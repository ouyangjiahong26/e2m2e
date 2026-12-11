//! 6D 编译型力模型传播：单段 `propagate_compiled` 与多段并发
//! `propagate_segments_py`。

use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use e2m2e_forces::forces::compiled::{compute_total_acceleration, CompiledForce};
use e2m2e_propagation::rk_methods::RkMethod;

use super::core::{force_boundary, propagate_rk, validate_t_eval};

/// 全 Rust 力模型传播器（不再跨 Python 与 Rust 的边界调用）。
///
/// Python 侧把所有 force 序列化为元组列表，Rust 在内部循环里直接调
/// `compute_total_acceleration` ，每个 RK 子阶段不再跨界回 Python。
/// 参数解析在持 GIL 段完成，积分核心在 `allow_threads` 内运行。
///
/// # 参数
/// - `method`: RkMethod
/// - `t0`/`y0`: 初始时刻与状态
/// - `h_init`: 初始步长
/// - `tol`: 容差
/// - `t_eval`: 评估时刻数组，须非空、单调且落在 `t0` 的积分方向一侧
/// - `observer`: 传播系 origin（如 "EARTH"）
/// - `forces_py`: force 元组列表
/// - `max_steps`: 最大步数
///
/// # 返回
/// Python dict：`{"time": [...], "states": [[...]], "n_steps": int, "n_rejected": int, "n_steps_capped": int}`
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn propagate_compiled(
    method: RkMethod,
    t0: f64,
    y0: Vec<f64>,
    h_init: f64,
    tol: f64,
    t_eval: Vec<f64>,
    observer: &str,
    forces_py: &Bound<'_, PyList>,
    max_steps: usize,
    py: Python<'_>,
) -> PyResult<PyObject> {
    if y0.len() != 6 {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "y0 must have length 6, got {}",
            y0.len()
        )));
    }
    if tol <= 0.0 || h_init <= 0.0 {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "tol and h_init must be positive",
        ));
    }
    validate_t_eval(&t_eval, t0, false).map_err(pyo3::exceptions::PyValueError::new_err)?;

    let mut forces: Vec<CompiledForce> = Vec::with_capacity(forces_py.len());
    for item in forces_py.iter() {
        forces.push(crate::force_parse::parse_force_tuple(&item)?);
    }

    // 释 GIL 段：RK 主循环 + 每步 compute_total_acceleration（纯 Rust，
    // cspice 走 FFI）。闭包内不构造 PyErr，错误以 String 回传后在此转换。
    let result = py
        .allow_threads(move || {
            let rhs = |ti: f64, yi: &[f64]| {
                let state6 = [yi[0], yi[1], yi[2], yi[3], yi[4], yi[5]];
                compute_total_acceleration(&forces, ti, &state6, observer)
                    .map(|a| vec![yi[3], yi[4], yi[5], a[0], a[1], a[2]])
            };
            propagate_rk(
                method,
                t0,
                &y0,
                h_init,
                tol,
                &t_eval,
                max_steps,
                rhs,
                force_boundary(&forces),
            )
        })
        .map_err(pyo3::exceptions::PyRuntimeError::new_err)?;

    let dict = PyDict::new(py);
    dict.set_item("time", result.times)?;
    dict.set_item("states", result.states)?;
    dict.set_item("n_steps", result.n_steps)?;
    dict.set_item("n_rejected", result.n_rejected)?;
    dict.set_item("n_steps_capped", result.n_steps_capped)?;
    Ok(dict.into())
}

/// 多段并发积分（segmented 逐段积分填 et_grid 用）。
///
/// 每段从 ``seg_states[i]`` 积分到 ``seg_t1[i]`` ，输出 ``t_eval_list[i]``
/// 逐点对应的状态序列（不追加段终点，语义同 `propagate_compiled` ）。
/// 段间独立（只依赖本段输入），rayon 并发，并行前提与多重打靶段积分相同
/// （strict + 预采样星历缓存，零 cspice FFI）。rayon 保序 collect，各段积分
/// 确定，因此并行与串行位级一致（``E2M2E_MS_PARALLEL=0`` 强制串行）。
///
/// 初值步长上限复刻 Python ``ForceModel._estimate_initial_step`` （2 pi r/v/100）。
/// 退化状态（|r|=0 或 |v|=0）没有轨道周期可估，取整个积分区间，与 Python
/// 侧一致，避免短段被 1e-6 倍区间的小步上限拆成上百万步。
/// 与 ``fm.propagate`` 路径的步长控制语义一致。
#[pyfunction]
#[pyo3(signature = (observer, forces, seg_t0, seg_t1, seg_states, t_eval_list, rtol, max_steps=500_000, method=RkMethod::Pd45))]
#[allow(clippy::too_many_arguments)]
pub fn propagate_segments_py(
    observer: &str,
    forces: Vec<PyObject>,
    seg_t0: Vec<f64>,
    seg_t1: Vec<f64>,
    seg_states: Vec<Vec<f64>>,
    t_eval_list: Vec<Vec<f64>>,
    rtol: f64,
    max_steps: usize,
    method: RkMethod,
    py: Python<'_>,
) -> PyResult<Vec<Vec<Vec<f64>>>> {
    let n_seg = seg_t0.len();
    if seg_t1.len() != n_seg || seg_states.len() != n_seg || t_eval_list.len() != n_seg {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "seg_t0/seg_t1/seg_states/t_eval_list 长度必须一致",
        ));
    }
    if forces.is_empty() {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "forces must not be empty",
        ));
    }
    for (index, t_eval) in t_eval_list.iter().enumerate() {
        validate_t_eval(t_eval, seg_t0[index], false).map_err(|msg| {
            pyo3::exceptions::PyValueError::new_err(format!("segment {index}: {msg}"))
        })?;
    }

    // 解析 forces: Vec<PyObject> -> Vec<CompiledForce>
    let mut compiled_forces: Vec<CompiledForce> = Vec::with_capacity(forces.len());
    for item in &forces {
        compiled_forces.push(crate::force_parse::parse_force_tuple(
            &item.bind(py).as_borrowed(),
        )?);
    }
    // 状态转 6 元组
    let states6: Vec<[f64; 6]> = seg_states
        .iter()
        .map(|s| {
            if s.len() != 6 {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "state must have 6 elements",
                ));
            }
            Ok([s[0], s[1], s[2], s[3], s[4], s[5]])
        })
        .collect::<PyResult<Vec<_>>>()?;

    let parallel = std::env::var("E2M2E_MS_PARALLEL").map_or(true, |v| v != "0");
    let run = |i: usize| -> Result<Vec<Vec<f64>>, String> {
        let y0 = &states6[i];
        let r = (y0[0] * y0[0] + y0[1] * y0[1] + y0[2] * y0[2]).sqrt();
        let v = (y0[3] * y0[3] + y0[4] * y0[4] + y0[5] * y0[5]).sqrt();
        let h_init = if r == 0.0 || v == 0.0 {
            (seg_t1[i] - seg_t0[i]).abs()
        } else {
            2.0 * std::f64::consts::PI * r / v / 100.0
        };
        let rhs = |ti: f64, yi: &[f64]| {
            let state6 = [yi[0], yi[1], yi[2], yi[3], yi[4], yi[5]];
            compute_total_acceleration(&compiled_forces, ti, &state6, observer)
                .map(|a| vec![yi[3], yi[4], yi[5], a[0], a[1], a[2]])
        };
        let result = propagate_rk(
            method,
            seg_t0[i],
            y0,
            h_init,
            rtol,
            &t_eval_list[i],
            max_steps,
            rhs,
            force_boundary(&compiled_forces),
        )?;
        Ok(result.states)
    };
    let results: Vec<Result<Vec<Vec<f64>>, String>> =
        py.allow_threads(move || -> Vec<Result<Vec<Vec<f64>>, String>> {
            if parallel {
                use rayon::prelude::*;
                (0..n_seg).into_par_iter().map(run).collect()
            } else {
                (0..n_seg).map(run).collect()
            }
        });
    let mut all = Vec::with_capacity(n_seg);
    for r in results {
        all.push(r.map_err(pyo3::exceptions::PyRuntimeError::new_err)?);
    }
    Ok(all)
}
