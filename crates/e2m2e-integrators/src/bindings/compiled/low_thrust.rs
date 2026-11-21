//! 7D 可变质量低推力传播、64D 灵敏度传播与 7D 单点求值。

use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use e2m2e_forces::forces::augmented_state::{
    augmented_eom_7d, augmented_eom_7d_with_sensitivity, ThrustParams,
};
use e2m2e_forces::forces::compiled::CompiledForce;
use e2m2e_propagation::rk_methods::RkMethod;

use super::core::{force_boundary, propagate_rk, validate_t_eval};

/// 7D 可变质量低推力传播：状态 `[x, y, z, vx, vy, vz, m]` 。
///
/// 受控动力学复用 `e2m2e-forces` 的 `augmented_eom_7d` ：重力走
/// `compute_total_acceleration` ，推力与质量流走 `ThrustParams` 。控制律为
/// 常量 throttle 与常量方向（与 `ThrustParams` 的常量语义对齐）；时变控制
/// 留待求解器期次。反向传播不受支持，递减 `t_eval` 报 `ValueError`。
///
/// # 参数
/// - `method`: RK 方法
/// - `t0`: 起始时刻（SPICE et 秒）
/// - `y0`: 初始状态，长度 7
/// - `h_init`: 初始步长
/// - `tol`: 步长误差容差
/// - `t_eval`: 评估时刻数组，须非空且从 `t0` 单调递增
/// - `observer`: 传播系 origin（如 "EARTH"）
/// - `forces_py`: 非推力 force 元组列表（格式同 `propagate_compiled` ）
/// - `thrust_spec`: `(t_max, isp, throttle, dir_x, dir_y, dir_z)`
/// - `max_steps`: 最大步数
///
/// # 返回
/// Python dict：`{"time": [...], "states": [[7], ...], "n_steps": int, "n_rejected": int, "n_steps_capped": int}`
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn propagate_compiled_lowthrust(
    method: RkMethod,
    t0: f64,
    y0: Vec<f64>,
    h_init: f64,
    tol: f64,
    t_eval: Vec<f64>,
    observer: &str,
    forces_py: &Bound<'_, PyList>,
    thrust_spec: (f64, f64, f64, f64, f64, f64),
    max_steps: usize,
    py: Python<'_>,
) -> PyResult<PyObject> {
    if y0.len() != 7 {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "y0 must have length 7 (low-thrust augmented state), got {}",
            y0.len()
        )));
    }
    if y0[6] <= 0.0 {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "initial mass (y0[6]) must be positive, got {}",
            y0[6]
        )));
    }
    if tol <= 0.0 || h_init <= 0.0 {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "tol and h_init must be positive",
        ));
    }
    validate_t_eval(&t_eval, t0, true).map_err(pyo3::exceptions::PyValueError::new_err)?;

    let (t_max, isp, throttle, dir_x, dir_y, dir_z) = thrust_spec;
    if !(0.0..=1.0).contains(&throttle) {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "throttle must be in [0, 1], got {throttle}"
        )));
    }
    let dir_norm = (dir_x * dir_x + dir_y * dir_y + dir_z * dir_z).sqrt();
    if throttle > 0.0 && dir_norm < 1e-15 {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "thrust direction must be non-zero when throttle > 0",
        ));
    }
    // 归一化方向（throttle=0 时方向不影响结果，给个占位单位向量避免 NaN）
    let direction: [f64; 3] = if dir_norm > 1e-15 {
        [dir_x / dir_norm, dir_y / dir_norm, dir_z / dir_norm]
    } else {
        [1.0, 0.0, 0.0]
    };
    let thrust = ThrustParams {
        t_max,
        isp,
        throttle,
        direction,
    };

    let mut forces: Vec<CompiledForce> = Vec::with_capacity(forces_py.len());
    for item in forces_py.iter() {
        forces.push(crate::force_parse::parse_force_tuple(&item)?);
    }

    let result = py
        .allow_threads(move || {
            let rhs = |ti: f64, yi: &[f64]| {
                let state7 = [yi[0], yi[1], yi[2], yi[3], yi[4], yi[5], yi[6]];
                augmented_eom_7d(&forces, observer, ti, &state7, &thrust)
                    .map(|d| vec![d[0], d[1], d[2], d[3], d[4], d[5], d[6]])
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

/// 7D 可变质量低推力 + 灵敏度传播（64D 增广状态）。
///
/// 在 ``propagate_compiled_lowthrust`` （7D 受控）基础上，同时积分：
/// - Phi（6×6 状态对初值 STM，链式接龙用）
/// - S（7×3 状态对控制参数 (throttle, theta_1, theta_2) 的灵敏度）
///
/// 一次传播同时产出末端状态、STM、灵敏度，供低推力求解器组装解析雅可比
/// （替代 SLSQP 数值差分）。详见 ``docs/plans/lowthrust-analytic-jacobian-prd.md`` 。
///
/// **参数**
///
/// - ``method``: RK 方法
/// - ``t0``: 起始时刻（SPICE et 秒）
/// - ``y0``: 初始状态，长度 7
/// - ``h_init``, ``tol``: 步长控制
/// - ``t_eval``: 评估时刻数组，须非空且从 ``t0`` 单调递增
/// - ``observer``: 传播系 origin
/// - ``forces_py``: 非推力 force 元组列表
/// - ``thrust_spec``: ``(t_max, isp, throttle, theta_1, theta_2)``
/// - ``max_steps``: 最大步数
///
/// **返回**
///
/// Python dict：``{"time": [...], "states": [[7]], "stm": [[36]], "sensitivity": [[21]], "n_steps": int, "n_rejected": int, "n_steps_capped": int}`` （逐 ``t_eval`` 点输出）
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn propagate_compiled_lowthrust_sensitivity(
    method: RkMethod,
    t0: f64,
    y0: Vec<f64>,
    h_init: f64,
    tol: f64,
    t_eval: Vec<f64>,
    observer: &str,
    forces_py: &Bound<'_, PyList>,
    thrust_spec: (f64, f64, f64, f64, f64),
    max_steps: usize,
    py: Python<'_>,
) -> PyResult<PyObject> {
    if y0.len() != 7 {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "y0 must have length 7, got {}",
            y0.len()
        )));
    }
    if y0[6] <= 0.0 {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "initial mass (y0[6]) must be positive, got {}",
            y0[6]
        )));
    }
    if tol <= 0.0 || h_init <= 0.0 {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "tol and h_init must be positive",
        ));
    }
    validate_t_eval(&t_eval, t0, true).map_err(pyo3::exceptions::PyValueError::new_err)?;

    let (t_max, isp, throttle, theta1, theta2) = thrust_spec;
    if !(0.0..=1.0).contains(&throttle) {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "throttle must be in [0, 1], got {throttle}"
        )));
    }
    let thrust = ThrustParams {
        t_max,
        isp,
        throttle,
        // 方向由 (theta_1,theta_2) 在 EOM 内部参数化，这里给占位单位向量
        direction: [1.0, 0.0, 0.0],
    };

    let mut forces: Vec<CompiledForce> = Vec::with_capacity(forces_py.len());
    for item in forces_py.iter() {
        forces.push(crate::force_parse::parse_force_tuple(&item)?);
    }

    // 初始 64D 增广状态：[x_7, Phi=I_6, S=0]
    let mut state64 = vec![0.0_f64; 64];
    state64[..7].copy_from_slice(&y0);
    for i in 0..6 {
        state64[7 + i * 6 + i] = 1.0; // Phi(0) = I_6
    }

    let result = py
        .allow_threads(move || {
            let rhs = |ti: f64, yi: &[f64]| {
                let mut state = [0.0_f64; 64];
                state.copy_from_slice(&yi[..64]);
                augmented_eom_7d_with_sensitivity(
                    &forces, observer, ti, &state, &thrust, theta1, theta2,
                )
                .map(|d| d.to_vec())
            };
            propagate_rk(
                method,
                t0,
                &state64,
                h_init,
                tol,
                &t_eval,
                max_steps,
                rhs,
                force_boundary(&forces),
            )
        })
        .map_err(pyo3::exceptions::PyRuntimeError::new_err)?;

    let states: Vec<Vec<f64>> = result.states.iter().map(|y| y[..7].to_vec()).collect();
    let stms: Vec<Vec<f64>> = result.states.iter().map(|y| y[7..43].to_vec()).collect();
    let sens: Vec<Vec<f64>> = result.states.iter().map(|y| y[43..64].to_vec()).collect();

    let dict = PyDict::new(py);
    dict.set_item("time", result.times)?;
    dict.set_item("states", states)?;
    dict.set_item("stm", stms)?;
    dict.set_item("sensitivity", sens)?;
    dict.set_item("n_steps", result.n_steps)?;
    dict.set_item("n_rejected", result.n_rejected)?;
    dict.set_item("n_steps_capped", result.n_steps_capped)?;
    Ok(dict.into())
}

/// 7D 受控动力学单点求值（配点法用）。
///
/// 包装 `augmented_eom_7d` ：给定状态 `[r,v,m]` 与控制参数
/// `(t_max, isp, throttle, theta_1, theta_2)` ，返回 7D 导数。方向由角度参数化还原。
///
/// # 参数
/// - `forces_py`: 非推力 force 元组列表（格式同 `propagate_compiled` ）
/// - `observer`: 传播系 origin
/// - `et`: 历元时刻（SPICE et 秒）
/// - `state7`: 状态 `[x,y,z,vx,vy,vz,m]`
/// - `thrust_spec`: `(t_max, isp, throttle, theta_1, theta_2)`
///
/// # 返回
/// 7D 导数 `[vx,vy,vz, ax,ay,az, m_dot]`
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn augmented_eom_7d_py(
    forces_py: &Bound<'_, PyList>,
    observer: &str,
    et: f64,
    state7: Vec<f64>,
    thrust_spec: (f64, f64, f64, f64, f64),
    py: Python<'_>,
) -> PyResult<PyObject> {
    if state7.len() != 7 {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "state7 must have length 7, got {}",
            state7.len()
        )));
    }
    let (t_max, isp, throttle, theta1, theta2) = thrust_spec;
    // 角度参数化方向（与 sensitivity 出口一致）
    let direction = [
        theta1.cos() * theta2.cos(),
        theta1.sin() * theta2.cos(),
        theta2.sin(),
    ];
    let thrust = ThrustParams {
        t_max,
        isp,
        throttle,
        direction,
    };

    let mut forces: Vec<CompiledForce> = Vec::with_capacity(forces_py.len());
    for item in forces_py.iter() {
        forces.push(crate::force_parse::parse_force_tuple(&item)?);
    }

    let mut s = [0.0_f64; 7];
    s.copy_from_slice(&state7);
    let d = augmented_eom_7d(&forces, observer, et, &s, &thrust)
        .map_err(pyo3::exceptions::PyRuntimeError::new_err)?;
    Ok(PyList::new(py, d.iter())?.into())
}
