//! 含 STM 或敏感列的传播入口：纯 NBody 42D/6D、编译型力模型 STM 与 IAS15。

use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use e2m2e_forces::forces::compiled::CompiledForce;
use e2m2e_propagation::rk_methods::RkMethod;

/// Python 接口：42 维增广状态传播（状态 + STM）。
///
/// 纯 N 体模型（EARTH/MOON/SUN 等），用于星历修正的逐段积分。
/// 调用 ``e2m2e-forces`` 的 ``propagate_with_stm`` （DOP853 + STM 变分方程）。
///
/// **参数**
///
/// - ``bodies``: 天体名称列表（如 ``["EARTH", "MOON", "SUN"]`` ）
/// - ``origin``: 原点天体名称（如 ``"EARTH"`` ）
/// - ``gm_values``: 各天体的 GM（km^3/s^2），与 ``bodies`` 一一对应
/// - ``t_span``: ``(t_start, t_end)`` 积分区间（SPICE et 秒）
/// - ``t_eval``: 输出时间点数组
/// - ``initial_state``: 初始状态 ``[x, y, z, vx, vy, vz]`` （km, km/s）
/// - ``rtol``, ``atol``: 积分容差
/// - ``max_step``: 最大步长（秒），``None`` 则不限制
/// - ``max_steps``: 最大步数，``None`` 则用默认上限
///
/// **返回**
///
/// Python dict：``{"states": [[6], ...], "stm": [[36], ...], "time": [...]}``
#[pyfunction]
#[pyo3(signature = (bodies, origin, gm_values, t_span, t_eval, initial_state, rtol, atol, max_step=None, max_steps=None))]
#[allow(clippy::too_many_arguments)]
pub fn propagate_with_stm_py(
    bodies: Vec<String>,
    origin: String,
    gm_values: Vec<f64>,
    t_span: (f64, f64),
    t_eval: Vec<f64>,
    initial_state: Vec<f64>,
    rtol: f64,
    atol: f64,
    max_step: Option<f64>,
    max_steps: Option<usize>,
    py: Python<'_>,
) -> PyResult<PyObject> {
    use e2m2e_forces::forces::nbody_stm::{propagate_with_stm, NBodyConfig};

    if initial_state.len() != 6 {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "initial_state must have length 6, got {}",
            initial_state.len()
        )));
    }
    if gm_values.len() != bodies.len() {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "gm_values length ({}) must match bodies length ({})",
            gm_values.len(),
            bodies.len()
        )));
    }
    if t_eval.is_empty() {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "t_eval must not be empty",
        ));
    }

    let config = NBodyConfig {
        bodies,
        origin,
        gm_values,
    };

    let mut state0 = [0.0_f64; 6];
    state0.copy_from_slice(&initial_state);

    let result = py
        .allow_threads(move || {
            propagate_with_stm(
                &config, t_span, &t_eval, &state0, rtol, atol, max_step, max_steps,
            )
        })
        .map_err(|e| crate::propagate_error_to_pyerr(py, "NBody STM propagation failed", e))?;

    // 转为 Python 对象
    let states_list: Vec<Vec<f64>> = result.states.iter().map(|s| s.to_vec()).collect();
    let stm_list: Vec<Vec<f64>> = result.stms.iter().map(|s| s.to_vec()).collect();

    let dict = PyDict::new(py);
    dict.set_item("states", states_list)?;
    dict.set_item("stm", stm_list)?;
    dict.set_item("time", result.times)?;
    Ok(dict.into())
}

/// Python 接口：6 维纯状态传播（不含 STM）。
///
/// 纯 N 体模型，与 `propagate_with_stm_py` 同用 `solve_ivp_capped` ，保证
/// 两条路径的 states 前 6 维逐位相等（parity）。供 `EphemerisDynamics`
/// 的纯状态路径（`with_stm=False` ）透明走 Rust，省去 42 维 STM 的开销。
///
/// # 参数
/// 同 `propagate_with_stm_py` ，但不返回 STM。
///
/// # 返回
/// Python dict：`{"states": [[6], ...], "time": [...]}`
#[pyfunction]
#[pyo3(signature = (bodies, origin, gm_values, t_span, t_eval, initial_state, rtol, atol, max_step=None, max_steps=None))]
#[allow(clippy::too_many_arguments)]
pub fn propagate_with_state_py(
    bodies: Vec<String>,
    origin: String,
    gm_values: Vec<f64>,
    t_span: (f64, f64),
    t_eval: Vec<f64>,
    initial_state: Vec<f64>,
    rtol: f64,
    atol: f64,
    max_step: Option<f64>,
    max_steps: Option<usize>,
    py: Python<'_>,
) -> PyResult<PyObject> {
    use e2m2e_forces::forces::nbody_stm::{propagate_with_state, NBodyConfig};

    if initial_state.len() != 6 {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "initial_state must have length 6, got {}",
            initial_state.len()
        )));
    }
    if gm_values.len() != bodies.len() {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "gm_values length ({}) must match bodies length ({})",
            gm_values.len(),
            bodies.len()
        )));
    }
    if t_eval.is_empty() {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "t_eval must not be empty",
        ));
    }

    let config = NBodyConfig {
        bodies,
        origin,
        gm_values,
    };

    let mut state0 = [0.0_f64; 6];
    state0.copy_from_slice(&initial_state);

    let result = py
        .allow_threads(move || {
            propagate_with_state(
                &config, t_span, &t_eval, &state0, rtol, atol, max_step, max_steps,
            )
        })
        .map_err(|e| crate::propagate_error_to_pyerr(py, "NBody propagation failed", e))?;

    let states_list: Vec<Vec<f64>> = result.states.iter().map(|s| s.to_vec()).collect();

    let dict = PyDict::new(py);
    dict.set_item("states", states_list)?;
    dict.set_item("time", result.times)?;
    Ok(dict.into())
}

/// 编译型力模型 + STM 的 PD45 传播（消除 cspice 隔离）。
///
/// 与 ``propagate_with_stm_py`` （纯 NBody）不同，本函数支持所有编译型力模型：
/// PointMass、GravityField、ThirdBody、IndirectTerm、SRP、Relativistic。
/// 使用 integrators crate 的 cspice 实例，避免跨 .so 内核池隔离问题。
///
/// **参数**
///
/// - ``observer``: 传播系 origin 天体名（如 "EARTH"）
/// - ``forces_py``: force 元组列表（格式同 ``propagate_compiled`` ）
/// - ``t_span``: ``(t_start, t_end)`` 积分区间（SPICE et 秒）
/// - ``t_eval``: 输出时间点数组
/// - ``initial_state``: 初始状态 ``[x, y, z, vx, vy, vz]`` （km, km/s）
/// - ``rtol``, ``atol``: 积分容差
/// - ``max_step``: 最大步长（秒），``None`` 则不限制
/// - ``max_steps``: 最大步数，``None`` 则用默认上限
/// - ``sens_params``: 可选，``[(force_index, "cr"|"cd"), ...]`` 参数敏感列。
///   ``force_index`` 是 ``forces_py`` 中的下标；每条参数追加
///   ``partial [r,v]/partial p`` 敏感列（ASSIST 式一阶变分方程）。
///
/// **返回**
///
/// Python dict：``{"states": [[6], ...], "stm": [[36], ...], "time": [...],
/// "n_steps": int, "n_rejected": int}``；带 ``sens_params`` 时额外含
/// ``"sensitivity": [[6·n_params], ...]``（列序同 ``sens_params``）。
#[pyfunction]
#[pyo3(signature = (observer, forces_py, t_span, t_eval, initial_state, rtol, atol, max_step=None, max_steps=None, method=RkMethod::Pd78, sens_params=None))]
#[allow(clippy::too_many_arguments)]
pub fn propagate_compiled_stm_py(
    observer: &str,
    forces_py: &Bound<'_, PyList>,
    t_span: (f64, f64),
    t_eval: Vec<f64>,
    initial_state: Vec<f64>,
    rtol: f64,
    atol: f64,
    max_step: Option<f64>,
    max_steps: Option<usize>,
    method: RkMethod,
    sens_params: Option<Vec<(usize, String)>>,
    py: Python<'_>,
) -> PyResult<PyObject> {
    use e2m2e_forces::forces::compiled_stm::propagate_compiled_stm_sens;

    if initial_state.len() != 6 {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "initial_state must have length 6, got {}",
            initial_state.len()
        )));
    }
    if t_eval.is_empty() {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "t_eval must not be empty",
        ));
    }

    let mut forces: Vec<CompiledForce> = Vec::with_capacity(forces_py.len());
    for item in forces_py.iter() {
        forces.push(crate::force_parse::parse_force_tuple(&item)?);
    }
    let sens = parse_sens_params(sens_params, forces.len())?;
    let has_sens = !sens.is_empty();

    let mut state0 = [0.0_f64; 6];
    state0.copy_from_slice(&initial_state);

    let result = py
        .allow_threads(move || {
            propagate_compiled_stm_sens(
                &forces, observer, t_span, &t_eval, &state0, rtol, atol, max_step, max_steps,
                method, &sens,
            )
        })
        .map_err(|e| {
            pyo3::exceptions::PyRuntimeError::new_err(format!("STM propagation failed: {}", e))
        })?;

    let states_list: Vec<Vec<f64>> = result.states.iter().map(|s| s.to_vec()).collect();
    let stm_list: Vec<Vec<f64>> = result.stms.iter().map(|s| s.to_vec()).collect();

    let dict = PyDict::new(py);
    dict.set_item("states", states_list)?;
    dict.set_item("stm", stm_list)?;
    dict.set_item("time", result.times)?;
    dict.set_item("n_steps", result.n_steps)?;
    dict.set_item("n_rejected", result.n_rejected)?;
    if has_sens {
        dict.set_item("sensitivity", result.sensitivities)?;
    }
    Ok(dict.into())
}

/// 解析 ``sens_params`` 为 ``(force_index, SensParam)`` 列表。
fn parse_sens_params(
    sens_params: Option<Vec<(usize, String)>>,
    n_forces: usize,
) -> PyResult<Vec<(usize, e2m2e_forces::forces::compiled::SensParam)>> {
    use e2m2e_forces::forces::compiled::SensParam;
    let mut out = Vec::new();
    for (force_idx, kind) in sens_params.unwrap_or_default() {
        if force_idx >= n_forces {
            return Err(pyo3::exceptions::PyValueError::new_err(format!(
                "sens_params force index {force_idx} out of range ({n_forces} forces)"
            )));
        }
        let param = SensParam::parse(&kind).ok_or_else(|| {
            pyo3::exceptions::PyValueError::new_err(format!(
                "unknown sensitivity parameter {kind:?} (valid: \"cr\", \"cd\")"
            ))
        })?;
        out.push((force_idx, param));
    }
    Ok(out)
}

/// 编译型力模型的 IAS15 传播（15 阶 Gauss-Radau，补偿求和）。
///
/// 与 RK 路径的差异：变阶预测-校正、容差 ``tol`` 为相对加速度采样量级
/// （单参数，无 rtol/atol 之分）、长弧段误差按 Brouwer 律 n^(1/2) 增长。
/// 适合高精度长弧段外推与近距交会（步长自动收缩）。
///
/// **参数**
///
/// - ``observer``, ``forces_py``, ``t_span``, ``t_eval``, ``initial_state``:
///   同 ``propagate_compiled_stm_py``
/// - ``tol``: 相对容差（建议 1e-12 ~ 1e-14）
/// - ``max_step``, ``max_steps``: 同 ``propagate_compiled_stm_py``
/// - ``with_stm``: 是否同时积分 6×6 STM（初值单位阵）
/// - ``sens_params``: 可选参数敏感列，格式同 ``propagate_compiled_stm_py``
///
/// **返回**
///
/// Python dict：``{"states": [[6], ...], "time": [...], "n_steps": int,
/// "n_rejected": int}``；``with_stm=True`` 时含 ``"stm"``，带
/// ``sens_params`` 时含 ``"sensitivity"``。
#[pyfunction]
#[pyo3(signature = (observer, forces_py, t_span, t_eval, initial_state, tol, max_step=None, max_steps=None, with_stm=false, sens_params=None))]
#[allow(clippy::too_many_arguments)]
pub fn propagate_compiled_ias15_py(
    observer: &str,
    forces_py: &Bound<'_, PyList>,
    t_span: (f64, f64),
    t_eval: Vec<f64>,
    initial_state: Vec<f64>,
    tol: f64,
    max_step: Option<f64>,
    max_steps: Option<usize>,
    with_stm: bool,
    sens_params: Option<Vec<(usize, String)>>,
    py: Python<'_>,
) -> PyResult<PyObject> {
    use e2m2e_forces::forces::compiled_ias15::propagate_compiled_ias15;

    if initial_state.len() != 6 {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "initial_state must have length 6, got {}",
            initial_state.len()
        )));
    }
    if t_eval.is_empty() {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "t_eval must not be empty",
        ));
    }

    let mut forces: Vec<CompiledForce> = Vec::with_capacity(forces_py.len());
    for item in forces_py.iter() {
        forces.push(crate::force_parse::parse_force_tuple(&item)?);
    }
    let sens = parse_sens_params(sens_params, forces.len())?;

    let mut state0 = [0.0_f64; 6];
    state0.copy_from_slice(&initial_state);

    let result = py
        .allow_threads(|| {
            propagate_compiled_ias15(
                &forces, observer, t_span, &t_eval, &state0, tol, max_step, max_steps, with_stm,
                &sens,
            )
        })
        .map_err(|e| {
            pyo3::exceptions::PyRuntimeError::new_err(format!("IAS15 propagation failed: {}", e))
        })?;

    let states_list: Vec<Vec<f64>> = result.states.iter().map(|s| s.to_vec()).collect();

    let dict = PyDict::new(py);
    dict.set_item("states", states_list)?;
    dict.set_item("time", result.times)?;
    dict.set_item("n_steps", result.n_steps)?;
    dict.set_item("n_rejected", result.n_rejected)?;
    if with_stm {
        let stm_list: Vec<Vec<f64>> = result.stms.iter().map(|s| s.to_vec()).collect();
        dict.set_item("stm", stm_list)?;
    }
    if !sens.is_empty() {
        dict.set_item("sensitivity", result.sensitivities)?;
    }
    Ok(dict.into())
}
