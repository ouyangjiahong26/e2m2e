//! 地心 EM/EMS 宿命的 DA 多项式流内核（issue #826，ADR 0059）。
//!
//! 制图内核 `cartography` 逐格做一次 PD78 传播，得到该格的 MEGNO 与宿命。
//! 本模块把同一套地心 EM/EMS 动力学连同 MEGNO 累加量一起多项式化：以格心
//! 初值的六分量偏差为 DA 变量（变量 1..=6 对应 delta x, delta y, delta z, delta vx, delta vy, delta vz），
//! 初值多项式取恒等映射 `y_i = constant(y_0_i) + variable(i)`，在 DA 算术下用
//! 固定步长经典 RK4 积分增广系统，各求值时刻给出格内任意初值偏差的状态、
//! MEGNO 瞬时值与 MEGNO 均值。
//!
//! # 增广状态
//!
//! 与 `cartography::fate_map_eom` 的 16 维 f64 增广一致，DA 侧为 14 个多项式：
//!
//! ```text
//! [r(3), v(3), delta r(3), delta v(3), I_1, I_2]
//! ```
//!
//! 切向量 delta 是独立积分的辅助多项式（初值单位 x 向量，常数多项式），走变分
//! 方程 `delta r_dot = delta v`、`delta v_dot = J(r)·delta r`。`J(r)` 由解析雅可比在 DA 算术下求值，
//! 因此 delta 的初值偏差依赖保留到完整截断阶，MEGNO 的格内变化与状态同阶。
//! 步边界按常数模长重归一化 delta（阈值与 `cartography` 相同），重归一化只乘
//! 常数因子，不改变 MEGNO 的比值。
//!
//! MEGNO 累加量逐项照抄 f64 内核：
//!
//! ```text
//! I_1_dot = t·(delta·delta_dot)/|delta|^2,  I_2_dot = 2·I_1/t
//! ```
//!
//! 求值时刻给出 `Y = 2·I_1/t` 与 `Y_bar = I_2/t` 的多项式。t = 0 时两者取常数零。
//!
//! # 宿命判据
//!
//! 判据与 `cartography` 一致：再入 `|r| <= R_earth`、撞月 `|r - r_moon| <= R_moon`、
//! 逃逸 `|r| >= r_H_earth`，优先序再入、撞月、逃逸。多项式流不提前停止，整窗
//! 积分完成后由 [`evaluate_fate_da`] 在求值时刻序列上求点和判据：
//!
//! - 点求值：给定格内偏差，求各时刻状态与 MEGNO，按相邻求值时刻的判据
//!   函数符号变化判定穿越，时刻按同一线性插值约定给出。
//! - 格内一致性：[`fate_da_cell_bounds`] 对偏差盒 `[-h, +h]` 给出三个判据
//!   函数的保守包围（单项式系数按半宽缩放后按 `Da::bound` 的约定求包围），逐时刻
//!   表达为 met（整盒满足）、unmet（整盒不满足）与 mixed（盒内不一致）。
//!   这里的包围只针对 1..=order 阶截断多项式，不含截断余项，且只对给定
//!   求值时刻成立，相邻时刻之间没有保证。分裂决策由后续 issue 驱动，本模块
//!   只负责可求值。
//!
//! # 与 f64 版的处理方式差异
//!
//! 固定步长 RK4 不设误差控制，精度由调用方给的步长决定。f64 版是 PD78 自适应
//! 且可终端早停。DA 版对整窗积分，因此同一格的逃逸时刻分辨率由 `t_eval`
//! 决定。DA 版右端项同样不设最小距离钳制，近碰撞在 DA 算术下表现为奇点，
//! 按 `DaFlowError::Runtime` 上抛。
//!
//! # 上下文约定
//!
//! DA 上下文是进程级全局状态，由调用方初始化（Python 侧 `da_init_py`）。
//! 数值初值入口只校验（已初始化、变量数 >= 6、截断阶在 1..=上下文阶数内）
//! 并临时切换线程局部截断阶，返回前恢复旧值，绝不自行 re-init。接受多项式
//! 初值的入口不限制变量数：状态变量由调用方决定，切向量与 MEGNO 累加量取
//! 常数初值，不额外占用变量。

use crate::cartography::{inv_cube, FateMapConfig, KeplerBody};
use crate::polynomial_flow::DaFlowError;
use e2m2e_da::{catch_da_panic, sqrt, Da};

/// delta 模长重归一化界（与 `cartography` 一致）。
const DELTA_NORM_LO: f64 = 1e-100;
const DELTA_NORM_HI: f64 = 1e100;

/// DA 多项式流的配置。只保留传播需要的字段。求值时刻由调用方另给。
#[derive(Clone, Copy)]
pub struct FateDaConfig {
    pub earth_gm: f64,
    pub moon: KeplerBody,
    /// EMS 模型加太阳点质量。None = EM 模型。
    pub sun: Option<KeplerBody>,
    pub earth_radius_km: f64,
    pub moon_radius_km: f64,
    /// 地球 Hill 界（逃逸判据），km。
    pub hill_earth_km: f64,
    /// 积分窗（s）。
    pub span_s: f64,
}

impl From<&FateMapConfig> for FateDaConfig {
    fn from(config: &FateMapConfig) -> Self {
        Self {
            earth_gm: config.earth_gm,
            moon: config.moon,
            sun: config.sun,
            earth_radius_km: config.earth_radius_km,
            moon_radius_km: config.moon_radius_km,
            hill_earth_km: config.hill_earth_km,
            span_s: config.span_s,
        }
    }
}

/// 多项式流传播结果。`flows[k][i]` 是第 k 个求值时刻第 i 个状态分量的多项式，
/// `megno[k]` 与 `megno_mean[k]` 是同一点的 MEGNO 瞬时值与均值多项式。
pub struct FateDaResult {
    pub times: Vec<f64>,
    pub states: Vec<[f64; 6]>,
    pub flows: Vec<Vec<Da>>,
    pub megno: Vec<Da>,
    pub megno_mean: Vec<Da>,
    /// RK4 步数（含对齐求值时刻的截短步）。
    pub n_steps: usize,
}

/// 判据在偏差盒上的状态。met 表示整盒满足判据函数 g <= 0，unmet 表示整盒
/// g > 0，mixed 表示盒内两者皆有。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CriterionStatus {
    Met,
    Unmet,
    Mixed,
}

impl CriterionStatus {
    pub fn as_str(self) -> &'static str {
        match self {
            CriterionStatus::Met => "met",
            CriterionStatus::Unmet => "unmet",
            CriterionStatus::Mixed => "mixed",
        }
    }
}

/// 单个判据函数在偏差盒上的保守包围与状态。
#[derive(Clone, Copy, Debug)]
pub struct CriterionBound {
    pub lo: f64,
    pub hi: f64,
    pub status: CriterionStatus,
}

/// 单个求值时刻的格内判据报告。
#[derive(Clone, Copy, Debug)]
pub struct FateCellSample {
    pub reentry: CriterionBound,
    pub impact: CriterionBound,
    pub escape: CriterionBound,
}

/// 单点宿命求值结果。布尔量与时刻按首次穿越记录。`terminal` 取最早穿越步
/// 的优先序事件（0 再入、1 撞月、2 逃逸）。
pub struct FatePointVerdict {
    pub states: Vec<[f64; 6]>,
    pub megno: Vec<f64>,
    pub megno_mean: Vec<f64>,
    pub reentry: bool,
    pub t_reentry_s: Option<f64>,
    pub impact: bool,
    pub t_impact_s: Option<f64>,
    pub escaped: bool,
    pub t_escape_s: Option<f64>,
    pub terminal: Option<u8>,
    pub t_terminal_s: Option<f64>,
}

/// 地心点质量加速度及其对位置的雅可比，全部为 DA 多项式。
///
/// 逐项转写 `cartography::accel_and_jacobian` 的公式，只是把 f64 换成 `Da`：
/// 中心项 `-mu_earth r/r^3`，摄动天体直接项与间接项。雅可比只含直接项。
fn accel_and_jacobian_da(config: &FateDaConfig, r: &[Da; 3], t_s: f64) -> ([Da; 3], [[Da; 3]; 3]) {
    let r2 = r[0].clone().powi(2) + r[1].clone().powi(2) + r[2].clone().powi(2);
    let inv_r3 = sqrt(&r2).powi(-3);
    let inv_r5 = inv_r3.clone() * r2.powi(-1);
    let mut acc: [Da; 3] =
        std::array::from_fn(|i| r[i].clone() * inv_r3.clone() * (-config.earth_gm));
    let mut jac: [[Da; 3]; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let delta = if i == j { 1.0 } else { 0.0 };
            (r[i].clone() * r[j].clone() * inv_r5.clone() * (3.0 * config.earth_gm))
                - inv_r3.clone() * (delta * config.earth_gm)
        })
    });

    for body in [Some(config.moon), config.sun].into_iter().flatten() {
        let rb = body.position(t_s, config.earth_gm);
        let ib3 = inv_cube(rb[0] * rb[0] + rb[1] * rb[1] + rb[2] * rb[2]);
        let d: [Da; 3] = std::array::from_fn(|i| r[i].clone() - rb[i]);
        let d2 = d[0].clone().powi(2) + d[1].clone().powi(2) + d[2].clone().powi(2);
        let inv_d3 = sqrt(&d2).powi(-3);
        let inv_d5 = inv_d3.clone() / d2;
        for i in 0..3 {
            acc[i] = acc[i].clone()
                + d[i].clone() * inv_d3.clone() * (-body.gm)
                + (-body.gm * rb[i] * ib3);
            for j in 0..3 {
                let delta = if i == j { 1.0 } else { 0.0 };
                jac[i][j] = jac[i][j].clone()
                    + d[i].clone() * d[j].clone() * inv_d5.clone() * (3.0 * body.gm)
                    - inv_d3.clone() * (delta * body.gm);
            }
        }
    }
    (acc, jac)
}

/// 14 维增广右端项（状态、切向量、MEGNO 累加量）。
fn fate_da_eom(config: &FateDaConfig, t_s: f64, y: &[Da; 14]) -> [Da; 14] {
    let r = [y[0].clone(), y[1].clone(), y[2].clone()];
    let (acc, jac) = accel_and_jacobian_da(config, &r, t_s);

    let mut out: [Da; 14] = std::array::from_fn(|_| Da::constant(0.0));
    out[0] = y[3].clone();
    out[1] = y[4].clone();
    out[2] = y[5].clone();
    out[3] = acc[0].clone();
    out[4] = acc[1].clone();
    out[5] = acc[2].clone();
    out[6] = y[9].clone();
    out[7] = y[10].clone();
    out[8] = y[11].clone();
    for i in 0..3 {
        out[9 + i] = jac[i][0].clone() * y[6].clone()
            + jac[i][1].clone() * y[7].clone()
            + jac[i][2].clone() * y[8].clone();
    }

    let delta_sq = y[6].clone().powi(2)
        + y[7].clone().powi(2)
        + y[8].clone().powi(2)
        + y[9].clone().powi(2)
        + y[10].clone().powi(2)
        + y[11].clone().powi(2);
    if delta_sq.cons() > 0.0 {
        let delta_dot = y[6].clone() * y[9].clone()
            + y[7].clone() * y[10].clone()
            + y[8].clone() * y[11].clone()
            + y[9].clone() * out[9].clone()
            + y[10].clone() * out[10].clone()
            + y[11].clone() * out[11].clone();
        out[12] = delta_dot * t_s / delta_sq;
        if t_s > 0.0 {
            out[13] = y[12].clone() * (2.0 / t_s);
        }
    }
    out
}

/// `y + h·k` 逐分量构造（DA 二元运算按值取用操作数，中间量需克隆）。
fn add_scaled(y: &[Da; 14], k: &[Da; 14], scale: f64) -> [Da; 14] {
    std::array::from_fn(|i| y[i].clone() + k[i].clone() * scale)
}

/// 固定步长经典 RK4 的一步。
fn rk4_step_da(config: &FateDaConfig, t_s: f64, h: f64, y: &[Da; 14]) -> [Da; 14] {
    let k1 = fate_da_eom(config, t_s, y);
    let y2 = add_scaled(y, &k1, 0.5 * h);
    let k2 = fate_da_eom(config, t_s + 0.5 * h, &y2);
    let y3 = add_scaled(y, &k2, 0.5 * h);
    let k3 = fate_da_eom(config, t_s + 0.5 * h, &y3);
    let y4 = add_scaled(y, &k3, h);
    let k4 = fate_da_eom(config, t_s + h, &y4);
    std::array::from_fn(|i| {
        y[i].clone()
            + (k1[i].clone() + k2[i].clone() * 2.0 + k3[i].clone() * 2.0 + k4[i].clone())
                * (h / 6.0)
    })
}

/// 按常数模长重归一化切向多项式（与 `cartography` 同阈值）。
fn normalize_tangent(y: &mut [Da; 14]) {
    let norm = y[6..12]
        .iter()
        .map(|v| {
            let c = v.cons();
            c * c
        })
        .sum::<f64>()
        .sqrt();
    if norm > 0.0 && norm.is_finite() && !(DELTA_NORM_LO..=DELTA_NORM_HI).contains(&norm) {
        for v in y[6..12].iter_mut() {
            *v = v.clone() / norm;
        }
    }
}

/// 记录一个求值时刻（状态多项式、MEGNO 多项式与名义值）。
fn record_point(y: &[Da; 14], t_s: f64, result: &mut FateDaResult) {
    result.times.push(t_s);
    result.states.push(std::array::from_fn(|i| y[i].cons()));
    result.flows.push(y[..6].to_vec());
    if t_s > 0.0 {
        result.megno.push(y[12].clone() * (2.0 / t_s));
        result.megno_mean.push(y[13].clone() * (1.0 / t_s));
    } else {
        result.megno.push(Da::constant(0.0));
        result.megno_mean.push(Da::constant(0.0));
    }
}

/// DA 上下文与截断阶前置校验（不限制变量数）。
///
/// 接受外部多项式初值的入口用这个校验：状态变量由调用方决定，切向量与
/// MEGNO 累加量取常数初值，不额外占用变量。
fn validate_context(order: u32) -> Result<(), DaFlowError> {
    if !e2m2e_da::initialized() {
        return Err(DaFlowError::Context(
            "DA 上下文未初始化：请先 da_init_py(order, nvars)".to_string(),
        ));
    }
    let ctx_order = e2m2e_da::max_order();
    if order < 1 || order > ctx_order {
        return Err(DaFlowError::Context(format!(
            "截断阶 {order} 越界：当前 DA 上下文阶数上限 {ctx_order}\
             （set_truncation_order 会静默钳制），请传 1..={ctx_order} 或重新 da_init_py"
        )));
    }
    Ok(())
}

/// DA 上下文与参数前置校验（数值初值入口，固定六变量布局）。
fn validate_context_and_order(order: u32) -> Result<(), DaFlowError> {
    validate_context(order)?;
    let ctx_vars = e2m2e_da::max_variables();
    if ctx_vars < 6 {
        return Err(DaFlowError::Context(format!(
            "DA 上下文变量数 {ctx_vars} < 6：多项式流需要 6 个初值偏差变量，\
             请 da_init_py(order, 6)"
        )));
    }
    Ok(())
}

/// 步长前置校验。
fn validate_step(step: f64) -> Result<(), DaFlowError> {
    if !step.is_finite() || step <= 0.0 {
        return Err(DaFlowError::Context(format!(
            "step 必须为正的有限值（步长模长），得到 {step}"
        )));
    }
    Ok(())
}

/// DA 上下文、截断阶与步长前置校验。
fn validate_context_and_step(order: u32, step: f64) -> Result<(), DaFlowError> {
    validate_context_and_order(order)?;
    validate_step(step)
}

/// 校验求值时刻序列落在积分窗 `[0, span_s]` 内且严格递增。
fn validate_t_eval(span_s: f64, t_eval: &[f64]) -> Result<(), DaFlowError> {
    if t_eval.is_empty() {
        return Err(DaFlowError::Context("t_eval 不能为空".to_string()));
    }
    for &te in t_eval {
        if !te.is_finite() || te < 0.0 || te > span_s {
            return Err(DaFlowError::Context(format!(
                "t_eval 含越界点 {te}：须全部落在 [0, {span_s}] 闭区间内"
            )));
        }
    }
    for w in t_eval.windows(2) {
        if w[1] - w[0] <= 0.0 {
            return Err(DaFlowError::Context("t_eval 必须严格递增".to_string()));
        }
    }
    Ok(())
}

/// 地心 EM/EMS 宿命的 DA 多项式流传播。
///
/// 初值多项式为恒等映射 `constant(y_0_i) + variable(i+1)`，切向量取单位 x
/// 向量，MEGNO 累加量取常数零。事件序列为 `t_eval` 逐点加积分窗右端，
/// 每个事件按 `h = min(step, 事件间隔)` 步进。求值时刻记录名义状态、
/// 六分量多项式、MEGNO 瞬时值与均值多项式。
///
/// 传播中临时把线程截断阶切到 `order`，返回前恢复旧值。
///
/// # 错误
/// - [`DaFlowError::Context`]：上下文未初始化、变量数 < 6、截断阶越界、
///   积分窗或步长非正非有限、`t_eval` 为空、越界或非严格递增。
/// - [`DaFlowError::Runtime`]：传播期 DA 运算失败（如近碰撞除零）。
pub fn propagate_geocentric_fate_da(
    config: &FateDaConfig,
    t_eval: &[f64],
    initial_state: &[f64; 6],
    order: u32,
    step: f64,
) -> Result<FateDaResult, DaFlowError> {
    validate_context_and_step(order, step)?;
    validate_span(config.span_s)?;
    if !initial_state.iter().all(|v| v.is_finite()) {
        return Err(DaFlowError::Context(
            "initial_state 分量必须为有限值".to_string(),
        ));
    }
    validate_t_eval(config.span_s, t_eval)?;

    // 状态 6 维恒等映射，切向与 MEGNO 累加量为常数初值。
    let mut y: [Da; 14] = std::array::from_fn(|i| {
        if i < 6 {
            Da::constant(initial_state[i]) + Da::variable(i as u32 + 1)
        } else {
            Da::constant(0.0)
        }
    });
    y[6] = Da::constant(1.0);
    run_fate_propagation(config, t_eval, y, order, step)
}

/// 由调用方多项式初值出发的地心 EM/EMS 宿命 DA 多项式流（issue #788）。
///
/// 状态六分量直接取调用方给的多项式，变量个数与含义由调用方决定，例如
/// 制图的 (a, e) 两变量。切向量取单位 x 向量的常数初值，MEGNO 累加量取
/// 常数零。切向量随雅可比演化为同一组变量上的多项式，因此不额外占用变量。
///
/// 事件序列与截断阶管理同 [`propagate_geocentric_fate_da`]。
///
/// # 错误
/// - [`DaFlowError::Context`]：上下文未初始化、截断阶越界、积分窗或步长
///   非正非有限、初值多项式常数部分非有限、`t_eval` 为空、越界或非严格递增。
/// - [`DaFlowError::Runtime`]：传播期 DA 运算失败，含跨代次对象混用。
pub fn propagate_geocentric_fate_da_with_initial(
    config: &FateDaConfig,
    t_eval: &[f64],
    initial_state: &[Da; 6],
    order: u32,
    step: f64,
) -> Result<FateDaResult, DaFlowError> {
    validate_context(order)?;
    validate_step(step)?;
    validate_span(config.span_s)?;
    if !initial_state.iter().all(|poly| poly.cons().is_finite()) {
        return Err(DaFlowError::Context(
            "initial_state 各多项式的常数部分必须为有限值".to_string(),
        ));
    }
    validate_t_eval(config.span_s, t_eval)?;

    let mut y: [Da; 14] = std::array::from_fn(|i| {
        if i < 6 {
            initial_state[i].clone()
        } else {
            Da::constant(0.0)
        }
    });
    y[6] = Da::constant(1.0);
    run_fate_propagation(config, t_eval, y, order, step)
}

/// 积分窗前置校验。
fn validate_span(span_s: f64) -> Result<(), DaFlowError> {
    if !span_s.is_finite() || span_s <= 0.0 {
        return Err(DaFlowError::Context(format!(
            "span_s 必须为正的有限值，得到 {span_s}"
        )));
    }
    Ok(())
}

/// 共享传播循环：调用方构造 14 维 DA 初值，本函数切换截断阶后积分。
fn run_fate_propagation(
    config: &FateDaConfig,
    t_eval: &[f64],
    y0: [Da; 14],
    order: u32,
    step: f64,
) -> Result<FateDaResult, DaFlowError> {
    let prev = e2m2e_da::truncation_order();
    e2m2e_da::set_truncation_order(order);
    let run = catch_da_panic(|| {
        let mut y = y0;
        let mut result = FateDaResult {
            times: Vec::with_capacity(t_eval.len()),
            states: Vec::with_capacity(t_eval.len()),
            flows: Vec::with_capacity(t_eval.len()),
            megno: Vec::with_capacity(t_eval.len()),
            megno_mean: Vec::with_capacity(t_eval.len()),
            n_steps: 0,
        };

        let tol_t = 1e-12 * (1.0 + config.span_s.abs());
        let mut t = 0.0_f64;
        let mut eval_idx = 0usize;

        if t_eval[0].abs() <= tol_t {
            record_point(&y, 0.0, &mut result);
            eval_idx = 1;
        }

        let mut events: Vec<f64> = t_eval[eval_idx..].to_vec();
        events.push(config.span_s);
        for &event in &events {
            while (event - t).abs() > tol_t {
                let h = step.min((event - t).abs());
                y = rk4_step_da(config, t, h, &y);
                t += h;
                result.n_steps += 1;
                normalize_tangent(&mut y);
            }
            if eval_idx < t_eval.len() && (t_eval[eval_idx] - event).abs() <= tol_t {
                record_point(&y, t_eval[eval_idx], &mut result);
                eval_idx += 1;
            }
        }

        if result.times.len() != t_eval.len() {
            return Err(DaFlowError::Context(format!(
                "输出点数不足：得到 {} 个，期望 {} 个",
                result.times.len(),
                t_eval.len()
            )));
        }
        Ok(result)
    });
    e2m2e_da::set_truncation_order(prev);

    run.map_err(|e| DaFlowError::Runtime(format!("DA 运算失败: {e}")))?
}

/// 判据函数在偏差盒上的保守包围：把每个单项式系数按半宽缩放后，用
/// `Da::bound` 的偶奇规则求包围。
fn bound_over_box(poly: &Da, half_widths: &[f64; 6]) -> (f64, f64) {
    let mut scaled = Da::constant(0.0);
    for monomial in poly.iter_monomials() {
        let mut coefficient = monomial.c;
        for (i, &exponent) in monomial.jj.iter().enumerate() {
            if exponent == 0 {
                continue;
            }
            let half_width = half_widths.get(i).copied().unwrap_or(0.0);
            coefficient *= half_width.powi(exponent as i32);
        }
        if coefficient != 0.0 {
            scaled += Da::monomial(&monomial.jj, coefficient);
        }
    }
    let interval = scaled.bound();
    (interval.lo, interval.hi)
}

fn criterion_bound(poly: &Da, half_widths: &[f64; 6]) -> CriterionBound {
    let (lo, hi) = bound_over_box(poly, half_widths);
    let status = if hi <= 0.0 {
        CriterionStatus::Met
    } else if lo > 0.0 {
        CriterionStatus::Unmet
    } else {
        CriterionStatus::Mixed
    };
    CriterionBound { lo, hi, status }
}

/// 求值时刻与状态流多项式形状校验。
fn validate_flow_rows(times: &[f64], flows: &[Vec<Da>]) -> Result<(), DaFlowError> {
    if times.is_empty() {
        return Err(DaFlowError::Context("times 不能为空".to_string()));
    }
    if flows.len() != times.len() {
        return Err(DaFlowError::Context(format!(
            "flows 长度 {} 与 times 长度 {} 不一致",
            flows.len(),
            times.len()
        )));
    }
    if flows.iter().any(|row| row.len() != 6) {
        return Err(DaFlowError::Context(
            "flows 的每个时刻须给出 6 个状态多项式".to_string(),
        ));
    }
    Ok(())
}

/// 判据函数多项式：逐求值时刻给出 `[g_re, g_im, g_es]`（issue #788）。
///
/// 判据函数为 `g_re = |r| - R_earth`、`g_im = |r - r_moon(t)| - R_moon`、
/// `g_es = r_H_earth - |r|`。返回的多项式与 `flows` 在同一组 DA 变量上，既可用
/// `Da::bound` 在单位盒上取包围，也可直接作为 ADS 的目标分量。
///
/// 构造判据多项式时临时把线程截断阶切到 `flow_order` 并返回前恢复，避免被
/// 调用方更低的线程阶悄悄截掉高阶项而失去保守性。`flow_order` 必须等于
/// 构造 `flows` 时的截断阶。判据多项式是流与 `sqrt` 的复合，传入更高的阶
/// 只会由低阶系数补出高次项，缺少流自身那一阶的系数。
///
/// # 错误
/// [`DaFlowError::Context`]：上下文未初始化、截断阶越界、长度不匹配。
/// [`DaFlowError::Runtime`]：DA 运算失败。
pub fn fate_da_criterion_polys(
    config: &FateDaConfig,
    times: &[f64],
    flows: &[Vec<Da>],
    flow_order: u32,
) -> Result<Vec<[Da; 3]>, DaFlowError> {
    validate_context(flow_order)?;
    validate_flow_rows(times, flows)?;

    let prev = e2m2e_da::truncation_order();
    e2m2e_da::set_truncation_order(flow_order);
    let run = catch_da_panic(|| {
        flows
            .iter()
            .zip(times.iter())
            .map(|(row, &t_s)| {
                let r = [row[0].clone(), row[1].clone(), row[2].clone()];
                let r2 = r[0].clone().powi(2) + r[1].clone().powi(2) + r[2].clone().powi(2);
                let r_norm = sqrt(&r2);
                let g_reentry = r_norm.clone() - config.earth_radius_km;

                let rb = config.moon.position(t_s, config.earth_gm);
                let d2 = (r[0].clone() - rb[0]).powi(2)
                    + (r[1].clone() - rb[1]).powi(2)
                    + (r[2].clone() - rb[2]).powi(2);
                let g_impact = sqrt(&d2) - config.moon_radius_km;

                let g_escape = Da::constant(config.hill_earth_km) - r_norm;
                [g_reentry, g_impact, g_escape]
            })
            .collect()
    });
    e2m2e_da::set_truncation_order(prev);
    run.map_err(|e| DaFlowError::Runtime(format!("DA 运算失败: {e}")))
}

/// 格内判据报告：逐求值时刻给出再入、撞月、逃逸判据函数的保守包围。
///
/// met 表示整盒满足 `g <= 0`。包围是针对 1..=flow_order 阶截断多项式在
/// `[-h, +h]` 上的保守范围，不含截断余项。它只在 `times` 各点构造，相邻
/// 求值时刻之间没有保证。
///
/// # 错误
/// [`DaFlowError::Context`]：上下文未初始化、变量数小于 6、截断阶越界、
/// 长度不匹配、半宽含负值或非有限数。
/// [`DaFlowError::Runtime`]：DA 运算失败。
pub fn fate_da_cell_bounds(
    config: &FateDaConfig,
    times: &[f64],
    flows: &[Vec<Da>],
    half_widths: &[f64; 6],
    flow_order: u32,
) -> Result<Vec<FateCellSample>, DaFlowError> {
    validate_context_and_order(flow_order)?;
    validate_flow_rows(times, flows)?;
    if !half_widths.iter().all(|h| h.is_finite() && *h >= 0.0) {
        return Err(DaFlowError::Context(
            "half_widths 各分量须为有限非负值".to_string(),
        ));
    }

    let polys = fate_da_criterion_polys(config, times, flows, flow_order)?;
    // 包围缩放用 DA 算术构造多项式，必须与判据多项式同一截断阶，否则会被
    // 调用方更低的线程阶截掉高阶项。
    let prev = e2m2e_da::truncation_order();
    e2m2e_da::set_truncation_order(flow_order);
    let samples: Vec<FateCellSample> = polys
        .iter()
        .map(|g| FateCellSample {
            reentry: criterion_bound(&g[0], half_widths),
            impact: criterion_bound(&g[1], half_widths),
            escape: criterion_bound(&g[2], half_widths),
        })
        .collect();
    e2m2e_da::set_truncation_order(prev);
    Ok(samples)
}

/// 在给定初值偏差处求值多项式流，得到该点的状态、MEGNO 与宿命判定。
///
/// 判据按相邻求值时刻的 `g` 符号变化判定穿越（起点须在判据外，`g > 0`），
/// 时刻按 `g_0/(g_0-g_1)` 线性插值，处理方式与 `cartography::check_events` 相同。
/// 终端码取最早穿越步的优先序事件。
///
/// # 错误
/// [`DaFlowError::Context`]：长度不匹配、偏差或求值时刻非有限、求值时刻非严格递增。
/// [`DaFlowError::Runtime`]：DA 运算失败或跨代次对象混用。
pub fn evaluate_fate_da(
    config: &FateDaConfig,
    times: &[f64],
    flows: &[Vec<Da>],
    megno: &[Da],
    megno_mean: &[Da],
    deviation: &[f64],
) -> Result<FatePointVerdict, DaFlowError> {
    if deviation.is_empty() {
        return Err(DaFlowError::Context(
            "deviation 不能为空：须给出与流变量个数一致的求值点".to_string(),
        ));
    }
    if times.is_empty() {
        return Err(DaFlowError::Context("times 不能为空".to_string()));
    }
    if flows.len() != times.len() || megno.len() != times.len() || megno_mean.len() != times.len() {
        return Err(DaFlowError::Context(
            "flows、megno、megno_mean 与 times 长度必须一致".to_string(),
        ));
    }
    if flows.iter().any(|row| row.len() != 6) {
        return Err(DaFlowError::Context(
            "flows 的每个时刻须给出 6 个状态多项式".to_string(),
        ));
    }
    if !deviation.iter().all(|v| v.is_finite()) {
        return Err(DaFlowError::Context(
            "deviation 各分量须为有限值".to_string(),
        ));
    }
    if !times.iter().all(|t| t.is_finite()) {
        return Err(DaFlowError::Context("times 各分量须为有限值".to_string()));
    }
    for window in times.windows(2) {
        if window[1] <= window[0] {
            return Err(DaFlowError::Context("times 必须严格递增".to_string()));
        }
    }

    let run = catch_da_panic(|| {
        let states: Vec<[f64; 6]> = flows
            .iter()
            .map(|row| std::array::from_fn(|i| row[i].eval(deviation)))
            .collect();
        let megno_values: Vec<f64> = megno.iter().map(|poly| poly.eval(deviation)).collect();
        let megno_mean_values: Vec<f64> =
            megno_mean.iter().map(|poly| poly.eval(deviation)).collect();

        let g_reentry: Vec<f64> = states
            .iter()
            .map(|state| state[0].hypot(state[1].hypot(state[2])) - config.earth_radius_km)
            .collect();
        let g_impact: Vec<f64> = states
            .iter()
            .zip(times.iter())
            .map(|(state, &t_s)| {
                let rb = config.moon.position(t_s, config.earth_gm);
                (state[0] - rb[0]).hypot((state[1] - rb[1]).hypot(state[2] - rb[2]))
                    - config.moon_radius_km
            })
            .collect();
        let g_escape: Vec<f64> = states
            .iter()
            .map(|state| config.hill_earth_km - state[0].hypot(state[1].hypot(state[2])))
            .collect();

        let mut verdict = FatePointVerdict {
            states,
            megno: megno_values,
            megno_mean: megno_mean_values,
            reentry: false,
            t_reentry_s: None,
            impact: false,
            t_impact_s: None,
            escaped: false,
            t_escape_s: None,
            terminal: None,
            t_terminal_s: None,
        };

        for k in 1..times.len() {
            let interpolate =
                |g0: f64, g1: f64| times[k - 1] + (times[k] - times[k - 1]) * (g0 / (g0 - g1));
            let crossed_reentry = g_reentry[k - 1] > 0.0 && g_reentry[k] <= 0.0;
            let crossed_impact = g_impact[k - 1] > 0.0 && g_impact[k] <= 0.0;
            let crossed_escape = g_escape[k - 1] > 0.0 && g_escape[k] <= 0.0;
            if crossed_reentry && !verdict.reentry {
                verdict.reentry = true;
                verdict.t_reentry_s = Some(interpolate(g_reentry[k - 1], g_reentry[k]));
            }
            if crossed_impact && !verdict.impact {
                verdict.impact = true;
                verdict.t_impact_s = Some(interpolate(g_impact[k - 1], g_impact[k]));
            }
            if crossed_escape && !verdict.escaped {
                verdict.escaped = true;
                verdict.t_escape_s = Some(interpolate(g_escape[k - 1], g_escape[k]));
            }
            if verdict.terminal.is_none() {
                let terminal = if crossed_reentry {
                    Some((0, verdict.t_reentry_s))
                } else if crossed_impact {
                    Some((1, verdict.t_impact_s))
                } else if crossed_escape {
                    Some((2, verdict.t_escape_s))
                } else {
                    None
                };
                if let Some((code, time)) = terminal {
                    verdict.terminal = Some(code);
                    verdict.t_terminal_s = time;
                }
            }
        }
        verdict
    });
    run.map_err(|e| DaFlowError::Runtime(format!("DA 运算失败: {e}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    const MOON_GM: f64 = 4902.800066163796;
    const EARTH_GM: f64 = 398_600.4354360959;
    const MOON_A_KM: f64 = 383_397.7725;

    fn config(span_s: f64) -> FateDaConfig {
        FateDaConfig {
            earth_gm: EARTH_GM,
            moon: KeplerBody {
                gm: MOON_GM,
                a_km: MOON_A_KM,
                ecc: 0.055545526,
                inc_rad: 0.0900617668,
                raan_rad: 311.07_f64.to_radians(),
                argp_rad: 175.84_f64.to_radians(),
                m0_rad: 0.0,
            },
            sun: None,
            earth_radius_km: 6378.1363,
            moon_radius_km: 1737.4,
            hill_earth_km: 1_496_532.0,
            span_s,
        }
    }

    fn map_config(cfg: &FateDaConfig) -> FateMapConfig {
        FateMapConfig {
            earth_gm: cfg.earth_gm,
            moon: cfg.moon,
            sun: cfg.sun,
            earth_radius_km: cfg.earth_radius_km,
            moon_radius_km: cfg.moon_radius_km,
            hill_earth_km: cfg.hill_earth_km,
            hill_moon_km: 61_364.0,
            span_s: cfg.span_s,
            stop_on_terminal: false,
            n_out: 2,
        }
    }

    /// 进程级 DA 上下文按需重建到（阶 >= order、变量 >= 6）。
    fn ensure_context(order: u32) {
        if !e2m2e_da::initialized()
            || e2m2e_da::max_order() < order
            || e2m2e_da::max_variables() < 6
        {
            e2m2e_da::init(order, 6).unwrap();
        }
    }

    fn circular_state(a_km: f64, inc_rad: f64, raan_rad: f64, gm: f64) -> [f64; 6] {
        let v = (gm / a_km).sqrt();
        let (si, ci) = inc_rad.sin_cos();
        let (so, co) = raan_rad.sin_cos();
        let r_orb = [1.0, 0.0, 0.0];
        let v_orb = [0.0, ci, si];
        let rot = |w: [f64; 3]| [co * w[0] - so * w[1], so * w[0] + co * w[1], w[2]];
        let r = rot(r_orb);
        let vv = rot(v_orb);
        [
            a_km * r[0],
            a_km * r[1],
            a_km * r[2],
            v * vv[0],
            v * vv[1],
            v * vv[2],
        ]
    }

    #[test]
    fn zero_deviation_eval_equals_nominal() {
        ensure_context(2);
        let cfg = config(6.0 * 3600.0);
        let state = circular_state(0.2 * MOON_A_KM, 0.09, 311.07_f64.to_radians(), EARTH_GM);
        let t_eval = [0.0, 1800.0, 3600.0, cfg.span_s];
        let result = propagate_geocentric_fate_da(&cfg, &t_eval, &state, 2, 120.0).unwrap();
        assert_eq!(result.times, t_eval);
        assert_eq!(result.megno[0].cons(), 0.0);
        assert_eq!(result.megno_mean[0].cons(), 0.0);
        for (k, flow) in result.flows.iter().enumerate() {
            for i in 0..6 {
                assert_eq!(
                    flow[i].eval(&[0.0; 6]),
                    result.states[k][i],
                    "flows[{k}][{i}] 零偏差求值应等于名义状态"
                );
            }
            assert_eq!(result.megno[k].eval(&[0.0; 6]), result.megno[k].cons());
            assert_eq!(
                result.megno_mean[k].eval(&[0.0; 6]),
                result.megno_mean[k].cons()
            );
        }
    }

    #[test]
    fn initial_mapping_is_identity() {
        ensure_context(2);
        let cfg = config(6.0 * 3600.0);
        let state = circular_state(0.2 * MOON_A_KM, 0.09, 0.0, EARTH_GM);
        let result = propagate_geocentric_fate_da(&cfg, &[0.0, 60.0], &state, 2, 120.0).unwrap();
        for i in 0..6 {
            let linear = result.flows[0][i].linear();
            for j in 0..6 {
                let expect = if i == j { 1.0 } else { 0.0 };
                assert_eq!(linear[j], expect);
            }
        }
    }

    #[test]
    fn polynomial_initial_matches_numeric_identity_entry() {
        ensure_context(2);
        let cfg = config(6.0 * 3600.0);
        let state = circular_state(0.2 * MOON_A_KM, 0.09, 311.07_f64.to_radians(), EARTH_GM);
        let t_eval = [0.0, 1200.0, 3600.0];
        let numeric = propagate_geocentric_fate_da(&cfg, &t_eval, &state, 2, 120.0).unwrap();
        let initial: [Da; 6] =
            std::array::from_fn(|i| Da::constant(state[i]) + Da::variable(i as u32 + 1));
        let poly =
            propagate_geocentric_fate_da_with_initial(&cfg, &t_eval, &initial, 2, 120.0).unwrap();

        assert_eq!(poly.times, numeric.times);
        assert_eq!(poly.states, numeric.states);
        for (k, (poly_row, num_row)) in poly.flows.iter().zip(numeric.flows.iter()).enumerate() {
            for i in 0..6 {
                let probe = [0.1, -0.05, 0.02, 0.01, -0.002, 0.003];
                assert!(
                    (poly_row[i].eval(&probe) - num_row[i].eval(&probe)).abs()
                        <= 1e-9 * num_row[i].eval(&probe).abs().max(1.0),
                    "flows[{k}][{i}] 的多项式初值结果应等于恒等映射入口"
                );
            }
        }
        let last = poly.megno_mean.last().unwrap().cons();
        let numeric_last = numeric.megno_mean.last().unwrap().cons();
        assert!((last - numeric_last).abs() < 1e-12);
    }

    #[test]
    fn criteria_polynomials_match_point_criteria() {
        ensure_context(2);
        let cfg = config(3600.0);
        let state = circular_state(0.2 * MOON_A_KM, 0.09, 311.07_f64.to_radians(), EARTH_GM);
        let t_eval = [0.0, 900.0, 3600.0];
        let result = propagate_geocentric_fate_da(&cfg, &t_eval, &state, 2, 120.0).unwrap();
        let criteria = fate_da_criterion_polys(&cfg, &result.times, &result.flows, 2).unwrap();
        assert_eq!(criteria.len(), t_eval.len());

        for (k, triple) in criteria.iter().enumerate() {
            let s = result.states[k];
            let r = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
            assert!((triple[0].cons() - (r - cfg.earth_radius_km)).abs() < 1e-8);
            assert!((triple[2].cons() - (cfg.hill_earth_km - r)).abs() < 1e-8);
            let rb = cfg.moon.position(t_eval[k], cfg.earth_gm);
            let d =
                ((s[0] - rb[0]).powi(2) + (s[1] - rb[1]).powi(2) + (s[2] - rb[2]).powi(2)).sqrt();
            assert!((triple[1].cons() - (d - cfg.moon_radius_km)).abs() < 1e-8);
            for g in triple {
                assert_eq!(g.eval(&[0.0; 6]), g.cons());
            }
        }
    }

    #[test]
    fn accepts_two_variable_cartography_polys() {
        e2m2e_da::init(2, 2).unwrap();
        let cfg = config(3600.0);
        let a = Da::constant(0.2 * MOON_A_KM) + Da::variable(1) * 500.0;
        let e = Da::constant(0.1) + Da::variable(2) * 0.01;
        let state: [Da; 6] = [
            a.clone(),
            e * 1000.0,
            Da::constant(0.0),
            Da::constant(0.0),
            sqrt(&(Da::constant(EARTH_GM) / a)),
            Da::constant(0.0),
        ];
        let t_eval = [0.0, 600.0];
        let result =
            propagate_geocentric_fate_da_with_initial(&cfg, &t_eval, &state, 2, 300.0).unwrap();
        assert_eq!(result.times, t_eval);
        let criteria = fate_da_criterion_polys(&cfg, &result.times, &result.flows, 2).unwrap();
        assert_eq!(criteria.len(), 2);
        let center = result.flows[0][0].eval(&[0.0, 0.0]);
        assert!(center.is_finite());
        assert!(result.flows[1][1].eval(&[0.0, 0.0]).is_finite());
    }

    #[test]
    fn nominal_matches_direct_fate_map() {
        ensure_context(3);
        let cfg = config(6.0 * 3600.0);
        let state = circular_state(0.2 * MOON_A_KM, 0.09, 311.07_f64.to_radians(), EARTH_GM);
        let t_eval = [0.0, 3600.0, 2.0 * 3600.0, 4.0 * 3600.0, cfg.span_s];
        let da = propagate_geocentric_fate_da(&cfg, &t_eval, &state, 3, 30.0).unwrap();
        let direct = crate::cartography::propagate_geocentric_fate_map(
            &map_config(&cfg),
            &state,
            1e-11,
            Some(3600.0),
            None,
        )
        .unwrap();

        let final_da = *da.states.last().unwrap();
        let final_direct = *direct.states.last().unwrap();
        for i in 0..3 {
            let scale = final_direct[i].abs().max(1.0);
            assert!(
                (final_da[i] - final_direct[i]).abs() / scale < 1e-10,
                "位置分量 {i}: DA {} 对直接积分 {}，相对误差超过 1e-10",
                final_da[i],
                final_direct[i]
            );
        }
        for i in 3..6 {
            let scale = final_direct[i].abs().max(1e-3);
            assert!(
                (final_da[i] - final_direct[i]).abs() / scale < 1e-9,
                "速度分量 {i}: DA {} 对直接积分 {}，相对误差超过 1e-9",
                final_da[i],
                final_direct[i]
            );
        }
        assert!(
            (da.megno_mean.last().unwrap().cons() - direct.ybar).abs() < 1e-9,
            "Y_bar: DA {} 对直接积分 {}",
            da.megno_mean.last().unwrap().cons(),
            direct.ybar
        );
    }

    #[test]
    fn first_order_matches_finite_difference() {
        ensure_context(1);
        let cfg = config(3600.0);
        let state = circular_state(0.2 * MOON_A_KM, 0.09, 0.0, EARTH_GM);
        let arc = 3600.0;
        let da = propagate_geocentric_fate_da(&cfg, &[0.0, arc], &state, 1, 30.0).unwrap();
        let direct = |delta: [f64; 6]| {
            let mut start = state;
            for i in 0..6 {
                start[i] += delta[i];
            }
            let r = crate::cartography::propagate_geocentric_fate_map(
                &map_config(&cfg),
                &start,
                1e-12,
                Some(3600.0),
                None,
            )
            .unwrap();
            *r.states.last().unwrap()
        };
        let steps = [1e0, 1e0, 1e0, 1e-3, 1e-3, 1e-3];
        for j in 0..6 {
            let mut plus = [0.0; 6];
            let mut minus = [0.0; 6];
            plus[j] = steps[j];
            minus[j] = -steps[j];
            let f_plus = direct(plus);
            let f_minus = direct(minus);
            for i in 0..6 {
                let fd = (f_plus[i] - f_minus[i]) / (2.0 * steps[j]);
                let got = da.flows.last().unwrap()[i].linear()[j];
                let scale = fd.abs().max(1.0);
                assert!(
                    (got - fd).abs() / scale < 1e-6,
                    "L[{i}][{j}] = {got} 对中心差分 {fd}，相对误差超过 1e-6"
                );
            }
        }
    }

    #[test]
    fn reentry_verdict_matches_direct_terminal() {
        ensure_context(1);
        let cfg = config(8.0 * 86_400.0);
        // 近地点略低于地球半径，起点在判据内。绕出后约一个周期返回再入。
        let a = 0.4 * MOON_A_KM;
        let rp = 6000.0;
        let vp = ((2.0 / rp - 1.0 / a) * EARTH_GM).sqrt();
        let state = [rp, 0.0, 0.0, 0.0, vp, 0.0];
        let n_out = 240usize;
        let t_eval: Vec<f64> = (0..n_out)
            .map(|i| cfg.span_s * i as f64 / (n_out as f64 - 1.0))
            .collect();
        let da = propagate_geocentric_fate_da(&cfg, &t_eval, &state, 1, 60.0).unwrap();
        let verdict = evaluate_fate_da(
            &cfg,
            &da.times,
            &da.flows,
            &da.megno,
            &da.megno_mean,
            &[0.0; 6],
        )
        .unwrap();
        let direct = crate::cartography::propagate_geocentric_fate_map(
            &map_config(&cfg),
            &state,
            1e-10,
            Some(3600.0),
            None,
        )
        .unwrap();
        assert_eq!(verdict.terminal, Some(0));
        assert!(verdict.reentry);
        let direct_t = direct.t_reentry_s.unwrap();
        assert!(
            (verdict.t_reentry_s.unwrap() - direct_t).abs() < 3600.0,
            "DA 再入时刻 {:?} 对直接积分 {direct_t} 偏差超过 1 小时",
            verdict.t_reentry_s
        );
    }

    #[test]
    fn cell_bounds_report_mixed_near_threshold() {
        ensure_context(2);
        let entry_order = e2m2e_da::truncation_order();
        let mut cfg = config(600.0);
        let state = circular_state(0.2 * MOON_A_KM, 0.0, 0.0, EARTH_GM);
        let radius = state[0].hypot(state[1].hypot(state[2]));
        cfg.hill_earth_km = radius + 5.0;
        let result = propagate_geocentric_fate_da(&cfg, &[0.0], &state, 2, 60.0).unwrap();
        let half_widths = [10.0, 10.0, 10.0, 0.0, 0.0, 0.0];
        let samples =
            fate_da_cell_bounds(&cfg, &result.times, &result.flows, &half_widths, 2).unwrap();
        assert_eq!(samples[0].escape.status, CriterionStatus::Mixed);
        assert!(samples[0].escape.lo < 0.0 && samples[0].escape.hi > 0.0);

        cfg.hill_earth_km = radius + 100.0;
        let samples =
            fate_da_cell_bounds(&cfg, &result.times, &result.flows, &half_widths, 2).unwrap();
        assert_eq!(samples[0].escape.status, CriterionStatus::Unmet);

        cfg.hill_earth_km = radius - 100.0;
        let samples =
            fate_da_cell_bounds(&cfg, &result.times, &result.flows, &half_widths, 2).unwrap();
        assert_eq!(samples[0].escape.status, CriterionStatus::Met);

        // 调用方线程阶低于流阶时，包围仍按传入阶构造并恢复原阶。
        cfg.hill_earth_km = radius + 5.0;
        let reference =
            fate_da_cell_bounds(&cfg, &result.times, &result.flows, &half_widths, 2).unwrap();
        e2m2e_da::set_truncation_order(1);
        let lowered =
            fate_da_cell_bounds(&cfg, &result.times, &result.flows, &half_widths, 2).unwrap();
        assert_eq!(e2m2e_da::truncation_order(), 1);
        assert_eq!(lowered[0].escape.lo, reference[0].escape.lo);
        assert_eq!(lowered[0].escape.hi, reference[0].escape.hi);
        assert_eq!(lowered[0].escape.status, CriterionStatus::Mixed);
        e2m2e_da::set_truncation_order(entry_order);
    }

    #[test]
    fn polynomial_initial_entry_validation() {
        ensure_context(2);
        let cfg = config(600.0);
        let state0 = circular_state(0.2 * MOON_A_KM, 0.0, 0.0, EARTH_GM);
        let state: [Da; 6] =
            std::array::from_fn(|i| Da::constant(state0[i]) + Da::variable(i as u32 + 1));
        assert!(matches!(
            propagate_geocentric_fate_da_with_initial(&cfg, &[], &state, 2, 60.0),
            Err(DaFlowError::Context(_))
        ));
        assert!(matches!(
            propagate_geocentric_fate_da_with_initial(&cfg, &[0.0, 1200.0], &state, 2, 60.0),
            Err(DaFlowError::Context(_))
        ));
        assert!(matches!(
            propagate_geocentric_fate_da_with_initial(&cfg, &[0.0, 60.0], &state, 2, 0.0),
            Err(DaFlowError::Context(_))
        ));
        assert!(matches!(
            propagate_geocentric_fate_da_with_initial(&cfg, &[0.0, 0.0], &state, 2, 60.0),
            Err(DaFlowError::Context(_))
        ));
        let result =
            propagate_geocentric_fate_da_with_initial(&cfg, &[0.0, 60.0], &state, 2, 60.0).unwrap();
        assert!(matches!(
            fate_da_criterion_polys(&cfg, &result.times[..1], &result.flows, 2),
            Err(DaFlowError::Context(_))
        ));
    }

    #[test]
    fn invalid_inputs_are_context_errors() {
        ensure_context(2);
        let cfg = config(3600.0);
        let state = circular_state(0.2 * MOON_A_KM, 0.0, 0.0, EARTH_GM);
        assert!(matches!(
            propagate_geocentric_fate_da(&cfg, &[], &state, 2, 60.0),
            Err(DaFlowError::Context(_))
        ));
        assert!(matches!(
            propagate_geocentric_fate_da(&cfg, &[0.0, 0.0], &state, 2, 60.0),
            Err(DaFlowError::Context(_))
        ));
        assert!(matches!(
            propagate_geocentric_fate_da(&cfg, &[0.0, 7200.0], &state, 2, 60.0),
            Err(DaFlowError::Context(_))
        ));
        assert!(matches!(
            propagate_geocentric_fate_da(&cfg, &[0.0], &state, 2, 0.0),
            Err(DaFlowError::Context(_))
        ));
        assert!(matches!(
            propagate_geocentric_fate_da(&cfg, &[0.0], &state, 9, 60.0),
            Err(DaFlowError::Context(_))
        ));
    }
}
