//! 十类轨道族（Axial/DPO/DRO/Halo/Lyapunov/NRHO/RO/SPO/LPO/Horseshoe）共享的
//! 传播、修正、模态和度量实现。

use crate::differential_correction::{run_correction, CorrectionRawResult};
use crate::family::collinear_center_modes;
use e2m2e_forces::cr3bp::propagate_cr3bp;

use std::f64::consts::{PI, TAU};

use super::types::{Context, Member, Outcome, PeriodicOrbit};

const SAMPLE_COUNT: usize = 1000;

/// RO 族成员的闭合误差约定上限 `1e-6`：`correct_ro_seed` 用它作为精确种子
/// 成员的最终验收判据，`ro_correction_tolerance` 用它作为派生收敛容差的
/// 上限，使修正判据不至于松到放行闭合误差越过该上限的成员。
const RO_MEMBER_CLOSURE_LIMIT: f64 = 1e-6;

/// 修正迭代收敛判据相对迭代内积分容差（`Context.rtol`）的间隔倍数。
/// Python `DifferentialCorrection` 的初始化注释记录了同一条噪声间隔规则：
/// 收敛判据低于 100 倍迭代内积分 rtol 时，Newton 会因积分噪声停滞。族生成
/// 把 `Context.rtol` 直接用作修正迭代内积分容差，RO 修正链的收敛容差因此
/// 取它的 100 倍，缺省配置（rtol 1e-12）为 1e-10。
const RO_CORRECTION_TOLERANCE_FACTOR: f64 = 100.0;

/// RO 修正链的停滞阈值，与 Python RO 族行走 `_correct_ro` 的
/// `corrector.stagnation_limit = 1e-16` 一致：族折返点附近的修正量可小于默认
/// 阈值 1e-14，但残差仍能继续下降到收敛容差，过早判停会把真实共振支误报
/// 为不可达。
const RO_STAGNATION_LIMIT: f64 = 1e-16;

/// 其余族修正链的收敛容差与停滞阈值。这些族的成员闭合误差约定上限是 1e-8，
/// 而按 `Context.rtol` 派生出的容差（测试上下文 rtol 1e-9 对应 1e-7）与该上限
/// 同量级，无法保证达标，故派生只用于闭合误差约定上限是 1e-6 的 RO 修正链。
const OTHER_FAMILY_CORRECTION_TOLERANCE: f64 = 1e-12;
const OTHER_FAMILY_STAGNATION_LIMIT: f64 = 1e-14;

/// DPO 族成员的闭合误差约定上限 `1e-8`：派生收敛容差以它为上限，修正链
/// 返回前也用它做最终验收判据，闭合误差越过该上限的成员按伪解拒绝。
const DPO_MEMBER_CLOSURE_LIMIT: f64 = 1e-8;

/// DPO 修正链的收敛容差：按迭代内积分容差 `Context.rtol` 的 100 倍派生
/// （与 Python `DifferentialCorrection` 的噪声间隔规则相同），并以成员
/// 闭合误差的约定上限 1e-8 封顶。DPO 主族在高振幅端接近折叠时牛顿修正量可降到
/// 1e-14 以下而残差仍在 1e-12 量级，固定 1e-12 容差会让修正链停滞在
/// 27,400 km 附近。按噪声间隔派生后同一链可继续到设计侧实测上界。
/// 派生值以成员闭合误差的约定上限 `DPO_MEMBER_CLOSURE_LIMIT` 封顶。
fn dpo_correction_tolerance(context: Context) -> f64 {
    (100.0 * context.rtol).clamp(1e-12, DPO_MEMBER_CLOSURE_LIMIT)
}

/// DRO 族标准种子（与 Python ``data/templates/seed.py`` 的 ``_DRO_SEED_*``
/// 同源）：近侧 x 轴穿越点 x0、vy0 与周期，振幅约 90,786 km。
pub(crate) const SEED_DRO_X0: f64 = 0.791_885_566_197_42;
pub(crate) const SEED_DRO_VY0: f64 = 0.536_819_842_572_739;
pub(crate) const SEED_DRO_PERIOD: f64 = 3.472_535_773_770_595;

/// DPO 族标准种子（与 Python ``data/templates/seed.py`` 的 ``_DPO_SEED_*``
/// 同源）：主族单圈延拓链上振幅约 10,007 km 的修正收敛成员。种子必须取
/// 主族单圈成员，多圈种子会让族行走沿多圈分支收敛（#841）。
pub(crate) const SEED_DPO_X0: f64 = 0.961_816_41;
pub(crate) const SEED_DPO_VY0: f64 = -0.657_869_570_929_703_8;
pub(crate) const SEED_DPO_PERIOD: f64 = 0.249_194_051_113_739_13;

#[derive(Debug)]
pub(crate) struct Failure {
    pub(crate) status: &'static str,
    pub(crate) cause: &'static str,
    pub(crate) message: String,
}

impl From<CorrectionRawResult> for Failure {
    fn from(result: CorrectionRawResult) -> Self {
        Self {
            status: result.status,
            cause: result.cause,
            message: result.message,
        }
    }
}

fn finish_correction(
    context: Context,
    result: CorrectionRawResult,
    full_period_multiplier: f64,
) -> Result<PeriodicOrbit, Failure> {
    let state = match result.solution_state {
        Some(state) => state,
        None => return Err(result.into()),
    };
    let solution_time = match result.solution_time {
        Some(time) => time,
        None => return Err(result.into()),
    };
    let period = solution_time * full_period_multiplier;
    let mut final_state = state;
    let mut closure = closure_error(context, final_state, period).map_err(|message| Failure {
        status: "failed",
        cause: "integration_failed",
        message,
    })?;
    // 与 Python `_create_corrected_orbit` 相同的 vy 半步微调（仅在更好时
    // 采用）：高偏心 RO 成员的闭合误差由积分噪声主导，该抛光可压到
    // 1e-9 量级。否则 3:1 等成员的原始闭合约 1.9e-6，越过公共约定上限 1e-6。
    if closure > 1e-10 {
        if let Ok(diff) = closure_diff(context, final_state, period) {
            if diff[..3].iter().any(|value| value.abs() > 1e-14)
                && diff[3..].iter().any(|value| value.abs() > 1e-14)
            {
                let mut polished = final_state;
                polished[4] -= 0.5 * diff[4];
                if let Ok(polished_closure) = closure_error(context, polished, period) {
                    if polished_closure < closure {
                        final_state = polished;
                        closure = polished_closure;
                    }
                }
            }
        }
    }
    Ok(PeriodicOrbit {
        state: final_state,
        period,
        closure_error: closure,
    })
}

/// RO 修正链的收敛容差：按迭代内积分容差 `Context.rtol` 的 100 倍派生，
/// 不再硬编码。默认 rtol 1e-12 得到 1e-10，比积分噪声高一个量级。派生值
/// 以 RO 成员闭合误差的约定上限 `RO_MEMBER_CLOSURE_LIMIT` 封顶：`Context.rtol` 是
/// 公开可改属性，调用方放宽到 1e-8 及以上时 100 倍派生值会触及或越过
/// 1e-6，封顶后宁可在修正阶段停滞或失败，也不放行闭合误差越过该上限的
/// 成员。
pub(super) fn ro_correction_tolerance(context: Context) -> f64 {
    (RO_CORRECTION_TOLERANCE_FACTOR * context.rtol).min(RO_MEMBER_CLOSURE_LIMIT)
}

#[allow(clippy::too_many_arguments)]
fn correct(
    context: Context,
    state: [f64; 6],
    initial_time: f64,
    constraint_indices: &[usize],
    free_variable_indices: &[usize],
    full_period: bool,
    recover_halo_time: bool,
    tolerance: f64,
    stagnation_limit: f64,
    max_iterations: usize,
) -> Result<PeriodicOrbit, Failure> {
    let targets = vec![0.0; constraint_indices.len()];
    let result = run_correction(
        context.mu,
        state,
        initial_time,
        constraint_indices,
        &targets,
        free_variable_indices,
        full_period,
        recover_halo_time,
        max_iterations,
        tolerance,
        stagnation_limit,
        1e10,
        context.rtol,
        context.atol,
        context.max_step,
        SAMPLE_COUNT,
    );
    finish_correction(context, result, if full_period { 1.0 } else { 2.0 })
}

pub(crate) fn correct_halo_fixed_z(
    context: Context,
    z0: f64,
    point: u8,
    guess: Option<&PeriodicOrbit>,
) -> Result<PeriodicOrbit, Failure> {
    let (mut state, period) = if let Some(orbit) = guess {
        (orbit.state, orbit.period)
    } else {
        halo_initial_guess(context.mu, point, z0)?
    };
    state[1] = 0.0;
    state[2] = z0;
    state[3] = 0.0;
    state[5] = 0.0;
    let orbit = correct(
        context,
        state,
        period / 2.0,
        &[1, 3, 5],
        &[0, 4, 6],
        false,
        true,
        OTHER_FAMILY_CORRECTION_TOLERANCE,
        OTHER_FAMILY_STAGNATION_LIMIT,
        150,
    )?;
    if let Some(previous) = guess {
        if orbit.period > 1.2 * previous.period {
            return Err(Failure {
                status: "diverged",
                cause: "divergence_detected",
                message: "Halo 修正跳到长周期伪解".to_string(),
            });
        }
    }
    Ok(orbit)
}

pub(crate) fn correct_halo_fixed_x(
    context: Context,
    x0: f64,
    guess: &PeriodicOrbit,
) -> Result<PeriodicOrbit, Failure> {
    let mut state = guess.state;
    state[0] = x0;
    state[1] = 0.0;
    state[3] = 0.0;
    state[5] = 0.0;
    correct(
        context,
        state,
        guess.period / 2.0,
        &[1, 3, 5],
        &[2, 4, 6],
        false,
        true,
        OTHER_FAMILY_CORRECTION_TOLERANCE,
        OTHER_FAMILY_STAGNATION_LIMIT,
        150,
    )
}

pub(crate) fn correct_axial_fixed_vz(
    context: Context,
    vz0: f64,
    guess: &PeriodicOrbit,
) -> Result<PeriodicOrbit, Failure> {
    let mut state = guess.state;
    state[1] = 0.0;
    state[2] = 0.0;
    state[3] = 0.0;
    state[5] = vz0;
    let orbit = correct(
        context,
        state,
        guess.period / 2.0,
        &[1, 2, 3],
        &[0, 4, 6],
        false,
        false,
        OTHER_FAMILY_CORRECTION_TOLERANCE,
        OTHER_FAMILY_STAGNATION_LIMIT,
        150,
    )?;
    if orbit.period > 1.2 * guess.period {
        return Err(Failure {
            status: "diverged",
            cause: "divergence_detected",
            message: "Axial 修正跳到长周期伪解".to_string(),
        });
    }
    Ok(orbit)
}

pub(crate) fn correct_dro_fixed_x(
    context: Context,
    x0: f64,
    guess: Option<&PeriodicOrbit>,
) -> Result<PeriodicOrbit, Failure> {
    if x0 >= 1.0 - context.mu {
        // 穿越点越过月球（对侧），已不在近侧 DRO 族参数域内
        return Err(invalid_failure(format!(
            "DRO x0={x0:.6} 越过月心位置，超出族参数域"
        )));
    }
    let (mut state, period) = match guess {
        Some(orbit) => (orbit.state, orbit.period),
        None => ([x0, 0.0, 0.0, 0.0, SEED_DRO_VY0, 0.0], SEED_DRO_PERIOD),
    };
    state[0] = x0;
    state[1] = 0.0;
    state[3] = 0.0;
    state[5] = 0.0;
    let orbit = correct(
        context,
        state,
        period / 2.0,
        &[1, 3],
        &[4, 6],
        false,
        false,
        OTHER_FAMILY_CORRECTION_TOLERANCE,
        OTHER_FAMILY_STAGNATION_LIMIT,
        50,
    )?;
    if orbit.period > 1.2 * period {
        // 大步长行走时修正器会跳到长周期伪解（多圈对称周期轨道），
        // 周期相对初猜显著变长即判为伪解，交由族行走退半步重试
        return Err(Failure {
            status: "diverged",
            cause: "divergence_detected",
            message: format!("DRO(x0={x0:.6}) 修正跳到长周期伪解"),
        });
    }
    Ok(orbit)
}

/// 月心族振幅（km）：一个周期内距月心距离最小/最大值的均值，与 Python
/// ``design_dro``、``design_dpo`` 同一定义。4000 点采样保证与单轨入口的
/// 测量一致。
pub(crate) fn moon_distance_amplitude_km(
    context: Context,
    orbit: &PeriodicOrbit,
) -> Result<f64, Failure> {
    let (minimum, maximum) =
        metric_minmax(context, orbit.state, orbit.period, "moon-distance", 0, 4000)?;
    Ok(0.5 * (minimum + maximum) * context.characteristic_length_km)
}

/// DPO 修正：固定近侧 x 轴穿越点 ``x0``，自由 vy0 与半周期，振幅与
/// 整周期绕月圈数一次传播同时给出。
///
/// 与 DRO 使用相同的对称修正，但 DPO 为顺行（vy0 < 0）。固定 x0 的
/// 修正同时存在逆行支与多圈支（#587、#841），收敛后依次按顺行月心
/// 角动量、整周期绕月圈数与周期相对初猜的突变拒绝伪解。拒绝按修正
/// 失败上报，交由族行走退半步重试。
pub(crate) fn correct_dpo_fixed_x(
    context: Context,
    x0: f64,
    guess: Option<&PeriodicOrbit>,
) -> Result<(PeriodicOrbit, f64), Failure> {
    if x0 >= 1.0 - context.mu {
        // 穿越点越过月球（对侧），已不在近侧 DPO 族参数域内
        return Err(invalid_failure(format!(
            "DPO x0={x0:.6} 越过月心位置，超出族参数域"
        )));
    }
    let (mut state, period) = match guess {
        Some(orbit) => (orbit.state, orbit.period),
        None => ([x0, 0.0, 0.0, 0.0, SEED_DPO_VY0, 0.0], SEED_DPO_PERIOD),
    };
    state[0] = x0;
    state[1] = 0.0;
    state[3] = 0.0;
    state[5] = 0.0;
    let orbit = correct(
        context,
        state,
        period / 2.0,
        &[1, 3],
        &[4, 6],
        false,
        false,
        dpo_correction_tolerance(context),
        OTHER_FAMILY_STAGNATION_LIMIT,
        50,
    )?;
    let x_moon = 1.0 - context.mu;
    let h_z = (orbit.state[0] - x_moon) * orbit.state[4];
    if h_z <= 0.0 {
        return Err(Failure {
            status: "diverged",
            cause: "divergence_detected",
            message: format!(
                "DPO(x0={x0:.6}) 修正收敛到逆行支（vy0={:+.4}，h_z={h_z:+.5}）",
                orbit.state[4]
            ),
        });
    }
    let (amplitude_km, winding) = dpo_metrics(context, &orbit)?;
    if (winding - 1.0).abs() > 0.05 {
        return Err(Failure {
            status: "diverged",
            cause: "divergence_detected",
            message: format!(
                "DPO(x0={x0:.6}) 修正收敛到 {winding:.0} 圈分支（T={:.3}，主族为单圈）",
                orbit.period
            ),
        });
    }
    if (orbit.period / period - 1.0).abs() > 0.3 {
        return Err(Failure {
            status: "diverged",
            cause: "divergence_detected",
            message: format!(
                "DPO(x0={x0:.6}) 修正跳到另一条单圈分支（T={:.3}，初猜 {period:.3}）",
                orbit.period
            ),
        });
    }
    if orbit.closure_error >= DPO_MEMBER_CLOSURE_LIMIT {
        return Err(Failure {
            status: "failed",
            cause: "level1_correction_failed",
            message: format!(
                "DPO(x0={x0:.6}) 成员闭合误差超限：{:.3e}",
                orbit.closure_error
            ),
        });
    }
    Ok((orbit, amplitude_km))
}

/// DPO 度量：振幅（km）与整周期绕月方位角累计变化除以 2 pi（顺行为正）。
/// 一次传播同时给出两者，与 Python ``_dpo_winding_number`` 的整周期
/// 方位角累计的定义一致。
pub(crate) fn dpo_metrics(context: Context, orbit: &PeriodicOrbit) -> Result<(f64, f64), Failure> {
    let count = 4000;
    let dt = orbit.period / (count - 1) as f64;
    let mut times: Vec<f64> = (0..count).map(|index| index as f64 * dt).collect();
    times[count - 1] = orbit.period;
    let propagation = propagate_cr3bp(
        context.mu,
        (0.0, orbit.period),
        &times,
        &orbit.state,
        context.rtol,
        context.atol,
        context.max_step,
        Some(500_000),
    )
    .map_err(|error| Failure {
        status: "failed",
        cause: "integration_failed",
        message: error.to_string(),
    })?;
    let x_moon = 1.0 - context.mu;
    let mut minimum = f64::INFINITY;
    let mut maximum = 0.0_f64;
    let mut total = 0.0;
    let mut previous_angle: Option<f64> = None;
    for sample in &propagation.states {
        let dx = sample[0] - x_moon;
        let distance = (dx * dx + sample[1] * sample[1] + sample[2] * sample[2]).sqrt();
        minimum = minimum.min(distance);
        maximum = maximum.max(distance);
        let angle = sample[1].atan2(dx);
        if let Some(previous) = previous_angle {
            let mut delta = angle - previous;
            if delta > PI {
                delta -= TAU;
            } else if delta < -PI {
                delta += TAU;
            }
            total += delta;
        }
        previous_angle = Some(angle);
    }
    Ok((
        0.5 * (minimum + maximum) * context.characteristic_length_km,
        total / TAU,
    ))
}

pub(crate) fn correct_planar_fixed_x(
    context: Context,
    state: [f64; 6],
    period: f64,
) -> Result<PeriodicOrbit, Failure> {
    correct(
        context,
        state,
        period,
        &[1, 3, 4],
        &[1, 3, 4, 6],
        true,
        false,
        OTHER_FAMILY_CORRECTION_TOLERANCE,
        OTHER_FAMILY_STAGNATION_LIMIT,
        150,
    )
}

/// 支持生成的共振比值 (p, q, 逆行)：与 Python 侧
/// ``RO_SUPPORTED_RESONANCES`` 同源。p:q = 航天器惯性圈数绝对值:月球
/// 圈数。净卷绕顺行 ``p-q``、逆行 ``-(p+q)``。前五组为顺行内共振
/// （锚定偏心族），顺行外共振 1:2 与逆行 2:1 走固定半周期入口。
pub(crate) const RO_SUPPORTED_RESONANCES: &[(u32, u32, bool)] = &[
    (2, 1, false),
    (3, 1, false),
    (3, 2, false),
    (4, 1, false),
    (4, 3, false),
    (1, 2, false),
    (2, 1, true),
];

/// 支持集的人读文本（报错用），按方向分组、比值升序，与集合同源。
fn ro_supported_text() -> String {
    let join = |items: &[(u32, u32)]| {
        items
            .iter()
            .map(|(p, q)| format!("{p}:{q}"))
            .collect::<Vec<_>>()
            .join("/")
    };
    let mut prograde: Vec<(u32, u32)> = RO_SUPPORTED_RESONANCES
        .iter()
        .filter(|(_, _, retrograde)| !retrograde)
        .map(|(p, q, _)| (*p, *q))
        .collect();
    prograde.sort_unstable();
    let mut retrograde: Vec<(u32, u32)> = RO_SUPPORTED_RESONANCES
        .iter()
        .filter(|(_, _, retrograde)| *retrograde)
        .map(|(p, q, _)| (*p, *q))
        .collect();
    retrograde.sort_unstable();
    let mut parts = Vec::new();
    if !prograde.is_empty() {
        parts.push(format!("顺行 {}", join(&prograde)));
    }
    if !retrograde.is_empty() {
        parts.push(format!("逆行 {}", join(&retrograde)));
    }
    parts.join("，")
}

/// RO 报错标签：同一 p:q 可能同时存在于顺行与逆行。
pub(crate) fn ro_label(resonance_p: u32, resonance_q: u32, retrograde: bool) -> String {
    format!(
        "RO({resonance_p}:{resonance_q}, {})",
        if retrograde { "retrograde" } else { "prograde" }
    )
}

/// 会合系净卷绕目标：顺行 ``p-q``，逆行 ``-(p+q)``。
pub(crate) fn ro_winding_target(resonance_p: u32, resonance_q: u32, retrograde: bool) -> f64 {
    if retrograde {
        -((resonance_p + resonance_q) as f64)
    } else {
        resonance_p as f64 - resonance_q as f64
    }
}

/// 恒星 p:q 共振的会合系闭合周期：q 个恒星月（``T = 2 pi q``）。
fn ro_period(_resonance_p: u32, resonance_q: u32) -> f64 {
    std::f64::consts::TAU * resonance_q as f64
}

fn ro_kepler_a(mu: f64, resonance_p: u32, resonance_q: u32) -> f64 {
    ((1.0 - mu) * (resonance_q as f64 / resonance_p as f64).powi(2)).cbrt()
}

fn ro_eccentric_seed(
    context: Context,
    resonance_p: u32,
    resonance_q: u32,
    eccentricity: f64,
    apoapsis: bool,
    retrograde: bool,
) -> ([f64; 6], f64, f64) {
    let a = ro_kepler_a(context.mu, resonance_p, resonance_q);
    let radius = a * if apoapsis {
        1.0 + eccentricity
    } else {
        1.0 - eccentricity
    };
    let x0 = radius - context.mu;
    let inertial_speed = ((1.0 - context.mu) * (2.0 / radius - 1.0 / a)).sqrt();
    let vy0 = if retrograde {
        -inertial_speed - x0
    } else if apoapsis {
        x0 - inertial_speed
    } else {
        inertial_speed - x0
    };
    (
        [x0, 0.0, 0.0, 0.0, vy0, 0.0],
        ro_period(resonance_p, resonance_q),
        a,
    )
}

/// 一次传播测出 RO 形状特征：净卷绕数（绕质心，单位 2 pi）与地心距包络。
fn ro_shape(context: Context, orbit: &PeriodicOrbit) -> Result<(f64, f64, f64), Failure> {
    let count = 2000usize;
    let dt = orbit.period / (count - 1) as f64;
    let mut times: Vec<f64> = (0..count).map(|index| index as f64 * dt).collect();
    times[count - 1] = orbit.period;
    let propagation = propagate_cr3bp(
        context.mu,
        (0.0, orbit.period),
        &times,
        &orbit.state,
        context.rtol,
        context.atol,
        context.max_step,
        Some(500_000),
    )
    .map_err(|error| Failure {
        status: "failed",
        cause: "integration_failed",
        message: error.to_string(),
    })?;
    let mut r_min = f64::INFINITY;
    let mut r_max = 0.0_f64;
    let mut winding = 0.0_f64;
    let mut previous_angle: Option<f64> = None;
    for sample in &propagation.states {
        let dx = sample[0] + context.mu;
        let radius = (dx * dx + sample[1] * sample[1] + sample[2] * sample[2]).sqrt();
        r_min = r_min.min(radius);
        r_max = r_max.max(radius);
        let angle = sample[1].atan2(sample[0]);
        if let Some(previous) = previous_angle {
            let mut delta = angle - previous;
            while delta > std::f64::consts::PI {
                delta -= std::f64::consts::TAU;
            }
            while delta < -std::f64::consts::PI {
                delta += std::f64::consts::TAU;
            }
            winding += delta;
        }
        previous_angle = Some(angle);
    }
    Ok((winding / std::f64::consts::TAU, r_min, r_max))
}

/// RO 伪支检查：Kepler 半长轴量级、卷绕数与（顺行内共振的）偏心形态。
/// 闭合误差的约定上限只在最终成员处验收（陡峭支的中间试探含不可抛光的积分噪声，
/// 逐点验收会把合法族成员拒之门外。检查判据与 Python `_guard_ro_branch` 相同）。
fn check_ro_member(
    context: Context,
    resonance_p: u32,
    resonance_q: u32,
    orbit: PeriodicOrbit,
    a_kepler: f64,
    retrograde: bool,
) -> Result<PeriodicOrbit, Failure> {
    let (winding, r_min, r_max) = ro_shape(context, &orbit)?;
    let amplitude = 0.5 * (r_min + r_max);
    let relative_error = (amplitude - a_kepler).abs() / a_kepler;
    if relative_error > 0.1 {
        return Err(Failure {
            status: "failed",
            cause: "constraint_violation",
            message: format!(
                "{} 偏离 Kepler 半长轴过大：均值={amplitude:.6} DU、a={a_kepler:.6} DU、相对偏差={relative_error:.2}%",
                ro_label(resonance_p, resonance_q, retrograde)
            ),
        });
    }
    // 形态检查只对顺行内共振生效：目录五族是偏心支，近圆 w=1/w=3 诱饵
    // 支靠它区分。外共振与逆行成员本身接近圆，形态检查会把真解拒之门外。
    if !retrograde && resonance_p > resonance_q && r_max / r_min < 1.2 {
        return Err(Failure {
            status: "failed",
            cause: "constraint_violation",
            message: format!(
                "{} 跳到近圆伪支：r_max/r_min={:.3} < 1.2",
                ro_label(resonance_p, resonance_q, retrograde),
                r_max / r_min
            ),
        });
    }
    let target_winding = ro_winding_target(resonance_p, resonance_q, retrograde);
    if (winding - target_winding).abs() > 0.01 {
        return Err(Failure {
            status: "failed",
            cause: "constraint_violation",
            message: format!(
                "{} 卷绕数 {winding:+.4} 不等于目标 {target_winding:+}",
                ro_label(resonance_p, resonance_q, retrograde)
            ),
        });
    }
    Ok(orbit)
}

/// 修正族参数 x_try 处的 RO 成员（族行走与割线法固定周期共用）。
/// 3:1/4:1 的 x0–vy0 映射在目标邻域很陡，邻点续猜会跳支。这两个比值按
/// x_try 重建近心点 Kepler 种子（逐点收敛已实证），其余比值沿用邻点
/// 续猜。
pub(crate) fn correct_ro_trial(
    context: Context,
    resonance_p: u32,
    resonance_q: u32,
    x_try: f64,
    guess: &PeriodicOrbit,
    retrograde: bool,
) -> Result<PeriodicOrbit, Failure> {
    if retrograde || !matches!((resonance_p, resonance_q), (3, 1) | (4, 1)) {
        return correct_ro_fixed_x(context, x_try, guess);
    }
    let a_kepler = ro_kepler_a(context.mu, resonance_p, resonance_q);
    let eccentricity = 1.0 - (x_try + context.mu) / a_kepler;
    if !(0.0..1.0).contains(&eccentricity) {
        return Err(invalid_failure(format!(
            "{} 试探点超出偏心种子域：x={x_try:.6}",
            ro_label(resonance_p, resonance_q, false)
        )));
    }
    let (state, period, _) = ro_eccentric_seed(
        context,
        resonance_p,
        resonance_q,
        eccentricity,
        false,
        false,
    );
    let fresh = PeriodicOrbit {
        state,
        period,
        closure_error: f64::INFINITY,
    };
    correct_ro_fixed_x(context, x_try, &fresh)
}

fn pin_ro_period_secant(
    context: Context,
    resonance_p: u32,
    resonance_q: u32,
    seed: PeriodicOrbit,
    a_kepler: f64,
    dx: f64,
) -> Result<PeriodicOrbit, Failure> {
    let target = ro_period(resonance_p, resonance_q);
    let tolerance = 1e-9 * target;
    let mut left = check_ro_member(context, resonance_p, resonance_q, seed, a_kepler, false)?;
    let mut x_left = left.state[0];
    let mut right = check_ro_member(
        context,
        resonance_p,
        resonance_q,
        correct_ro_trial(context, resonance_p, resonance_q, x_left + dx, &left, false)?,
        a_kepler,
        false,
    )?;
    let mut x_right = x_left + dx;
    for _ in 0..8 {
        let denominator = right.period - left.period;
        if denominator == 0.0 {
            break;
        }
        let x_try = x_left + (target - left.period) / denominator * (x_right - x_left);
        let guess = if (x_try - x_left).abs() <= (x_try - x_right).abs() {
            &left
        } else {
            &right
        };
        let candidate = check_ro_member(
            context,
            resonance_p,
            resonance_q,
            correct_ro_trial(context, resonance_p, resonance_q, x_try, guess, false)?,
            a_kepler,
            false,
        )?;
        if (candidate.period - target).abs() <= tolerance {
            return Ok(candidate);
        }
        if (candidate.period - target) * (left.period - target) <= 0.0 {
            right = candidate;
            x_right = x_try;
        } else {
            left = candidate;
            x_left = x_try;
        }
    }
    Err(invalid_failure(format!(
        "{} 割线法固定周期未命中目标",
        ro_label(resonance_p, resonance_q, false)
    )))
}

fn correct_ro_fast_21_seed(
    context: Context,
    resonance_p: u32,
    resonance_q: u32,
) -> Result<PeriodicOrbit, Failure> {
    let (mut state, period, a_kepler) = ro_eccentric_seed(context, 2, 1, 0.75, false, false);
    state[0] += 0.0008;
    state[4] -= 0.025;
    let initial = PeriodicOrbit {
        state,
        period,
        closure_error: f64::INFINITY,
    };
    let seed = check_ro_member(
        context,
        resonance_p,
        resonance_q,
        correct_ro_fixed_x(context, state[0], &initial)?,
        a_kepler,
        false,
    )?;
    pin_ro_period_secant(context, resonance_p, resonance_q, seed, a_kepler, 0.0002)
}

fn correct_ro_eccentric_seed(
    context: Context,
    resonance_p: u32,
    resonance_q: u32,
    eccentricity: f64,
    apoapsis: bool,
) -> Result<PeriodicOrbit, Failure> {
    let (state, period, a_kepler) = ro_eccentric_seed(
        context,
        resonance_p,
        resonance_q,
        eccentricity,
        apoapsis,
        false,
    );
    let initial = PeriodicOrbit {
        state,
        period,
        closure_error: f64::INFINITY,
    };
    let upper = correct_ro_fixed_x(context, state[0], &initial)?;
    walk_ro_period(context, resonance_p, resonance_q, upper, a_kepler)
}

fn walk_ro_period(
    context: Context,
    resonance_p: u32,
    resonance_q: u32,
    seed: PeriodicOrbit,
    a_kepler: f64,
) -> Result<PeriodicOrbit, Failure> {
    let target = ro_period(resonance_p, resonance_q);
    let tolerance = 1e-9 * target;
    let current = check_ro_member(context, resonance_p, resonance_q, seed, a_kepler, false)?;
    let p = current.state[0];
    let measure = current.period;
    if (measure - target).abs() <= tolerance {
        return Ok(current);
    }

    let dp_init = 0.0025;
    let probe = correct_ro_fixed_x(context, p + dp_init, &current).and_then(|orbit| {
        check_ro_member(context, resonance_p, resonance_q, orbit, a_kepler, false)
    })?;
    let slope = (probe.period - measure) / dp_init;
    if slope == 0.0 {
        return Err(invalid_failure(
            "RO 族行走停滞：周期不随参数变化".to_string(),
        ));
    }
    let direction = if (target - measure) / slope > 0.0 {
        1.0
    } else {
        -1.0
    };
    let mut step = dp_init;
    let mut p_prev = p;
    let mut m_prev = measure;
    let mut orbit_prev = current;
    let mut bracket: Option<(f64, f64, PeriodicOrbit, PeriodicOrbit)> = None;
    for _ in 0..600 {
        let p_try = p_prev + direction * step;
        let orbit_new = match correct_ro_fixed_x(context, p_try, &orbit_prev).and_then(|orbit| {
            check_ro_member(context, resonance_p, resonance_q, orbit, a_kepler, false)
        }) {
            Ok(orbit) => orbit,
            Err(_) => {
                step *= 0.5;
                if step < 1e-5 {
                    return Err(invalid_failure(
                        "RO 族行走步长已减至最小仍未跨过目标周期".to_string(),
                    ));
                }
                continue;
            }
        };
        let m_new = orbit_new.period;
        if (m_new - target).abs() <= tolerance {
            return Ok(orbit_new);
        }
        if (m_new - target) * (m_prev - target) <= 0.0 {
            bracket = Some((p_prev, p_try, orbit_prev, orbit_new));
            break;
        }
        p_prev = p_try;
        m_prev = m_new;
        orbit_prev = orbit_new;
    }
    let (mut p_lo, mut p_hi, mut orbit_lo, mut orbit_hi) = bracket
        .ok_or_else(|| invalid_failure(format!("RO 族行走未在预算内跨过目标周期 {target:.12}")))?;
    let mut m_lo = orbit_lo.period;
    for _ in 0..600 {
        let p_mid = 0.5 * (p_lo + p_hi);
        let orbit_mid = correct_ro_fixed_x(
            context,
            p_mid,
            if (p_mid - p_lo).abs() <= (p_mid - p_hi).abs() {
                &orbit_lo
            } else {
                &orbit_hi
            },
        )
        .and_then(|orbit| {
            check_ro_member(context, resonance_p, resonance_q, orbit, a_kepler, false)
        })?;
        let m_mid = orbit_mid.period;
        if (m_mid - target).abs() <= tolerance {
            return Ok(orbit_mid);
        }
        if (m_mid - target) * (m_lo - target) > 0.0 {
            p_lo = p_mid;
            m_lo = m_mid;
            orbit_lo = orbit_mid;
        } else {
            p_hi = p_mid;
            orbit_hi = orbit_mid;
        }
    }
    Err(invalid_failure(format!(
        "RO 族行走二分未命中目标周期 {target:.12}"
    )))
}

/// 3:1/4:1 的偏心 Kepler 种子入口：偏心率取值使近心点 x0 落在目录
/// 精确成员穿越点邻域（3:1 x0 approx 0.021、4:1 x0 approx 0.280），固定 x0 修正
/// 直接落在目标偏心支，再用割线法固定周期 ``T = 2 pi q``。
fn correct_ro_plain_seed(
    context: Context,
    resonance_p: u32,
    resonance_q: u32,
    eccentricity: f64,
) -> Result<PeriodicOrbit, Failure> {
    let (state, period, a_kepler) = ro_eccentric_seed(
        context,
        resonance_p,
        resonance_q,
        eccentricity,
        false,
        false,
    );
    let initial = PeriodicOrbit {
        state,
        period,
        closure_error: f64::INFINITY,
    };
    let seed = check_ro_member(
        context,
        resonance_p,
        resonance_q,
        correct_ro_fixed_x(context, state[0], &initial)?,
        a_kepler,
        false,
    )?;
    pin_ro_period_secant(context, resonance_p, resonance_q, seed, a_kepler, -0.0025)
}

/// 固定半周期入口：外共振与逆行成员不在文献偏心族上，固定
/// ``T/2 = pi q``、以 (x0, vy0) 为自由变量直接上族，种子只选收敛盆。
fn correct_ro_fixed_period_seed(
    context: Context,
    resonance_p: u32,
    resonance_q: u32,
    eccentricity: f64,
    apoapsis: bool,
    retrograde: bool,
) -> Result<PeriodicOrbit, Failure> {
    let (state, period, a_kepler) = ro_eccentric_seed(
        context,
        resonance_p,
        resonance_q,
        eccentricity,
        apoapsis,
        retrograde,
    );
    let orbit = correct(
        context,
        state,
        period / 2.0,
        &[1, 3],
        &[0, 4],
        false,
        false,
        ro_correction_tolerance(context),
        RO_STAGNATION_LIMIT,
        100,
    )?;
    check_ro_member(
        context,
        resonance_p,
        resonance_q,
        orbit,
        a_kepler,
        retrograde,
    )
}

/// RO 精确共振种子：p:q 为航天器惯性圈数绝对值:月球圈数，闭合条件为
/// q 个恒星月内绕地 |p| 圈（``T = 2 pi q``）。净卷绕顺行 ``p-q``、逆行
/// ``-(p+q)``。顺行内共振从偏心族入口上族并把周期固定为目标值。顺行
/// 外共振 1:2 与逆行 2:1 走固定半周期入口。
pub(crate) fn correct_ro_seed(
    context: Context,
    resonance_p: u32,
    resonance_q: u32,
    retrograde: bool,
) -> Result<PeriodicOrbit, Failure> {
    if !RO_SUPPORTED_RESONANCES.contains(&(resonance_p, resonance_q, retrograde)) {
        let direction = if retrograde { "retrograde" } else { "prograde" };
        return Err(invalid_failure(format!(
            "不支持的共振比 {resonance_p}:{resonance_q}（{direction}）。\
             RO 支持 {}（p:q = 卫星:月球惯性圈数比）",
            ro_supported_text()
        )));
    }
    let orbit = match (resonance_p, resonance_q, retrograde) {
        (3, 1, false) => correct_ro_plain_seed(context, resonance_p, resonance_q, 0.93)?,
        (4, 1, false) => correct_ro_plain_seed(context, resonance_p, resonance_q, 0.26)?,
        (2, 1, false) => correct_ro_fast_21_seed(context, resonance_p, resonance_q)?,
        (3, 2, false) => correct_ro_eccentric_seed(context, resonance_p, resonance_q, 0.5, false)?,
        (4, 3, false) => correct_ro_eccentric_seed(context, resonance_p, resonance_q, 0.6, true)?,
        (1, 2, false) => {
            correct_ro_fixed_period_seed(context, resonance_p, resonance_q, 0.1, false, false)?
        }
        (2, 1, true) => {
            correct_ro_fixed_period_seed(context, resonance_p, resonance_q, 0.05, false, true)?
        }
        _ => unreachable!(),
    };
    let member = orbit;
    // 最终成员按闭合误差的约定上限验收（各入口的伪支检查已在中间试探逐个应用）。
    if member.closure_error >= RO_MEMBER_CLOSURE_LIMIT {
        return Err(Failure {
            status: "failed",
            cause: "level1_correction_failed",
            message: format!(
                "{} 精确成员闭合误差超限：{:.3e}",
                ro_label(resonance_p, resonance_q, retrograde),
                member.closure_error
            ),
        });
    }
    Ok(member)
}

/// RO 族成员修正：固定 +x 穿越点 x0，自由 vy0 与半周期。周期跳变超
/// ±20% 判为异周期伪解，交由族行走退半步重试（RO 族周期随 x0 双向
/// 变化，双侧判定，与 DRO 单侧不同）。
pub(crate) fn correct_ro_fixed_x(
    context: Context,
    x0: f64,
    guess: &PeriodicOrbit,
) -> Result<PeriodicOrbit, Failure> {
    let mut state = guess.state;
    state[0] = x0;
    state[1] = 0.0;
    state[3] = 0.0;
    state[5] = 0.0;
    let orbit = correct(
        context,
        state,
        guess.period / 2.0,
        &[1, 3],
        &[4, 6],
        false,
        false,
        ro_correction_tolerance(context),
        RO_STAGNATION_LIMIT,
        50,
    )?;
    if (orbit.period - guess.period).abs() > 0.2 * guess.period {
        return Err(Failure {
            status: "diverged",
            cause: "divergence_detected",
            message: format!("RO(x0={x0:.6}) 修正跳到异周期伪解"),
        });
    }
    Ok(orbit)
}

/// RO 振幅（km）：一个周期内距地心距离最小/最大值的均值，与 Python
/// ``design_ro`` 同一定义。4000 点采样保证与单轨入口的测量一致。
pub(crate) fn ro_amplitude_km(context: Context, orbit: &PeriodicOrbit) -> Result<f64, Failure> {
    let (minimum, maximum) = metric_minmax(
        context,
        orbit.state,
        orbit.period,
        "earth-distance",
        0,
        4000,
    )?;
    Ok(0.5 * (minimum + maximum) * context.characteristic_length_km)
}

/// 族行走成员的方向校验：一次传播同时给出振幅（km）与净卷绕数。
pub(crate) fn ro_amplitude_and_winding_km(
    context: Context,
    orbit: &PeriodicOrbit,
) -> Result<(f64, f64), Failure> {
    let (winding, r_min, r_max) = ro_shape(context, orbit)?;
    Ok((
        0.5 * (r_min + r_max) * context.characteristic_length_km,
        winding,
    ))
}

fn halo_initial_guess(mu: f64, point: u8, z0: f64) -> Result<([f64; 6], f64), Failure> {
    let (x_l, omega_xy, _, _) = collinear_center_modes(mu, point).map_err(invalid_failure)?;
    let (k, delta) = match point {
        1 => (1.0, -1.0),
        2 => (-1.0, 1.0),
        _ => return Err(invalid_failure("Halo 平动点必须为 L1 或 L2".to_string())),
    };
    let amplitude = z0.abs();
    let x0 = x_l + delta * amplitude * 0.05;
    let vy0 = k * amplitude.sqrt() * 0.5 * omega_xy;
    Ok((
        [x0, 0.0, z0, 0.0, vy0, 0.0],
        std::f64::consts::TAU / omega_xy,
    ))
}

pub(crate) fn triangular_seed(
    context: Context,
    point: u8,
    short_period: bool,
    amplitude_km: f64,
) -> Result<([f64; 6], f64), Failure> {
    if point != 4 && point != 5 {
        return Err(invalid_failure("三角族平动点必须为 L4 或 L5".to_string()));
    }
    let discriminant = 1.0 - 27.0 * context.mu * (1.0 - context.mu);
    if discriminant <= 0.0 {
        return Err(invalid_failure(
            "质量参数超过 L4/L5 线性稳定范围".to_string(),
        ));
    }
    let omega_squared = if short_period {
        0.5 * (1.0 + discriminant.sqrt())
    } else {
        0.5 * (1.0 - discriminant.sqrt())
    };
    let omega = omega_squared.sqrt();
    let omega_xy =
        if point == 4 { 1.0 } else { -1.0 } * 3.0 * 3.0_f64.sqrt() / 4.0 * (1.0 - 2.0 * context.mu);
    let numerator = -omega_squared - 0.75;
    let denominator = omega_xy * omega_xy + 4.0 * omega_squared;
    // 取 X=-1 的相位约定，与既有 L4/L5 种子方向一致。
    let y_real = -numerator * omega_xy / denominator;
    let y_imag = numerator * 2.0 * omega / denominator;
    let position_norm = (1.0 + y_real * y_real + y_imag * y_imag).sqrt();
    let alpha = (amplitude_km / context.characteristic_length_km) / position_norm;
    let x_l = 0.5 - context.mu;
    let y_l = if point == 4 {
        3.0_f64.sqrt() / 2.0
    } else {
        -3.0_f64.sqrt() / 2.0
    };
    let state = [
        x_l - alpha,
        y_l + alpha * y_real,
        0.0,
        0.0,
        -alpha * omega * y_imag,
        0.0,
    ];
    Ok((state, std::f64::consts::TAU / omega))
}

pub(crate) fn closure_diff(
    context: Context,
    state: [f64; 6],
    period: f64,
) -> Result<[f64; 6], String> {
    let result = propagate_cr3bp(
        context.mu,
        (0.0, period),
        &[period],
        &state,
        context.rtol,
        context.atol,
        context.max_step,
        Some(500_000),
    )
    .map_err(|error| error.to_string())?;
    let final_state = result.states.last().ok_or("周期传播未返回末态")?;
    let mut diff = [0.0; 6];
    for index in 0..6 {
        diff[index] = final_state[index] - state[index];
    }
    Ok(diff)
}

pub(crate) fn closure_error(context: Context, state: [f64; 6], period: f64) -> Result<f64, String> {
    let diff = closure_diff(context, state, period)?;
    Ok(diff.iter().map(|value| value.abs()).fold(0.0, f64::max))
}

/// CR3BP Jacobi 常数（Parker 约定，不含 ½mu(1-mu) 常数项）：C = 2U - v^2。
/// 与 Python 侧 ``CR3BPSystem.get_jacobi_constant`` 同一定义，保证能量
/// 窗口筛选与库内 jacobi 包络逐位一致。
pub(crate) fn jacobi_constant(mu: f64, state: [f64; 6]) -> f64 {
    let (x, y, z, vx, vy, vz) = (state[0], state[1], state[2], state[3], state[4], state[5]);
    let r1 = ((x + mu).powi(2) + y * y + z * z).sqrt();
    let r2 = ((x - 1.0 + mu).powi(2) + y * y + z * z).sqrt();
    let potential = (x * x + y * y) / 2.0 + (1.0 - mu) / r1 + mu / r2;
    2.0 * potential - (vx * vx + vy * vy + vz * vz)
}

pub(crate) fn metric_minmax(
    context: Context,
    state: [f64; 6],
    period: f64,
    metric: &str,
    point: u8,
    sample_count: usize,
) -> Result<(f64, f64), Failure> {
    let count = sample_count.max(2);
    let dt = period / (count - 1) as f64;
    let mut times: Vec<f64> = (0..count).map(|index| index as f64 * dt).collect();
    times[count - 1] = period;
    let propagation = propagate_cr3bp(
        context.mu,
        (0.0, period),
        &times,
        &state,
        context.rtol,
        context.atol,
        context.max_step,
        Some(500_000),
    )
    .map_err(|error| Failure {
        status: "failed",
        cause: "integration_failed",
        message: error.to_string(),
    })?;
    let mut minimum = f64::INFINITY;
    let mut maximum = 0.0_f64;
    for sample in &propagation.states {
        let value = match metric {
            "moon-distance" => {
                let dx = sample[0] - (1.0 - context.mu);
                (dx * dx + sample[1] * sample[1] + sample[2] * sample[2]).sqrt()
            }
            "earth-distance" => {
                let dx = sample[0] + context.mu;
                (dx * dx + sample[1] * sample[1] + sample[2] * sample[2]).sqrt()
            }
            "l45-distance" => {
                let x_l = 0.5 - context.mu;
                let y_l = if point == 4 {
                    3.0_f64.sqrt() / 2.0
                } else {
                    -3.0_f64.sqrt() / 2.0
                };
                ((sample[0] - x_l).powi(2) + (sample[1] - y_l).powi(2)).sqrt()
            }
            "z-amplitude" => sample[2].abs(),
            "y-amplitude" => sample[1].abs(),
            _ => return Err(invalid_failure(format!("未知轨道族度量 {metric}"))),
        };
        minimum = minimum.min(value);
        maximum = maximum.max(value);
    }
    Ok((minimum, maximum))
}

/// Lyapunov 族成员闭合误差的约定上限：族生成返回的成员必须满足。
const LYAPUNOV_MEMBER_CLOSURE_LIMIT: f64 = 1e-8;

/// 相邻 Lyapunov 成员允许的 Jacobi 变化：与 Python 单轨入口的跳支判据
/// 同一阈值（``design_lyapunov`` 的固定半周期段）。
const LYAPUNOV_JACOBI_JUMP: f64 = 0.02;

/// Lyapunov 种子：线性模态给出 (x0, 0, 0, 0, vy_seed, 0)，固定 x0 修正
/// 出首条成员。后续行走用 ``continue_lyapunov_fixed_x0``，不再重建种子。
pub(crate) fn lyapunov_seed_orbit(
    context: Context,
    x0: f64,
    vy_seed: f64,
    initial_half_period: f64,
) -> Result<PeriodicOrbit, Failure> {
    let state = [x0, 0.0, 0.0, 0.0, vy_seed, 0.0];
    correct_lyapunov_x0_state(context, state, initial_half_period, None)
}

/// 固定 x0 自然延拓一条平面 Lyapunov 轨道：自由变量为 y_dot0 与半周期，
/// 约束半周期处 y=0、x_dot=0，与 Python ``symmetric_2d_fixed_x0`` 同一
/// 策略。
pub(crate) fn continue_lyapunov_fixed_x0(
    context: Context,
    x0: f64,
    guess: &PeriodicOrbit,
) -> Result<PeriodicOrbit, Failure> {
    let mut state = guess.state;
    state[0] = x0;
    state[1] = 0.0;
    state[2] = 0.0;
    state[3] = 0.0;
    state[5] = 0.0;
    correct_lyapunov_x0_state(context, state, guess.period / 2.0, Some(guess))
}

fn correct_lyapunov_x0_state(
    context: Context,
    state: [f64; 6],
    half_period: f64,
    guess: Option<&PeriodicOrbit>,
) -> Result<PeriodicOrbit, Failure> {
    let orbit = correct(
        context,
        state,
        half_period,
        &[1, 3],
        &[4, 6],
        false,
        false,
        OTHER_FAMILY_CORRECTION_TOLERANCE,
        OTHER_FAMILY_STAGNATION_LIMIT,
        150,
    )?;
    check_lyapunov_member(&orbit, guess)?;
    Ok(orbit)
}

/// 固定半周期修正一条平面 Lyapunov 轨道：自由变量为 x0 与 y_dot0，
/// 与 Python ``symmetric_2d_fixed_t`` 同一策略。用于越过种子振幅后的
/// 大振幅段，固定 x0 在该段会因同一 x0 的多解而跳支。
pub(crate) fn correct_lyapunov_fixed_half_period(
    context: Context,
    t_half: f64,
    guess: &PeriodicOrbit,
) -> Result<PeriodicOrbit, Failure> {
    let mut state = guess.state;
    state[1] = 0.0;
    state[2] = 0.0;
    state[3] = 0.0;
    state[5] = 0.0;
    let orbit = correct(
        context,
        state,
        t_half,
        &[1, 3],
        &[0, 4],
        false,
        false,
        OTHER_FAMILY_CORRECTION_TOLERANCE,
        OTHER_FAMILY_STAGNATION_LIMIT,
        150,
    )?;
    check_lyapunov_jacobi_jump(context, &orbit, guess)?;
    check_lyapunov_member(&orbit, Some(guess))?;
    Ok(orbit)
}

/// 相邻 Lyapunov 成员的 Jacobi 跳支检查：固定半周期与 L3 固定 x0
/// 两条大振幅段共用同一阈值。
pub(crate) fn check_lyapunov_jacobi_jump(
    context: Context,
    orbit: &PeriodicOrbit,
    guess: &PeriodicOrbit,
) -> Result<(), Failure> {
    let jump =
        (jacobi_constant(context.mu, orbit.state) - jacobi_constant(context.mu, guess.state)).abs();
    if jump > LYAPUNOV_JACOBI_JUMP {
        return Err(Failure {
            status: "diverged",
            cause: "divergence_detected",
            message: format!("Lyapunov 修正跳支（Delta C={jump:.4}）"),
        });
    }
    Ok(())
}

/// Lyapunov 成员准入：拒绝平动点平凡解、闭合误差越过约定上限与长周期伪解。
fn check_lyapunov_member(
    orbit: &PeriodicOrbit,
    guess: Option<&PeriodicOrbit>,
) -> Result<(), Failure> {
    if orbit.state[4].abs() < 1e-9 {
        return Err(Failure {
            status: "diverged",
            cause: "divergence_detected",
            message: "Lyapunov 修正收敛到平动点平凡解".to_string(),
        });
    }
    if orbit.closure_error > LYAPUNOV_MEMBER_CLOSURE_LIMIT {
        return Err(Failure {
            status: "infeasible",
            cause: "constraint_violation",
            message: format!(
                "Lyapunov 成员闭合误差 {:.2e} 超过 {LYAPUNOV_MEMBER_CLOSURE_LIMIT:.0e}",
                orbit.closure_error
            ),
        });
    }
    if let Some(previous) = guess {
        if orbit.period > 1.2 * previous.period {
            return Err(Failure {
                status: "diverged",
                cause: "divergence_detected",
                message: "Lyapunov 修正跳到长周期伪解".to_string(),
            });
        }
    }
    Ok(())
}

/// Lyapunov 振幅（km）：一个周期内 ``max|y|``，与 Python 单轨入口同一定义。
pub(crate) fn lyapunov_amplitude_km(
    context: Context,
    orbit: &PeriodicOrbit,
) -> Result<f64, Failure> {
    let (_, maximum) = metric_minmax(context, orbit.state, orbit.period, "y-amplitude", 0, 1000)?;
    Ok(maximum * context.characteristic_length_km)
}

/// 带振幅的周期族成员（DRO 与 Lyapunov 共用）。
pub(crate) fn member_with_amplitude(orbit: &PeriodicOrbit, amplitude_km: f64) -> Member {
    let mut result = Member::periodic(orbit.state, orbit.period, orbit.closure_error, None);
    result.amplitude_km = Some(amplitude_km);
    result
}

/// 算法层软失败结局：原样传递修正器的状态三元组，按族名标注。
pub(crate) fn failure_outcome(
    family_type: &'static str,
    member_limit: usize,
    members: Vec<Member>,
    failure: Failure,
) -> Outcome {
    Outcome::soft_failure(
        family_type,
        "periodic",
        member_limit,
        members,
        failure.status,
        failure.cause,
        failure.message,
    )
}

pub(crate) fn invalid_failure(message: String) -> Failure {
    Failure {
        status: "failed",
        cause: "invalid_input",
        message,
    }
}
