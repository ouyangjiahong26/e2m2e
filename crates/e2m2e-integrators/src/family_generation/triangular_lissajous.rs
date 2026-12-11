//! L4/L5 三模态李萨如族：一阶线性初猜加非线性传播有界性验证。
//!
//! 三角点没有镜面对称，也不存在可修正到的闭合周期解，PAL 不适用。
//! 成员按选项 A 参数化：面外振幅固定，面内振幅从请求值的 1/n 线性扫到
//! 上限，并按均分约定各 50% 分给面内短周期与长周期模态。每个成员由
//! 线性模态叠加的初猜直接送入非线性 CR3BP 传播，按最大偏离不超过
//! 线性振幅和的有界性倍数筛选，并记录三模态谱线性频率与 Jacobi 漂移。

use e2m2e_forces::cr3bp::propagate_cr3bp;

use super::common::jacobi_constant;
use super::types::{Context, Member, Outcome};

/// 有界性判据：非线性传播的最大偏离不超过请求线性振幅和的倍数。
/// 包络标定见 ADR 0073。公开包络在默认 n_periods=3 下留有余量。
const BOUNDEDNESS_FACTOR: f64 = 1.5;

/// L4/L5 线性化平面模态的比值约定：短/长周期模态的 y 与 x 复数比。
struct Modes {
    omega_short: f64,
    omega_long: f64,
    omega_vertical: f64,
    y_short: (f64, f64),
    y_long: (f64, f64),
    anchor: [f64; 3],
}

impl Modes {
    fn frequencies(&self) -> [f64; 3] {
        [self.omega_short, self.omega_long, self.omega_vertical]
    }
}

fn triangular_modes(context: Context, point: u8) -> Result<Modes, String> {
    if point != 4 && point != 5 {
        return Err("三角点李萨如的平动点必须为 L4 或 L5".to_string());
    }
    let discriminant = 1.0 - 27.0 * context.mu * (1.0 - context.mu);
    if discriminant <= 0.0 {
        return Err("质量参数超过 L4/L5 线性稳定范围".to_string());
    }
    let omega_short = (0.5 * (1.0 + discriminant.sqrt())).sqrt();
    let omega_long = (0.5 * (1.0 - discriminant.sqrt())).sqrt();
    // 平面线性化耦合项 3 sqrt(3)/4(2 mu-1) 在 L4 与 L5 反号（镜面对称）。
    let coupling =
        if point == 4 { 1.0 } else { -1.0 } * 3.0 * 3.0_f64.sqrt() / 4.0 * (1.0 - 2.0 * context.mu);
    let ratio = |omega: f64| {
        let squared = omega * omega;
        let denominator = coupling * coupling + 4.0 * squared;
        let scale = squared + 0.75;
        (
            -scale * coupling / denominator,
            2.0 * omega * scale / denominator,
        )
    };
    let anchor = [
        0.5 - context.mu,
        if point == 4 {
            3.0_f64.sqrt() / 2.0
        } else {
            -3.0_f64.sqrt() / 2.0
        },
        0.0,
    ];
    Ok(Modes {
        omega_short,
        omega_long,
        omega_vertical: 1.0,
        y_short: ratio(omega_short),
        y_long: ratio(omega_long),
        anchor,
    })
}

/// 三模态谱线性初猜：面内振幅均分给短/长周期模态，相位同步作用于两者。
fn initial_state(
    modes: &Modes,
    characteristic_length_km: f64,
    amplitude_in_km: f64,
    amplitude_out_km: f64,
    phase_in: f64,
    phase_out: f64,
) -> [f64; 6] {
    let phi = phase_in * std::f64::consts::TAU;
    let psi = phase_out * std::f64::consts::TAU;
    let half_in = 0.5 * amplitude_in_km / characteristic_length_km;
    let mut state = [0.0; 6];
    state[..3].copy_from_slice(&modes.anchor);
    for (omega, (y_real, y_imag)) in [
        (modes.omega_short, modes.y_short),
        (modes.omega_long, modes.y_long),
    ] {
        let norm = (1.0 + y_real * y_real + y_imag * y_imag).sqrt();
        let alpha = half_in / norm;
        state[0] += alpha * phi.cos();
        state[1] += alpha * (y_real * phi.cos() - y_imag * phi.sin());
        state[3] += -alpha * omega * phi.sin();
        state[4] += -alpha * omega * (y_imag * phi.cos() + y_real * phi.sin());
    }
    let beta = amplitude_out_km / characteristic_length_km;
    state[2] += beta * psi.cos();
    state[5] += -beta * modes.omega_vertical * psi.sin();
    state
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn generate(
    context: Context,
    point: u8,
    amplitude_in_km: f64,
    amplitude_out_km: f64,
    phase_in: f64,
    phase_out: f64,
    member_limit: usize,
    n_periods: usize,
) -> Result<Outcome, String> {
    // 参数校验由 lissajous 分发入口统一完成，本模块只做三角点数值生成。
    let modes = match triangular_modes(context, point) {
        Ok(modes) => modes,
        Err(message) => {
            return Ok(Outcome::soft_failure(
                "lissajous",
                "quasi-periodic",
                member_limit,
                Vec::new(),
                "failed",
                "backend_failure",
                message,
            ));
        }
    };
    let nominal_period = std::f64::consts::TAU / modes.omega_short;
    let point_count = (60 * n_periods).max(30);
    let final_time = n_periods as f64 * nominal_period;
    let times: Vec<f64> = (0..point_count)
        .map(|index| {
            if index + 1 == point_count {
                final_time
            } else {
                index as f64 * final_time / (point_count - 1) as f64
            }
        })
        .collect();
    let mut members = Vec::with_capacity(member_limit);
    let mut rejected = 0usize;
    for index in 1..=member_limit {
        let fraction = index as f64 / member_limit as f64;
        let member_in_km = fraction * amplitude_in_km;
        let state0 = initial_state(
            &modes,
            context.characteristic_length_km,
            member_in_km,
            amplitude_out_km,
            phase_in,
            phase_out,
        );
        let propagation = match propagate_cr3bp(
            context.mu,
            (0.0, final_time),
            &times,
            &state0,
            context.rtol,
            context.atol,
            context.max_step,
            Some(500_000),
        ) {
            Ok(propagation) => propagation,
            Err(error) => {
                return Ok(Outcome::soft_failure(
                    "lissajous",
                    "quasi-periodic",
                    member_limit,
                    members,
                    "failed",
                    "integration_failed",
                    format!("L{point} 李萨如成员 {index} 非线性传播失败：{error}"),
                )
                .with_mode_frequencies(modes.frequencies()));
            }
        };
        let initial_jacobi = jacobi_constant(context.mu, state0);
        let mut max_displacement_km = 0.0_f64;
        let mut jacobi_drift = 0.0_f64;
        for sample in &propagation.states {
            let dx = sample[0] - modes.anchor[0];
            let dy = sample[1] - modes.anchor[1];
            let dz = sample[2] - modes.anchor[2];
            let displacement_km =
                (dx * dx + dy * dy + dz * dz).sqrt() * context.characteristic_length_km;
            max_displacement_km = max_displacement_km.max(displacement_km);
            let drift = (jacobi_constant(context.mu, *sample) - initial_jacobi).abs();
            jacobi_drift = jacobi_drift.max(drift);
        }
        let linear_envelope_km = member_in_km + amplitude_out_km;
        if !max_displacement_km.is_finite()
            || max_displacement_km > BOUNDEDNESS_FACTOR * linear_envelope_km
        {
            rejected += 1;
            continue;
        }
        members.push(Member {
            states: propagation.states,
            times: times.clone(),
            period: Some(nominal_period),
            closure_error: None,
            amplitude_km: None,
            perilune_height_km: None,
            sampling_fraction: Some(fraction),
            max_displacement_km: Some(max_displacement_km),
            jacobi_drift: Some(jacobi_drift),
            newton_iterations: None,
            tangent_system_rank: None,
            tangent_system_condition: None,
            augmented_system_rank: None,
            augmented_system_condition: None,
            step_size: None,
        });
    }
    if rejected == 0 {
        return Ok(
            Outcome::converged("lissajous", "quasi-periodic", member_limit, members)
                .with_mode_frequencies(modes.frequencies()),
        );
    }
    let message = format!(
        "L{point} 李萨如 {rejected} 个成员未通过有界性验证（最大偏离上限 {:.1} × 线性振幅和）",
        BOUNDEDNESS_FACTOR
    );
    Ok(Outcome::soft_failure(
        "lissajous",
        "quasi-periodic",
        member_limit,
        members,
        "infeasible",
        "constraint_violation",
        message,
    )
    .with_mode_frequencies(modes.frequencies()))
}
