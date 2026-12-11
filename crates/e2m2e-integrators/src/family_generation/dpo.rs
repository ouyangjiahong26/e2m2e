//! DPO（远距顺行轨道族）的单次 Rust 生成。
//!
//! DPO 与 DRO 共用固定 x0 的对称修正与月心振幅定义，差别在顺行分支、
//! 整周期绕月圈数校验与主族参数方向：振幅随 x0 减小而增大。

use super::common::{correct_dpo_fixed_x, jacobi_constant, Failure, SEED_DPO_X0};
use super::types::{Context, Member, Outcome, PeriodicOrbit};

/// 名义延拓步长（x0 方向）。DPO 主族在种子附近对步长更敏感，0.002 会在
/// 数步内跳到多圈或另一条单圈分支，0.001 稳定。失败时仍减半重试。
const STEP_X0: f64 = 0.001;
const MIN_STEP_X0: f64 = 1e-4;
/// 单方向行走的步数预算（备用限制，正常在成员满额或越过窗口边界处停止）。
const STEP_BUDGET: usize = 800;
/// 相邻链点 Jacobi 常数差上限（无量纲）。DPO 主族在 x0 步长 0.001 下
/// 实测最大差约 3.5e-2。超过 0.1 视为跳支，减半步长重试。
const MAX_JACOBI_GAP: f64 = 0.1;

pub(crate) fn generate(
    context: Context,
    min_amplitude_km: f64,
    max_amplitude_km: f64,
    member_limit: usize,
    direction: &str,
) -> Result<Outcome, String> {
    if member_limit == 0 {
        return Err("n_orbits 必须大于 0".to_string());
    }
    if min_amplitude_km <= 0.0 || min_amplitude_km >= max_amplitude_km {
        return Err("振幅范围必须满足 0 < min_amplitude_km < max_amplitude_km".to_string());
    }
    let primary = match direction {
        "decrease-x0" => -1.0,
        "increase-x0" => 1.0,
        other => return Err(format!("未知 continuation_direction {other}")),
    };

    let (seed, seed_amplitude) = match correct_dpo_fixed_x(context, SEED_DPO_X0, None) {
        Ok(seed) => seed,
        Err(failure) => return Ok(failure_outcome(member_limit, Vec::new(), failure)),
    };

    // 先按请求方向行走，再走反方向补齐窗口另一侧。单侧窗口可能先走
    // 背离方向一步即越过边界，反向行走仍覆盖请求窗口。
    let directions = [primary, -primary];
    let mut members: Vec<Member> = Vec::new();
    let mut covered_lower = seed_amplitude <= min_amplitude_km;
    let mut covered_upper = seed_amplitude >= max_amplitude_km;
    if (min_amplitude_km..=max_amplitude_km).contains(&seed_amplitude) {
        members.push(member(&seed, seed_amplitude));
    }
    let mut failure: Option<Failure> = None;
    'walk: for &walk_direction in &directions {
        let mut current = seed;
        let mut previous_jacobi = jacobi_constant(context.mu, seed.state);
        for _ in 0..STEP_BUDGET {
            if members.len() >= member_limit {
                break 'walk;
            }
            match step_once(context, walk_direction, current, previous_jacobi) {
                Step::Orbit(orbit, amplitude, jacobi) => {
                    covered_lower |= amplitude <= min_amplitude_km;
                    covered_upper |= amplitude >= max_amplitude_km;
                    if (min_amplitude_km..=max_amplitude_km).contains(&amplitude) {
                        members.push(member(&orbit, amplitude));
                    }
                    // 越过该方向上的窗口边界后不再有命中成员
                    if walk_direction > 0.0 && amplitude < min_amplitude_km {
                        break;
                    }
                    if walk_direction < 0.0 && amplitude > max_amplitude_km {
                        break;
                    }
                    current = orbit;
                    previous_jacobi = jacobi;
                }
                Step::Failed(walk_failure) => {
                    failure = Some(walk_failure);
                    break;
                }
            }
        }
    }
    members.sort_by(|left, right| {
        left.amplitude_km
            .expect("DPO 成员振幅已测量")
            .total_cmp(&right.amplitude_km.expect("DPO 成员振幅已测量"))
    });

    if !members.is_empty() && (members.len() >= member_limit || (covered_lower && covered_upper)) {
        return Ok(Outcome::converged("dpo", "periodic", member_limit, members));
    }
    if let Some(failure) = failure {
        return Ok(failure_outcome(member_limit, members, failure));
    }
    if members.is_empty() {
        return Ok(Outcome::soft_failure(
            "dpo",
            "periodic",
            member_limit,
            members,
            "infeasible",
            "constraint_violation",
            format!(
                "DPO 族延拓未覆盖振幅窗口 [{min_amplitude_km:.0}, {max_amplitude_km:.0}] km 的成员"
            ),
        ));
    }
    Ok(Outcome::soft_failure(
        "dpo",
        "periodic",
        member_limit,
        members,
        "stagnated",
        "stagnation_detected",
        format!("DPO 族延拓在 {STEP_BUDGET} 步预算内未覆盖完整请求范围"),
    ))
}

enum Step {
    /// 修正成功：周期轨道、振幅（km）与初始状态 Jacobi 常数。
    Orbit(PeriodicOrbit, f64, f64),
    /// 修正、测量或 Jacobi 连续性校验失败（步长耗尽时已合成停滞失败）。
    Failed(Failure),
}

fn step_once(
    context: Context,
    direction: f64,
    current: PeriodicOrbit,
    previous_jacobi: f64,
) -> Step {
    let mut step = STEP_X0;
    loop {
        let x_try = current.state[0] + direction * step;
        match correct_dpo_fixed_x(context, x_try, Some(&current)) {
            Ok((orbit, amplitude)) => {
                let jacobi = jacobi_constant(context.mu, orbit.state);
                if (jacobi - previous_jacobi).abs() > MAX_JACOBI_GAP {
                    step *= 0.5;
                    if step < MIN_STEP_X0 {
                        return Step::Failed(Failure {
                            status: "stagnated",
                            cause: "stagnation_detected",
                            message: format!(
                                "DPO 族行走 Jacobi 常数跳变超过 {MAX_JACOBI_GAP}，步长已减至 {MIN_STEP_X0}"
                            ),
                        });
                    }
                    continue;
                }
                return Step::Orbit(orbit, amplitude, jacobi);
            }
            Err(failure) => {
                step *= 0.5;
                if step < MIN_STEP_X0 {
                    return Step::Failed(Failure {
                        status: "stagnated",
                        cause: "stagnation_detected",
                        message: format!(
                            "DPO 族行走步长已减至 {MIN_STEP_X0} 仍未跨过振幅窗口（最后原因：{}）",
                            failure.message
                        ),
                    });
                }
            }
        }
    }
}

fn member(orbit: &PeriodicOrbit, amplitude: f64) -> Member {
    let mut result = Member::periodic(orbit.state, orbit.period, orbit.closure_error, None);
    result.amplitude_km = Some(amplitude);
    result
}

fn failure_outcome(member_limit: usize, members: Vec<Member>, failure: Failure) -> Outcome {
    Outcome::soft_failure(
        "dpo",
        "periodic",
        member_limit,
        members,
        failure.status,
        failure.cause,
        failure.message,
    )
}
