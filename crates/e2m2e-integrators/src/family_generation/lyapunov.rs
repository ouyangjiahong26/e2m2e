//! Lyapunov 族：共线点邻域的平面周期轨道族（issue #860）。
//!
//! 振幅定义为一个周期内 ``max|y|``（km），与 Python 单轨入口一致。小振
//! 幅段固定 x0 修正。L1/L2 越过种子振幅后改用固定半周期修正，避免同一
//! x0 上的 Lyapunov/DRO 多解跳支。L3 的固定半周期修正会收敛到平动点
//! 平凡解，因此大振幅段继续用固定 x0 小步延拓。延拓按振幅间隔推进并在
//! 窗口内按成员预算采样，而不是把成员预算全部花在窗口一端。

use std::f64::consts::TAU;

use crate::family::collinear_center_modes;

use super::common::{
    check_lyapunov_jacobi_jump, continue_lyapunov_fixed_x0, correct_lyapunov_fixed_half_period,
    failure_outcome, lyapunov_amplitude_km, lyapunov_seed_orbit, member_with_amplitude, Failure,
};
use super::types::{Context, Member, Outcome, PeriodicOrbit};

/// 种子 x0 距平动点的偏移（DU），与 Python 单轨入口同源。
const SEED_DX: f64 = 0.01;
/// 小振幅段（固定 x0）的名义步长与下限。
const STEP_X0: f64 = 0.002;
const MIN_STEP_X0: f64 = 1e-4;
/// 大振幅段（固定半周期）的窗口内步长上限与下限。
const STEP_HALF_PERIOD: f64 = 0.01;
const MIN_STEP_HALF_PERIOD: f64 = 1e-4;
/// 窗口外行程允许的更大半周期步长：成员不进族，连续性由窗口内步长保证。
const MAX_TRAVEL_HALF_PERIOD: f64 = 0.05;
/// 单方向行走在成员预算之外的余量：窗口外的行程步用较粗的振幅间隔，
/// 进入窗口后按成员预算采样，余量覆盖两种步长的切换与失败减半。
const STEP_MARGIN: usize = 64;

/// 窗口外的行程振幅间隔（km）：从种子振幅走向远窗口时用粗步，避免窄
/// 窗口远置时按窗口宽度分摊步长导致步数爆炸。
const TRAVEL_AMPLITUDE_STEP_KM: f64 = 5000.0;

/// 行程步数预算的保守振幅间隔（km/步）。L3 的固定 x0 行程步被
/// STEP_X0 钳制在约 1500 km/步，这里按更小的 500 km/步估算上限。
const MIN_TRAVEL_AMPLITUDE_STEP_KM: f64 = 500.0;

/// 窗口内的采样振幅间隔（km）：由成员预算分摊窗口宽度，上限保证相邻
/// 成员 Jacobi 连续，下限避免极窄窗口把步长压到修正噪声量级。
const MAX_SAMPLING_AMPLITUDE_STEP_KM: f64 = 1000.0;
const MIN_SAMPLING_AMPLITUDE_STEP_KM: f64 = 200.0;

pub(crate) fn generate(
    context: Context,
    point: u8,
    min_amplitude_km: f64,
    max_amplitude_km: f64,
    member_limit: usize,
    direction: &str,
) -> Result<Outcome, String> {
    if point != 1 && point != 2 && point != 3 {
        return Err("Lyapunov 平动点必须为 L1、L2 或 L3".to_string());
    }
    if member_limit == 0 {
        return Err("n_orbits 必须大于 0".to_string());
    }
    if !(min_amplitude_km > 0.0 && min_amplitude_km < max_amplitude_km) {
        return Err("振幅范围必须满足 0 < min_amplitude_km < max_amplitude_km".to_string());
    }
    if direction != "increase-amplitude" && direction != "decrease-amplitude" {
        return Err(format!(
            "Lyapunov continuation_direction 必须为 increase-amplitude 或 decrease-amplitude，当前 {direction:?}"
        ));
    }

    let (x_l, omega_xy, _, y_ratio) = collinear_center_modes(context.mu, point)
        .map_err(|message| format!("Lyapunov 中心模态计算失败：{message}"))?;
    let t_lin = TAU / omega_xy;
    let vy_factor = -omega_xy * y_ratio;
    let vy_seed = -SEED_DX * vy_factor;
    let seed = match lyapunov_seed_orbit(context, x_l - SEED_DX, vy_seed, t_lin / 2.0) {
        Ok(orbit) => orbit,
        Err(failure) => {
            return Ok(failure_outcome(
                "lyapunov",
                member_limit,
                Vec::new(),
                failure,
            ))
        }
    };
    let seed_amplitude = match lyapunov_amplitude_km(context, &seed) {
        Ok(amplitude) => amplitude,
        Err(failure) => {
            return Ok(failure_outcome(
                "lyapunov",
                member_limit,
                Vec::new(),
                failure,
            ))
        }
    };

    // 窗口内采样间隔按成员预算摊到请求窗口，窗口很窄时成员自然少于预算。
    let sampling_step = ((max_amplitude_km - min_amplitude_km) / member_limit as f64).clamp(
        MIN_SAMPLING_AMPLITUDE_STEP_KM,
        MAX_SAMPLING_AMPLITUDE_STEP_KM,
    );
    // 步数预算同时覆盖窗口宽度（按最大采样间隔折算）与成员预算：宽窗口
    // 且成员少的请求也要能走到窗口上端。
    let window_steps =
        ((max_amplitude_km - min_amplitude_km) / MAX_SAMPLING_AMPLITUDE_STEP_KM).ceil() as usize;
    // L3 的固定 x0 行程步被 STEP_X0 钳制，远离种子的窗口需要更多步。
    // 按保守的 500 km/步估算种子到窗口两端的行程，只作步数上限。
    let travel_km = (max_amplitude_km - seed_amplitude)
        .abs()
        .max((seed_amplitude - min_amplitude_km).abs());
    let travel_steps = (travel_km / MIN_TRAVEL_AMPLITUDE_STEP_KM).ceil() as usize;
    let step_budget = member_limit
        .max(window_steps)
        .max(travel_steps)
        .saturating_add(STEP_MARGIN);

    let mut covered_lower = seed_amplitude <= min_amplitude_km;
    let mut covered_upper = seed_amplitude >= max_amplitude_km;
    let mut candidates: Vec<(PeriodicOrbit, f64)> = Vec::new();
    let mut failure: Option<Failure> = None;

    let low_first = direction == "decrease-amplitude";
    for low_candidate in [low_first, !low_first] {
        if low_candidate {
            if seed_amplitude <= min_amplitude_km {
                continue;
            }
            let (members, covered, branch_failure) = walk_low(
                context,
                seed,
                seed_amplitude,
                x_l,
                min_amplitude_km,
                max_amplitude_km,
                sampling_step,
                step_budget,
            );
            candidates.extend(members);
            covered_lower |= covered;
            if failure.is_none() {
                failure = branch_failure;
            }
        } else {
            if seed_amplitude >= max_amplitude_km {
                continue;
            }
            let (members, covered, branch_failure) = if point == 3 {
                walk_high_fixed_x0(
                    context,
                    seed,
                    seed_amplitude,
                    min_amplitude_km,
                    max_amplitude_km,
                    sampling_step,
                    step_budget,
                )
            } else {
                walk_high(
                    context,
                    seed,
                    seed_amplitude,
                    min_amplitude_km,
                    max_amplitude_km,
                    sampling_step,
                    step_budget,
                )
            };
            candidates.extend(members);
            covered_upper |= covered;
            if failure.is_none() {
                failure = branch_failure;
            }
        }
    }

    if (min_amplitude_km..=max_amplitude_km).contains(&seed_amplitude) {
        candidates.push((seed, seed_amplitude));
    }
    candidates.sort_by(|left, right| left.1.total_cmp(&right.1));

    let mut members: Vec<Member> = candidates
        .into_iter()
        .map(|(orbit, amplitude)| member_with_amplitude(&orbit, amplitude))
        .collect();
    if members.len() > member_limit {
        members = subsample(members, member_limit);
    }

    if !members.is_empty() && covered_lower && covered_upper {
        return Ok(Outcome::converged(
            "lyapunov",
            "periodic",
            member_limit,
            members,
        ));
    }
    if let Some(failure) = failure {
        return Ok(failure_outcome("lyapunov", member_limit, members, failure));
    }
    if members.is_empty() {
        return Ok(Outcome::soft_failure(
            "lyapunov",
            "periodic",
            member_limit,
            members,
            "infeasible",
            "constraint_violation",
            format!(
                "Lyapunov 族延拓未覆盖振幅窗口 [{min_amplitude_km:.0}, {max_amplitude_km:.0}] km 的成员"
            ),
        ));
    }
    Ok(Outcome::soft_failure(
        "lyapunov",
        "periodic",
        member_limit,
        members,
        "stagnated",
        "stagnation_detected",
        "Lyapunov 族延拓在步数预算内未覆盖完整请求范围",
    ))
}

/// 小振幅段：固定 x0，向平动点方向行走，振幅递减。
#[allow(clippy::too_many_arguments)]
fn walk_low(
    context: Context,
    seed: PeriodicOrbit,
    seed_amplitude: f64,
    x_l: f64,
    min_amplitude_km: f64,
    max_amplitude_km: f64,
    sampling_step: f64,
    step_budget: usize,
) -> (Vec<(PeriodicOrbit, f64)>, bool, Option<Failure>) {
    let mut members = Vec::new();
    let mut covered = false;
    let mut current = seed;
    let mut current_x0 = seed.state[0];
    let mut current_amplitude = seed_amplitude;
    // 首步取最小步长探测局部斜率，随后按振幅间隔调整：窄窗口下名义步长
    // 会一步跨过整个窗口，成员全被筛掉。
    let mut step = MIN_STEP_X0;
    let mut failure = None;

    for _ in 0..step_budget {
        let x_try = current_x0 + step;
        if x_try >= x_l - 1e-6 {
            failure = Some(stagnated_failure(
                "Lyapunov 小振幅段已到达平动点，振幅不能再减小",
            ));
            break;
        }
        let orbit = match continue_lyapunov_fixed_x0(context, x_try, &current) {
            Ok(orbit) => orbit,
            Err(step_failure) => {
                step *= 0.5;
                if step < MIN_STEP_X0 {
                    failure = Some(step_failure);
                    break;
                }
                continue;
            }
        };
        let amplitude = match lyapunov_amplitude_km(context, &orbit) {
            Ok(amplitude) => amplitude,
            Err(measure_failure) => {
                failure = Some(measure_failure);
                break;
            }
        };
        // 振幅用 1000 点采样取 max|y|，相邻步的采样噪声在亚 km 量级。
        // 1 km 容差只挡真实折返，不把采样抖动当跳支。
        if amplitude > current_amplitude + 1.0 {
            failure = Some(stagnated_failure("Lyapunov 小振幅段振幅不再随 x0 单调递减"));
            break;
        }
        covered |= amplitude <= min_amplitude_km;
        if (min_amplitude_km..=max_amplitude_km).contains(&amplitude) {
            members.push((orbit, amplitude));
        }
        if amplitude < min_amplitude_km {
            break;
        }
        let slope = (amplitude - current_amplitude) / (x_try - current_x0);
        if slope.abs() < 1e-12 {
            failure = Some(stagnated_failure("Lyapunov 小振幅段振幅对 x0 的变化率归零"));
            break;
        }
        let target = if (min_amplitude_km..=max_amplitude_km).contains(&amplitude) {
            sampling_step
        } else {
            TRAVEL_AMPLITUDE_STEP_KM
        };
        step = (target / slope.abs()).clamp(MIN_STEP_X0, STEP_X0);
        current = orbit;
        current_x0 = x_try;
        current_amplitude = amplitude;
    }
    (members, covered, failure)
}

/// 大振幅段：固定半周期，向长周期方向行走，振幅递增。
fn walk_high(
    context: Context,
    seed: PeriodicOrbit,
    seed_amplitude: f64,
    min_amplitude_km: f64,
    max_amplitude_km: f64,
    sampling_step: f64,
    step_budget: usize,
) -> (Vec<(PeriodicOrbit, f64)>, bool, Option<Failure>) {
    let mut members = Vec::new();
    let mut covered = false;
    let mut current = seed;
    let mut current_t = seed.period / 2.0;
    let mut current_amplitude = seed_amplitude;
    let mut step = MIN_STEP_HALF_PERIOD;
    let mut failure = None;

    for _ in 0..step_budget {
        let t_try = current_t + step;
        let orbit = match correct_lyapunov_fixed_half_period(context, t_try, &current) {
            Ok(orbit) => orbit,
            Err(step_failure) => {
                step *= 0.5;
                if step < MIN_STEP_HALF_PERIOD {
                    failure = Some(step_failure);
                    break;
                }
                continue;
            }
        };
        let amplitude = match lyapunov_amplitude_km(context, &orbit) {
            Ok(amplitude) => amplitude,
            Err(measure_failure) => {
                failure = Some(measure_failure);
                break;
            }
        };
        if amplitude < current_amplitude - 1.0 {
            failure = Some(stagnated_failure(
                "Lyapunov 大振幅段振幅不再随半周期单调递增",
            ));
            break;
        }
        covered |= amplitude >= max_amplitude_km;
        if (min_amplitude_km..=max_amplitude_km).contains(&amplitude) {
            members.push((orbit, amplitude));
        }
        if amplitude > max_amplitude_km {
            break;
        }
        let slope = (amplitude - current_amplitude) / (t_try - current_t);
        if slope <= 1e-12 {
            failure = Some(stagnated_failure(
                "Lyapunov 大振幅段振幅对半周期的变化率归零",
            ));
            break;
        }
        let in_window = (min_amplitude_km..=max_amplitude_km).contains(&amplitude);
        let (target, max_step) = if in_window {
            (sampling_step, STEP_HALF_PERIOD)
        } else {
            (TRAVEL_AMPLITUDE_STEP_KM, MAX_TRAVEL_HALF_PERIOD)
        };
        step = (target / slope).clamp(MIN_STEP_HALF_PERIOD, max_step);
        current = orbit;
        current_t = t_try;
        current_amplitude = amplitude;
    }
    (members, covered, failure)
}

/// 大振幅段（L3）：固定 x0，向远离平动点方向行走，振幅递增。
///
/// L3 的固定半周期修正会收敛到平动点平凡解，因此大振幅段继续用固定
/// x0 小步延拓。步长按振幅间隔与局部斜率换算，修正失败时减半重试。
fn walk_high_fixed_x0(
    context: Context,
    seed: PeriodicOrbit,
    seed_amplitude: f64,
    min_amplitude_km: f64,
    max_amplitude_km: f64,
    sampling_step: f64,
    step_budget: usize,
) -> (Vec<(PeriodicOrbit, f64)>, bool, Option<Failure>) {
    let mut members = Vec::new();
    let mut covered = false;
    let mut current = seed;
    let mut current_x0 = seed.state[0];
    let mut current_amplitude = seed_amplitude;
    let mut step = MIN_STEP_X0;
    let mut failure = None;

    for _ in 0..step_budget {
        let x_try = current_x0 - step;
        let orbit = match continue_lyapunov_fixed_x0(context, x_try, &current) {
            Ok(orbit) => orbit,
            Err(step_failure) => {
                step *= 0.5;
                if step < MIN_STEP_X0 {
                    failure = Some(step_failure);
                    break;
                }
                continue;
            }
        };
        if let Err(jump_failure) = check_lyapunov_jacobi_jump(context, &orbit, &current) {
            step *= 0.5;
            if step < MIN_STEP_X0 {
                failure = Some(jump_failure);
                break;
            }
            continue;
        }
        let amplitude = match lyapunov_amplitude_km(context, &orbit) {
            Ok(amplitude) => amplitude,
            Err(measure_failure) => {
                failure = Some(measure_failure);
                break;
            }
        };
        if amplitude < current_amplitude - 1.0 {
            failure = Some(stagnated_failure(
                "Lyapunov L3 大振幅段振幅不再随 x0 单调递增",
            ));
            break;
        }
        covered |= amplitude >= max_amplitude_km;
        if (min_amplitude_km..=max_amplitude_km).contains(&amplitude) {
            members.push((orbit, amplitude));
        }
        if amplitude > max_amplitude_km {
            break;
        }
        let slope = (amplitude - current_amplitude) / (x_try - current_x0);
        if slope >= -1e-12 {
            failure = Some(stagnated_failure(
                "Lyapunov L3 大振幅段振幅对 x0 的变化率归零",
            ));
            break;
        }
        let target = if (min_amplitude_km..=max_amplitude_km).contains(&amplitude) {
            sampling_step
        } else {
            TRAVEL_AMPLITUDE_STEP_KM
        };
        step = (target / slope.abs()).clamp(MIN_STEP_X0, STEP_X0);
        current = orbit;
        current_x0 = x_try;
        current_amplitude = amplitude;
    }
    (members, covered, failure)
}

/// 按成员预算均匀抽取，保留窗口两端，避免预算全部落在窗口一端。
fn subsample(members: Vec<Member>, limit: usize) -> Vec<Member> {
    if limit == 0 || members.len() <= limit {
        return members;
    }
    let last = members.len() - 1;
    let mut picked = Vec::with_capacity(limit);
    let mut previous = usize::MAX;
    for index in 0..limit {
        let position = if limit == 1 {
            0
        } else {
            index * last / (limit - 1)
        };
        if position != previous {
            picked.push(members[position].clone());
            previous = position;
        }
    }
    picked
}

fn stagnated_failure(message: impl Into<String>) -> Failure {
    Failure {
        status: "stagnated",
        cause: "stagnation_detected",
        message: message.into(),
    }
}
