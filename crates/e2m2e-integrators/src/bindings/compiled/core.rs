//! 6D、7D 与 64D 增广状态共用的 RK 主循环与 `t_eval` 校验。
//!
//! 主循环只处理状态向量、方向、间断点切分与步长控制，右端项由调用方以
//! 闭包注入。方向符号由 `t_eval` 末点与 `t0` 的关系决定，间断点由调用方
//! 提供的闭包给出，步数耗尽的语义只有一份（报错，不返回截断结果）。

use e2m2e_forces::forces::compiled::{
    next_force_discontinuity, prev_force_discontinuity, CompiledForce,
};
use e2m2e_propagation::butcher::{explicit_rk_step, suggest_next_step};
use e2m2e_propagation::rk_methods::RkMethod;

/// 主循环输出：逐 `t_eval` 点的完整增广状态与步数统计。
pub(crate) struct RkPropagation {
    pub times: Vec<f64>,
    pub states: Vec<Vec<f64>>,
    pub n_steps: usize,
    pub n_rejected: usize,
    pub n_steps_capped: usize,
}

/// 低推力入口拒绝反向或递减 `t_eval` 时的统一说明。
const BACKWARD_UNSUPPORTED: &str =
    "low-thrust propagation does not support backward or decreasing t_eval (t_eval must increase from t0)";

/// `t_eval` 的边界与单调容差。
///
/// `t_eval` 是 SPICE et（约 1e9 s），抖动来自 `ulp(t)` 而不是区间长度。
/// 取 64 个 ulp 覆盖累加与格式转换误差。下限 1e-6 是与分段入口的约定：
/// `design_orbit` 用 `et_grid >= seg_t0 - 1e-6` 取段首点。校验与首点判定
/// 共用同一值，否则首点落在两者之间时步长会被设成反号。
pub(crate) fn t_eval_tolerance(t0: f64, t_final: f64) -> f64 {
    (64.0 * f64::EPSILON * t0.abs().max(t_final.abs())).max(1e-6)
}

/// 校验 `t_eval`：非空、单调、落在 `t0` 的积分方向一侧。
///
/// `require_forward` 为真时拒绝反向输入，供低推力入口使用。
pub(crate) fn validate_t_eval(
    t_eval: &[f64],
    t0: f64,
    require_forward: bool,
) -> Result<(), String> {
    if t_eval.is_empty() {
        return Err("t_eval must not be empty".to_string());
    }
    let t_final = t_eval[t_eval.len() - 1];
    let backward = t_final < t0;
    if require_forward && backward {
        return Err(BACKWARD_UNSUPPORTED.to_string());
    }
    let eps = t_eval_tolerance(t0, t_final);
    for &t in t_eval {
        let outside = if backward {
            t > t0 + eps || t < t_final - eps
        } else {
            t < t0 - eps || t > t_final + eps
        };
        if outside {
            return Err(if require_forward {
                BACKWARD_UNSUPPORTED.to_string()
            } else if backward {
                "t_eval must lie within [t_final, t0] for backward propagation".to_string()
            } else {
                "t_eval must lie within [t0, t_final]".to_string()
            });
        }
    }
    let reversed = t_eval.windows(2).any(|w| {
        if backward {
            w[1] > w[0] + eps
        } else {
            w[0] > w[1] + eps
        }
    });
    if reversed {
        return Err(if require_forward {
            BACKWARD_UNSUPPORTED.to_string()
        } else if backward {
            "t_eval must be monotonically decreasing for backward propagation".to_string()
        } else {
            "t_eval must be monotonically increasing".to_string()
        });
    }
    Ok(())
}

/// 力模型间断点闭包：正向取下一边界，反向取上一边界。
///
/// 推力开关等编译型力模型自带的不连续面由此切分 RK 步，保证单步不跨越
/// 不连续点。调用方提供 `forces` 的生命周期覆盖整个积分过程。
pub(crate) fn force_boundary(
    forces: &[CompiledForce],
) -> impl Fn(f64, f64, f64) -> Option<f64> + '_ {
    move |t, t_final, dir| {
        if dir > 0.0 {
            next_force_discontinuity(forces, t, t_final)
        } else {
            prev_force_discontinuity(forces, t, t_final)
        }
    }
}

/// 共用 RK 主循环。
///
/// `rhs(t, y)` 返回状态导数，`boundary(t, t_final, dir)` 返回下一个力模型
/// 间断点。调用方须先用 [`validate_t_eval`] 校验输入。成功时时间序列覆盖
/// `t_eval` 末点，步数耗尽时报错而不是返回截断结果。
#[allow(clippy::too_many_arguments)]
pub(crate) fn propagate_rk<F, B>(
    method: RkMethod,
    t0: f64,
    y0: &[f64],
    h_init: f64,
    tol: f64,
    t_eval: &[f64],
    max_steps: usize,
    rhs: F,
    boundary: B,
) -> Result<RkPropagation, String>
where
    F: Fn(f64, &[f64]) -> Result<Vec<f64>, String>,
    B: Fn(f64, f64, f64) -> Option<f64>,
{
    let t_final = t_eval[t_eval.len() - 1];
    let dir = (t_final - t0).signum();
    let table = method.table();
    let mut y = y0.to_vec();
    let mut t = t0;
    let mut h = dir * h_init;
    // 输出起点跟随 t_eval：首点落在 t0 的容差内时记录初值、eval_idx 从 1
    // 起步。t_eval[0]>t0（逐段积分常态）时不预设 t0，由循环匹配首个评估点。
    // 容差与 validate_t_eval 共用，否则首点落在两者之间时步长会被设成反号。
    let mut times: Vec<f64> = Vec::with_capacity(t_eval.len());
    let mut states: Vec<Vec<f64>> = Vec::with_capacity(t_eval.len());
    let mut eval_idx = 0usize;
    if (t0 - t_eval[0]).abs() <= t_eval_tolerance(t0, t_final) {
        times.push(t0);
        states.push(y.clone());
        eval_idx = 1;
    }
    let mut n_steps = 0usize;
    let mut n_rejected = 0usize;
    let mut n_steps_capped = 0usize;

    while dir * (t_final - t) > 0.0 && n_steps < max_steps {
        n_steps += 1;
        // 步长终点取下一个评估点与下一个间断点中更早者
        let mut t_next = if eval_idx < t_eval.len() {
            t_eval[eval_idx]
        } else {
            t_final
        };
        if let Some(boundary_t) = boundary(t, t_final, dir) {
            t_next = if dir > 0.0 {
                t_next.min(boundary_t)
            } else {
                t_next.max(boundary_t)
            };
        }
        if dir * (t + h - t_next) > 0.0 {
            h = t_next - t;
        }
        // 稀疏 t_eval 下自适应步长失控：限制不超过 h_init
        if h.abs() > h_init {
            n_steps_capped += 1;
            h = dir * h_init;
        }

        let (y_new, error) = explicit_rk_step(table, t, &y, h, &rhs, None)
            .map_err(|f| format!("RK step force error: {}", f.cause))?;

        if error <= tol {
            t += h;
            y = y_new;
            while eval_idx < t_eval.len() && dir * (t - t_eval[eval_idx]) >= -1e-9 {
                times.push(t_eval[eval_idx]);
                states.push(y.clone());
                eval_idx += 1;
            }
            h = suggest_next_step(h, error, tol, method.embedded_order());
        } else {
            n_rejected += 1;
            h = suggest_next_step(h, error, tol, method.embedded_order());
            if h.abs() < 1e-12 * (t_final - t0).abs() {
                return Err("step size collapsed below minimum".to_string());
            }
        }
    }

    if n_steps >= max_steps && dir * (t_final - t) > 0.0 {
        return Err(format!(
            "propagation reached max_steps ({max_steps}) before t_final"
        ));
    }

    Ok(RkPropagation {
        times,
        states,
        n_steps,
        n_rejected,
        n_steps_capped,
    })
}
