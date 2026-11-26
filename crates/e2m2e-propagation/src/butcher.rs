//! 显式 Runge-Kutta 通用驱动器，由 Butcher 表参数化。
//!
//! 所有显式嵌入 RK 方法（PD45、PD78、RK89 等）共享同样的单步结构；
//! 仅 Butcher 系数不同。本模块存放共享的 [`explicit_rk_step`] 驱动器、
//! 按容差归一化的 [`explicit_rk_step_scaled`] 与阶数感知的
//! [`suggest_next_step`] 启发式，各具体方法只需贡献一个
//! [`ButcherTable`] 常量。

use std::fmt;

/// 显式嵌入 Runge-Kutta 方法的 Butcher 表。
///
/// 所有系数切片均为 `&'static` —— 表为编译期常量，来源为 GMAT / 文献。
/// 整体维度由 [`ButcherTable::new`] 在构造时校验（`const` 情形下在编译期校验）；
/// 每行下三角形状由各方法自身的单元测试覆盖。
pub struct ButcherTable {
    /// 级数 `s`。
    pub stages: usize,
    /// 主解（高阶解）的阶数 `p`。
    pub order: usize,
    /// 用于误差估计的嵌入（低阶）解的阶数。
    pub embedded_order: usize,
    /// 时间节点 `c[i]`（长度 `stages`）；`c[0]` 惯例为 0。
    pub c: &'static [f64],
    /// Runge-Kutta 矩阵行 `a[i]`；第 `i` 行长度为 `i`（严格下三角）。
    pub a: &'static [&'static [f64]],
    /// 主解（高阶）权重 `b`（长度 `stages`）。
    pub b: &'static [f64],
    /// 嵌入（低阶）解的权重 `b_star`（长度 `stages`）。
    pub b_star: &'static [f64],
}

impl ButcherTable {
    /// 构造一张表，校验整体维度一致性。
    ///
    /// 供 `const` 初始化器使用，使格式错误的表在编译期失败。
    /// 断言 `c`、`b`、`b_star`、`a` 各有 `stages` 个元素。
    /// 逐行长度（`a[i].len() == i`）因 `const fn` 中尚不允许逐元素切片索引，
    /// 由各方法的测试强制执行。
    pub const fn new(
        stages: usize,
        order: usize,
        embedded_order: usize,
        c: &'static [f64],
        a: &'static [&'static [f64]],
        b: &'static [f64],
        b_star: &'static [f64],
    ) -> Self {
        assert!(c.len() == stages);
        assert!(b.len() == stages);
        assert!(b_star.len() == stages);
        assert!(a.len() == stages);
        Self {
            stages,
            order,
            embedded_order,
            c,
            a,
            b,
            b_star,
        }
    }
}

/// 一次级回调失败：回调被调用的时刻与回调返回的原始错误。
///
/// 级时间按 `t + c[i]·h` 计算。节点超过 1 的表（如 RK89 的 4/3）会在步区间
/// 终点之外求值（`h > 0` 时高于 `t + h`，`h < 0` 时低于 `t + h`），失败时刻
/// 因此可能落在步区间之外。
#[derive(Debug)]
pub struct CallbackFailure<E> {
    /// 回调被调用的时刻。
    pub at: f64,
    /// 回调返回的原始错误。
    pub cause: E,
}

impl<E: fmt::Display> fmt::Display for CallbackFailure<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "callback failed at t={}: {}", self.at, self.cause)
    }
}

/// 使用 `table` 执行一次显式 Runge-Kutta 单步。
///
/// 返回主解（高阶解）与局部误差估计。误差为主解与嵌入解之差的 L2 范数，
/// 仅统计前 ``error_dim`` 个分量（``error_dim`` 为 ``None`` 时统计全部）。
/// 这个范数没有按容差归一化，调用方拿它与自己的绝对阈值比较。按 ``rtol``
/// 与 ``atol`` 归一化的步长控制用 [`explicit_rk_step_scaled`]。
///
/// 级时间按 `t + c[i]·h` 计算，回调失败时返回 [`CallbackFailure`]，带失败
/// 时刻。表的节点可以超过 1（RK89 的 4/3），此时级时间越过步终点（`h > 0`
/// 时高于 `t + h`，`h < 0` 时低于 `t + h`），右端只在步区间内有效时不能使用
/// 这样的表。
///
/// STM 增广传播时，物理状态占前 6 维、状态转移矩阵展平占后 36 维。后者不
/// 参与步长误差控制（与 GMAT 一致：STM 元素禁用误差控制），否则 STM 分量
/// 会主导 L2 范数、导致步长过小。
pub fn explicit_rk_step<F, E>(
    table: &ButcherTable,
    t: f64,
    y: &[f64],
    h: f64,
    f: F,
    error_dim: Option<usize>,
) -> Result<(Vec<f64>, f64), CallbackFailure<E>>
where
    F: Fn(f64, &[f64]) -> Result<Vec<f64>, E>,
{
    rk_step_reduced(table, t, y, h, f, error_dim, |err, _| {
        err.iter().map(|e| e * e).sum::<f64>().sqrt()
    })
}

/// 使用 `table` 执行一次显式 Runge-Kutta 单步，误差估计按容差归一化。
///
/// 返回主解（高阶解）与 SciPy `solve_ivp` 默认口径的误差范数。对参与步长
/// 控制的前 ``error_dim`` 个分量，逐分量取
/// ``scale = atol + rtol * max(|y_i|, |y_new_i|)``，误差范数是
/// ``(y_high_i - y_low_i) / scale`` 的均方根，不超过 1 表示该步满足容差。
/// 分量的统计范围与 STM 的处理同 [`explicit_rk_step`]。
#[allow(clippy::too_many_arguments)]
pub fn explicit_rk_step_scaled<F, E>(
    table: &ButcherTable,
    t: f64,
    y: &[f64],
    h: f64,
    f: F,
    error_dim: Option<usize>,
    rtol: f64,
    atol: f64,
) -> Result<(Vec<f64>, f64), CallbackFailure<E>>
where
    F: Fn(f64, &[f64]) -> Result<Vec<f64>, E>,
{
    rk_step_reduced(table, t, y, h, f, error_dim, |err, y_new| {
        scaled_error_norm(err, y, y_new, rtol, atol)
    })
}

/// 单步的共享实现：级求值与主解组合只写一份，误差估计由 `reduce` 给出。
///
/// `reduce` 收到两个切片，都只含参与步长控制的前 ``error_dim`` 个分量：
/// 主解与嵌入解之差，以及主解。
fn rk_step_reduced<F, E, R>(
    table: &ButcherTable,
    t: f64,
    y: &[f64],
    h: f64,
    f: F,
    error_dim: Option<usize>,
    reduce: impl FnOnce(&[f64], &[f64]) -> R,
) -> Result<(Vec<f64>, R), CallbackFailure<E>>
where
    F: Fn(f64, &[f64]) -> Result<Vec<f64>, E>,
{
    let n = y.len();
    let s = table.stages;

    debug_assert_eq!(table.c.len(), s);
    debug_assert_eq!(table.b.len(), s);
    debug_assert_eq!(table.b_star.len(), s);
    debug_assert_eq!(table.a.len(), s);

    let mut k = vec![vec![0.0; n]; s];
    k[0] = f(t, y).map_err(|cause| CallbackFailure { at: t, cause })?;

    for i in 1..s {
        let ti = t + h * table.c[i];
        let mut yi = y.to_vec();
        let ai = table.a[i];
        for (j, &aij) in ai.iter().enumerate() {
            for l in 0..n {
                yi[l] += h * aij * k[j][l];
            }
        }
        k[i] = f(ti, &yi).map_err(|cause| CallbackFailure { at: ti, cause })?;
    }

    let mut y_high = vec![0.0; n];
    let mut y_low = vec![0.0; n];
    for l in 0..n {
        for ((bi, bstar_i), ki) in table.b.iter().zip(table.b_star.iter()).zip(k.iter()) {
            y_high[l] += bi * ki[l];
            y_low[l] += bstar_i * ki[l];
        }
        y_high[l] = y[l] + h * y_high[l];
        y_low[l] = y[l] + h * y_low[l];
    }

    // 误差只统计前 error_dim 维（默认全部），让 STM 分量不主导步长控制。
    // 嵌入解缓冲区的前 dim 个分量就地改存逐分量误差，不另分配。
    let dim = error_dim.unwrap_or(n).min(n);
    for (err, hi) in y_low[..dim].iter_mut().zip(&y_high[..dim]) {
        *err = hi - *err;
    }
    let error = reduce(&y_low[..dim], &y_high[..dim]);

    Ok((y_high, error))
}

/// SciPy `solve_ivp` 默认口径的归一化误差范数。
///
/// `err`、`y`、`y_new` 是同一步的嵌入误差、步初态与主解，按分量一一对应。
/// `y` 可以比 `err` 长，STM 增广传播时后 36 维不参与。
fn scaled_error_norm(err: &[f64], y: &[f64], y_new: &[f64], rtol: f64, atol: f64) -> f64 {
    if err.is_empty() {
        return 0.0;
    }
    let sum = err
        .iter()
        .zip(y.iter())
        .zip(y_new.iter())
        .map(|((e, yi), yni)| {
            let scale = atol + rtol * yi.abs().max(yni.abs());
            // atol 为零且该分量在步首与步末都为零时 scale 为零。这样的分量
            // 按误差为零计入误差统计，避免 0 除 0 得到 NaN。
            let scaled = if scale == 0.0 { 0.0 } else { e / scale };
            scaled * scaled
        })
        .sum::<f64>();
    (sum / err.len() as f64).sqrt()
}

/// 由局部误差估计建议下一步步长。
///
/// 标准控制器：`h_next = h · clamp(0.9 · (tol/error)^(1/(p+1)), 0.1, 5)`，
/// 其中 `p = embedded_order`。指数与嵌入误差估计的阶数一致。
pub fn suggest_next_step(h: f64, error: f64, tol: f64, embedded_order: usize) -> f64 {
    if error == 0.0 {
        return h * 5.0;
    }
    let ratio = tol / error;
    let p = embedded_order as f64;
    let factor = 0.9 * ratio.powf(1.0 / (p + 1.0));
    h * factor.clamp(0.1, 5.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 平面谐振子外加一个恒为零的分量：y'' = -y，z' = 0。
    fn planar_oscillator(_t: f64, y: &[f64]) -> Result<Vec<f64>, String> {
        Ok(vec![y[1], -y[0], 0.0])
    }

    #[test]
    fn scaled_error_stays_finite_with_zero_atol_and_zero_component() {
        // atol 为零而某分量恒为零时，该分量的 scale 为零，误差范数不能变成 NaN。
        let y0 = [1.0, 0.0, 0.0];
        let (_, error) = explicit_rk_step_scaled(
            &crate::rk89::RK89_TABLE,
            0.0,
            &y0,
            0.1,
            planar_oscillator,
            None,
            1e-10,
            0.0,
        )
        .unwrap();

        assert!(error.is_finite(), "error={error}");
    }
}
