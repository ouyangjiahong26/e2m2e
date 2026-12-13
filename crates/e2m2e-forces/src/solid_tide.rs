//! 固体潮修正（1:1 移植自 Python ``earth_tide.py``）。
//!
//! 球谐核由 Rust 实现后（commit 533095e），潮汐路径的 Python 三角函数循环是
//! 下一个显著热点，每步 ~200 个三角函数（step1 ~50 + step2 ~142），全程 Python
//! 解释执行。本模块把 step1/step2 + pole/permanent 全部用纯 Rust 标量循环重写，
//! 由 Python 侧经 PyO3 单次调用。
//!
//! 公式与系数取自 IERS Technical Note 32 (Conventions 2003)，与 GMAT R2026a
//! ``HarmonicGravity`` 一致。单位一致：位置 km、GM km^3/s^2、参考半径 km。
//! 数值与 Python 版逐项一致，精度回归 < 1e-15（机器精度）。
//!
//! 输出布局：返回长度 50 的 Vec<f64> = C(25) ++ S(25)，对应两个 5×5 矩阵的
//! 行优先扁平化。Python 侧 reshape 成 (5,5) 即可。

// ----------------------------------------------------------------------------
// 时间与角度常量
// ----------------------------------------------------------------------------

use e2m2e_propagation::constants::{
    DAYS_PER_JULIAN_CENTURY as DAYS_PER_JULIAN_CENTURY_CONST,
    DAYS_PER_JULIAN_YEAR as DAYS_PER_YEAR_CONST, RAD_PER_DEG,
};

const JD_J2000: f64 = 2451545.0;
const DAYS_PER_JULIAN_CENTURY: f64 = DAYS_PER_JULIAN_CENTURY_CONST;
const DAYS_PER_YEAR: f64 = DAYS_PER_YEAR_CONST;

// ----------------------------------------------------------------------------
// Table 6.3（IERS TN32 p.64/66，迁移 GMAT HarmonicGravity.cpp 静态数组；IERS Conventions
// 2010 的同一组表编为表 6.5a/b/c）
// 每行：[N1, N2, N3, N4, N5, ip, op]
//   前 5 列是 5 个 Delaunay 幅角的整数乘子
//   ip, op: 频率相关改正量 delta k 的同相振幅 A delta kR 与异相位振幅 A delta kI（单位 1e-12）。
//   op 列是滞弹性引起的 Love 数虚部在共振分潮上的改正，属于耗散项，不是实部的正交分量，
//   已在 Step 2 中计入，TideDissipation 的开关不再叠加它。
// Table63c 只有 amp（1 列），2010 版表 6.5c 写明该表只改正实部
// ----------------------------------------------------------------------------

/// Table63a：48 行，C21/S21。列 [N1..N5, ip, op]，op 为 delta k 虚部的异相位振幅
const TABLE_63A: [[f64; 7]; 48] = [
    [2.0, 0.0, 2.0, 0.0, 2.0, -0.1, 0.0],
    [0.0, 0.0, 2.0, 2.0, 2.0, -0.1, 0.0],
    [1.0, 0.0, 2.0, 0.0, 1.0, -0.1, 0.0],
    [1.0, 0.0, 2.0, 0.0, 2.0, -0.7, 0.1],
    [-1.0, 0.0, 2.0, 2.0, 2.0, -0.1, 0.0],
    [0.0, 0.0, 2.0, 0.0, 1.0, -1.3, 0.1],
    [0.0, 0.0, 2.0, 0.0, 2.0, -6.8, 0.6],
    [0.0, 0.0, 0.0, 2.0, 0.0, 0.1, 0.0],
    [1.0, 0.0, 2.0, -2.0, 2.0, 0.1, 0.0],
    [-1.0, 0.0, 2.0, 0.0, 1.0, 0.1, 0.0],
    [-1.0, 0.0, 2.0, 0.0, 2.0, 0.4, 0.0],
    [1.0, 0.0, 0.0, 0.0, 0.0, 1.3, -0.1],
    [1.0, 0.0, 0.0, 0.0, 1.0, 0.3, 0.0],
    [-1.0, 0.0, 0.0, 2.0, 0.0, 0.3, 0.0],
    [-1.0, 0.0, 0.0, 2.0, 1.0, 0.1, 0.0],
    [0.0, 1.0, 2.0, -2.0, 2.0, -1.9, 0.1],
    [0.0, 0.0, 2.0, -2.0, 1.0, 0.5, 0.0],
    [0.0, 0.0, 2.0, -2.0, 2.0, -43.4, 2.9],
    [0.0, -1.0, 2.0, -2.0, 2.0, 0.6, 0.0],
    [0.0, 1.0, 0.0, 0.0, 0.0, 1.6, -0.1],
    [-2.0, 0.0, 2.0, 0.0, 1.0, 0.1, 0.0],
    [0.0, 0.0, 0.0, 0.0, -2.0, 0.1, 0.0],
    [0.0, 0.0, 0.0, 0.0, -1.0, -8.8, 0.5],
    [0.0, 0.0, 0.0, 0.0, 0.0, 470.9, -30.2],
    [0.0, 0.0, 0.0, 0.0, 1.0, 68.1, -4.6],
    [0.0, 0.0, 0.0, 0.0, 2.0, -1.6, 0.1],
    [-1.0, 0.0, 0.0, 1.0, 0.0, 0.1, 0.0],
    [0.0, -1.0, 0.0, 0.0, -1.0, -0.1, 0.0],
    [0.0, -1.0, 0.0, 0.0, 0.0, -20.6, -0.3],
    [0.0, 1.0, -2.0, 2.0, -2.0, 0.3, 0.0],
    [0.0, -1.0, 0.0, 0.0, 1.0, -0.3, 0.0],
    [-2.0, 0.0, 0.0, 2.0, 0.0, -0.2, 0.0],
    [-2.0, 0.0, 0.0, 2.0, 1.0, -0.1, 0.0],
    [0.0, 0.0, -2.0, 2.0, -2.0, -5.0, 0.3],
    [0.0, 0.0, -2.0, 2.0, -1.0, 0.2, 0.0],
    [0.0, -1.0, -2.0, 2.0, -2.0, -0.2, 0.0],
    [1.0, 0.0, 0.0, -2.0, 0.0, -0.5, 0.0],
    [1.0, 0.0, 0.0, -2.0, 1.0, -0.1, 0.0],
    [-1.0, 0.0, 0.0, 0.0, -1.0, 0.1, 0.0],
    [-1.0, 0.0, 0.0, 0.0, 0.0, -2.1, 0.1],
    [-1.0, 0.0, 0.0, 0.0, 1.0, -0.4, 0.0],
    [0.0, 0.0, 0.0, -2.0, 0.0, -0.2, 0.0],
    [-2.0, 0.0, 0.0, 0.0, 0.0, -0.1, 0.0],
    [0.0, 0.0, -2.0, 0.0, -2.0, -0.6, 0.0],
    [0.0, 0.0, -2.0, 0.0, -1.0, -0.4, 0.0],
    [0.0, 0.0, -2.0, 0.0, 0.0, -0.1, 0.0],
    [-1.0, 0.0, -2.0, 0.0, -2.0, -0.1, 0.0],
    [-1.0, 0.0, -2.0, 0.0, -1.0, -0.1, 0.0],
];

/// Table63b：21 行，C20。列 [N1..N5, ip, op]，op 为 delta k 虚部的异相位振幅
const TABLE_63B: [[f64; 7]; 21] = [
    [0.0, 0.0, 0.0, 0.0, 1.0, 16.6, -6.7],
    [0.0, 0.0, 0.0, 0.0, 2.0, -0.1, 0.1],
    [0.0, -1.0, 0.0, 0.0, 0.0, -1.2, 0.8],
    [0.0, 0.0, -2.0, 2.0, -2.0, -5.5, 4.3],
    [0.0, 0.0, -2.0, 2.0, -1.0, 0.1, -0.1],
    [0.0, -1.0, -2.0, 2.0, -2.0, -0.3, 0.2],
    [1.0, 0.0, 0.0, -2.0, 0.0, -0.3, 0.7],
    [-1.0, 0.0, 0.0, 0.0, -1.0, 0.1, -0.2],
    [-1.0, 0.0, 0.0, 0.0, 0.0, -1.2, 3.7],
    [-1.0, 0.0, 0.0, 0.0, 1.0, 0.1, -0.2],
    [1.0, 0.0, -2.0, 0.0, -2.0, 0.1, -0.2],
    [0.0, 0.0, 0.0, -2.0, 0.0, 0.0, 0.6],
    [-2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.3],
    [0.0, 0.0, -2.0, 0.0, -2.0, 0.6, 6.3],
    [0.0, 0.0, -2.0, 0.0, -1.0, 0.2, 2.6],
    [0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 0.2],
    [1.0, 0.0, -2.0, -2.0, -2.0, 0.1, 0.2],
    [-1.0, 0.0, -2.0, 0.0, -2.0, 0.4, 1.1],
    [-1.0, 0.0, -2.0, 0.0, -1.0, 0.2, 0.5],
    [0.0, 0.0, -2.0, -2.0, -2.0, 0.1, 0.2],
    [-2.0, 0.0, -2.0, 0.0, -2.0, 0.1, 0.1],
];

/// Table63c：2 行，C22/S22。列 [N1..N5, amp]
const TABLE_63C: [[f64; 6]; 2] = [
    [1.0, 0.0, 2.0, 0.0, 2.0, -0.3],
    [0.0, 0.0, 2.0, 0.0, 2.0, -1.2],
];

// ----------------------------------------------------------------------------
// 内部辅助：5×5 表扁平化布局：[n, m] -> n*5 + m
// ----------------------------------------------------------------------------

/// 把 (deltaC, deltaS) 两个 5×5 矩阵打包成 Vec<f64> 长度 50。
fn pack_cs(dc: &[[f64; 5]; 5], ds: &[[f64; 5]; 5]) -> Vec<f64> {
    let mut out = Vec::with_capacity(50);
    for row in dc {
        for &val in row {
            out.push(val);
        }
    }
    for row in ds {
        for &val in row {
            out.push(val);
        }
    }
    out
}

// ----------------------------------------------------------------------------
// Step2 频率相关
// ----------------------------------------------------------------------------

/// 计算 5 个 Delaunay 幅角（度）与 GMST（度）。
///
/// 公式取自 IERS TN32 p.48/60，与 GMAT IncrementEarthTide 幅角段一致。
/// 返回 `(F: [f64; 5], gmst_deg: f64)`。
fn delanay_args_and_gmst(jd: f64) -> ([f64; 5], f64) {
    let t = (jd - JD_J2000) / DAYS_PER_JULIAN_CENTURY;
    let t2 = t * t;
    let t3 = t2 * t;
    let t4 = t3 * t;

    let mut f = [0.0_f64; 5];
    f[0] = (134.96340251e3 + 1717915923.2178 * t + 31.8792 * t2 + 0.051635 * t3 - 0.00024470 * t4)
        / 3600.0;
    f[1] = (357.52910918e3 + 129596581.0481 * t - 0.5532 * t2 + 0.000136 * t3 - 0.00001149 * t4)
        / 3600.0;
    f[2] = (93.27209062e3 + 1739527262.8478 * t - 12.7512 * t2 - 0.001037 * t3 + 0.00000417 * t4)
        / 3600.0;
    f[3] = (297.85019547e3 + 1602961601.2090 * t - 6.3706 * t2 + 0.006593 * t3 - 0.00003169 * t4)
        / 3600.0;
    f[4] = (125.04455501e3 - 6962890.5431 * t + 7.4722 * t2 + 0.007702 * t3 - 0.00005939 * t4)
        / 3600.0;

    let gmst_sec = 67310.54841 + 3164400184.812866 * t + 0.093104 * t2 - 6.2e-06 * t3;
    let gmst_deg = gmst_sec / 240.0;

    (f, gmst_deg)
}

/// 固体潮 Step 2（频率相关）。返回长度 50 的 `Vec<f64>`（C25 + S25 扁平化）。
///
/// 只影响 (2,0)/(2,1)/(2,2)。量级 ~1e-10。表 6.3a/b 的 op 列是 delta k 虚部的异相位振幅，
/// 这部分滞弹性耗散随 Step 2 一起计入，与 `TideDissipation` 开关无关，不重复叠加。
pub fn solid_tide_step2(et: f64) -> Vec<f64> {
    let jd = JD_J2000 + et / 86400.0;
    let (f, gmst) = delanay_args_and_gmst(jd);

    let mut dc = [[0.0_f64; 5]; 5];
    let mut ds = [[0.0_f64; 5]; 5];

    // (2,0) 频率相关：IERS eqn 5a
    let mut freq_c20 = 0.0_f64;
    for row in TABLE_63B.iter() {
        // theta = -dot(row[0..5], F) * RAD_PER_DEG
        let dot: f64 =
            row[0] * f[0] + row[1] * f[1] + row[2] * f[2] + row[3] * f[3] + row[4] * f[4];
        let theta = -dot * RAD_PER_DEG;
        freq_c20 += row[5] * theta.cos() - row[6] * theta.sin();
    }
    dc[2][0] += freq_c20 * 1e-12;

    // (2,1) 频率相关：IERS eqn 5b，m=1
    let mut freq_c21 = 0.0_f64;
    let mut freq_s21 = 0.0_f64;
    let m1 = 1.0;
    for row in TABLE_63A.iter() {
        let dot: f64 =
            row[0] * f[0] + row[1] * f[1] + row[2] * f[2] + row[3] * f[3] + row[4] * f[4];
        let theta = (m1 * (gmst + 180.0) - dot) * RAD_PER_DEG;
        freq_c21 += row[5] * theta.sin() + row[6] * theta.cos();
        freq_s21 += row[5] * theta.cos() - row[6] * theta.sin();
    }
    dc[2][1] += freq_c21 * 1e-12;
    ds[2][1] += freq_s21 * 1e-12;

    // (2,2) 频率相关：m=2，Table63c 只有 amp
    let mut freq_c22 = 0.0_f64;
    let mut freq_s22 = 0.0_f64;
    let m2 = 2.0;
    for row in TABLE_63C.iter() {
        let dot: f64 =
            row[0] * f[0] + row[1] * f[1] + row[2] * f[2] + row[3] * f[3] + row[4] * f[4];
        let theta = (m2 * (gmst + 180.0) - dot) * RAD_PER_DEG;
        freq_c22 += row[5] * theta.cos();
        freq_s22 += -row[5] * theta.sin();
    }
    dc[2][2] += freq_c22 * 1e-12;
    ds[2][2] += freq_s22 * 1e-12;

    pack_cs(&dc, &ds)
}

// ----------------------------------------------------------------------------
// Step1 天体无关
// ----------------------------------------------------------------------------

/// 计算 n=2,3 的完全正规化 associated Legendre（与 GMAT PolarToLegendre 一致）。
///
/// 返回 5×5 数组 P[n][m]，未计算的项为零。
fn legendre_23(s: f64, c: f64) -> [[f64; 5]; 5] {
    let mut p = [[0.0_f64; 5]; 5];
    let sqrt5 = (5.0_f64).sqrt();
    let sqrt5over3 = (5.0_f64 / 3.0).sqrt();
    let sqrt7 = (7.0_f64).sqrt();
    let sqrt7over6 = (7.0_f64 / 6.0).sqrt();
    let sqrt7over15 = (7.0_f64 / 15.0).sqrt();
    let sqrt_point7 = (0.7_f64).sqrt();

    // n=2
    p[2][0] = sqrt5 * (1.5 * s * s - 0.5);
    p[2][1] = 3.0 * sqrt5over3 * c * s;
    p[2][2] = 1.5 * sqrt5over3 * c * c;
    // n=3
    p[3][0] = sqrt7 * (2.5 * s * s * s - 1.5 * s);
    p[3][1] = sqrt7over6 * c * (7.5 * s * s - 1.5);
    p[3][2] = 7.5 * sqrt7over15 * c * c * s;
    p[3][3] = 2.5 * sqrt_point7 * c * c * c;
    p
}

/// 固体潮 Step 1（频率无关，天体无关）。返回长度 50 的 `Vec<f64>`（C25 + S25）。
///
/// 对一组扰动天体累加 Delta C/Delta S。Love 数由调用方按中心天体传入。
/// - `perturbers_flat`：扁平化的扰动体列表，每 4 个元素一组 = `[px, py, pz, gm]`
///   （位置 km，gm km^3/s^2），故总长度 = `n_perturbers * 4`
/// - `k_love_flat`：Love 数表实部扁平化，长度 25（5×5 行优先）
/// - `k_love_imag_flat`：Love 数表虚部扁平化，长度 25，空表示无耗散。虚部给出 IERS
///   异相位项：`Delta C(op) = (ki / (2n+1)) F sin(m lambda)`，
///   `Delta S(op) = -(ki / (2n+1)) F cos(m lambda)`，
///   即同一 (n, m) 的弹性部分按 ki / kr 的比例做四分周旋转。IERS Conventions (2010)
///   表 6.3 的虚部为负，对应隆起相对日月东向超前。
/// - `k_plus_flat`：弹性 Love 数扁平化，长度 5。空表示无贡献（如月球）
pub fn solid_tide_step1(
    perturbers_flat: &[f64],
    k_love_flat: &[f64],
    k_love_imag_flat: Option<&[f64]>,
    k_plus_flat: Option<&[f64]>,
    mu_central: f64,
    r_central: f64,
) -> Vec<f64> {
    assert_eq!(k_love_flat.len(), 25, "k_love_flat must be length 25 (5x5)");
    if let Some(ki) = k_love_imag_flat {
        assert_eq!(ki.len(), 25, "k_love_imag_flat must be length 25 (5x5)");
    }
    if let Some(kp) = k_plus_flat {
        assert_eq!(kp.len(), 5, "k_plus_flat must be length 5");
    }
    assert!(
        perturbers_flat.len().is_multiple_of(4),
        "perturbers_flat length must be multiple of 4"
    );
    let n_perturbers = perturbers_flat.len() / 4;

    // 把 Love 数 reshape 成 [5][5]
    let mut k_love = [[0.0_f64; 5]; 5];
    for n in 0..5 {
        for m in 0..5 {
            k_love[n][m] = k_love_flat[n * 5 + m];
        }
    }
    let k_plus: Option<[f64; 5]> = k_plus_flat.map(|kp| {
        let mut arr = [0.0_f64; 5];
        arr.copy_from_slice(kp);
        arr
    });
    let mut k_love_imag = [[0.0_f64; 5]; 5];
    if let Some(ki) = k_love_imag_flat {
        for n in 0..5 {
            for m in 0..5 {
                k_love_imag[n][m] = ki[n * 5 + m];
            }
        }
    }

    let mut dc = [[0.0_f64; 5]; 5];
    let mut ds = [[0.0_f64; 5]; 5];

    for i in 0..n_perturbers {
        let px = perturbers_flat[i * 4];
        let py = perturbers_flat[i * 4 + 1];
        let pz = perturbers_flat[i * 4 + 2];
        let mu_perturber = perturbers_flat[i * 4 + 3];

        let r = (px * px + py * py + pz * pz).sqrt();
        if r == 0.0 {
            panic!("perturber position must be non-zero");
        }

        // 中心纬度 phi、经度 lambda
        let xy = (px * px + py * py).sqrt();
        let lat = pz.atan2(xy);
        let lon = py.atan2(px);
        let s = lat.sin();
        let c = lat.cos();

        let p = legendre_23(s, c);
        let massratio = mu_perturber / mu_central;
        let rho = r_central / r;

        for n in 2usize..=3 {
            let rho_n = rho.powi((n + 1) as i32);
            for m in 0..=n {
                let f = massratio * rho_n * p[n][m];
                let cm = ((m as f64) * lon).cos();
                let sm = ((m as f64) * lon).sin();
                let kn = k_love[n][m] / (2 * n + 1) as f64;
                let mut dc_add = kn * f * cm;
                let mut ds_add = kn * f * sm;
                let ki = k_love_imag[n][m];
                if ki != 0.0 {
                    let ki_n = ki / (2 * n + 1) as f64;
                    dc_add += ki_n * f * sm;
                    ds_add -= ki_n * f * cm;
                }
                dc[n][m] += dc_add;
                ds[n][m] += ds_add;
                if n == 2 {
                    if let Some(kp) = k_plus {
                        let kplus = kp[m] / (2 * n + 1) as f64; // 5
                        dc[4][m] += kplus * f * cm;
                        ds[4][m] += kplus * f * sm;
                    }
                }
            }
        }
    }

    pack_cs(&dc, &ds)
}

// ----------------------------------------------------------------------------
// 极潮
// ----------------------------------------------------------------------------

/// 极潮（固体极潮 IERS p.65 + Desai 海洋极潮 TN32 §6.3）。返回长度 50 的 Vec<f64>。
///
/// 只影响 (2,1)。与 GMAT `ETide::SolidAndPole` 一致。
pub fn pole_tide(et: f64, xp: f64, yp: f64) -> Vec<f64> {
    let jd = JD_J2000 + et / 86400.0;
    let ym2000 = (jd - JD_J2000) / DAYS_PER_YEAR;
    let xp_bar = 0.054 + ym2000 * 0.00083;
    let yp_bar = 0.357 + ym2000 * 0.00395;

    let m1 = xp - xp_bar;
    let m2 = -(yp - yp_bar);

    let mut dc = [[0.0_f64; 5]; 5];
    let mut ds = [[0.0_f64; 5]; 5];

    // 固体极潮（IERS p.65）
    dc[2][1] -= 1.333e-09 * (m1 + 0.0115 * m2);
    ds[2][1] -= 1.333e-09 * (m2 - 0.0115 * m1);

    // 海洋极潮（Desai, TN32 §6.3）
    dc[2][1] -= 2.2344e-10 * (m1 - 0.01737 * m2);
    ds[2][1] -= 1.7680e-10 * (m2 - 0.03351 * m1);

    pack_cs(&dc, &ds)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Step2 在 et=0 的输出应该是有限的、量级 ~1e-10。
    #[test]
    fn test_step2_finite_and_scale() {
        let out = solid_tide_step2(0.0);
        assert_eq!(out.len(), 50);
        let dc = &out[0..25];
        let ds = &out[25..50];
        // (2,0) 非零且量级 1e-10
        assert!(dc[10].abs() > 1e-12); // [2,0]
                                       // (2,1) 非零
        assert!(dc[11].abs() > 1e-12 || ds[11].abs() > 1e-12);
        // 所有项有限
        assert!(out.iter().all(|v| v.is_finite()));
    }

    /// Step1 在地球 + Sun/Moon 扰动下应非零。
    #[test]
    #[allow(clippy::approx_constant)] // K22 = 0.30102 是真实 Love 数，碰巧接近 LOG10_2
    fn test_step1_earth_sun_moon() {
        // 地球 Love 数（只填 n=2,3 的前几项）
        let mut k_love_flat = vec![0.0_f64; 25];
        k_love_flat[2 * 5] = 0.30190; // K20
        k_love_flat[2 * 5 + 1] = 0.29830; // K21
        k_love_flat[2 * 5 + 2] = 0.30102; // K22
        k_love_flat[3 * 5] = 0.093;
        k_love_flat[3 * 5 + 1] = 0.093;
        k_love_flat[3 * 5 + 2] = 0.093;
        k_love_flat[3 * 5 + 3] = 0.094;

        let k_plus_flat = vec![-0.00087, -0.00079, -0.00057, 0.0, 0.0];

        // 扰动体：Sun (1.5e8 km, GM 1.327e11) + Moon (3.84e5 km, GM 4902.8)
        let perturbers_flat = vec![
            1.5e8,
            0.0,
            0.0,
            1.32712440018e11,
            3.844e5,
            0.0,
            0.0,
            4902.8001,
        ];

        let out = solid_tide_step1(
            &perturbers_flat,
            &k_love_flat,
            None,
            Some(&k_plus_flat),
            398600.4415,
            6378.1363,
        );
        assert_eq!(out.len(), 50);
        // (2,0) 应该有显著值
        assert!(out[2 * 5].abs() > 1e-9);
        // 所有项有限
        assert!(out.iter().all(|v| v.is_finite()));
    }

    fn earth_k_love() -> Vec<f64> {
        let mut k_love_flat = vec![0.0_f64; 25];
        k_love_flat[2 * 5] = 0.30190;
        k_love_flat[2 * 5 + 1] = 0.29830;
        k_love_flat[2 * 5 + 2] = 0.30102;
        k_love_flat[3 * 5] = 0.093;
        k_love_flat[3 * 5 + 1] = 0.093;
        k_love_flat[3 * 5 + 2] = 0.093;
        k_love_flat[3 * 5 + 3] = 0.094;
        k_love_flat
    }

    fn earth_k_plus() -> Vec<f64> {
        vec![-0.00087, -0.00079, -0.00057, 0.0, 0.0]
    }

    /// IERS Conventions (2010) 表 6.3 的 Anelastic Earth 虚部：只有 (2,1)、(2,2) 非零。
    fn earth_k_love_imag() -> Vec<f64> {
        let mut k_imag = vec![0.0_f64; 25];
        k_imag[2 * 5 + 1] = -0.00144;
        k_imag[2 * 5 + 2] = -0.00130;
        k_imag
    }

    /// 虚部表全零时输出与不传虚部表逐位相同（默认结果不变）。
    #[test]
    fn test_step1_zero_imaginary_is_bitwise_elastic() {
        let perturbers_flat = vec![
            3.844e5,
            0.0,
            0.0,
            4902.8001,
            1.5e8,
            0.3e8,
            0.1e8,
            1.32712440018e11,
        ];
        let elastic = solid_tide_step1(
            &perturbers_flat,
            &earth_k_love(),
            None,
            Some(&earth_k_plus()),
            398600.4415,
            6378.1363,
        );
        let zero_imag = solid_tide_step1(
            &perturbers_flat,
            &earth_k_love(),
            Some(&vec![0.0_f64; 25]),
            Some(&earth_k_plus()),
            398600.4415,
            6378.1363,
        );
        for i in 0..50 {
            assert_eq!(zero_imag[i].to_bits(), elastic[i].to_bits(), "index {i}");
        }
    }

    /// 异相位部分是同一 (n, m) 弹性部分按 ki / kr 的四分周旋转：
    /// Delta C(op) = (ki / kr) Delta S(el)，Delta S(op) = -(ki / kr) Delta C(el)。只作用于 (2,1)、(2,2)。
    #[test]
    fn test_step1_out_of_phase_is_quarter_turn_of_elastic() {
        let perturbers_flat = vec![
            3.844e5,
            0.2e5,
            -0.1e5,
            4902.8001,
            1.5e8,
            0.3e8,
            0.1e8,
            1.32712440018e11,
        ];
        let k_plus = earth_k_plus();
        let k_imag = earth_k_love_imag();
        let elastic = solid_tide_step1(
            &perturbers_flat,
            &earth_k_love(),
            None,
            Some(&k_plus),
            398600.4415,
            6378.1363,
        );
        let full = solid_tide_step1(
            &perturbers_flat,
            &earth_k_love(),
            Some(&k_imag),
            Some(&k_plus),
            398600.4415,
            6378.1363,
        );
        let k_r = earth_k_love();
        for n in 0..5usize {
            for m in 0..=n {
                let idx = n * 5 + m;
                let d_c = full[idx] - elastic[idx];
                let d_s = full[25 + idx] - elastic[25 + idx];
                if (n == 2) && (m == 1 || m == 2) {
                    let ratio = k_imag[idx] / k_r[idx];
                    assert!((d_c - ratio * elastic[25 + idx]).abs() < 1e-24);
                    assert!((d_s + ratio * elastic[idx]).abs() < 1e-24);
                } else {
                    assert_eq!(d_c, 0.0, "({n},{m}) dC");
                    assert_eq!(d_s, 0.0, "({n},{m}) dS");
                }
            }
        }
    }

    /// 月球位于赤道经度 0、距离 384400 km 时，Delta S(op)22 为正且等于手算值，Delta C(op)22 为零，
    /// (2,2) 图样经度 0.5 atan2(Delta S22, Delta C22) 为正，隆起东向超前。
    #[test]
    fn test_step1_earth_out_of_phase_magnitude_and_sign() {
        let r_moon = 384400.0_f64;
        let mu_earth = 398600.4415_f64;
        let r_earth = 6378.1363_f64;
        let mu_moon = 4902.8001_f64;
        let perturbers_flat = vec![r_moon, 0.0, 0.0, mu_moon];
        let k_plus = earth_k_plus();
        let k_imag = earth_k_love_imag();
        let elastic = solid_tide_step1(
            &perturbers_flat,
            &earth_k_love(),
            None,
            Some(&k_plus),
            mu_earth,
            r_earth,
        );
        let full = solid_tide_step1(
            &perturbers_flat,
            &earth_k_love(),
            Some(&k_imag),
            Some(&k_plus),
            mu_earth,
            r_earth,
        );
        // 手算：Delta S(op)22 = -(ki22 / 5) (GM_m / GM_e) (R_e / r)^3 P22(0)
        let p22_0 = 1.5 * (5.0_f64 / 3.0).sqrt();
        let expected_s22 =
            -(-0.00130_f64 / 5.0) * (mu_moon / mu_earth) * (r_earth / r_moon).powi(3) * p22_0;
        let d_c22 = full[2 * 5 + 2] - elastic[2 * 5 + 2];
        let d_s22 = full[25 + 2 * 5 + 2] - elastic[25 + 2 * 5 + 2];
        assert!(
            (d_s22 - expected_s22).abs() < 1e-24,
            "dS22(op)={d_s22:e} expected={expected_s22:e}"
        );
        assert!(d_s22 > 0.0);
        assert!((d_s22 - 2.8e-11).abs() < 0.1e-11, "magnitude {d_s22:e}");
        assert!(d_c22.abs() < 1e-24);
        let bulge_lon = 0.5 * full[25 + 2 * 5 + 2].atan2(full[2 * 5 + 2]);
        let expected_lon = 0.5 * (0.00130_f64 / 0.30102).atan();
        assert!(
            (bulge_lon - expected_lon).abs() < 1e-15,
            "bulge {bulge_lon:e} expected {expected_lon:e}"
        );
    }

    /// 异相位加速度的方向：位于月球下点（经度 0）的试探粒子受东向（+y）加速度，
    /// 与月球轨道后退、地球自转减慢的耗散方向一致。
    #[test]
    fn test_step1_out_of_phase_acceleration_points_east() {
        let perturbers_flat = vec![384400.0_f64, 0.0, 0.0, 4902.8001];
        let k_plus = earth_k_plus();
        let elastic = solid_tide_step1(
            &perturbers_flat,
            &earth_k_love(),
            None,
            Some(&k_plus),
            398600.4415,
            6378.1363,
        );
        let full = solid_tide_step1(
            &perturbers_flat,
            &earth_k_love(),
            Some(&earth_k_love_imag()),
            Some(&k_plus),
            398600.4415,
            6378.1363,
        );
        // 只取异相位部分（full 减 elastic），弹性隆起在下点只有径向分量。
        let mut c = vec![0.0_f64; 25];
        let mut s = vec![0.0_f64; 25];
        for n in 0..5usize {
            for m in 0..=n {
                let idx = n * 5 + m;
                c[idx] = full[idx] - elastic[idx];
                s[idx] = full[25 + idx] - elastic[25 + idx];
            }
        }
        let a = crate::spherical_harmonic::spherical_harmonic_accel(
            &[7000.0, 0.0, 0.0],
            &c,
            &s,
            398600.4415,
            6378.1363,
            4,
            4,
        );
        assert!(a[1] > 0.0, "eastward acceleration expected, a_y={}", a[1]);
        assert!(
            a[0].abs() < 1e-12 * a[1].abs(),
            "radial component a_x={}",
            a[0]
        );
    }

    /// pole_tide 在中等极移下应该非零。
    #[test]
    fn test_pole_tide_basic() {
        let out = pole_tide(0.0, 0.1, 0.3);
        assert_eq!(out.len(), 50);
        // (2,1) 非零：index [2,1] = 11
        assert!(out[11].abs() > 1e-12 || out[25 + 11].abs() > 1e-12);
    }
}
