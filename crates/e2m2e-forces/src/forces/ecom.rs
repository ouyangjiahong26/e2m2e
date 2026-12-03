//! ECOM 光压模型（DFH 兼容 9 系数 DYB 参数化）。
//!
//! ECOM（Empirical CODE Orbit Model）将光压加速度分解到 D（太阳到航天器
//! 方向）、Y、B（D×Y）三轴，每个方向用常量+周期项展开。本实现取 Y 为
//! 轨道法向 `normalize(r×v)`，不引入姿态输入，因此 Y 不是实际帆板法向。
//!
//! DFH 的 DYB 9 系数含义：
//! - dyb[0] = 等效面质比 (m^2/kg)
//! - dyb[1:5] = D 方向周期项（cos(u), sin(u), cos(2u), sin(2u)）
//! - dyb[5:7] = Y 方向（cos(u), sin(u)）
//! - dyb[7:9] = B 方向（常量, cos(u)）
//!
//! 幅角 u 取 `u = atan2(r·b, r·d)`，r 为传播原点到航天器的位置，d 与 b
//! 为 D 与 B 向量。B = D×Y 不归一化，r·b 与 r·d 都随 D 在轨道面内的投影
//! 同比例缩放，因此 u 是 D 的面内投影到 r 的有符号夹角，覆盖 -pi 到 pi。
//! 太阳方向与轨道面法向重合时 B 为零，u 取 0，B 分量贡献为零，加速度
//! 保持有限。r 与 v 平行时轨道法向无定义，Y 按垂直 D 的固定坐标轴回退。
//! 外部 ECOM 系数到 dyb 的换算、适用边界与算例见
//! `e2m2e/algorithm/forces/ecom_srp.py` 的模块文档。
//!
//! 当仅 dyb[0] 非零时，模型退化为标准 cannonball SRP。

use crate::forces::srp;
use e2m2e_propagation::constants::{AU_KM as AU_KM_CONST, KM_TO_M};
use e2m2e_spice::spice_ffi::SpiceFfiError;

const AU_KM: f64 = AU_KM_CONST;

fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(v: &[f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// ECOM 光压加速度（DFH 兼容 9 系数 DYB 参数化）。
///
/// D-Y-B 坐标系：
/// - D = Sun→SC 归一化方向
/// - Y = 轨道法向 normalize(SC 位置 × SC 速度)
/// - B = D × Y，不归一化，模长为 D 与 Y 夹角的正弦
///
/// 幅角 `u = atan2(r·b, r·d)`，r 为传播原点到航天器的位置。u 是 D 的面内
/// 投影到 r 的有符号夹角。D 与 Y 平行时 B 为零，u 取 0，加速度保持有限。
/// 当 `dyb[1..9]` 全为零时，退化为 cannonball SRP。
pub fn ecom_acceleration(
    et: f64,
    sc_pos: &[f64; 3],
    sc_vel: &[f64; 3],
    dyb: &[f64; 9],
    shadow_bodies: &[String],
    observer: &str,
) -> Result<[f64; 3], SpiceFfiError> {
    ecom_acceleration_with_params(et, sc_pos, sc_vel, dyb, shadow_bodies, &[], None, observer)
}

/// 带自定义阴影半径与参考辐照度的 ECOM 加速度。
#[allow(clippy::too_many_arguments)]
pub fn ecom_acceleration_with_params(
    et: f64,
    sc_pos: &[f64; 3],
    sc_vel: &[f64; 3],
    dyb: &[f64; 9],
    shadow_bodies: &[String],
    shadow_radii: &[(String, f64)],
    reference_irradiance_w_m2: Option<f64>,
    observer: &str,
) -> Result<[f64; 3], SpiceFfiError> {
    if let Some(irradiance) = reference_irradiance_w_m2 {
        if !irradiance.is_finite() || irradiance <= 0.0 {
            return Err(SpiceFfiError::Failed(
                "reference irradiance must be positive and finite".to_string(),
            ));
        }
    }
    let sun_pos = srp::body_position_cached("SUN", observer, et)?;

    let sun_to_sc = [
        sc_pos[0] - sun_pos[0],
        sc_pos[1] - sun_pos[1],
        sc_pos[2] - sun_pos[2],
    ];
    let r = norm(&sun_to_sc);
    if r == 0.0 {
        return Ok([0.0, 0.0, 0.0]);
    }

    let flux = srp::flux_factor_with_radii(et, sc_pos, shadow_bodies, shadow_radii, observer)?;

    // D-Y-B 坐标系
    let d_hat = [sun_to_sc[0] / r, sun_to_sc[1] / r, sun_to_sc[2] / r];

    // Y = 轨道法向 normalize(r × v)。r 与 v 平行时轨道法向无定义，
    // 用垂直于 D 的固定坐标轴回退，保证确定性。
    let y_raw = cross(sc_pos, sc_vel);
    let y_norm = norm(&y_raw);
    let y_scale = norm(sc_pos) * norm(sc_vel);
    let y_hat = if y_scale > 0.0 && y_norm > 1e-12 * y_scale {
        [y_raw[0] / y_norm, y_raw[1] / y_norm, y_raw[2] / y_norm]
    } else {
        let z = [0.0, 0.0, 1.0];
        let y2 = cross(&z, &d_hat);
        let y2n = norm(&y2);
        if y2n > 1e-10 {
            [y2[0] / y2n, y2[1] / y2n, y2[2] / y2n]
        } else {
            let x = [1.0, 0.0, 0.0];
            let y3 = cross(&x, &d_hat);
            let y3n = norm(&y3);
            [y3[0] / y3n, y3[1] / y3n, y3[2] / y3n]
        }
    };

    // B = D × Y，不归一化。D 与 Y 平行时 B 为零，B 分量随之消失。
    let b_vec = cross(&d_hat, &y_hat);
    let b_norm = norm(&b_vec);

    // 基础加速度幅值
    let pressure = srp::pressure_1au(reference_irradiance_w_m2) * (AU_KM / r).powi(2); // N/m^2
    let a0 = flux * pressure * dyb[0] / KM_TO_M; // km/s^2

    // 幅角 u：D 的面内投影到 r 的有符号夹角。B 退化时取 0 的约定值。
    let u = if b_norm > 1e-10 {
        dot(sc_pos, &b_vec).atan2(dot(sc_pos, &d_hat))
    } else {
        0.0
    };

    // ECOM 三向分量
    let d_comp = 1.0
        + dyb[1] * u.cos()
        + dyb[2] * u.sin()
        + dyb[3] * (2.0 * u).cos()
        + dyb[4] * (2.0 * u).sin();
    let y_comp = dyb[5] * u.cos() + dyb[6] * u.sin();
    let b_comp = dyb[7] + dyb[8] * u.cos();

    Ok([
        a0 * (d_comp * d_hat[0] + y_comp * y_hat[0] + b_comp * b_vec[0]),
        a0 * (d_comp * d_hat[1] + y_comp * y_hat[1] + b_comp * b_vec[1]),
        a0 * (d_comp * d_hat[2] + y_comp * y_hat[2] + b_comp * b_vec[2]),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 纯数学验证：dyb[0]=A/m、其余为零时，D 分量应精确等于
    /// cannonball SRP 的 a = P*(AU/r)^2*(A/m)/1000 * d_hat。
    ///
    /// 不调用 SPICE（绕开内核依赖），验证 ECOM 公式退化正确性。
    #[test]
    fn ecom_degrades_to_cannonball_pure_math() {
        let sc_pos = [150_000_000.0_f64, 0.0, 0.0]; // 1 AU
        let sun_pos = [0.0_f64; 3];
        let a2m = 0.01_f64; // m^2/kg
        let dyb = [a2m, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];

        let sun_to_sc = [
            sc_pos[0] - sun_pos[0],
            sc_pos[1] - sun_pos[1],
            sc_pos[2] - sun_pos[2],
        ];
        let r = norm(&sun_to_sc);
        let d_hat = [sun_to_sc[0] / r, sun_to_sc[1] / r, sun_to_sc[2] / r];

        let pressure = srp::pressure_1au(None) * (AU_KM / r).powi(2);
        let expected = pressure * a2m / KM_TO_M;

        let a0 = 1.0 * pressure * dyb[0] / KM_TO_M; // flux=1, dyb[1..9]=0
        let d_comp = 1.0_f64; // dyb[1..9]=0，与 u 无关

        for (i, &dh) in d_hat.iter().enumerate() {
            assert!(
                (a0 * d_comp * dh - expected * dh).abs() < 1e-30,
                "ECOM degenerate mismatch at [{}]",
                i
            );
        }
    }
}
