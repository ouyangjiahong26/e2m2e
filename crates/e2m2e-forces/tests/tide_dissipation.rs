#![cfg(feature = "spice")]

//! 固体潮耗散分量的按定义验证（ADR 0013）与默认结果的回归夹具（#1012）。
//!
//! 覆盖四件事：
//!
//! 1. 耗散关闭时 EARTH 与 MOON 的有效系数增量与改动前实现逐元素一致（回归夹具）。
//!    快照取自 ABI 41 的实现，只用来锁默认结果，不是物理正确性的 oracle。
//! 2. 时滞参数化：Delta t = 0 时逐位等于弹性结果，Delta t > 0 时等于弹性 Step 1 在 t - Delta t
//!    时刻的固连系扰动体位置上的结果（按定义）。
//! 3. 常数 Q 参数化：等于按扰动体固连系相对变化率折算的等效时滞结果（按定义）。
//! 4. IERS 异相位项：增量等于纯函数 `solid_tide_step1` 带虚部 Love 数与不带之差。

use e2m2e_forces::forces::gravity_field::{
    effective_coefficients, TideConfig, TideDissipation, TideMode,
};
use e2m2e_forces::solid_tide::solid_tide_step1;
use e2m2e_spice::spice_ffi::{mat3_t_mul_vec, pxform, spkezr};

const MU_EARTH: f64 = 398600.4415;
const R_EARTH: f64 = 6378.1363;
const MU_MOON: f64 = 4902.8001;
const R_MOON: f64 = 1738.0;

fn load_kernels() {
    let kernel_dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .and_then(|p| p.parent())
        .unwrap()
        .join("kernels");
    for name in [
        "naif0012.tls",
        "pck00010.tpc",
        "de430.bsp",
        "earth_latest_high_prec.bpc",
        "SPICEEarthPredictedKernel.bpc",
        "SPICELunaFrameKernel.tf",
        "SPICELunaCurrentKernel.bpc",
    ] {
        let path = kernel_dir.join(name);
        if path.exists() {
            let _ = e2m2e_spice::furnish_kernel(&path.to_string_lossy());
        }
    }
    e2m2e_spice::spice_ffi::register_bodies();
}

fn base_coefficients() -> (Vec<f64>, Vec<f64>) {
    let nn = 5usize;
    let base_c: Vec<f64> = (0..nn * nn).map(|i| 1e-6 * (i as f64 + 1.0)).collect();
    let base_s: Vec<f64> = (0..nn * nn).map(|i| 1e-7 * (i as f64 + 1.0)).collect();
    (base_c, base_s)
}

fn earth_k_love() -> Vec<f64> {
    let mut k = vec![0.0_f64; 25];
    k[2 * 5] = 0.30190;
    k[2 * 5 + 1] = 0.29830;
    k[2 * 5 + 2] = 0.30102;
    k[3 * 5] = 0.093;
    k[3 * 5 + 1] = 0.093;
    k[3 * 5 + 2] = 0.093;
    k[3 * 5 + 3] = 0.094;
    k
}

fn earth_k_love_imag() -> Vec<f64> {
    let mut k = vec![0.0_f64; 25];
    k[2 * 5 + 1] = -0.00144;
    k[2 * 5 + 2] = -0.00130;
    k
}

fn moon_k_love() -> Vec<f64> {
    let mut k = vec![0.0_f64; 25];
    k[2 * 5] = 0.024116;
    k[2 * 5 + 1] = 0.024116;
    k[2 * 5 + 2] = 0.024116;
    k
}

fn earth_tide(dissipation: TideDissipation) -> TideConfig {
    TideConfig {
        mode: TideMode::Solid,
        k_love_flat: earth_k_love(),
        k_plus_flat: Some(vec![-0.00087, -0.00079, -0.00057, 0.0, 0.0]),
        dissipation,
    }
}

fn moon_tide(dissipation: TideDissipation) -> TideConfig {
    TideConfig {
        mode: TideMode::Solid,
        k_love_flat: moon_k_love(),
        k_plus_flat: None,
        dissipation,
    }
}

/// 有效系数相对 base 的增量，按 (n, m) 取前 5×5 的下三角。
fn delta(body: &str, et: f64, tide: &TideConfig) -> Vec<(usize, usize, f64, f64)> {
    let (mu, radius) = if body == "EARTH" {
        (MU_EARTH, R_EARTH)
    } else {
        (MU_MOON, R_MOON)
    };
    let (base_c, base_s) = base_coefficients();
    let (c, s) = effective_coefficients(et, body, &base_c, &base_s, mu, radius, tide)
        .expect("effective_coefficients failed");
    let mut out = Vec::new();
    for n in 0..5usize {
        for m in 0..=n {
            let i = n * 5 + m;
            out.push((n, m, c[i] - base_c[i], s[i] - base_s[i]));
        }
    }
    out
}

fn assert_matches_snapshot(
    actual: &[(usize, usize, f64, f64)],
    snapshot: &[(usize, usize, f64, f64)],
) {
    assert_eq!(actual.len(), snapshot.len());
    for (a, s) in actual.iter().zip(snapshot.iter()) {
        assert_eq!((a.0, a.1), (s.0, s.1));
        for (x, y, name) in [(a.2, s.2, "dC"), (a.3, s.3, "dS")] {
            if y == 0.0 {
                assert_eq!(x, 0.0, "({},{}) {name}", a.0, a.1);
            } else {
                let rel = ((x - y) / y).abs();
                assert!(
                    rel <= 1e-15,
                    "({},{}) {name}: actual={x:e} snapshot={y:e} rel={rel:e}",
                    a.0,
                    a.1
                );
            }
        }
    }
}

/// 改动前实现（ABI 41）算出的 EARTH 在 et = 0 s 的 Step 1 加 Step 2 增量，
/// 每行 (n, m, Delta C, Delta S)。
const SNAPSHOT_EARTH_0: [(usize, usize, f64, f64); 15] = [
    (0, 0, 0.00000000000000000e0, 0.00000000000000000e0),
    (1, 0, 0.00000000000000000e0, 0.00000000000000000e0),
    (1, 1, 0.00000000000000000e0, 0.00000000000000000e0),
    (2, 0, -3.94651648425619391e-9, 0.00000000000000000e0),
    (2, 1, -2.87879295860893997e-9, 1.76118075234644561e-9),
    (2, 2, 3.08211855409311927e-10, -4.86459935842893873e-9),
    (3, 0, 7.29242923032803574e-12, 0.00000000000000000e0),
    (3, 1, -7.19405856433141637e-12, 1.13916246020173511e-11),
    (3, 2, 4.11788617730979821e-12, 8.69057010883686162e-12),
    (3, 3, -2.04678138214433192e-11, -2.42779318347886776e-12),
    (4, 0, 1.13585348436161682e-11, 0.00000000000000000e0),
    (4, 1, 8.94677961680049802e-12, -4.58996335897006317e-12),
    (4, 2, -5.84448274824032887e-13, 9.21403631629178106e-12),
    (4, 3, 0.00000000000000000e0, 0.00000000000000000e0),
    (4, 4, 0.00000000000000000e0, 0.00000000000000000e0),
];

/// 改动前实现（ABI 41）算出的 MOON 在 et = 0 s 的 Step 1 加 Step 2 增量，
/// 每行 (n, m, Delta C, Delta S)。
const SNAPSHOT_MOON_0: [(usize, usize, f64, f64); 15] = [
    (0, 0, 0.00000000000000000e0, 0.00000000000000000e0),
    (1, 0, 0.00000000000000000e0, 0.00000000000000000e0),
    (1, 1, 0.00000000000000000e0, 0.00000000000000000e0),
    (2, 0, -3.38689261617256351e-8, 0.00000000000000000e0),
    (2, 1, -1.41169258876463631e-8, -1.23615753027021877e-9),
    (2, 2, 5.94089863686321284e-8, 1.04847652691286771e-8),
    (3, 0, 0.00000000000000000e0, 0.00000000000000000e0),
    (3, 1, 0.00000000000000000e0, 0.00000000000000000e0),
    (3, 2, 0.00000000000000000e0, 0.00000000000000000e0),
    (3, 3, 0.00000000000000000e0, 0.00000000000000000e0),
    (4, 0, 0.00000000000000000e0, 0.00000000000000000e0),
    (4, 1, 0.00000000000000000e0, 0.00000000000000000e0),
    (4, 2, 0.00000000000000000e0, 0.00000000000000000e0),
    (4, 3, 0.00000000000000000e0, 0.00000000000000000e0),
    (4, 4, 0.00000000000000000e0, 0.00000000000000000e0),
];

/// 改动前实现（ABI 41）算出的 EARTH 在 et = 80000000 s 的 Step 1 加 Step 2 增量，
/// 每行 (n, m, Delta C, Delta S)。
const SNAPSHOT_EARTH_80000000: [(usize, usize, f64, f64); 15] = [
    (0, 0, 0.00000000000000000e0, 0.00000000000000000e0),
    (1, 0, 0.00000000000000000e0, 0.00000000000000000e0),
    (1, 1, 0.00000000000000000e0, 0.00000000000000000e0),
    (2, 0, -5.19598615114542385e-9, 0.00000000000000000e0),
    (2, 1, 1.12225171765735889e-9, 2.17282759982337408e-9),
    (2, 2, -5.92768928863259990e-9, 7.73112340621315327e-10),
    (3, 0, -5.04426379409773223e-12, 0.00000000000000000e0),
    (3, 1, 2.01489613364737481e-12, -2.27724178138438845e-11),
    (3, 2, -6.41128672029746445e-12, -1.13061188926521963e-12),
    (3, 3, 8.07768022121398838e-12, -2.96684050592494896e-11),
    (4, 0, 1.50100297080133730e-11, 0.00000000000000000e0),
    (4, 1, -4.21182045403506455e-12, -5.82794967943187927e-12),
    (4, 2, 1.12262490258453317e-11, -1.46268868184127091e-12),
    (4, 3, 0.00000000000000000e0, 0.00000000000000000e0),
    (4, 4, 0.00000000000000000e0, 0.00000000000000000e0),
];

/// 改动前实现（ABI 41）算出的 MOON 在 et = 80000000 s 的 Step 1 加 Step 2 增量，
/// 每行 (n, m, Delta C, Delta S)。
const SNAPSHOT_MOON_80000000: [(usize, usize, f64, f64); 15] = [
    (0, 0, 0.00000000000000000e0, 0.00000000000000000e0),
    (1, 0, 0.00000000000000000e0, 0.00000000000000000e0),
    (1, 1, 0.00000000000000000e0, 0.00000000000000000e0),
    (2, 0, -4.43380284761731556e-8, 0.00000000000000000e0),
    (2, 1, -1.80516225443490459e-8, -1.46901187194697713e-10),
    (2, 2, 7.88514344252816987e-8, 1.28344545796622859e-9),
    (3, 0, 0.00000000000000000e0, 0.00000000000000000e0),
    (3, 1, 0.00000000000000000e0, 0.00000000000000000e0),
    (3, 2, 0.00000000000000000e0, 0.00000000000000000e0),
    (3, 3, 0.00000000000000000e0, 0.00000000000000000e0),
    (4, 0, 0.00000000000000000e0, 0.00000000000000000e0),
    (4, 1, 0.00000000000000000e0, 0.00000000000000000e0),
    (4, 2, 0.00000000000000000e0, 0.00000000000000000e0),
    (4, 3, 0.00000000000000000e0, 0.00000000000000000e0),
    (4, 4, 0.00000000000000000e0, 0.00000000000000000e0),
];

/// 耗散关闭时默认结果与改动前实现一致（回归夹具）。
#[test]
fn test_default_matches_snapshot_before_change() {
    load_kernels();
    for (et, earth_snap, moon_snap) in [
        (0.0, &SNAPSHOT_EARTH_0, &SNAPSHOT_MOON_0),
        (8.0e7, &SNAPSHOT_EARTH_80000000, &SNAPSHOT_MOON_80000000),
    ] {
        assert_matches_snapshot(
            &delta("EARTH", et, &earth_tide(TideDissipation::None)),
            earth_snap,
        );
        assert_matches_snapshot(
            &delta("MOON", et, &moon_tide(TideDissipation::None)),
            moon_snap,
        );
    }
}

/// 时滞 Delta t = 0 时与弹性结果逐位相同。
#[test]
fn test_time_lag_zero_is_bitwise_elastic() {
    load_kernels();
    let et = 86400.0;
    let elastic = delta("MOON", et, &moon_tide(TideDissipation::None));
    let zero = delta(
        "MOON",
        et,
        &moon_tide(TideDissipation::TimeLag { time_lag_s: 0.0 }),
    );
    for (a, b) in zero.iter().zip(elastic.iter()) {
        assert_eq!(a.2.to_bits(), b.2.to_bits(), "dC ({},{})", a.0, a.1);
        assert_eq!(a.3.to_bits(), b.3.to_bits(), "dS ({},{})", a.0, a.1);
    }
}

/// 时滞 Delta t > 0 时等于弹性 Step 1 在 t - Delta t 的固连系扰动体位置上的结果（月球无 Step 2）。
#[test]
fn test_time_lag_equals_elastic_at_retarded_epoch() {
    load_kernels();
    let et = 86400.0;
    let dt = 600.0;
    let lagged = delta(
        "MOON",
        et,
        &moon_tide(TideDissipation::TimeLag { time_lag_s: dt }),
    );
    let retarded = delta("MOON", et - dt, &moon_tide(TideDissipation::None));
    let elastic = delta("MOON", et, &moon_tide(TideDissipation::None));
    for ((a, r), _e) in lagged.iter().zip(retarded.iter()).zip(elastic.iter()) {
        assert!(
            (a.2 - r.2).abs() <= 1e-15 * r.2.abs(),
            "dC ({},{})",
            a.0,
            a.1
        );
        assert!(
            (a.3 - r.3).abs() <= 1e-15 * r.3.abs(),
            "dS ({},{})",
            a.0,
            a.1
        );
    }
    // 滞后结果与弹性结果有差别，且 (2,2) 项的相对差别是小量。
    let mag = |t: &(usize, usize, f64, f64)| (t.2 * t.2 + t.3 * t.3).sqrt();
    let rel = (mag(&lagged[5]) - mag(&elastic[5])).abs() / mag(&elastic[5]);
    assert!(rel > 1e-12 && rel < 1e-2, "relative change {rel:e}");
}

/// 常数 Q 等于按扰动体固连系相对变化率折算的等效时滞结果。
#[test]
fn test_constant_q_equals_time_lag_with_measured_rate() {
    load_kernels();
    let et = 86400.0;
    let q: f64 = 37.0;
    // 用 cspice 直接量地球在月固系的相对变化率（与实现同式的独立复算）。
    let pos = |t: f64| -> [f64; 3] {
        let (st, _) = spkezr("EARTH", t, "J2000", "NONE", "MOON").expect("spkezr");
        let m = pxform("MOON_PA", "J2000", t).expect("pxform");
        mat3_t_mul_vec(&m, &[st[0], st[1], st[2]])
    };
    let now = pos(et);
    let prev = pos(et - 60.0);
    let d = [now[0] - prev[0], now[1] - prev[1], now[2] - prev[2]];
    let rate = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
        / (60.0 * (now[0] * now[0] + now[1] * now[1] + now[2] * now[2]).sqrt());
    let dt = (1.0 / q).asin() / rate;
    let cq = delta(
        "MOON",
        et,
        &moon_tide(TideDissipation::ConstantQ { quality_factor: q }),
    );
    let tl = delta(
        "MOON",
        et,
        &moon_tide(TideDissipation::TimeLag { time_lag_s: dt }),
    );
    for (a, b) in cq.iter().zip(tl.iter()) {
        assert!(
            (a.2 - b.2).abs() <= 1e-9 * b.2.abs().max(1e-30),
            "dC ({},{})",
            a.0,
            a.1
        );
        assert!(
            (a.3 - b.3).abs() <= 1e-9 * b.3.abs().max(1e-30),
            "dS ({},{})",
            a.0,
            a.1
        );
    }
}

/// IERS 异相位项的增量等于纯函数带虚部与不带虚部之差，只有 (2,1)、(2,2) 非零。
#[test]
fn test_earth_out_of_phase_matches_pure_step1() {
    load_kernels();
    let et = 86400.0;
    let pos = |name: &str, t: f64| -> [f64; 3] {
        let (st, _) = spkezr(name, t, "J2000", "NONE", "EARTH").expect("spkezr");
        let m = pxform("ITRF93", "J2000", t).expect("pxform");
        mat3_t_mul_vec(&m, &[st[0], st[1], st[2]])
    };
    let (sun, moon) = (pos("SUN", et), pos("MOON", et));
    let perturbers = vec![
        sun[0],
        sun[1],
        sun[2],
        e2m2e_propagation::constants::SUN_GM_DE440,
        moon[0],
        moon[1],
        moon[2],
        e2m2e_propagation::constants::MOON_GM_DE440,
    ];
    let k_plus = [-0.00087, -0.00079, -0.00057, 0.0, 0.0];
    let elastic = solid_tide_step1(
        &perturbers,
        &earth_k_love(),
        None,
        Some(&k_plus),
        MU_EARTH,
        R_EARTH,
    );
    let full = solid_tide_step1(
        &perturbers,
        &earth_k_love(),
        Some(&earth_k_love_imag()),
        Some(&k_plus),
        MU_EARTH,
        R_EARTH,
    );
    let actual_elastic = delta("EARTH", et, &earth_tide(TideDissipation::None));
    let actual_full = delta(
        "EARTH",
        et,
        &earth_tide(TideDissipation::OutOfPhase {
            k_love_imag_flat: earth_k_love_imag(),
        }),
    );
    for (a, e) in actual_full.iter().zip(actual_elastic.iter()) {
        let (n, m) = (a.0, a.1);
        let i = n * 5 + m;
        // 基系数约 5e-6，双精度下相减的舍入约 1e-21，异相位量级 1e-12，容差取 1e-20。
        assert!(
            (a.2 - e.2 - (full[i] - elastic[i])).abs() < 1e-20,
            "dC ({n},{m}) actual={} expected={}",
            a.2 - e.2,
            full[i] - elastic[i]
        );
        assert!(
            (a.3 - e.3 - (full[25 + i] - elastic[25 + i])).abs() < 1e-20,
            "dS ({n},{m}) actual={} expected={}",
            a.3 - e.3,
            full[25 + i] - elastic[25 + i]
        );
        if !((n == 2) && (m == 1 || m == 2)) {
            assert_eq!(a.2, e.2, "dC ({n},{m})");
            assert_eq!(a.3, e.3, "dS ({n},{m})");
        }
    }
}
