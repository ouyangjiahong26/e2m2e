//! SPICE 内核装卸、诊断查询与星历缓存开关的 PyO3 绑定（整模块 spice 门控）。

use pyo3::prelude::*;
use pyo3::types::PyList;

/// PoC：查询 `target` 相对 `observer` 在 J2000 系下的位置（km）。
///
/// 走 ADR 0051 的纯 Rust SPK 后端（`spice_ffi::spkezr` → `native_spk`），
/// 零 cspice FFI；内核须经 `spice_furnsh`（`furnish_kernel`）双登记。
///
/// 用于验证：maturin 链路是否正常、native 注册表与 Python spiceypy 的
/// 查询是否一致。仅在 `spice` feature 下编译。返回长度 3 的 `Vec<f64>` 。
#[cfg(feature = "spice")]
#[pyfunction]
pub fn spice_poc_body_position(et: f64, target: &str, observer: &str) -> PyResult<Vec<f64>> {
    let (state, _lt) = e2m2e_spice::spice_ffi::spkezr(target, et, "J2000", "NONE", observer)
        .map_err(|e| {
            pyo3::exceptions::PyRuntimeError::new_err(format!("native spkezr failed: {e}"))
        })?;
    Ok(state[..3].to_vec())
}

/// 首次调用时经 Once 触发 Rust CSPICE 实例的行星名别名注册（对称 Python
/// 侧 SPICEManager.load_kernel 的 boddef）。幂等。
#[cfg(feature = "spice")]
pub(crate) fn ensure_bodies_registered() {
    static REGISTERED: std::sync::Once = std::sync::Once::new();
    REGISTERED.call_once(e2m2e_spice::spice_ffi::register_bodies);
}

/// 在 Rust 侧加载一个内核文件（ADR 0051 双登记：native SPK 注册表 +
/// cspice 内核池）。
///
/// Rust cspice 与 Python spiceypy 是**独立的 CSPICE 实例** （静态链接，全局状态
/// 不共享）。Python 侧 furnsh 的内核，Rust 看不见；反之亦然。要让 Rust 查询
/// 可用，必须用本函数在 Rust 侧再 furnsh 一次（同一份文件，两边独立加载）。
/// native SPK 注册表与 CSPICE 池由 [`e2m2e_spice::furnish_kernel`] 一次性
/// 双登记：二进制 DAF 内核进 native 注册表（`spkezr` 求值路径），文本内核
/// 只进 CSPICE 池；任一真实错误上抛。
///
/// 同时在首次加载时把行星名注册到质心/本体 ID（`register_bodies` ），使本
/// 实例对 "MARS"/"JUPITER" 等的解析与 Python spiceypy 实例（那边在
/// manager.load_kernel 里 boddef）以及 DFH 一致，否则 CSPICE 默认表会把
/// "MARS" 解析成不存在的本体 499。
#[cfg(feature = "spice")]
#[pyfunction]
pub fn spice_furnsh(path: &str) -> PyResult<()> {
    ensure_bodies_registered();
    e2m2e_spice::furnish_kernel(path)
        .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(format!("furnsh failed: {e}")))?;
    track_loaded(path);
    Ok(())
}

/// 已通过 [`spice_furnsh`] 加载到 Rust 内核池的内核路径清单。
///
/// 清单保证 [`spice_unload`] 只对确实 furnsh 过的文件动池，未加载文件静默
/// 跳过（Python 侧 `SPICEManager.unload_kernel` 的幂等语义）。
#[cfg(feature = "spice")]
static LOADED_KERNELS: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());

/// 取清单锁。与同 crate 的 native 池一致忽略中毒：本锁只在簿记时短暂持有，
/// 中毒只可能来自其他路径持锁期间 panic，清单内容本身仍然有效，不该让此后
/// 每次装卸内核都 panic。
#[cfg(feature = "spice")]
fn loaded_kernels() -> std::sync::MutexGuard<'static, Vec<String>> {
    LOADED_KERNELS.lock().unwrap_or_else(|e| e.into_inner())
}

/// 把内核路径登记进清单（同一路径重复 furnsh 只占一条）。
#[cfg(feature = "spice")]
fn track_loaded(path: &str) {
    let mut loaded = loaded_kernels();
    if !loaded.iter().any(|p| p == path) {
        loaded.push(path.to_string());
    }
}

/// 路径是否在清单内。
#[cfg(feature = "spice")]
fn is_tracked(path: &str) -> bool {
    loaded_kernels().iter().any(|p| p == path)
}

/// cspice 池卸载一个内核，错误文本带上 CSPICE 诊断。
#[cfg(feature = "spice")]
fn unload_cspice(path: &str) -> Result<(), String> {
    cspice_rs::data::unload(path).map_err(|e| format!("unload failed: {e:?}"))
}

/// 卸载状态机：cspice 池卸载成功后才清 native 三池并从清单移除。
///
/// `cspice_unload` 是卸载动作的注入点，测试用它模拟 cspice 一侧失败。native
/// 三池的卸载不会失败，故只需保证 cspice 在前。调用 cspice 期间不持有清单锁
/// （见 [`loaded_kernels`] 的中毒说明）。PyO3 入口全程持有 GIL，清单状态不会
/// 被并发改写。
#[cfg(feature = "spice")]
fn unload_impl<F>(path: &str, cspice_unload: F) -> Result<(), String>
where
    F: FnOnce(&str) -> Result<(), String>,
{
    if !is_tracked(path) {
        return Ok(());
    }
    cspice_unload(path)?;
    let p = std::path::Path::new(path);
    e2m2e_spice::native_spk::unload(p);
    e2m2e_spice::native_frame::unload(p);
    e2m2e_spice::native_time::unload(p);
    loaded_kernels().retain(|q| q != path);
    Ok(())
}

/// 从 Rust 内核池卸载一个内核文件（与 [`spice_furnsh`] 对称）。
///
/// Rust cspice 与 Python spiceypy 独立（见 [`spice_furnsh`] 文档）。
/// `SPICEManager.load_kernel` 双 furnsh，卸载必须对称：否则 Rust 内核池残留
/// 已卸载文件，测试结果依赖同进程执行顺序。只卸载清单中
/// 确已加载的文件，其余静默跳过（保持幂等语义）。
#[cfg(feature = "spice")]
#[pyfunction]
pub fn spice_unload(path: &str) -> PyResult<()> {
    unload_impl(path, unload_cspice).map_err(pyo3::exceptions::PyRuntimeError::new_err)
}

/// 诊断用：在 Rust 侧查 spkezr（与 spiceypy.spkezr 同名函数对齐）。
///
/// 用于对比 Python（spiceypy）与 Rust 侧后端（native_spk，ADR 0051 起不跨
/// FFI）的查询结果，排查内核加载 / boddef 同步问题。常规查询仍走
/// ``SPICEManager`` / spiceypy。返回 ``(state[6], lt)`` 。
#[cfg(feature = "spice")]
#[pyfunction]
pub fn spice_spkezr(
    target: &str,
    et: f64,
    frame: &str,
    abcorr: &str,
    observer: &str,
) -> PyResult<(Vec<f64>, f64)> {
    ensure_bodies_registered();
    let (state, lt) = e2m2e_spice::spice_ffi::spkezr(target, et, frame, abcorr, observer)
        .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(format!("{e}")))?;
    Ok((state.to_vec(), lt))
}

/// 诊断用：在 Rust 侧查 pxform（与 spiceypy.pxform 同名函数对齐）。
///
/// 用于对比 Python（spiceypy）与 Rust 侧后端（native_frame，ADR 0056 起
/// 不跨 FFI）的帧旋转查询，排查内核加载同步问题。常规查询仍走
/// ``SPICEManager`` / spiceypy。返回 3×3 行优先矩阵。
#[cfg(feature = "spice")]
#[pyfunction]
pub fn spice_pxform(from: &str, to: &str, et: f64) -> PyResult<Vec<Vec<f64>>> {
    ensure_bodies_registered();
    let m = e2m2e_spice::spice_ffi::pxform(from, to, et)
        .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(format!("{e}")))?;
    Ok(m.iter().map(|row| row.to_vec()).collect())
}

/// 激活 Rust 星历预采样缓存。
///
/// 在积分前把要用到的天体状态与帧旋转矩阵在均匀网格上预采样、建三次样条，
/// 装入进程级缓存。此后 Rust 力模型（ThirdBody/IndirectTerm/GravityField/Relativistic）
/// 每步查表，不再调 cspice FFI。需在 SPICE 内核已加载后调用。
///
/// **参数**
///
/// - ``targets``: 要缓存的天体对 ``[(target, observer), ...]`` ，如
///   ``[("MOON", "EARTH"), ("SUN", "EARTH"), ("EARTH", "SOLAR SYSTEM BARYCENTER")]``
/// - ``frame_pairs``: 要缓存的帧旋转对 ``[(from, to), ...]`` ，如
///   ``[("ITRF93", "J2000"), ("MOON_PA", "J2000")]``
/// - ``sxform_pairs``: 要缓存的 6×6 状态变换对 ``[(from, to), ...]`` ，如
///   ``[("ITRF93", "J2000")]`` （Lense-Thirring 用）。关键字参数，默认 ``None`` 。
/// - ``et_start``, ``et_end``: 积分时间范围（SPICE et 秒）
/// - ``dt``: 网格步长（秒），默认 3600
#[cfg(feature = "spice")]
#[pyfunction]
#[pyo3(signature = (targets, frame_pairs, et_start, et_end, dt=3600.0, *, sxform_pairs=None))]
pub fn enable_ephem_cache(
    targets: &Bound<'_, PyList>,
    frame_pairs: &Bound<'_, PyList>,
    et_start: f64,
    et_end: f64,
    dt: f64,
    sxform_pairs: Option<&Bound<'_, PyList>>,
) -> PyResult<()> {
    let mut bodies: Vec<(String, String)> = Vec::new();
    for item in targets.iter() {
        let tup: (String, String) = item.extract()?;
        bodies.push(tup);
    }
    let mut frames: Vec<(String, String)> = Vec::new();
    for item in frame_pairs.iter() {
        let tup: (String, String) = item.extract()?;
        frames.push(tup);
    }
    let mut sxforms: Vec<(String, String)> = Vec::new();
    if let Some(pairs) = sxform_pairs {
        for item in pairs.iter() {
            let tup: (String, String) = item.extract()?;
            sxforms.push(tup);
        }
    }
    let cache = e2m2e_spice::ephem_cache::EphemCache::build(
        &bodies, &frames, &sxforms, et_start, et_end, dt,
    )
    .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(format!("ephem cache build: {e:?}")))?;
    e2m2e_spice::ephem_cache::enable(cache);
    Ok(())
}

/// 关闭 Rust 星历缓存（回到逐次 cspice 查询）。
#[cfg(feature = "spice")]
#[pyfunction]
pub fn disable_ephem_cache() {
    e2m2e_spice::ephem_cache::disable();
}

#[cfg(all(test, feature = "spice"))]
mod tests {
    use super::{is_tracked, track_loaded, unload_cspice, unload_impl};
    use std::path::PathBuf;
    use std::sync::{Mutex, MutexGuard};

    /// 本模块用例串行：cspice 池与内核清单都是进程级状态，裸跑 cargo test
    /// 默认多线程会串池。
    static TEST_LOCK: Mutex<()> = Mutex::new(());

    fn lock() -> MutexGuard<'static, ()> {
        TEST_LOCK.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// `kernels/` 下的内核路径。未下载内核时返回 None（调用方跳过）。
    fn kernel(name: &str) -> Option<PathBuf> {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .and_then(|p| p.parent())
            .expect("仓库根目录")
            .join("kernels")
            .join(name);
        path.exists().then_some(path)
    }

    /// cspice 一侧卸载失败时，native 三池与清单必须保持卸载前状态，重试可成功。
    #[test]
    fn unload_failure_keeps_native_pools_and_tracking() {
        let _g = lock();
        let Some(lsk) = kernel("naif0012.tls") else {
            eprintln!("跳过：内核 naif0012.tls 不存在（kernels/ 未下载）");
            return;
        };
        // 三池各取一个内核：LSK 进 native_time，文本 FK 进 native_frame，
        // SPK 进 native_spk。任一池被提前清空都应被下面的断言逮住。
        let mut kernels = vec![("naif0012.tls".to_string(), lsk)];
        for name in ["SPICELunaFrameKernel.tf", "de440s.bsp"] {
            if let Some(path) = kernel(name) {
                kernels.push((name.to_string(), path));
            }
        }
        let paths: Vec<String> = kernels
            .iter()
            .map(|(_, p)| p.to_string_lossy().into_owned())
            .collect();
        // 前置：清掉可能残留的登记，从“已登记且已双登记”开始。
        for path in &paths {
            let _ = unload_impl(path, unload_cspice);
            e2m2e_spice::furnish_kernel(path).expect("双登记内核");
            track_loaded(path);
        }
        assert!(e2m2e_spice::native_time::is_loaded(&kernels[0].1));
        assert!(paths.iter().all(|p| is_tracked(p)));
        e2m2e_spice::spice_ffi::et2utc(0.0, 3).expect("前置：闰秒查询可用");

        // 逐个路径注入 cspice 卸载失败：无论哪一个路径被提前清池，都会在
        // 下一轮断言里暴露。
        for idx in 0..paths.len() {
            let err = unload_impl(&paths[idx], |_| Err("注入失败".to_string()))
                .expect_err("注入失败应上抛");
            assert_eq!(err, "注入失败");
            for (i, (name, path)) in kernels.iter().enumerate() {
                assert!(
                    is_tracked(&paths[i]),
                    "cspice 卸载失败后清单不应移除 {name}"
                );
                assert!(
                    kernel_pool_loaded(name, path),
                    "cspice 卸载失败后 native 池不应清空 {name}"
                );
            }
        }
        e2m2e_spice::spice_ffi::et2utc(0.0, 3).expect("卸载失败后闰秒查询仍可用");

        for path in &paths {
            unload_impl(path, unload_cspice).expect("重试卸载应成功");
        }
        for (name, path) in &kernels {
            assert!(
                !kernel_pool_loaded(name, path),
                "卸载后 {name} 应离开 native 池"
            );
        }
        assert!(paths.iter().all(|p| !is_tracked(p)));
        assert!(
            e2m2e_spice::spice_ffi::et2utc(0.0, 3).is_err(),
            "卸载后闰秒查询应报缺内核"
        );

        // 复原：内核池是进程级状态，本用例清空后重装，避免影响同二进制的其他用例。
        for path in &paths {
            e2m2e_spice::furnish_kernel(path).expect("复原内核");
            track_loaded(path);
        }
    }

    /// 内核在对应 native 池中的登记状态（按文件类型分派）。
    fn kernel_pool_loaded(name: &str, path: &std::path::Path) -> bool {
        if name.ends_with(".tls") {
            e2m2e_spice::native_time::is_loaded(path)
        } else if name.ends_with(".tf") {
            e2m2e_spice::native_frame::is_loaded(path)
        } else {
            e2m2e_spice::native_spk::is_loaded(path)
        }
    }

    /// 清单锁中毒后，登记与卸载仍必须照常工作。
    #[test]
    fn tracking_survives_poisoned_lock() {
        let _g = lock();
        // 造中毒：持锁线程 panic。屏蔽 panic 输出，只保留断言失败信息。
        let hook = std::panic::take_hook();
        std::panic::set_hook(Box::new(|_| {}));
        let poisoned = std::thread::spawn(|| {
            let _guard = super::LOADED_KERNELS.lock().expect("首次加锁");
            panic!("注入中毒");
        })
        .join();
        std::panic::set_hook(hook);
        assert!(poisoned.is_err(), "前置：清单锁已中毒");

        track_loaded("__probe__");
        assert!(is_tracked("__probe__"), "中毒后登记仍应生效");
        assert!(
            unload_impl("__probe__", |_| Err("注入失败".to_string())).is_err(),
            "中毒后卸载失败仍应上抛"
        );
        assert!(is_tracked("__probe__"), "失败后仍应保留登记");
        unload_impl("__probe__", |_| Ok(())).expect("中毒后卸载仍应成功");
        assert!(!is_tracked("__probe__"));
    }
}
