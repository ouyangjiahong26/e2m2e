//! SPICE 内核装卸、诊断查询与星历缓存开关的 PyO3 绑定。

use pyo3::prelude::*;
use pyo3::types::PyList;

/// PoC：查询 `target` 相对 `observer` 在 J2000 系下的位置（km）。
///
/// 经 ADR 0051 的纯 Rust SPK 后端查询，由 `spice_ffi::spkezr` 转到 `native_spk`，
/// 零 cspice FFI。内核须经 `spice_furnsh`（`furnish_kernel`）双登记。
///
/// 用于验证：maturin 构建流程是否正常、native 注册表与 Python spiceypy 的
/// 查询是否一致。返回长度 3 的 `Vec<f64>` 。
#[pyfunction]
pub fn spice_poc_body_position(et: f64, target: &str, observer: &str) -> PyResult<Vec<f64>> {
    let (state, _lt) = e2m2e_spice::spice_ffi::spkezr(target, et, "J2000", "NONE", observer)
        .map_err(|e| {
            pyo3::exceptions::PyRuntimeError::new_err(format!("native spkezr failed: {e}"))
        })?;
    Ok(state[..3].to_vec())
}

/// 首次调用时经 Once 触发 Rust 侧内核后端的行星名别名注册（对称 Python
/// 侧 SPICEManager.load_kernel 的 boddef）。幂等。
pub(crate) fn ensure_bodies_registered() {
    static REGISTERED: std::sync::Once = std::sync::Once::new();
    REGISTERED.call_once(e2m2e_spice::spice_ffi::register_bodies);
}

/// 在 Rust 侧加载一个内核文件（ADR 0051 双登记：native SPK 注册表 +
/// cspice 内核池）。
///
/// Rust 侧内核后端与 Python 的 spiceypy 池互不共享：查询走纯 Rust 的 native
/// 星历、帧与时间池（ADR 0051、ADR 0056，不跨 cspice FFI），Rust 侧另有一份
/// cspice 池只用于内核注册与校验。Python 侧 furnsh 的内核，Rust 看不见。
/// 要让 Rust 查询可用，必须用本函数在 Rust 侧再 furnsh 一次（同一份文件，
/// 两边独立加载）。native 池与 cspice 池由 [`e2m2e_spice::furnish_kernel`]
/// 一次性双登记：二进制 DAF 内核进 native 注册表（`spkezr` 求值路径），
/// 文本内核只进 cspice 池。任一真实错误上抛。
///
/// 与 CSPICE 一致按实例计数：同一路径重复加载各登记一条，[`spice_unload`]
/// 一次只撤销一条，最后一次卸载才把内核从两侧整体移除。
///
/// 同时在首次加载时把行星名注册到质心/本体 ID（`register_bodies` ），使本
/// 实例对 "MARS"/"JUPITER" 等的解析与 Python spiceypy 实例（那边在
/// manager.load_kernel 里 boddef）以及 DFH 一致，否则 CSPICE 默认表会把
/// "MARS" 解析成不存在的本体 499。
#[pyfunction]
pub fn spice_furnsh(path: &str) -> PyResult<()> {
    ensure_bodies_registered();
    e2m2e_spice::furnish_kernel(path)
        .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(format!("furnsh failed: {e}")))?;
    track_loaded(path);
    Ok(())
}

/// 已通过 [`spice_furnsh`] 加载到 Rust 内核池的实例清单，按 furnsh 次序，允许
/// 同一路径重复出现。
///
/// 与 CSPICE 内核池同构：重复 furnsh 追加一条，`unload` 抹掉最近的一条（最近
/// 一次 furnsh）。同一文件的生效位置是它最近一条实例的位置，故部分卸载后该
/// 文件的优先级可能前移，native 三池须按剩余实例的次序重排，否则 Rust 查询的
/// 优先级与 Python 池分叉。清单同时保证 [`spice_unload`] 只对确实 furnsh 过的
/// 文件动池，未加载文件静默跳过（Python 侧 `SPICEManager.unload_kernel` 的
/// 幂等语义）。
static LOADED_KERNELS: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());

/// 取清单锁。与同 crate 的 native 池一致忽略中毒：本锁只在簿记时短暂持有，
/// 中毒只可能来自其他路径持锁期间 panic，清单内容本身仍然有效，不该让此后
/// 每次装卸内核都 panic。
fn loaded_kernels() -> std::sync::MutexGuard<'static, Vec<String>> {
    LOADED_KERNELS.lock().unwrap_or_else(|e| e.into_inner())
}

/// 追加一条实例登记（每次成功的 furnsh 各一条）。
fn track_loaded(path: &str) {
    loaded_kernels().push(path.to_string());
}

/// 路径是否在清单内。
fn is_tracked(path: &str) -> bool {
    loaded_kernels().iter().any(|p| p == path)
}

/// 按实例清单排出各路径的优先级次序（末位最高）。
///
/// 同一路径取它最后一次出现的位置，与 CSPICE 池里该文件的生效位置一致。
fn priority_order(instances: &[String]) -> Vec<std::path::PathBuf> {
    let mut order: Vec<&String> = Vec::new();
    for path in instances {
        if let Some(position) = order.iter().position(|q| *q == path) {
            order.remove(position);
        }
        order.push(path);
    }
    order.into_iter().map(std::path::PathBuf::from).collect()
}

/// 按剩余实例重排 native 三池，使优先级与 CSPICE 内核池一致。
fn sync_native_order(instances: &[String]) {
    let order = priority_order(instances);
    e2m2e_spice::native_spk::reorder(&order);
    e2m2e_spice::native_frame::reorder(&order);
    e2m2e_spice::native_time::reorder(&order);
}

/// cspice 池卸载一个内核，错误文本带上 CSPICE 诊断。
fn unload_cspice(path: &str) -> Result<(), String> {
    cspice_rs::data::unload(path).map_err(|e| format!("unload failed: {e:?}"))
}

/// 卸载状态机：先调 cspice 池卸载一条，成功后才抹掉最近一条实例。失败时清单
/// 与三池保持卸载前状态。剩余实例归零才清 native 三池，否则按剩余实例重排
/// 三池的优先级次序。
///
/// `cspice_unload` 是卸载动作的注入点，测试用它模拟 cspice 一侧失败。native
/// 三池的重排与卸载不会失败，故只需保证 cspice 在前。调用 cspice 期间不持有
/// 清单锁（见 [`loaded_kernels`] 的中毒说明）。PyO3 入口全程持有 GIL，清单
/// 状态不会被并发改写。
fn unload_impl<F>(path: &str, cspice_unload: F) -> Result<(), String>
where
    F: FnOnce(&str) -> Result<(), String>,
{
    if !is_tracked(path) {
        return Ok(());
    }
    cspice_unload(path)?;
    // 在锁内只做清单更新，重排 native 三池放到锁外，避免与 furnish 路径的
    // 锁次序交叉。
    let remaining = {
        let mut instances = loaded_kernels();
        if let Some(index) = instances.iter().rposition(|p| p == path) {
            instances.remove(index);
        }
        if instances.iter().any(|p| p == path) {
            Some(instances.clone())
        } else {
            None
        }
    };
    match remaining {
        Some(instances) => sync_native_order(&instances),
        None => {
            let p = std::path::Path::new(path);
            e2m2e_spice::native_spk::unload(p);
            e2m2e_spice::native_frame::unload(p);
            e2m2e_spice::native_time::unload(p);
        }
    }
    Ok(())
}

/// 从 Rust 内核池卸载一个内核文件（与 [`spice_furnsh`] 对称）。
///
/// `SPICEManager.load_kernel` 双 furnsh，卸载必须对称：否则 Rust 内核池残留
/// 已卸载文件，测试结果依赖同进程执行顺序。按实例计数卸载，与 CSPICE 和
/// Python 池一致：同一路径加载几次就要卸载几次，末次卸载才清 native 三池。
/// 尚有实例时按剩余实例的次序重排 native 三池，保持“末次加载者生效”的优先级。
/// 只卸载清单中确已加载的文件，其余静默跳过（保持幂等语义）。
#[pyfunction]
pub fn spice_unload(path: &str) -> PyResult<()> {
    unload_impl(path, unload_cspice).map_err(pyo3::exceptions::PyRuntimeError::new_err)
}

/// 诊断用：在 Rust 侧查 spkezr（与 spiceypy.spkezr 同名，语义一致）。
///
/// 用于对比 Python（spiceypy）与 Rust 侧后端（native_spk，ADR 0051 起不跨
/// FFI）的查询结果，排查内核加载 / boddef 同步问题。常规查询仍走
/// ``SPICEManager`` / spiceypy。返回 ``(state[6], lt)`` 。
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

/// 诊断用：在 Rust 侧查 pxform（与 spiceypy.pxform 同名，语义一致）。
///
/// 用于对比 Python（spiceypy）与 Rust 侧后端（native_frame，ADR 0056 起
/// 不跨 FFI）的帧旋转查询，排查内核加载同步问题。常规查询仍走
/// ``SPICEManager`` / spiceypy。返回 3×3 行优先矩阵。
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
#[pyfunction]
pub fn disable_ephem_cache() {
    e2m2e_spice::ephem_cache::disable();
}

#[cfg(test)]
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
        // SPK 进 native_spk。任一池被提前清空都应被下面的断言发现。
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
        // 前置：清掉可能残留的登记（含多实例），从“已登记且已双登记”开始。
        for path in &paths {
            while is_tracked(path) {
                unload_impl(path, unload_cspice).expect("清理残留实例");
            }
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

    /// 同一内核重复加载按实例计数：一次卸载只撤销一条，末次卸载才清 native 池。
    #[test]
    fn repeated_load_keeps_kernel_until_last_unload() {
        let _g = lock();
        let Some(spk) = kernel("de440s.bsp") else {
            eprintln!("跳过：内核 de440s.bsp 不存在（kernels/ 未下载）");
            return;
        };
        let path = spk.to_string_lossy().into_owned();
        while is_tracked(&path) {
            unload_impl(&path, unload_cspice).expect("清理残留实例");
        }
        for _ in 0..2 {
            e2m2e_spice::furnish_kernel(&path).expect("双登记内核");
            track_loaded(&path);
        }
        assert!(e2m2e_spice::native_spk::is_loaded(&spk));

        unload_impl(&path, unload_cspice).expect("第一次卸载");
        assert!(is_tracked(&path), "还留一条实例，清单不应清空");
        assert!(
            e2m2e_spice::native_spk::is_loaded(&spk),
            "还留一条实例，native 星历池不应清空"
        );

        unload_impl(&path, unload_cspice).expect("第二次卸载");
        assert!(!is_tracked(&path), "实例归零后清单应清空");
        assert!(
            !e2m2e_spice::native_spk::is_loaded(&spk),
            "实例归零后 native 星历池应清空"
        );
        // 未登记路径再卸载静默返回（幂等语义）。
        unload_impl(&path, unload_cspice).expect("未登记卸载应静默");
    }

    /// 优先级次序取每条路径的最后一次加载（与 CSPICE 池里该文件的生效位置一致）。
    #[test]
    fn priority_order_uses_last_occurrence() {
        // 先 a、再 b、再 a：b 的生效位置在第一条 a 之后，a 的最后一条在末尾。
        let instances: Vec<String> = ["a", "b", "a"].iter().map(|s| s.to_string()).collect();
        assert_eq!(
            super::priority_order(&instances),
            vec![std::path::PathBuf::from("b"), std::path::PathBuf::from("a")]
        );
    }

    /// 交错重载后部分卸载，native 星历池的优先级次序须跟随剩余实例前移。
    #[test]
    fn partial_unload_reorders_native_pools() {
        let _g = lock();
        let (Some(first), Some(second)) = (kernel("de421.bsp"), kernel("de440s.bsp")) else {
            eprintln!("跳过：内核 de421.bsp 或 de440s.bsp 不存在（kernels/ 未下载）");
            return;
        };
        let paths: Vec<String> = [&first, &second]
            .iter()
            .map(|p| p.to_string_lossy().into_owned())
            .collect();
        // 记住进入时的实例数，结束时按数量复原：本二进制里其他用例共享这两池。
        let before = [instance_count(&paths[0]), instance_count(&paths[1])];

        // 依次加载 A、B、A：A 的生效位置在 B 之后。
        for path in [&paths[0], &paths[1], &paths[0]] {
            e2m2e_spice::furnish_kernel(path).expect("双登记内核");
            track_loaded(path);
        }
        assert_eq!(
            relative_spk_order(&first, &second),
            vec![second.clone(), first.clone()]
        );

        // 卸载 A 一次：剩余 A 是更早的那条实例，优先级落到 B 之后。
        unload_impl(&paths[0], unload_cspice).expect("第一次卸载");
        assert_eq!(
            relative_spk_order(&first, &second),
            vec![first.clone(), second.clone()]
        );

        // 复原：把本次增加的实例逐个卸掉，回到进入时的数量。
        for (path, count) in paths.iter().zip(before) {
            while instance_count(path) > count {
                unload_impl(path, unload_cspice).expect("复原实例数");
            }
        }
    }

    /// 交错重载后部分卸载，帧池与时间池的次序同样跟随剩余实例。
    #[test]
    fn partial_unload_reorders_text_pools() {
        let _g = lock();
        let (Some(fk), Some(lsk_old), Some(lsk_new)) = (
            kernel("SPICELunaFrameKernel.tf"),
            kernel("naif0011.tls"),
            kernel("naif0012.tls"),
        ) else {
            eprintln!("跳过：帧或闰秒内核不存在（kernels/ 未下载）");
            return;
        };
        // 第二份帧内核：同一内容的临时副本，用来观察两份 FK 的注册次序。
        let fk_copy = std::env::temp_dir().join("e2m2e-reorder-probe.tf");
        std::fs::copy(&fk, &fk_copy).expect("复制帧内核");
        let paths: Vec<String> = [&fk, &fk_copy, &lsk_old, &lsk_new]
            .iter()
            .map(|p| p.to_string_lossy().into_owned())
            .collect();
        let before: Vec<usize> = paths.iter().map(|p| instance_count(p)).collect();
        let supply = |path: &str| {
            e2m2e_spice::furnish_kernel(path).expect("双登记内核");
            track_loaded(path);
        };

        // 帧池：依次加载 A、B、A，再卸载 A 一次，A 的生效位置回到 B 之前。
        supply(&paths[0]);
        supply(&paths[1]);
        supply(&paths[0]);
        unload_impl(&paths[0], unload_cspice).expect("卸载帧内核一次");
        assert_eq!(
            filtered(&e2m2e_spice::native_frame::fk_paths(), &fk, &fk_copy),
            vec![fk.clone(), fk_copy.clone()]
        );

        // 时间池：依次加载旧表、新表、旧表，再卸载旧表一次，生效者回到新表。
        supply(&paths[2]);
        supply(&paths[3]);
        supply(&paths[2]);
        unload_impl(&paths[2], unload_cspice).expect("卸载闰秒内核一次");
        assert_eq!(
            filtered(&e2m2e_spice::native_time::lsk_paths(), &lsk_old, &lsk_new),
            vec![lsk_old.clone(), lsk_new.clone()]
        );
        let delta = e2m2e_spice::native_time::deltet(540_000_000.0, false).expect("闰秒表可用");
        assert!(
            (delta - 69.184).abs() < 0.01,
            "2017 年及以后应取 naif0012 的闰秒表，实际 {delta}"
        );

        for (path, count) in paths.iter().zip(before) {
            while instance_count(path) > count {
                unload_impl(path, unload_cspice).expect("复原实例数");
            }
        }
        let _ = std::fs::remove_file(&fk_copy);
    }

    /// 给定池次序里这两个路径的相对次序。
    fn filtered(paths: &[PathBuf], first: &PathBuf, second: &PathBuf) -> Vec<PathBuf> {
        paths
            .iter()
            .filter(|p| *p == first || *p == second)
            .cloned()
            .collect()
    }

    /// 清单里某路径的实例数。
    fn instance_count(path: &str) -> usize {
        super::loaded_kernels()
            .iter()
            .filter(|p| *p == path)
            .count()
    }

    /// native 星历池里这两个内核的相对次序（由低到高），过滤掉其他用例的内核。
    fn relative_spk_order(first: &PathBuf, second: &PathBuf) -> Vec<PathBuf> {
        spk_order()
            .into_iter()
            .filter(|p| p == first || p == second)
            .collect()
    }

    /// native 星历池里各文件的次序（按首次出现去重，即优先级由低到高）。
    fn spk_order() -> Vec<PathBuf> {
        let mut order: Vec<PathBuf> = Vec::new();
        for (path, _) in e2m2e_spice::native_spk::segments() {
            if !order.contains(&path) {
                order.push(path);
            }
        }
        order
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
