"""HJB 平面全星历截面投影光压实验（#977）。

结论先行。把 cannonball 光压按 ``z=0`` 截面投影加入平面全星历 HJB
Hamiltonian 后，值函数相对无光压解的变化比网格离散误差低三个到四个
量级。名义面质比 0.01 m2/kg 时，开与关的最大差异从 0.05 窗口的
8.0e-7 增到 1.0 窗口的 5.3e-5。9 到 11 节点加密带来的值函数差异从
1.2e-2 增到 6.3e-2。在 0.05 到 0.20 窗口把面质比放大到 10 m2/kg，
光压差异为 1.3e-3 到 5.1e-3，仍低于网格误差。1.0 窗口放大档升到
5.4e-2，与 6.3e-2 的网格差异同量级但仍低于它。结论是不把
截面投影光压作为平面 HJB 值函数实验的保留项，``solve_hjb_py`` 的
``srp_*`` 参数只保留为复现本研究的诊断开关。

模型与口径
----------

节点 ``(x, y)`` 对应的三维惯性位置为 ``R = d (x e_r + y e_theta)``。
cannonball 光压在该位置按三维公式计算，再投影到 ``(e_r, e_theta)``。
截面投影只保留面内分量，面外分量与面外速度耦合不在平面模型内。
光压是非保守项，不能写成自治势。阴影用圆锥模型，太阳与遮挡体位置
来自 ``EphemCache``。

三种处理的口径如下。固定开启取无阴影 ``flux=1``，固定关闭取
``srp_enabled=0``，平滑阴影取圆锥半影模型。事件切分不是网格层的
有效处理：每个网格节点的阴影进出时刻不同，不存在一个全局时间分区
能同时对齐所有节点。事件切分只适用于单条轨迹的传播。网格层的平滑
处理就是圆锥阴影，固定开关给出上下界。

复跑
----

快速矩阵约两分钟，只跑 7 与 9 节点、0.05 与 0.10 两个窗口。完整矩阵约
十分钟，增加 11 节点与 0.20、1.00 窗口。两者都只在本机跑，不进入默认 pytest：

```bash
uv run --no-sync python scripts/research_hjb_srp_section.py --quick
uv run --no-sync python scripts/research_hjb_srp_section.py
```

脚本需要 SPICE 内核与 ``make dev`` 构建的扩展。数值只是研究证据，
不是产品验收阈值。
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy import ndimage
from scipy.interpolate import RegularGridInterpolator

from e2m2e import integrators
from e2m2e.data.constants import MOON, SOLAR_FLUX_W_M2, SPEED_OF_LIGHT_KMS
from e2m2e.data.kernels.manager import SPICEManager
from e2m2e.integrators import disable_ephem_cache, enable_ephem_cache

MU_EARTH = 398600.435507
MU_MOON = MOON.gm_by_datum["DE440"]
MU_SUN = 1.32712440018e11
KERNEL = "kernels/de440s.bsp"
EPOCH = "2025-06-21T11:00:06"

#: 名义面质比 0.01 m2/kg，与 #948 扰动预算同档。
SRP_NOMINAL = {
    "srp_enabled": 1.0,
    "srp_area": 10.0,
    "srp_mass": 1000.0,
    "srp_cr": 1.3,
    "srp_shadow_earth": 1.0,
}

#: 与名义档同参数，但固定开启，即无阴影通量恒为 1。
SRP_FIXED_ON = {
    "srp_enabled": 1.0,
    "srp_area": 10.0,
    "srp_mass": 1000.0,
    "srp_cr": 1.3,
    "srp_shadow_earth": 0.0,
}

#: 放大到 10 m2/kg，用来给出一个远高于名义档的上界。
#: 4 维 HJB 只有一个固定质量，所以放大面积而不改质量。
SRP_AMPLIFIED = {
    "srp_enabled": 1.0,
    "srp_area": 10000.0,
    "srp_mass": 1000.0,
    "srp_cr": 2.0,
    "srp_shadow_earth": 1.0,
}


@dataclass(frozen=True)
class Scale:
    """求解窗的非维尺度。"""

    et0: float
    length_km: float
    omega: float


def _load_scale(spice: SPICEManager) -> Scale:
    et0 = spice.utc_to_et(EPOCH)
    state, _ = integrators.spice_spkezr("MOON", et0, "J2000", "NONE", "EARTH")
    r = np.asarray(state[:3], dtype=float)
    v = np.asarray(state[3:], dtype=float)
    length = float(np.linalg.norm(r))
    omega = float(np.linalg.norm(np.cross(r, v))) / length**2
    return Scale(et0=et0, length_km=length, omega=omega)


def _base_params(scale: Scale) -> dict[str, float]:
    # 推力量级取无量纲 0.5，与 tests/numerical/integrators/bindings 的
    # ephemeris_planar 算例一致。
    return {
        "mu_earth": MU_EARTH,
        "mu_moon": MU_MOON,
        "mu_sun": MU_SUN,
        "et0": scale.et0,
        "thrust": 0.5 * scale.omega**2 * 1000.0 * 1000.0,
        "isp": 300.0,
        "g0": 9.80665,
        "fuel_weight": 0.1 * scale.omega,
        "mass_mode": 0.0,
        "fixed_mass": 1000.0,
    }


def _grid(scale: Scale, n: int) -> tuple[list[float], list[float], list[list[float]]]:
    minimum = [0.5, -0.5, -scale.omega, -scale.omega]
    maximum = [1.5, 0.5, scale.omega, scale.omega]
    shape = [n] * 4
    axes = [
        np.linspace(lo, hi, k, endpoint=False) + (hi - lo) / (2 * k)
        for lo, hi, k in zip(minimum, maximum, shape, strict=True)
    ]
    return minimum, maximum, axes


def _terminal(axes: list[np.ndarray], omega: float) -> list[float]:
    axes_nondim = [a / s for a, s in zip(axes, [1.0, 1.0, omega, omega], strict=True)]
    states = np.stack(np.meshgrid(*axes_nondim, indexing="ij"), axis=-1)
    return (np.linalg.norm(states - np.array([1.0, 0.0, 0.0, 0.0]), axis=-1) - 0.2).ravel().tolist()


def _run_case(
    scale: Scale,
    n: int,
    tf_nondim: float,
    extra: dict[str, float],
) -> tuple[np.ndarray, dict[str, float]]:
    tf_s = tf_nondim / scale.omega
    enable_ephem_cache(
        [("MOON", "EARTH"), ("SUN", "EARTH")],
        [],
        scale.et0,
        scale.et0 + tf_s + 1.0,
        3600.0,
    )
    try:
        minimum, maximum, axes = _grid(scale, n)
        terminal = _terminal(axes, scale.omega)
        params = {**_base_params(scale), **extra}
        start = time.perf_counter()
        raw = integrators.solve_hjb_py(
            terminal,
            minimum,
            maximum,
            [n] * 4,
            0.0,
            tf_s,
            "ephemeris_planar",
            params,
            0.5,
            tf_s / 50.0,
        )
        elapsed = time.perf_counter() - start
    finally:
        disable_ephem_cache()
    values = np.asarray(raw["values"], dtype=float).reshape((-1, n, n, n, n))
    return values[0], {
        "steps": float(raw["steps"]),
        "seconds": elapsed,
        "min": float(values[0].min()),
        "max": float(values[0].max()),
    }


def _probe_values(values: np.ndarray, axes: list[np.ndarray], probes: np.ndarray) -> np.ndarray:
    interp = RegularGridInterpolator(
        tuple(axes), values, method="linear", bounds_error=False, fill_value=np.nan
    )
    out = np.asarray(interp(probes), dtype=float)
    if not np.all(np.isfinite(out)):
        raise ValueError("探针落在网格插值域外，不能静默丢弃")
    return out


def _probes(scale: Scale) -> np.ndarray:
    rng = np.random.default_rng(7)
    nondim = np.column_stack(
        [
            rng.uniform(0.6, 1.4, 8),
            rng.uniform(-0.4, 0.4, 8),
            rng.uniform(-0.8, 0.8, 8),
            rng.uniform(-0.8, 0.8, 8),
        ]
    )
    return nondim * np.array([1.0, 1.0, scale.omega, scale.omega])


def _diff(a: np.ndarray, b: np.ndarray) -> dict[str, float]:
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(b))):
        raise ValueError("差值输入含非有限值，不能静默丢弃")
    d = np.abs(a - b)
    return {"max": float(d.max()), "rms": float(np.sqrt(np.mean(d**2)))}


def _topology_metrics(
    values: np.ndarray,
    axes: list[np.ndarray],
    thresholds: list[float] | None = None,
) -> dict[str, Any]:
    """子水平集比例与 ux=uy=0 切片连通分量。

    ``thresholds`` 为空时按本解的最小值与最大值生成，否则复用调用方给出的
    同一组阈值。比较不同 SRP 档时必须复用无光压解的阈值，不能各自平移。
    """
    if thresholds is None:
        vmin, vmax = float(values.min()), float(values.max())
        thresholds = [vmin + q * (vmax - vmin) for q in (0.1, 0.25, 0.5, 0.75)]
    fractions = [float((values <= t).mean()) for t in thresholds]
    ix = int(np.argmin(np.abs(axes[2])))
    iy = int(np.argmin(np.abs(axes[3])))
    slice_values = values[:, :, ix, iy]
    components = []
    for threshold in thresholds:
        _, count = ndimage.label(slice_values <= threshold)
        components.append(int(count))
    return {
        "thresholds": thresholds,
        "fractions": fractions,
        "components": components,
    }


def run_matrix(quick: bool) -> dict[str, Any]:
    """运行 SRP 开与关、放大档与网格加密矩阵。"""
    spice = SPICEManager()
    spice.load_kernel(KERNEL)
    try:
        scale = _load_scale(spice)
        probes = _probes(scale)
        horizons = [0.05, 0.1] if quick else [0.05, 0.1, 0.2, 1.0]
        grids = [7, 9] if quick else [7, 9, 11]
        records: list[dict[str, Any]] = []
        for tf_nondim in horizons:
            print(f"时间窗 {tf_nondim:.2f} 非维", file=sys.stderr, flush=True)
            for n in grids:
                vals: dict[str, np.ndarray] = {}
                full: dict[str, np.ndarray] = {}
                stats: dict[str, dict[str, float]] = {}
                axes = _grid(scale, n)[2]
                for label, extra in (
                    ("off", {}),
                    ("nominal", SRP_NOMINAL),
                    ("fixed_on", SRP_FIXED_ON),
                    ("amplified", SRP_AMPLIFIED),
                ):
                    values, meta = _run_case(scale, n, tf_nondim, extra)
                    full[label] = values
                    vals[label] = _probe_values(values, axes, probes)
                    stats[label] = meta
                    print(
                        f"  n={n:2d} {label:9s} steps={meta['steps']:.0f} "
                        f"t={meta['seconds']:.1f}s Vmin={meta['min']:.8f}",
                        file=sys.stderr,
                        flush=True,
                    )
                off_topo = _topology_metrics(full["off"], axes)
                records.append(
                    {
                        "tf_nondim": tf_nondim,
                        "n": n,
                        "stats": stats,
                        "srp_nominal": _diff(vals["nominal"], vals["off"]),
                        "srp_fixed_on": _diff(vals["fixed_on"], vals["nominal"]),
                        "srp_amplified": _diff(vals["amplified"], vals["off"]),
                        "probe_off": vals["off"].tolist(),
                        "topology_off": off_topo,
                        "topology_nominal": _topology_metrics(
                            full["nominal"], axes, off_topo["thresholds"]
                        ),
                        "topology_fixed_on": _topology_metrics(
                            full["fixed_on"], axes, off_topo["thresholds"]
                        ),
                    }
                )
        # 网格收敛：同一时间窗下比较 9 与 11 节点的无光压解。
        convergence: list[dict[str, Any]] = []
        if not quick:
            for tf_nondim in horizons:
                by_n = {
                    r["n"]: np.asarray(r["probe_off"])
                    for r in records
                    if r["tf_nondim"] == tf_nondim
                }
                if 9 in by_n and 11 in by_n:
                    convergence.append(
                        {
                            "tf_nondim": tf_nondim,
                            "grid_9_11": _diff(by_n[11], by_n[9]),
                        }
                    )
        return {
            "epoch": EPOCH,
            "et0": scale.et0,
            "length_km": scale.length_km,
            "omega": scale.omega,
            "solar_flux_w_m2": SOLAR_FLUX_W_M2,
            "speed_of_light_kms": SPEED_OF_LIGHT_KMS,
            "records": records,
            "convergence": convergence,
        }
    finally:
        spice.unload_kernel(KERNEL)


def format_markdown(result: dict[str, Any]) -> str:
    """把结果格式化为 Markdown 表。"""
    lines = [
        "# HJB 截面投影光压实验",
        "",
        f"- 历元：{result['epoch']}，et0 = {result['et0']:.3f} s",
        f"- 月地距：{result['length_km']:.3f} km",
        f"- 会合角速度：{result['omega']:.6e} rad/s",
        "",
        "| 时间窗（非维） | 节点数 | SRP 名义 max | SRP 名义 rms | SRP 放大 max | SRP 放大 rms |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for r in result["records"]:
        lines.append(
            f"| {r['tf_nondim']:.2f} | {r['n']} | "
            f"{r['srp_nominal']['max']:.3e} | {r['srp_nominal']['rms']:.3e} | "
            f"{r['srp_amplified']['max']:.3e} | {r['srp_amplified']['rms']:.3e} |"
        )
    lines.extend(
        [
            "",
            "| 时间窗（非维） | 节点数 | 固定开启 vs 名义 max | 固定开启 vs 名义 rms |",
            "| --- | --- | --- | --- |",
        ]
    )
    for r in result["records"]:
        lines.append(
            f"| {r['tf_nondim']:.2f} | {r['n']} | "
            f"{r['srp_fixed_on']['max']:.3e} | {r['srp_fixed_on']['rms']:.3e} |"
        )
    topology_record = next(
        (r for r in result["records"] if r["tf_nondim"] == 0.1 and r["n"] == 9),
        result["records"][0],
    )
    lines.extend(
        [
            "",
            "| 阈值分位 | 无光压比例 | 名义比例 | 固定开启比例 | "
            "连通分量（无光压） | 连通分量（名义） | 连通分量（固定开启） |",
            "| --- | --- | --- | --- | --- | --- | --- |",
        ]
    )
    for i, quantile in enumerate((0.1, 0.25, 0.5, 0.75)):
        off_topo = topology_record["topology_off"]
        nominal_topo = topology_record["topology_nominal"]
        fixed_topo = topology_record["topology_fixed_on"]
        lines.append(
            f"| {quantile:.2f} | {off_topo['fractions'][i]:.12f} | "
            f"{nominal_topo['fractions'][i]:.12f} | "
            f"{fixed_topo['fractions'][i]:.12f} | {off_topo['components'][i]} | "
            f"{nominal_topo['components'][i]} | {fixed_topo['components'][i]} |"
        )
    if result["convergence"]:
        lines.extend(
            [
                "",
                "| 时间窗（非维） | 网格 9 到 11 的 max | 网格 9 到 11 的 rms |",
                "| --- | --- | --- |",
            ]
        )
        for c in result["convergence"]:
            lines.append(
                f"| {c['tf_nondim']:.2f} | {c['grid_9_11']['max']:.3e} | "
                f"{c['grid_9_11']['rms']:.3e} |"
            )
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="只跑 7/9 节点与两个短时间窗")
    parser.add_argument("--json", action="store_true", help="输出 JSON 而不是 Markdown")
    args = parser.parse_args()
    result = run_matrix(quick=args.quick)
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        print(format_markdown(result))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
