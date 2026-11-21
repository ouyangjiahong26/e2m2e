"""DA 制图与均匀网格的同预算对照（issue #788，ADR 0059）。

协议分四步，全部常量在模块顶部前置登记。跑基线前改阈值即改验收口径，
跑完后不得再放宽。

1. 单位成本：在同一构建、同一步长与阶数下测一次点积分与一次叶 DA 传播的
   中位耗时，换算 DA 传播的点积分当量 ``n_da = t_da / t_point``。
2. 预算：DA 侧每个基础格固定 ``LEAVES_PER_CELL`` 片叶子，ADS 最多调用
   回调 ``2L - 1`` 次。均匀基线按实测点积分当量反推分辨率并向上取整，使
   基线预算不小于 DA 成本。
3. 参考网格：均匀点网格按 ``REFERENCE_FACTOR`` 加密，作为边界定位与共点
   对照的基准。参考边界点取相邻标签不同的边中点。
4. 量测：边界定位误差为参考边界点到方法边界点的最近距离在归一化
   ``(a/a_moon, e)`` 平面上的中位数与 p90。参考边界取参考网格相邻标签不同的
   边中点；均匀基线取自身网格的边中点；DA 路径在参考网格加密
   ``DA_BOUNDARY_REFINE`` 倍的节点网格上由多项式求值得到标签再取边中点，
   两套边中点不重合，避免把标签一致误算成零定位误差。共点 fate 一致率与
   MEGNO 差值分布在参考网格点上计算。边界定位数字只报告不设门槛，
   门槛化的性能验证另立 #858。

CSV 写到 ``datasets/da_cartography/calibration.csv``。构建档位影响 n_da，
数值依赖机器，生产对照请先 ``make dev-release``::

    .venv/bin/python scripts/da_cartography_calibration.py
    .venv/Scripts/python.exe scripts/da_cartography_calibration.py
"""

from __future__ import annotations

import csv
import math
import statistics
import time
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from e2m2e.algorithm.spatiography.cartography import (
    ECLIPSE_EPOCH_SCENARIO,
    dynamical_map,
    elements_to_state,
    zone_grid,
)
from e2m2e.algorithm.spatiography.constants import PRIMER_DEFAULTS as C
from e2m2e.algorithm.spatiography.da_cartography import (
    da_dynamical_map,
    elements_to_state_da,
)
from e2m2e.algorithm.spatiography.fate import FATE_CLASSES
from e2m2e.algorithm.spatiography.scales import hill_radius_earth, hill_radius_moon
from e2m2e.integrators import (
    Da,
    da_init_py,
    geocentric_fate_criteria_py,
    propagate_geocentric_fate_da_with_initial_py,
    propagate_geocentric_fate_map_py,
)

# ---- 前置登记常量（跑基线前写死） ----
ZONE = "secular_cislunar"
MODEL = "em"
E_MIN = 0.0
E_MAX = 0.6
SPAN_YEARS = 0.05
ORDER = 2
STEP_S = 3600.0
T_EVAL_POINTS = 17
TOLERANCE = 1e-2
TOLERANCE_KIND = "relative"
MAX_SPLITS_PER_VAR = 6
DA_CELLS = (2, 2)
#: 每个基础格固定的叶子上限。DA 侧预算由此固定，均匀基线按实测点积分
#: 当量反推分辨率，避免整数取整随机器负载漂移改变 DA 分辨率。
LEAVES_PER_CELL = 8
REFERENCE_FACTOR = 2
POINT_RTOL = 1e-9
POINT_MAX_STEP_S = 6.0 * 3600.0
REPEATS = 3
#: DA 边界在参考网格加密这个倍数的节点网格上由多项式求值得到。节点网格
#: 与参考网格的边中点不重合，避免把标签一致误算成零定位误差。
DA_BOUNDARY_REFINE = 4
#: 共点 fate 一致率下限。叶子尺寸远大于参考网格，边界带错分留出余量。
FATE_AGREEMENT_TARGET = 0.75
#: 共点 MEGNO 差值（相对参考点网格）的中位与 p95 上限。固定步长 3600 s
#: 与二阶截断下的筛选级容差，细步长的格内口径由 tests 覆盖。
MEGNO_MEDIAN_TARGET = 0.05
MEGNO_P95_TARGET = 1.0
OUTPUT = Path(__file__).resolve().parents[1] / "datasets" / "da_cartography" / "calibration.csv"

MOON_ELEMENTS = list(ECLIPSE_EPOCH_SCENARIO.moon_elements)
HILL_EARTH = hill_radius_earth(C)
HILL_MOON = hill_radius_moon(C)
MAP_CONFIG = (
    C.earth_gm,
    C.moon_gm,
    MOON_ELEMENTS,
    0.0 if MODEL == "em" else C.sun_gm,
    None if MODEL == "em" else list(ECLIPSE_EPOCH_SCENARIO.sun_elements),
    C.earth_ref_radius_km,
    C.moon_radius_km,
    HILL_EARTH,
    HILL_MOON,
)
SECONDS_PER_YEAR = 365.25 * 86400.0
FATE_LABELS = {name: index for index, name in enumerate(FATE_CLASSES)}


def _profile() -> str:
    """扩展自报的构建档位。"""
    import e2m2e._integrators as extension

    profile = getattr(extension, "_build_profile_py", None)
    if profile is None:
        raise RuntimeError("扩展缺少 _build_profile_py（需要 ABI v34 及以上），请用 make dev 重建")
    return str(profile())


def _median_time(fn, repeats: int = REPEATS) -> float:
    """预热一次后重复取中位耗时。"""
    fn()
    samples = []
    for _ in range(repeats):
        start = time.perf_counter()
        fn()
        samples.append(time.perf_counter() - start)
    return statistics.median(samples)


def _representative_state() -> list[float]:
    """secular_cislunar 区低偏心率代表点，远离地球再入带。"""
    a_km = 0.35 * C.moon_a_km
    state = elements_to_state(
        a_km,
        0.1,
        math.radians(C.moon_inc_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.raan_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.argp_deg),
        0.0,
        C.earth_gm,
    )
    return [float(v) for v in state]


def _unit_costs(span_s: float, t_eval: list[float]) -> tuple[float, float, float]:
    """返回 (点积分秒, 叶 DA 传播秒, 点积分当量 n_da)。"""
    state = _representative_state()

    def point_call() -> None:
        propagate_geocentric_fate_map_py(
            *MAP_CONFIG,
            span_s,
            True,
            2,
            state,
            POINT_RTOL,
            POINT_MAX_STEP_S,
            None,
        )

    a_km = 0.35 * C.moon_a_km
    edges_a, edges_e = zone_grid(ZONE, DA_CELLS[0] + 1, DA_CELLS[1] + 1, e_min=E_MIN, e_max=E_MAX)
    a_half = 0.5 * (float(edges_a[1]) - float(edges_a[0])) * C.moon_a_km
    e_half = 0.5 * (float(edges_e[1]) - float(edges_e[0]))

    def da_call() -> None:
        a_poly = Da.constant(a_km) + Da.variable(1) * a_half
        e_poly = Da.constant(0.1) + Da.variable(2) * e_half
        initial = elements_to_state_da(
            a_poly,
            e_poly,
            math.radians(C.moon_inc_deg),
            math.radians(ECLIPSE_EPOCH_SCENARIO.raan_deg),
            math.radians(ECLIPSE_EPOCH_SCENARIO.argp_deg),
            0.0,
            C.earth_gm,
        )
        flow = propagate_geocentric_fate_da_with_initial_py(
            *MAP_CONFIG, span_s, t_eval, list(initial), ORDER, STEP_S
        )
        geocentric_fate_criteria_py(*MAP_CONFIG, t_eval, flow["flows"], ORDER)

    t_point = _median_time(point_call)
    da_init_py(ORDER, 2)
    t_da = _median_time(da_call)
    return t_point, t_da, t_da / t_point


def _normalize(axis: np.ndarray, low: float, high: float) -> np.ndarray:
    return (axis - low) / (high - low)


def _boundary_points(labels: np.ndarray, a_norm: np.ndarray, e_norm: np.ndarray) -> np.ndarray:
    """标签不同的相邻格边中点，归一化坐标。"""
    points: list[tuple[float, float]] = []
    n_a, n_e = labels.shape
    for i in range(n_a - 1):
        for j in range(n_e):
            if labels[i, j] != labels[i + 1, j]:
                points.append((0.5 * (a_norm[i] + a_norm[i + 1]), e_norm[j]))
    for i in range(n_a):
        for j in range(n_e - 1):
            if labels[i, j] != labels[i, j + 1]:
                points.append((a_norm[i], 0.5 * (e_norm[j] + e_norm[j + 1])))
    return np.asarray(points, dtype=float).reshape(-1, 2)


def _distance_stats(reference: np.ndarray, method: np.ndarray) -> tuple[float, float]:
    """参考边界点到方法边界点的最近距离中位数与 p90。"""
    if reference.size == 0 or method.size == 0:
        return math.nan, math.nan
    distances, _ = cKDTree(method).query(reference)
    return float(np.median(distances)), float(np.percentile(distances, 90))


def main() -> int:
    span_s = SPAN_YEARS * SECONDS_PER_YEAR
    t_eval = [float(t) for t in np.linspace(0.0, span_s, T_EVAL_POINTS)]
    t_point, t_da, n_da = _unit_costs(span_s, t_eval)
    cells = DA_CELLS[0] * DA_CELLS[1]
    # 每个基础格固定 L 片叶子，ADS 最多调用回调 2L - 1 次。均匀基线按同一
    # 点积分当量反推分辨率，向上取整保证基线预算不小于 DA 成本。
    da_propagations_target = (2 * LEAVES_PER_CELL - 1) * cells
    budget_points = da_propagations_target * n_da
    baseline_na = max(2, math.ceil(math.sqrt(budget_points)))
    baseline_ne = max(2, math.ceil(budget_points / baseline_na))
    baseline_points = baseline_na * baseline_ne
    max_leaves = LEAVES_PER_CELL

    start = time.perf_counter()
    da_map = da_dynamical_map(
        ZONE,
        model=MODEL,
        n_a=DA_CELLS[0],
        n_e=DA_CELLS[1],
        e_min=E_MIN,
        e_max=E_MAX,
        span_years=SPAN_YEARS,
        tolerance=TOLERANCE,
        tolerance_kind=TOLERANCE_KIND,
        max_splits_per_var=MAX_SPLITS_PER_VAR,
        max_leaves=max_leaves,
        order=ORDER,
        step_seconds=STEP_S,
        t_eval_points=T_EVAL_POINTS,
    )
    da_seconds = time.perf_counter() - start

    start = time.perf_counter()
    baseline = dynamical_map(
        ZONE,
        model=MODEL,
        n_a=baseline_na,
        n_e=baseline_ne,
        e_min=E_MIN,
        e_max=E_MAX,
        span_years=SPAN_YEARS,
        stop_on_terminal=False,
    )
    baseline_seconds = time.perf_counter() - start

    ref_na = baseline_na * REFERENCE_FACTOR
    ref_ne = baseline_ne * REFERENCE_FACTOR
    reference = dynamical_map(
        ZONE,
        model=MODEL,
        n_a=ref_na,
        n_e=ref_ne,
        e_min=E_MIN,
        e_max=E_MAX,
        span_years=SPAN_YEARS,
        stop_on_terminal=False,
    )

    a_low, a_high = float(reference.a_over_a_moon[0]), float(reference.a_over_a_moon[-1])
    e_low, e_high = float(reference.e_grid[0]), float(reference.e_grid[-1])
    ref_a_norm = _normalize(reference.a_over_a_moon, a_low, a_high)
    ref_e_norm = _normalize(reference.e_grid, e_low, e_high)
    grid_a, grid_e = np.meshgrid(ref_a_norm, ref_e_norm, indexing="ij")
    query_a = grid_a.ravel()
    query_e = grid_e.ravel()

    reference_labels = reference.fate_ids
    da_labels = np.full(reference_labels.shape, -2, dtype=int)
    da_ybar = np.full(reference_labels.shape, np.nan)
    a_values = a_low + query_a * (a_high - a_low)
    e_values = e_low + query_e * (e_high - e_low)
    for idx, (a_ratio, e_ratio) in enumerate(zip(a_values, e_values, strict=True)):
        i, j = divmod(idx, len(ref_e_norm))
        try:
            label = da_map.fate_pointwise_at(float(a_ratio), float(e_ratio))
            da_labels[i, j] = FATE_LABELS[label]
        except ValueError:
            da_labels[i, j] = -2
        da_ybar[i, j] = da_map.ybar_at(float(a_ratio), float(e_ratio))

    reference_boundary = _boundary_points(reference_labels, ref_a_norm, ref_e_norm)
    baseline_boundary = _boundary_points(
        baseline.fate_ids,
        _normalize(baseline.a_over_a_moon, a_low, a_high),
        _normalize(baseline.e_grid, e_low, e_high),
    )
    fine_na = ref_na * DA_BOUNDARY_REFINE - 1
    fine_ne = ref_ne * DA_BOUNDARY_REFINE - 1
    fine_a_norm = np.linspace(0.0, 1.0, fine_na)
    fine_e_norm = np.linspace(0.0, 1.0, fine_ne)
    fine_labels = np.full((fine_na, fine_ne), -2, dtype=int)
    for i, frac_a in enumerate(fine_a_norm):
        a_ratio = a_low + frac_a * (a_high - a_low)
        for j, frac_e in enumerate(fine_e_norm):
            e_ratio = e_low + frac_e * (e_high - e_low)
            try:
                fine_labels[i, j] = FATE_LABELS[
                    da_map.fate_pointwise_at(float(a_ratio), float(e_ratio))
                ]
            except ValueError:
                fine_labels[i, j] = -2
    da_boundary = _boundary_points(fine_labels, fine_a_norm, fine_e_norm)
    baseline_median, baseline_p90 = _distance_stats(reference_boundary, baseline_boundary)
    da_median, da_p90 = _distance_stats(reference_boundary, da_boundary)
    ratio = da_median / baseline_median if baseline_median > 0.0 else math.nan

    valid = da_labels >= 0
    agreement = (
        float(np.mean(da_labels[valid] == reference_labels[valid])) if valid.any() else math.nan
    )
    finite = np.isfinite(da_ybar) & np.isfinite(reference.ybar_field)
    delta = np.abs(da_ybar[finite] - reference.ybar_field[finite])
    megno_median = float(np.median(delta)) if delta.size else math.nan
    megno_p95 = float(np.percentile(delta, 95)) if delta.size else math.nan
    da_cost_points = da_map.propagations * n_da
    budget_ratio = da_cost_points / baseline_points
    # 成本门槛在构造上只校验 ADS 回调次数不超过 2L - 1 的节点数不变量：
    # 基线分辨率由同一 n_da 反推，n_da 变大会同步放大基线预算。墙钟耗时
    # 记录在 da_seconds / uniform_seconds 两列，不设门槛（机器相关）。
    checks = {
        "cost_ratio": budget_ratio <= 1.0,
        "fate_agreement": agreement >= FATE_AGREEMENT_TARGET,
        "megno_median": megno_median <= MEGNO_MEDIAN_TARGET,
        "megno_p95": megno_p95 <= MEGNO_P95_TARGET,
    }

    rows = [
        ("source", "build_profile", _profile()),
        ("source", "n_star_da_per_point", n_da),
        ("budget", "da_leaves", len(da_map.leaves)),
        ("budget", "da_propagations", da_map.propagations),
        ("budget", "da_max_leaves_per_cell", max_leaves),
        ("budget", "da_seconds", da_seconds),
        ("budget", "da_cost_points", da_cost_points),
        ("budget", "uniform_points", baseline_points),
        ("budget", "uniform_na", baseline_na),
        ("budget", "uniform_ne", baseline_ne),
        ("budget", "uniform_seconds", baseline_seconds),
        ("budget", "cost_ratio", budget_ratio),
        ("boundary", "da_median_norm", da_median),
        ("boundary", "da_p90_norm", da_p90),
        ("boundary", "uniform_median_norm", baseline_median),
        ("boundary", "uniform_p90_norm", baseline_p90),
        ("boundary", "ratio", ratio),
        ("agreement", "fate_rate", agreement),
        ("megno", "median_abs_diff", megno_median),
        ("megno", "p95_abs_diff", megno_p95),
        ("verdict", "cost_pass", checks["cost_ratio"]),
        ("verdict", "fate_pass", checks["fate_agreement"]),
        ("verdict", "megno_median_pass", checks["megno_median"]),
        ("verdict", "megno_p95_pass", checks["megno_p95"]),
        ("verdict", "pass", all(checks.values())),
    ]

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["section", "metric", "value"])
        writer.writerows(rows)

    print(f"build={_profile()} zone={ZONE} model={MODEL} span={SPAN_YEARS} yr")
    print(
        f"n_da={n_da:.2f} 点积分当量  da_leaves={len(da_map.leaves)}  "
        f"da_propagations={da_map.propagations}  预算={baseline_points} 点"
    )
    print(f"成本比（DA 点积分当量 / 均匀点数）{budget_ratio:.3f}")
    print(
        f"边界误差中位（仅报告，门槛见 #858）: DA {da_median:.5f} / "
        f"均匀 {baseline_median:.5f} = {ratio:.3f}"
    )
    print(f"边界误差 p90: DA {da_p90:.5f} / 均匀 {baseline_p90:.5f}")
    print(
        f"共点 fate 一致率 {agreement:.4f}，MEGNO |Delta| 中位 {megno_median:.3e}、"
        f"p95 {megno_p95:.3e}"
    )
    verdicts = "，".join(f"{name}={'通过' if ok else '未通过'}" for name, ok in checks.items())
    print(f"验收项: {verdicts}")
    print(f"结果写入 {OUTPUT}")
    return 0 if all(checks.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
