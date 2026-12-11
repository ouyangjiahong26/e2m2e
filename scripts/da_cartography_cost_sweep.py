"""DA 制图成本换精度的边界定位扫描（issue #858，ADR 0059 谱系）。

与 da_cartography_calibration 的固定叶预算对照不同，本脚本按目标精度找
两侧最低成本：目标精度是边界定位误差（归一化 (a/a_moon, e) 平面中位）的三个
目标值，DA 侧沿 ADS 容差与叶预算阶梯收紧，均匀侧沿分辨率阶梯加密，各取首个
达标的梯级，报告成本比（DA 点当量比均匀点当量）。

步骤（全部常量在模块顶部前置登记）：

1. 单位成本：同一构建、同一步长与阶数下测一次点积分与一次基础格 DA 传播
   的中位耗时，换算点当量 n_da = t_da / t_point。点积分按全窗计时（不开
   终端早停），避免代表点早停低估点秒。折算率只在同一构建、同一机器内可
   比，代表点取制图域带心。
2. 参考网格：只算最细一张，每轴节点数取 REF_FACTOR 除以最细目标
   （4 / 0.01 = 400，即 400×400 节点、每轴 399 个区间，归一步长 1/399，
   约最细目标的四分之一）。全部目标精度的边界距离都量到这张参考上，不再按
   梯级跨步子采样，参考量化成分对各梯级相同。参考与均匀侧逐点积分开终端早停
   （成本按真实用法计），边界点取相邻标签不同的边中点。
3. 均匀侧：分辨率阶梯上取首个边界中位误差不超过目标的梯级，成本按实测墙钟
   折点当量（终端早停的折扣自然计入），格点数另行登记。标签只在自身节点
   上有定义，不另做加密提取。
4. DA 侧：容差与叶预算阶梯逐级全部执行（达标后不提前停），每级的传播数、叶数、
   墙钟与边界中位、p90 逐级落行。达标梯级（首个中位不超过目标的梯级）计成本，
   成本记传播次数乘点当量。DA 边界在与参考同密度的偏置节点网格上由多项式
   求值取标签（节点偏置半个步长，避免与参考边中点重合）。
5. 登记：边界格占比（参考整图）、ADS 叶深分布、共点宿命一致率及其有效点
   数（多项式求值失败的点计入无效分母单列）、MEGNO 差值中位与 p90、DA 下限
   （全部执行阶梯的中位全局最小值及其所在梯级与阶梯序号）。
6. 19 年窗登记：制图域缺省窗下单次 2×2 配置的墙钟与点当量，不进扫描。

墙钟预算由 --budget-hours 控制（默认 5）。参考网格与每个阶梯梯级开工前按
实测单位成本外推，预计超出剩余预算的梯级跳过并在 CSV 记 skipped 行，取舍
写进 summary。结果写 datasets/da_cartography/cost_sweep.csv。构建模式影响
n_da，数值依赖机器，正式扫描先 make dev-release::

    .venv/bin/python scripts/da_cartography_cost_sweep.py
    .venv/Scripts/python.exe scripts/da_cartography_cost_sweep.py

--smoke 用 0.05 年窗与缩小的阶梯验证计算流程，结果写 cost_sweep_smoke.csv，
不作为度量依据。
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics
import time
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from e2m2e.algorithm.spatiography.cartography import (
    ECLIPSE_EPOCH_SCENARIO,
    MAP_ZONE_NAMES,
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

# ---- 前置登记常量（跑扫描前固定） ----
ZONE = "circumlunar_gateway"
MODEL = "em"
E_MIN = 0.0
E_MAX = 0.6
SPAN_YEARS = 1.0
#: 目标精度：边界定位误差（归一化坐标中位）。
TIERS = (0.05, 0.02, 0.01)
#: 参考量化步长 = 最细目标 / REF_FACTOR。DA 提取网格与参考同密度、偏置半步。
REF_FACTOR = 4
ORDER = 2
STEP_S = 3600.0
#: 求值时刻间距（年）。1 年窗 33 点，19 年窗按同间距取点。
T_EVAL_SPACING_YEARS = 1.0 / 32.0
DA_CELLS = (2, 2)
#: DA 阶梯：(relative 容差, 每基础格叶上限)。由松到紧，逐级全部执行。
DA_LADDER = ((1e-2, 8), (1e-3, 16), (1e-4, 32), (1e-5, 64))
MAX_SPLITS_PER_VAR = 8
#: 均匀侧分辨率阶梯（每轴节点数）。
UNIFORM_LADDER = (6, 8, 10, 12, 16, 20, 24, 32, 40, 52, 64, 80, 96, 128, 160, 192)
POINT_RTOL = 1e-9
POINT_MAX_STEP_S = 6.0 * 3600.0
REPEATS = 3
#: 终端早停对逐点积分的平均折扣（外推用，只影响预算判断不影响量测）。
EARLY_STOP_DISCOUNT = 0.7
#: 19 年窗登记配置：与 0.05 年窗标定同容差与叶预算，便于跨窗对照。
REGISTER_SPAN_YEARS = 19.0
REGISTER_TOLERANCE = 1e-2
REGISTER_LEAVES = 8
OUTPUT = Path(__file__).resolve().parents[1] / "datasets" / "da_cartography" / "cost_sweep.csv"
REGISTER_OUTPUT = (
    Path(__file__).resolve().parents[1] / "datasets" / "da_cartography" / "cost_sweep_register.csv"
)
SMOKE_OUTPUT = (
    Path(__file__).resolve().parents[1] / "datasets" / "da_cartography" / "cost_sweep_smoke.csv"
)

SECONDS_PER_YEAR = 365.25 * 86400.0
FATE_LABELS = {name: index for index, name in enumerate(FATE_CLASSES)}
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


def _band() -> tuple[float, float]:
    """制图域的 a/a_moon 带宽（随常数集自洽派生，不硬编码表值）。"""
    from e2m2e.algorithm.spatiography.regions import table4_bands

    bands = table4_bands(C)
    idx = MAP_ZONE_NAMES.index(ZONE)
    return float(bands.lower[idx]), float(bands.upper[idx])


def _profile() -> str:
    """扩展自报的构建模式。"""
    import e2m2e._integrators as extension

    profile = getattr(extension, "_build_profile_py", None)
    if profile is None:
        raise RuntimeError("扩展缺少 _build_profile_py（需要 ABI v34 及以上），请用 make dev 重建")
    return str(profile())


def _t_eval_points(span_years: float) -> int:
    """按登记间距取求值时刻数（含 0 与窗末）。"""
    return max(2, int(round(span_years / T_EVAL_SPACING_YEARS)) + 1)


def _representative_state() -> list[float]:
    """制图域带心代表点（e 取偏心率范围中点）。"""
    lo, hi = _band()
    a_km = 0.5 * (lo + hi) * C.moon_a_km
    state = elements_to_state(
        a_km,
        0.5 * (E_MIN + E_MAX),
        math.radians(C.moon_inc_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.raan_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.argp_deg),
        0.0,
        C.earth_gm,
    )
    return [float(v) for v in state]


def _median_time(fn, repeats: int) -> float:
    """预热一次后重复取中位耗时。"""
    fn()
    samples = []
    for _ in range(repeats):
        start = time.perf_counter()
        fn()
        samples.append(time.perf_counter() - start)
    return statistics.median(samples)


def _unit_costs(span_s: float, t_eval: list[float], repeats: int) -> tuple[float, float, float]:
    """返回 (点积分秒, 叶 DA 传播秒, 点积分当量 n_da)。"""
    state = _representative_state()

    def point_call() -> None:
        propagate_geocentric_fate_map_py(
            *MAP_CONFIG,
            span_s,
            False,
            2,
            state,
            POINT_RTOL,
            POINT_MAX_STEP_S,
            None,
        )

    lo, hi = _band()
    edges_a, edges_e = zone_grid(ZONE, DA_CELLS[0] + 1, DA_CELLS[1] + 1, e_min=E_MIN, e_max=E_MAX)
    a_half = 0.5 * (float(edges_a[1]) - float(edges_a[0])) * C.moon_a_km
    e_half = 0.5 * (float(edges_e[1]) - float(edges_e[0]))

    def da_call() -> None:
        a_poly = Da.constant(0.5 * (lo + hi) * C.moon_a_km) + Da.variable(1) * a_half
        e_poly = Da.constant(0.5 * (E_MIN + E_MAX)) + Da.variable(2) * e_half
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

    t_point = _median_time(point_call, repeats)
    da_init_py(ORDER, 2)
    t_da = _median_time(da_call, repeats)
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


def _boundary_fraction(labels: np.ndarray) -> float:
    """相邻标签相异的边占比（边界主导判据，两方向合计）。"""
    diff_a = labels[:-1, :] != labels[1:, :]
    diff_e = labels[:, :-1] != labels[:, 1:]
    total = diff_a.size + diff_e.size
    return float((diff_a.sum() + diff_e.sum()) / total) if total else math.nan


def _distance_stats(reference: np.ndarray, method: np.ndarray) -> tuple[float, float]:
    """参考边界点到方法边界点的最近距离中位数与 p90。"""
    if reference.size == 0 or method.size == 0:
        return math.nan, math.nan
    distances, _ = cKDTree(method).query(reference)
    return float(np.median(distances)), float(np.percentile(distances, 90))


def _label_grid(
    da_map, a_values: np.ndarray, e_values: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """DA 路径在给定节点上取宿命标签与 MEGNO 均值（失败点 -2 / NaN）。"""
    labels = np.full(a_values.shape, -2, dtype=int)
    ybar = np.full(a_values.shape, np.nan)
    for i, (a_ratio, e_ratio) in enumerate(zip(a_values, e_values, strict=True)):
        try:
            labels[i] = FATE_LABELS[da_map.fate_pointwise_at(float(a_ratio), float(e_ratio))]
        except ValueError:
            labels[i] = -2
        ybar[i] = da_map.ybar_at(float(a_ratio), float(e_ratio))
    return labels, ybar


class _Budget:
    """墙钟预算记录：开工前外推，预计超出剩余预算返回 True。"""

    def __init__(self, hours: float) -> None:
        self.deadline = time.perf_counter() + hours * 3600.0

    def remaining(self) -> float:
        return self.deadline - time.perf_counter()

    def skip(self, projected_seconds: float, label: str) -> bool:
        over = projected_seconds > self.remaining()
        if over:
            print(
                f"[预算] 跳过 {label}：预计 {projected_seconds / 60.0:.0f} 分钟"
                f" > 剩余 {self.remaining() / 60.0:.0f} 分钟"
            )
        return over


def _uniform_ladder_meet(
    tier: float,
    ref_boundary: np.ndarray,
    a_low: float,
    a_high: float,
    e_low: float,
    e_high: float,
    span_years: float,
    ladder: tuple[int, ...],
    t_point: float,
    budget: _Budget,
    tier_key: str,
    rows: list[tuple],
) -> tuple[int, float, float, float]:
    """均匀侧阶梯：返回 (达标 n, 墙钟, 中位, p90)。未达标时 n 为 0。"""
    skipped = 0
    for n in ladder:
        if budget.skip(n * n * t_point * EARLY_STOP_DISCOUNT, f"{tier_key} 均匀 n={n}"):
            skipped += 1
            continue
        start = time.perf_counter()
        grid = dynamical_map(
            ZONE,
            model=MODEL,
            n_a=n,
            n_e=n,
            e_min=E_MIN,
            e_max=E_MAX,
            span_years=span_years,
            stop_on_terminal=True,
        )
        wall = time.perf_counter() - start
        boundary = _boundary_points(
            grid.fate_ids,
            _normalize(grid.a_over_a_moon, a_low, a_high),
            _normalize(grid.e_grid, e_low, e_high),
        )
        median, p90 = _distance_stats(ref_boundary, boundary)
        print(f"  均匀 n={n}: 中位 {median:.5f} p90 {p90:.5f} 墙钟 {wall:.1f}s")
        if median <= tier:
            return n, wall, median, p90
    if skipped:
        rows.append((tier_key, "uniform_skipped_rungs", float(skipped)))
    return 0, math.nan, math.nan, math.nan


def _da_ladder_meet(
    tier: float,
    ref_boundary: np.ndarray,
    ref_labels: np.ndarray,
    ref_ybar: np.ndarray,
    ref_a_norm: np.ndarray,
    ref_e_norm: np.ndarray,
    a_low: float,
    a_high: float,
    e_low: float,
    e_high: float,
    span_years: float,
    t_eval: list[float],
    ladder: tuple[tuple[float, int], ...],
    n_da: float,
    t_da: float,
    budget: _Budget,
    tier_key: str,
    rows: list[tuple],
) -> dict[str, float]:
    """DA 侧阶梯：逐级全部执行并逐级落行，返回达标梯级与登记量。

    达标梯级为首个中位不超过目标的梯级。未达标时 met_rung 为 0，质量登记取
    最后一个执行的梯级。下限相关行由调用方从逐级行聚合。
    """
    cells = DA_CELLS[0] * DA_CELLS[1]
    extract_n = ref_a_norm.size
    extract_ax = (np.arange(extract_n) + 0.5) / extract_n
    grid_a, grid_e = np.meshgrid(extract_ax, extract_ax, indexing="ij")
    extract_av = a_low + grid_a.ravel() * (a_high - a_low)
    extract_ev = e_low + grid_e.ravel() * (e_high - e_low)
    best: dict[str, float] = {
        "met_rung": 0.0,
        "tolerance": math.nan,
        "max_leaves": math.nan,
        "wall_seconds": math.nan,
        "cost_points": math.nan,
        "median": math.nan,
        "p90": math.nan,
        "leaves": math.nan,
        "max_depth": math.nan,
        "mean_depth": math.nan,
        "mixed_fraction": math.nan,
        "fate_rate": math.nan,
        "fate_valid_points": math.nan,
        "fate_invalid_points": math.nan,
        "megno_median": math.nan,
        "megno_p90": math.nan,
    }
    skipped = 0
    chosen = None
    met = False
    for rung, (tol, leaves) in enumerate(ladder, start=1):
        if budget.skip((2 * leaves - 1) * cells * t_da, f"{tier_key} DA 阶梯第 {rung} 梯级"):
            skipped += 1
            continue
        start = time.perf_counter()
        da_map = da_dynamical_map(
            ZONE,
            model=MODEL,
            n_a=DA_CELLS[0],
            n_e=DA_CELLS[1],
            e_min=E_MIN,
            e_max=E_MAX,
            span_years=span_years,
            tolerance=tol,
            tolerance_kind="relative",
            max_splits_per_var=MAX_SPLITS_PER_VAR,
            max_leaves=leaves,
            order=ORDER,
            step_seconds=STEP_S,
            t_eval_points=len(t_eval),
        )
        wall = time.perf_counter() - start
        fine_labels, _ = _label_grid(da_map, extract_av, extract_ev)
        boundary = _boundary_points(
            fine_labels.reshape(extract_n, extract_n), extract_ax, extract_ax
        )
        median, p90 = _distance_stats(ref_boundary, boundary)
        rows.extend(
            [
                (tier_key, f"da_rung{rung}_median", median),
                (tier_key, f"da_rung{rung}_p90", p90),
                (tier_key, f"da_rung{rung}_propagations", float(da_map.propagations)),
                (tier_key, f"da_rung{rung}_leaves", float(len(da_map.leaves))),
                (tier_key, f"da_rung{rung}_wall_seconds", wall),
            ]
        )
        print(
            f"  DA 第 {rung} 梯级 tol={tol:g} leaves<={leaves}: 中位 {median:.5f} "
            f"p90 {p90:.5f} 叶 {len(da_map.leaves)} 传播 {da_map.propagations} "
            f"墙钟 {wall:.1f}s"
        )
        if not met and median <= tier:
            met = True
            chosen = (rung, tol, leaves, wall, median, p90, da_map)
        elif not met:
            chosen = (rung, tol, leaves, wall, median, p90, da_map)
    if skipped:
        rows.append((tier_key, "da_skipped_rungs", float(skipped)))
    if chosen is None:
        return best
    rung, tol, leaves, wall, median, p90, da_map = chosen
    depths = [leaf.depth[0] + leaf.depth[1] for leaf in da_map.leaves]
    mixed = float(np.mean([leaf.mixed_fate for leaf in da_map.leaves]))
    grid_a, grid_e = np.meshgrid(ref_a_norm, ref_e_norm, indexing="ij")
    flat_a = grid_a.ravel()
    flat_e = grid_e.ravel()
    da_labels, da_ybar = _label_grid(
        da_map,
        a_low + flat_a * (a_high - a_low),
        e_low + flat_e * (e_high - e_low),
    )
    da_labels = da_labels.reshape(ref_labels.shape)
    da_ybar = da_ybar.reshape(ref_labels.shape)
    valid = da_labels >= 0
    agreement = float(np.mean(da_labels[valid] == ref_labels[valid])) if valid.any() else math.nan
    finite = np.isfinite(da_ybar) & np.isfinite(ref_ybar)
    delta = np.abs(da_ybar[finite] - ref_ybar[finite])
    best.update(
        met_rung=float(rung) if met else 0.0,
        tolerance=tol,
        max_leaves=float(leaves),
        wall_seconds=wall,
        cost_points=da_map.propagations * n_da,
        median=median,
        p90=p90,
        leaves=float(len(da_map.leaves)),
        max_depth=float(max(depths)),
        mean_depth=float(np.mean(depths)),
        mixed_fraction=mixed,
        fate_rate=agreement,
        fate_valid_points=float(valid.sum()),
        fate_invalid_points=float((~valid).sum()),
        megno_median=float(np.median(delta)) if delta.size else math.nan,
        megno_p90=float(np.percentile(delta, 90)) if delta.size else math.nan,
    )
    return best


def _register_19yr(rows: list[tuple], budget: _Budget) -> None:
    """19 年窗单次 2×2 登记配置的墙钟与点当量，按实测单位成本做预算外推。"""
    span_s = REGISTER_SPAN_YEARS * SECONDS_PER_YEAR
    t_eval = [float(t) for t in np.linspace(0.0, span_s, _t_eval_points(REGISTER_SPAN_YEARS))]
    t_point, t_da, n_da = _unit_costs(span_s, t_eval, 2)
    projected = (2 * REGISTER_LEAVES - 1) * DA_CELLS[0] * DA_CELLS[1] * t_da
    if budget.skip(projected, "19 年窗登记"):
        rows.append(("register_19yr", "skipped", 1.0))
        return
    start = time.perf_counter()
    da_map = da_dynamical_map(
        ZONE,
        model=MODEL,
        n_a=DA_CELLS[0],
        n_e=DA_CELLS[1],
        e_min=E_MIN,
        e_max=E_MAX,
        span_years=REGISTER_SPAN_YEARS,
        tolerance=REGISTER_TOLERANCE,
        tolerance_kind="relative",
        max_splits_per_var=MAX_SPLITS_PER_VAR,
        max_leaves=REGISTER_LEAVES,
        order=ORDER,
        step_seconds=STEP_S,
        t_eval_points=len(t_eval),
    )
    wall = time.perf_counter() - start
    start = time.perf_counter()
    uniform = dynamical_map(
        ZONE,
        model=MODEL,
        n_a=DA_CELLS[0] + 1,
        n_e=DA_CELLS[1] + 1,
        e_min=E_MIN,
        e_max=E_MAX,
        span_years=REGISTER_SPAN_YEARS,
        stop_on_terminal=True,
    )
    uniform_wall = time.perf_counter() - start
    rows.extend(
        [
            ("register_19yr", "n_star_da_per_point", n_da),
            ("register_19yr", "point_seconds", t_point),
            ("register_19yr", "da_leaf_seconds", t_da),
            ("register_19yr", "da_propagations", float(da_map.propagations)),
            ("register_19yr", "da_wall_seconds", wall),
            ("register_19yr", "da_cost_points", da_map.propagations * n_da),
            ("register_19yr", "uniform_wall_seconds", uniform_wall),
            ("register_19yr", "uniform_points", float(uniform.fate_ids.size)),
        ]
    )
    print(
        f"19 年窗登记: DA {da_map.propagations} 次传播 {wall / 60.0:.1f} 分钟"
        f"（{da_map.propagations * n_da:.0f} 点当量），均匀 {uniform.fate_ids.size} 点"
        f" {uniform_wall:.1f}s"
    )


def _write(output: Path, rows: list[tuple]) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["tier", "metric", "value"])
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="DA 制图成本换精度扫描（issue #858）")
    parser.add_argument("--budget-hours", type=float, default=5.0, help="扫描总墙钟预算（小时）")
    parser.add_argument("--smoke", action="store_true", help="0.05 年窗缩小阶梯，只验计算流程")
    parser.add_argument("--skip-registration", action="store_true", help="跳过 19 年窗登记")
    parser.add_argument(
        "--register-only",
        action="store_true",
        help="只跑 19 年窗登记，结果另写 cost_sweep_register.csv",
    )
    parser.add_argument("--output", type=Path, default=None, help="结果 CSV 路径")
    args = parser.parse_args(argv)

    span_years = 0.05 if args.smoke else SPAN_YEARS
    tiers: tuple[float, ...] = (0.05,) if args.smoke else TIERS
    da_ladder: tuple[tuple[float, int], ...] = ((1e-2, 8),) if args.smoke else DA_LADDER
    uniform_ladder: tuple[int, ...] = (6, 8, 10) if args.smoke else UNIFORM_LADDER
    ref_n = 80 if args.smoke else max(2, int(round(REF_FACTOR / min(tiers))))
    output = args.output or (
        SMOKE_OUTPUT if args.smoke else REGISTER_OUTPUT if args.register_only else OUTPUT
    )

    budget = _Budget(args.budget_hours)
    t_eval = [
        float(t)
        for t in np.linspace(0.0, span_years * SECONDS_PER_YEAR, _t_eval_points(span_years))
    ]
    print(f"build={_profile()} zone={ZONE} model={MODEL} span={span_years} yr tiers={tiers}")
    t_point, t_da, n_da = _unit_costs(span_years * SECONDS_PER_YEAR, t_eval, REPEATS)
    print(f"n_da={n_da:.2f} 点积分当量（点 {t_point:.4f}s，叶 DA {t_da:.3f}s）")
    rows: list[tuple] = [
        ("source", "build_profile", _profile()),
        ("source", "zone", ZONE),
        ("source", "span_years", span_years),
        ("source", "n_star_da_per_point", n_da),
        ("source", "point_seconds", t_point),
        ("source", "da_leaf_seconds", t_da),
        ("source", "reference_n", float(ref_n)),
    ]

    if args.register_only:
        _register_19yr(rows, budget)
        _write(output, rows)
        return 0

    if budget.skip(ref_n * ref_n * t_point * EARLY_STOP_DISCOUNT, f"参考网格 {ref_n}×{ref_n}"):
        print("参考网格超预算，扫描无法进行，调大 --budget-hours 或放宽目标精度")
        return 1
    start = time.perf_counter()
    reference = dynamical_map(
        ZONE,
        model=MODEL,
        n_a=ref_n,
        n_e=ref_n,
        e_min=E_MIN,
        e_max=E_MAX,
        span_years=span_years,
        stop_on_terminal=True,
    )
    ref_wall = time.perf_counter() - start
    a_low = float(reference.a_over_a_moon[0])
    a_high = float(reference.a_over_a_moon[-1])
    e_low = float(reference.e_grid[0])
    e_high = float(reference.e_grid[-1])
    ref_a_norm = _normalize(reference.a_over_a_moon, a_low, a_high)
    ref_e_norm = _normalize(reference.e_grid, e_low, e_high)
    ref_boundary = _boundary_points(reference.fate_ids, ref_a_norm, ref_e_norm)
    boundary_fraction = _boundary_fraction(reference.fate_ids)
    print(
        f"参考网格 {ref_n}×{ref_n} 完成 {ref_wall / 60.0:.1f} 分钟，"
        f"边界格占比 {boundary_fraction:.4f}，边界点 {ref_boundary.shape[0]}"
    )
    rows.extend(
        [
            ("source", "reference_wall_seconds", ref_wall),
            ("source", "boundary_fraction", boundary_fraction),
        ]
    )

    for tier in tiers:
        tier_key = f"tier_{tier:g}"
        print(f"目标 {tier:g}: 共用参考边界点 {ref_boundary.shape[0]}")
        u_n, u_wall, u_median, u_p90 = _uniform_ladder_meet(
            tier,
            ref_boundary,
            a_low,
            a_high,
            e_low,
            e_high,
            span_years,
            uniform_ladder,
            t_point,
            budget,
            tier_key,
            rows,
        )
        u_cost = u_wall / t_point if u_n else math.nan
        rows.extend(
            [
                (tier_key, "uniform_met_n", float(u_n)),
                (tier_key, "uniform_points", float(u_n * u_n) if u_n else math.nan),
                (tier_key, "uniform_wall_seconds", u_wall),
                (tier_key, "uniform_cost_points", u_cost),
                (tier_key, "uniform_median_norm", u_median),
                (tier_key, "uniform_p90_norm", u_p90),
            ]
        )
        da = _da_ladder_meet(
            tier,
            ref_boundary,
            reference.fate_ids,
            reference.ybar_field,
            ref_a_norm,
            ref_e_norm,
            a_low,
            a_high,
            e_low,
            e_high,
            span_years,
            t_eval,
            da_ladder,
            n_da,
            t_da,
            budget,
            tier_key,
            rows,
        )
        cost_ratio = (
            da["cost_points"] / u_cost
            if u_n and math.isfinite(da["cost_points"]) and math.isfinite(u_cost)
            else math.nan
        )
        rows.extend(
            [
                (tier_key, "da_met_rung", da["met_rung"]),
                (tier_key, "da_tolerance", da["tolerance"]),
                (tier_key, "da_max_leaves", da["max_leaves"]),
                (tier_key, "da_leaves", da["leaves"]),
                (tier_key, "da_propagation_cost_points", da["cost_points"]),
                (tier_key, "da_wall_seconds", da["wall_seconds"]),
                (tier_key, "da_median_norm", da["median"]),
                (tier_key, "da_p90_norm", da["p90"]),
                (tier_key, "da_max_depth", da["max_depth"]),
                (tier_key, "da_mean_depth", da["mean_depth"]),
                (tier_key, "da_mixed_leaf_fraction", da["mixed_fraction"]),
                (tier_key, "fate_rate", da["fate_rate"]),
                (tier_key, "fate_valid_points", da["fate_valid_points"]),
                (tier_key, "fate_invalid_points", da["fate_invalid_points"]),
                (tier_key, "megno_median_abs_diff", da["megno_median"]),
                (tier_key, "megno_p90_abs_diff", da["megno_p90"]),
                (tier_key, "cost_ratio", cost_ratio),
            ]
        )
        print(
            f"目标 {tier:g}: 均匀达标 n={u_n}（{u_cost:.0f} 点当量），DA 达标阶梯 "
            f"{da['met_rung']:.0f}（{da['cost_points']:.0f} 点当量），成本比 {cost_ratio:.3f}"
        )

    da_floor = min(
        (
            (row[0], row[1], row[2])
            for row in rows
            if row[1].startswith("da_rung") and row[1].endswith("_median")
        ),
        key=lambda item: item[2] if math.isfinite(item[2]) else math.inf,
        default=None,
    )
    if da_floor is not None:
        rows.extend(
            [
                ("da_floor", "median_norm", da_floor[2]),
                ("da_floor", "tier", float(da_floor[0].removeprefix("tier_"))),
                (
                    "da_floor",
                    "rung",
                    float(da_floor[1].removeprefix("da_rung").removesuffix("_median")),
                ),
            ]
        )
        print(
            f"DA 下限（全部执行阶梯中位全局最小）: {da_floor[2]:.5f}"
            f"（{da_floor[0]} 第 {da_floor[1].removesuffix('_median').removeprefix('da_rung')} "
            f"梯级）"
        )

    if not args.skip_registration and not args.smoke:
        _register_19yr(rows, budget)

    _write(output, rows)
    print(f"结果写入 {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
