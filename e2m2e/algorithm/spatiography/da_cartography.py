"""DA 制图路径：格内多项式流与 ADS 自适应分裂（issue #788，ADR 0059）。

点网格制图逐格积分，流域边界的分辨率受预算线性约束。本模块把每个 ADS
子盒中心的初值写成 (a, e) 两变量的多项式，用 #826 的地心 EM/EMS 宿命 DA
流传播一次得到该子盒内任意点的状态、MEGNO 与宿命判据，再由 dace-rs 的 ADS
驱动器（#787 的 ``da_ads_split``）按诊断量容差递归分裂。边界格因判据函数
在盒内跨零而持续加密，光滑内部格在容差满足后收叶。每个待判子盒各传播一次，
一个基础格共 ``2L - 1`` 次（L 为叶子数），不是每基础格一次。

分裂目标是四个量：各求值时刻的 MEGNO 均值多项式，以及同一批时刻上的
再入、撞月、逃逸判据函数多项式。容差缺省用相对定义，判据在零附近时相对
包围宽度不会随分裂单调收敛，于是边界格自然被推到深度或叶子预算上限。

每个叶子记录中心点的宿命与 MEGNO 均值、加密深度、判据包围与达标情况。
宿命标签取自 :data:`~e2m2e.algorithm.spatiography.fate.FATE_CLASSES`。
判据在格内不一致的叶子标为 mixed，不强行赋单一标签。

DA 上下文是进程级全局状态，本模块在入口处调用 ``da_init_py(order, 2)``
重建为两变量上下文，并把当前线程截断阶设到 ``order``。调用方不应在同一个
进程里与自己的 DA 对象混用。
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from ...integrators import (
    Da,
    da_ads_split,
    da_init_py,
    da_set_truncation_order_py,
    evaluate_geocentric_fate_da_at_py,
    geocentric_fate_criteria_py,
    propagate_geocentric_fate_da_with_initial_py,
    require_rust_extension,
)
from ...status import ConvergenceState, FailureCause, ResultStatus
from .cartography import (
    _ZONE_DIAGNOSTIC_FOCUS,
    _ZONE_SPAN_YEARS,
    ECLIPSE_EPOCH_SCENARIO,
    MAP_ZONE_NAMES,
    Scenario,
    zone_grid,
)
from .constants import PRIMER_DEFAULTS, PrimerConstants
from .fate import FATE_CLASSES, FateDiagnostics, FateThresholds, classify_fate
from .scales import hill_radius_earth, hill_radius_moon

__all__ = ["DaMapLeaf", "DaMapResult", "da_dynamical_map", "elements_to_state_da"]

#: 秒 / 年（与制图侧定义一致）。
_SECONDS_PER_YEAR = 365.25 * 86400.0

#: 秒 / 天。
_SECONDS_PER_DAY = 86400.0


def _solve_kepler_da(mean_anom_rad: float, ecc: Any) -> Any:
    """在 DA 算术下解 Kepler 方程 ``E - e·sin E = M``（牛顿迭代）。

    收敛判据只看常数部分的残差。e < 1 时迭代在多项式系数上同样收缩，
    60 次上限覆盖本仓库制图域的偏心率范围。
    """
    ecc_anom = Da.constant(mean_anom_rad)
    for _ in range(60):
        residual = ecc_anom - ecc * ecc_anom.sin() - mean_anom_rad
        if abs(residual.cons()) < 1e-14:
            break
        ecc_anom = ecc_anom - residual / (Da.constant(1.0) - ecc * ecc_anom.cos())
    return ecc_anom


def elements_to_state_da(
    a_km: Any,
    ecc: Any,
    inc_rad: float,
    raan_rad: float,
    argp_rad: float,
    mean_anom_rad: float,
    gm_km3_s2: float,
) -> tuple[Any, ...]:
    """经典根数到地心惯性态的 DA 版本（处理方式与 ``elements_to_state`` 相同）。

    只有半长轴与偏心率为 ``Da``，倾角、升交点、近点幅角与平近点角取常数。
    Kepler 方程按牛顿迭代在 DA 算术下求解，其余代数恒等式逐项转写浮点版。

    Returns:
        六元组，位置三分量在前，速度三分量在后。

    调用前须先 ``da_init_py(order, nvars)`` 建好上下文，变量编号沿用调用方
    当前上下文中的 1 基编号。

    Raises:
        RustExtensionUnavailableError: Rust 扩展缺失或 ``Da`` 符号不可用。
    """
    require_rust_extension("Da")
    e_anom = _solve_kepler_da(mean_anom_rad, ecc)
    cos_e = e_anom.cos()
    sin_e = e_anom.sin()
    one_minus = Da.constant(1.0) - ecc * cos_e
    r_km = a_km * one_minus
    cos_f = (cos_e - ecc) / one_minus
    sin_f = (Da.constant(1.0) - ecc * ecc).sqrt() * sin_e / one_minus
    p_km = a_km * (Da.constant(1.0) - ecc * ecc)
    v_factor = (Da.constant(gm_km3_s2) / p_km).sqrt()

    x_p = r_km * cos_f
    y_p = r_km * sin_f
    vx_p = -(v_factor * sin_f)
    vy_p = v_factor * (ecc + cos_f)

    (so, co), (si, ci), (sw, cw) = (
        (math.sin(raan_rad), math.cos(raan_rad)),
        (math.sin(inc_rad), math.cos(inc_rad)),
        (math.sin(argp_rad), math.cos(argp_rad)),
    )
    r11, r12 = co * cw - so * sw * ci, -co * sw - so * cw * ci
    r21, r22 = so * cw + co * sw * ci, -so * sw + co * cw * ci
    r31, r32 = sw * si, cw * si
    return (
        x_p * r11 + y_p * r12,
        x_p * r21 + y_p * r22,
        x_p * r31 + y_p * r32,
        vx_p * r11 + vy_p * r12,
        vx_p * r21 + vy_p * r22,
        vx_p * r31 + vy_p * r32,
    )


@dataclass(frozen=True)
class DaMapLeaf:
    """DA 制图的一片叶子（基础格内的一次 ADS 收叶）。

    Attributes:
        cell: 基础格的 (a 索引, e 索引)。
        a_center / e_center: 叶中心（a/a_moon 与偏心率）。
        a_half_width / e_half_width: 叶半宽。
        depth: 两轴各自的二分次数。
        ybar: 叶中心的 MEGNO 均值。初值近点入地时为 NaN，处理方式与点网格一致。
        ybar_bounds: 末次求值时刻 MEGNO 均值多项式在叶上的保守包围。
        fate: 宿命标签，取自 :data:`FATE_CLASSES`。传播失败的叶子为 None。
        t_escape_years: 首次逃逸时刻，年，未逃逸为 NaN。
        mixed_fate: 至少一个判据在某个求值时刻于叶内跨零。
        criteria: 再入、撞月、逃逸三个判据在全部求值时刻上的聚合状态
            （met 表示整盒满足 g <= 0，unmet 表示整盒 g > 0）。
        met: ADS 报告的目标分量全部满足容差。
        unmet_targets: 未满足容差的目标分量下标。布局为前 ``n_times`` 个是
            各求值时刻的 MEGNO 均值，其后每时刻依次是再入、撞月、逃逸判据，
            下标 ``n_times + 3 * k + c`` 对应第 ``k`` 个时刻的第 ``c`` 个判据。
        error: 传播或分裂失败的原因，正常叶子为 None。
        _ybar_poly: 末次求值时刻的 MEGNO 均值多项式，供叶内求值。
    """

    cell: tuple[int, int]
    a_center: float
    e_center: float
    a_half_width: float
    e_half_width: float
    depth: tuple[int, int]
    ybar: float
    ybar_bounds: tuple[float, float]
    fate: str | None
    t_escape_years: float
    mixed_fate: bool
    criteria: tuple[str, str, str]
    met: bool
    unmet_targets: tuple[int, ...]
    error: str | None = None
    _ybar_poly: Any = field(default=None, repr=False, compare=False)
    _flows: Any = field(default=None, repr=False, compare=False)
    _megno: Any = field(default=None, repr=False, compare=False)
    _megno_mean: Any = field(default=None, repr=False, compare=False)


@dataclass(frozen=True)
class DaMapResult:
    """DA 制图结果：基础网格加逐叶分裂元数据。

    Attributes:
        zone / model: 制图域与模型（"em" / "ems"）。
        a_over_a_moon / e_grid: 基础网格边界（长度分别为 n_a + 1、n_e + 1）。
        leaves: 全部叶子。
        span_years / thresholds / scenario / diagnostic_focus: 回显。
        status / cause / message: 结果状态。任一基础格传播失败时为 FAILED。
        tolerance / tolerance_kind / max_splits_per_var / max_leaves: 分裂配置回显。
        order / step_seconds / t_eval_seconds: 数值配置回显。
        propagations: ADS 回调实际执行的传播次数（按节点计，不只按叶子计）。
        dispatch_config / span_seconds / earth_radius_km / moon_a_km: 点求值与
            再入判据所需的内部分派参数。
    """

    zone: str
    model: str
    a_over_a_moon: np.ndarray
    e_grid: np.ndarray
    leaves: tuple[DaMapLeaf, ...]
    span_years: float
    thresholds: FateThresholds
    scenario: Scenario
    diagnostic_focus: str
    status: ConvergenceState
    cause: FailureCause
    message: str
    tolerance: float
    tolerance_kind: str
    max_splits_per_var: int
    max_leaves: int
    order: int
    step_seconds: float
    t_eval_seconds: tuple[float, ...]
    dispatch_config: tuple[Any, ...] = field(repr=False, compare=False)
    span_seconds: float = 0.0
    earth_radius_km: float = 0.0
    moon_a_km: float = 0.0
    propagations: int = 0
    _leaf_index: dict[tuple[int, int], tuple[DaMapLeaf, ...]] = field(
        init=False, repr=False, compare=False, default_factory=dict
    )

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)
        index: dict[tuple[int, int], list[DaMapLeaf]] = {}
        for leaf in self.leaves:
            index.setdefault(leaf.cell, []).append(leaf)
        object.__setattr__(self, "_leaf_index", {key: tuple(value) for key, value in index.items()})

    @property
    def cells(self) -> int:
        """基础格数。"""
        return (len(self.a_over_a_moon) - 1) * (len(self.e_grid) - 1)

    def leaves_of(self, cell: tuple[int, int]) -> tuple[DaMapLeaf, ...]:
        """某个基础格内的叶子（ADS 的确定性叶序）。"""
        return self._leaf_index.get(cell, ())

    def leaf_at(self, a_ratio: float, e_ratio: float) -> DaMapLeaf:
        """包含给定 (a/a_moon, e) 的叶子。"""
        if (
            a_ratio < self.a_over_a_moon[0]
            or a_ratio > self.a_over_a_moon[-1]
            or e_ratio < self.e_grid[0]
            or e_ratio > self.e_grid[-1]
        ):
            raise ValueError(f"点 ({a_ratio}, {e_ratio}) 不在制图域内")
        ia = int(np.searchsorted(self.a_over_a_moon, a_ratio, side="right") - 1)
        ie = int(np.searchsorted(self.e_grid, e_ratio, side="right") - 1)
        ia = min(max(ia, 0), len(self.a_over_a_moon) - 2)
        ie = min(max(ie, 0), len(self.e_grid) - 2)
        for leaf in self.leaves_of((ia, ie)):
            a_tol = 1e-12 * max(abs(leaf.a_center), leaf.a_half_width) + 1e-15
            e_tol = 1e-12 * max(abs(leaf.e_center), leaf.e_half_width) + 1e-15
            if (
                abs(a_ratio - leaf.a_center) <= leaf.a_half_width + a_tol
                and abs(e_ratio - leaf.e_center) <= leaf.e_half_width + e_tol
            ):
                return leaf
        raise ValueError(f"点 ({a_ratio}, {e_ratio}) 未落入任何叶子")

    def fate_at(self, a_ratio: float, e_ratio: float) -> str | None:
        """给定点的宿命标签（取所在叶子的标签，不做多项式求值）。"""
        return self.leaf_at(a_ratio, e_ratio).fate

    def ybar_at(self, a_ratio: float, e_ratio: float) -> float:
        """给定点的 MEGNO 均值（末次求值时刻的多项式求值）。

        初值近点低于地表时返回 NaN，处理方式与点网格一致。
        """
        if a_ratio * self.moon_a_km * (1.0 - e_ratio) <= self.earth_radius_km:
            return math.nan
        leaf = self.leaf_at(a_ratio, e_ratio)
        if leaf._ybar_poly is None:
            return math.nan
        u_a = (a_ratio - leaf.a_center) / leaf.a_half_width
        u_e = (e_ratio - leaf.e_center) / leaf.e_half_width
        return float(leaf._ybar_poly.eval([u_a, u_e]))

    def verdict_at(self, a_ratio: float, e_ratio: float) -> dict[str, Any]:
        """在给定点求值所在叶的多项式流，返回宿命判定字典。

        求值点用叶内归一化坐标，坐标范围 ``[-1, 1]``。叶内求值不重新传播，
        精度受截断阶与叶尺寸约束。
        """
        leaf = self.leaf_at(a_ratio, e_ratio)
        if leaf._flows is None:
            raise ValueError(f"叶 ({leaf.a_center}, {leaf.e_center}) 没有可求值的多项式流")
        u_a = (a_ratio - leaf.a_center) / leaf.a_half_width
        u_e = (e_ratio - leaf.e_center) / leaf.e_half_width
        return evaluate_geocentric_fate_da_at_py(
            *self.dispatch_config,
            list(self.t_eval_seconds),
            list(leaf._flows),
            list(leaf._megno),
            list(leaf._megno_mean),
            [u_a, u_e],
        )

    def fate_pointwise_at(self, a_ratio: float, e_ratio: float) -> str:
        """给定点的宿命标签（叶内多项式求值，不是叶中心标签）。"""
        verdict = self.verdict_at(a_ratio, e_ratio)
        fate, _ = _classify_verdict(
            verdict,
            a_ratio=a_ratio,
            e_ratio=e_ratio,
            earth_radius_km=self.earth_radius_km,
            moon_a_km=self.moon_a_km,
            thresholds=self.thresholds,
            span_s=self.span_seconds,
        )
        return fate

    def fate_fractions(self) -> dict[str, float]:
        """各类宿命按叶子数计的占比（0–1）。"""
        total = len(self.leaves)
        if total == 0:
            return dict.fromkeys(FATE_CLASSES, 0.0)
        counts = dict.fromkeys(FATE_CLASSES, 0)
        for leaf in self.leaves:
            if leaf.fate is not None:
                counts[leaf.fate] += 1
        return {name: count / total for name, count in counts.items()}


def _seconds_to_days(value: float | None) -> float | None:
    """秒转天，None 原样返回。"""
    return None if value is None else float(value) / _SECONDS_PER_DAY


def _violates(lo: float, hi: float, tolerance: float, kind: str) -> bool:
    """复现 ADS 的容差判据：分量包围宽度是否超过容差。"""
    width = hi - lo
    if kind == "absolute":
        return width > tolerance
    scale = max(abs(lo), abs(hi))
    return width > tolerance * scale


def _criterion_status(bounds: list[tuple[float, float]]) -> str:
    """把一串时刻上的判据包围聚合为 met / unmet / mixed。"""
    if all(hi <= 0.0 for _, hi in bounds):
        return "met"
    if all(lo > 0.0 for lo, _ in bounds):
        return "unmet"
    return "mixed"


def _classify_verdict(
    verdict: dict[str, Any],
    *,
    a_ratio: float,
    e_ratio: float,
    earth_radius_km: float,
    moon_a_km: float,
    thresholds: FateThresholds,
    span_s: float,
) -> tuple[str, float]:
    """按点判据结果给出宿命标签与 MEGNO 均值。

    初值近点低于地表时按制图侧的约定直接判再入并返回 NaN 的 MEGNO 均值。
    """
    perigee_km = a_ratio * moon_a_km * (1.0 - e_ratio)
    if perigee_km <= earth_radius_km:
        return "earth_reentry", math.nan
    diagnostics = FateDiagnostics(
        escaped=bool(verdict["escaped"]),
        t_escape_days=_seconds_to_days(verdict["t_escape_s"]),
        earth_reentry=bool(verdict["reentry"]),
        t_reentry_days=_seconds_to_days(verdict["t_reentry_s"]),
        moon_impact=bool(verdict["impact"]),
        t_impact_days=_seconds_to_days(verdict["t_impact_s"]),
        min_geocentric_km=math.nan,
        min_selenocentric_km=math.nan,
        moon_hill_entries=0,
        span_days=span_s / _SECONDS_PER_DAY,
    )
    ybar = float(verdict["megno_mean"][-1])
    fate, _, _, _ = classify_fate(diagnostics, ybar, thresholds)
    return fate, ybar


def _leaf_from_ads(
    leaf: Any,
    *,
    cell: tuple[int, int],
    cache: dict[tuple[float, float, float, float], tuple[dict[str, Any], list[Any]]],
    config: tuple[Any, ...],
    span_s: float,
    t_eval: list[float],
    tolerance: float,
    tolerance_kind: str,
    thresholds: FateThresholds,
    base_half: tuple[float, float],
    earth_radius_km: float,
    moon_a_km: float,
) -> DaMapLeaf:
    """把一个 ADS 叶子整理成 :class:`DaMapLeaf`。"""
    key = (leaf.center[0], leaf.center[1], leaf.half_width[0], leaf.half_width[1])
    cached = cache.get(key)
    if cached is None:
        return DaMapLeaf(
            cell=cell,
            a_center=float(leaf.center[0]),
            e_center=float(leaf.center[1]),
            a_half_width=float(leaf.half_width[0]),
            e_half_width=float(leaf.half_width[1]),
            depth=(0, 0),
            ybar=math.nan,
            ybar_bounds=(math.nan, math.nan),
            fate=None,
            t_escape_years=math.nan,
            mixed_fate=False,
            criteria=("mixed", "mixed", "mixed"),
            met=False,
            unmet_targets=(),
            error="ADS 叶子在传播缓存中缺失",
        )

    prop, _criteria_polys = cached
    n_times = len(t_eval)
    unmet = tuple(
        i for i, (lo, hi) in enumerate(leaf.bounds) if _violates(lo, hi, tolerance, tolerance_kind)
    )
    criteria: list[str] = []
    for c in range(3):
        boxes = [leaf.bounds[n_times + 3 * k + c] for k in range(n_times)]
        criteria.append(_criterion_status(boxes))
    # 叶内跨零：判据在某个求值时刻的包围同时含正负。跨时刻换侧（例如早期
    # 整盒触发、晚段整盒不触发）不算盒内不一致。
    mixed = any(lo < 0.0 < hi for lo, hi in leaf.bounds[n_times:])

    depth = (
        round(math.log2(base_half[0] / max(leaf.half_width[0], 1e-300))),
        round(math.log2(base_half[1] / max(leaf.half_width[1], 1e-300))),
    )

    verdict = evaluate_geocentric_fate_da_at_py(
        *config,
        t_eval,
        prop["flows"],
        prop["megno"],
        prop["megno_mean"],
        [0.0, 0.0],
    )
    fate, ybar = _classify_verdict(
        verdict,
        a_ratio=float(leaf.center[0]),
        e_ratio=float(leaf.center[1]),
        earth_radius_km=earth_radius_km,
        moon_a_km=moon_a_km,
        thresholds=thresholds,
        span_s=span_s,
    )

    t_escape_years = (
        math.nan
        if verdict["t_escape_s"] is None
        else float(verdict["t_escape_s"]) / _SECONDS_PER_YEAR
    )
    ybar_bounds = leaf.bounds[n_times - 1]
    return DaMapLeaf(
        cell=cell,
        a_center=float(leaf.center[0]),
        e_center=float(leaf.center[1]),
        a_half_width=float(leaf.half_width[0]),
        e_half_width=float(leaf.half_width[1]),
        depth=depth,
        ybar=ybar,
        ybar_bounds=(float(ybar_bounds[0]), float(ybar_bounds[1])),
        fate=fate,
        t_escape_years=t_escape_years,
        mixed_fate=mixed,
        criteria=(criteria[0], criteria[1], criteria[2]),
        met=bool(leaf.met),
        unmet_targets=unmet,
        _ybar_poly=prop["megno_mean"][-1],
        _flows=prop["flows"],
        _megno=prop["megno"],
        _megno_mean=prop["megno_mean"],
    )


def da_dynamical_map(
    zone: str,
    *,
    model: str = "em",
    n_a: int = 12,
    n_e: int = 8,
    e_min: float = 0.0,
    e_max: float = 0.9,
    span_years: float | None = None,
    thresholds: FateThresholds | None = None,
    tolerance: float = 1e-3,
    tolerance_kind: str = "relative",
    max_splits_per_var: int = 8,
    max_leaves: int = 256,
    order: int = 2,
    step_seconds: float = 3600.0,
    t_eval_points: int = 33,
    scenario: Scenario | None = None,
    constants: PrimerConstants = PRIMER_DEFAULTS,
) -> DaMapResult:
    """DA 制图：基础格上做多项式流传播，ADS 按诊断量容差自适应分裂。

    成本：每个基础格最多 ``2 * max_leaves - 1`` 次传播，单次传播的 RK4 步数
    约为 ``span_s / step_seconds``。缺省网格与 19 年窗在 3600 s 步长下最坏
    可达数万次传播，包内使用请缩小基础网格或叶子预算，并先
    ``make dev-release``。

    Args:
        zone: :data:`MAP_ZONE_NAMES` 之一。
        model: ``"em"`` 或 ``"ems"``。
        n_a / n_e: 基础格数，网格边界取 ``zone_grid(zone, n_a + 1, n_e + 1)``。
        e_min / e_max: 偏心率范围。
        span_years: 积分窗，None = Table 4 区带缺省。
        thresholds: 宿命分类阈值（None = Phase 3b 登记缺省）。
        tolerance: 目标分量容差，正有限值。
        tolerance_kind: ``"relative"``（缺省）或 ``"absolute"``。
        max_splits_per_var: 每方向二分上限。
        max_leaves: 每个基础格的总叶子预算（含未达标叶子）。
        order: 截断阶，取 1..=当前 DA 上下文阶数。
        step_seconds: RK4 步长（s），正有限值。
        t_eval_points: 求值时刻数（含 0 与窗末），至少 2。
        scenario: 命名场景（None = :data:`ECLIPSE_EPOCH_SCENARIO`）。
        constants: Primer 常数集。

    Note:
        入口把进程级 DA 上下文重建为 (order, 2) 两变量并把线程截断阶设到
        order。调用方不应持有跨本调用的 Da 对象，新旧代次混算会报错。
        也不支持多线程并发调用，调用方需自行串行化。

    Returns:
        :class:`DaMapResult`。任一基础格传播失败时结果状态为 FAILED，失败格
        以单叶形式保留错误信息，不静默丢弃。

    Raises:
        ValueError: 参数非法。
        RustExtensionUnavailableError: Rust 扩展或所需符号缺失。
    """
    require_rust_extension(
        "Da",
        "da_ads_split",
        "da_init_py",
        "da_set_truncation_order_py",
        "propagate_geocentric_fate_da_with_initial_py",
        "evaluate_geocentric_fate_da_at_py",
        "geocentric_fate_criteria_py",
    )
    if model not in ("em", "ems"):
        raise ValueError(f"model 须为 em/ems，得到 {model!r}")
    if zone not in MAP_ZONE_NAMES:
        raise ValueError(f"未知制图域 zone={zone!r}，支持 {'/'.join(MAP_ZONE_NAMES)}")
    if not (math.isfinite(e_min) and math.isfinite(e_max) and 0.0 <= e_min < e_max < 1.0):
        raise ValueError(f"偏心率范围须满足 0 <= e_min < e_max < 1，得到 [{e_min}, {e_max}]")
    if n_a < 1 or n_e < 1:
        raise ValueError(f"基础格数至少 1×1，得到 {n_a}×{n_e}")
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError(f"tolerance 须为正的有限值，得到 {tolerance}")
    if tolerance_kind not in ("absolute", "relative"):
        raise ValueError(f"tolerance_kind 须为 absolute 或 relative，得到 {tolerance_kind!r}")
    if max_splits_per_var < 0:
        raise ValueError(f"max_splits_per_var 须非负，得到 {max_splits_per_var}")
    if max_leaves < 1:
        raise ValueError(f"max_leaves 须为正，得到 {max_leaves}")
    if order < 1:
        raise ValueError(f"order 须为正，得到 {order}")
    if not math.isfinite(step_seconds) or step_seconds <= 0.0:
        raise ValueError(f"step_seconds 须为正的有限值，得到 {step_seconds}")
    if t_eval_points < 2:
        raise ValueError(f"t_eval_points 至少 2，得到 {t_eval_points}")

    thresholds = thresholds or FateThresholds()
    scen = scenario or ECLIPSE_EPOCH_SCENARIO
    span = float(span_years if span_years is not None else _ZONE_SPAN_YEARS[zone])
    edges_a, edges_e = zone_grid(
        zone, n_a + 1, n_e + 1, e_min=e_min, e_max=e_max, constants=constants
    )

    c = constants
    hill_e = hill_radius_earth(c)
    hill_m = hill_radius_moon(c)
    span_s = span * _SECONDS_PER_YEAR
    inc_rad = math.radians(c.moon_inc_deg) if scen.inclination_is_moon_plane else 0.0
    raan_rad = math.radians(scen.raan_deg)
    argp_rad = math.radians(scen.argp_deg)
    mean_anom_rad = math.radians(scen.mean_anom_deg)
    sun_gm = c.sun_gm if model == "ems" else 0.0
    sun_elements = list(scen.sun_elements) if model == "ems" else None
    config = (
        c.earth_gm,
        c.moon_gm,
        list(scen.moon_elements),
        sun_gm,
        sun_elements,
        c.earth_ref_radius_km,
        c.moon_radius_km,
        hill_e,
        hill_m,
    )
    t_eval = [float(t) for t in np.linspace(0.0, span_s, t_eval_points)]
    n_targets = t_eval_points + 3 * t_eval_points
    tolerances = [tolerance] * n_targets

    da_init_py(order, 2)
    # 元素到态的 DA 算术不经过传播入口，截断阶在入口处显式设到 order。
    da_set_truncation_order_py(order)

    leaves: list[DaMapLeaf] = []
    failures: list[str] = []
    propagation_count = 0
    for i in range(n_a):
        a_lo, a_hi = float(edges_a[i]), float(edges_a[i + 1])
        base_half_a = 0.5 * (a_hi - a_lo)
        for j in range(n_e):
            e_lo, e_hi = float(edges_e[j]), float(edges_e[j + 1])
            base_half_e = 0.5 * (e_hi - e_lo)
            cache: dict[tuple[float, float, float, float], tuple[dict[str, Any], list[Any]]] = {}

            def callback(xs: list[Any], _cache: dict = cache) -> list[Any]:
                nonlocal propagation_count
                propagation_count += 1
                a_poly, e_poly = xs
                initial = elements_to_state_da(
                    a_poly * c.moon_a_km,
                    e_poly,
                    inc_rad,
                    raan_rad,
                    argp_rad,
                    mean_anom_rad,
                    c.earth_gm,
                )
                prop = propagate_geocentric_fate_da_with_initial_py(
                    *config, span_s, t_eval, list(initial), order, step_seconds
                )
                criteria = geocentric_fate_criteria_py(*config, t_eval, prop["flows"], order)
                linear_a = a_poly.linear()
                linear_e = e_poly.linear()
                key = (a_poly.cons(), e_poly.cons(), linear_a[0], linear_e[1])
                _cache[key] = (prop, criteria)
                out = list(prop["megno_mean"])
                for row in criteria:
                    out.extend(row)
                return out

            try:
                split = da_ads_split(
                    callback,
                    [(a_lo, a_hi), (e_lo, e_hi)],
                    tolerances,
                    tolerance_kind=tolerance_kind,
                    max_splits_per_var=max_splits_per_var,
                    max_leaves=max_leaves,
                )
            except RuntimeError as exc:
                failures.append(f"格 ({i}, {j}): {exc}")
                leaves.append(
                    DaMapLeaf(
                        cell=(i, j),
                        a_center=0.5 * (a_lo + a_hi),
                        e_center=0.5 * (e_lo + e_hi),
                        a_half_width=base_half_a,
                        e_half_width=base_half_e,
                        depth=(0, 0),
                        ybar=math.nan,
                        ybar_bounds=(math.nan, math.nan),
                        fate=None,
                        t_escape_years=math.nan,
                        mixed_fate=False,
                        criteria=("mixed", "mixed", "mixed"),
                        met=False,
                        unmet_targets=(),
                        error=str(exc),
                    )
                )
                continue

            for leaf in split.leaves:
                leaves.append(
                    _leaf_from_ads(
                        leaf,
                        cell=(i, j),
                        cache=cache,
                        config=config,
                        span_s=span_s,
                        t_eval=t_eval,
                        tolerance=tolerance,
                        tolerance_kind=tolerance_kind,
                        thresholds=thresholds,
                        base_half=(base_half_a, base_half_e),
                        earth_radius_km=c.earth_ref_radius_km,
                        moon_a_km=c.moon_a_km,
                    )
                )

    if failures:
        status = ConvergenceState.FAILED
        cause = FailureCause.INTEGRATION_FAILED
        message = f"{len(failures)} 个基础格传播失败：" + "。".join(failures[:3])
    else:
        status = ConvergenceState.CONVERGED
        cause = FailureCause.NONE
        message = "ok"
    return DaMapResult(
        zone=zone,
        model=model,
        a_over_a_moon=edges_a,
        e_grid=edges_e,
        leaves=tuple(leaves),
        span_years=span,
        thresholds=thresholds,
        scenario=scen,
        diagnostic_focus=_ZONE_DIAGNOSTIC_FOCUS[zone],
        status=status,
        cause=cause,
        message=message,
        tolerance=tolerance,
        tolerance_kind=tolerance_kind,
        max_splits_per_var=max_splits_per_var,
        max_leaves=max_leaves,
        order=order,
        step_seconds=step_seconds,
        t_eval_seconds=tuple(t_eval),
        dispatch_config=config,
        span_seconds=span_s,
        earth_radius_km=c.earth_ref_radius_km,
        moon_a_km=c.moon_a_km,
        propagations=propagation_count,
    )
