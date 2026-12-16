"""驻留轨道参数扫描与单族延拓共用编排。

网格展开（把参数空间展开成参数点序列）在接口层完成，接口层持有请求
模型的取值范围。本模块只做逐点执行与失败语义：单点硬失败捕获为带标记
的结局，不中断扫描，已得到的结果保留（软失败语义）。

能量（Jacobi）窗口点按（族、平动点、生成参数）分组。同组共享一次
延拓 trace（Rust 单次调用返回各窗口结果），并约定 trace 只生成一次，
与共享机制的实现无关。
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, field
from typing import Any

from ..data.types.orbit import Orbit, OrbitFamily
from ..status import ConvergenceState, FailureCause
from .family import (
    design_axial_family,
    design_direct_prograde_orbit_family,
    design_dro_family,
    design_figure_eight_family,
    design_halo_family,
    design_horseshoe_family,
    design_lissajous_family,
    design_long_period_orbit_family,
    design_low_lunar_family,
    design_lyapunov_family,
    design_nrho_family,
    design_resonant_orbit_family,
    design_ring_family,
    design_short_period_orbit_family,
    design_vertical_family,
)
from .family.rust_generation import generate_rust_family_windows
from .results import FamilyGenerationResult

__all__ = ["FamilySweepPoint", "SweepPointResult", "run_family_sweep", "supported_orbit_types"]

#: 每种族唯一的算法入口。单族任务与参数扫描都从这里分派。
_ENTRIES = {
    "halo": design_halo_family,
    "nrho": design_nrho_family,
    "axial": design_axial_family,
    "lyapunov": design_lyapunov_family,
    "vertical": design_vertical_family,
    "lissajous": design_lissajous_family,
    "short_period_orbit": design_short_period_orbit_family,
    "long_period_orbit": design_long_period_orbit_family,
    "horseshoe": design_horseshoe_family,
    "direct_prograde_orbit": design_direct_prograde_orbit_family,
    "dro": design_dro_family,
    "low_lunar_orbit": design_low_lunar_family,
    "resonant_orbit": design_resonant_orbit_family,
    "figure_eight": design_figure_eight_family,
    "ring": design_ring_family,
}


def supported_orbit_types() -> frozenset[str]:
    """返回单族延拓和批量扫描共同支持的族。"""
    return frozenset(_ENTRIES)


@dataclass(frozen=True)
class FamilySweepPoint:
    """扫描单参数点：族、平动点、成员上限与族特定参数（算法层术语）。

    ``jacobi_window`` 非空时该点是能量窗口点：同一（族、平动点、
    ``n_orbits``、``kwargs``）的窗口点共享一次延拓 trace，各窗口的
    成员筛选在 Rust 单次调用内完成。``seed_orbit`` 非空时该点从显式
    CR3BP 周期轨道继续生成，使用已有 PAL 入口，不参与能量窗口批处理。
    """

    orbit_type: str
    libration_point: int | None
    n_orbits: int
    kwargs: dict[str, Any] = field(default_factory=dict)
    jacobi_window: tuple[float, float] | None = None
    seed_orbit: Orbit | None = None


@dataclass(frozen=True)
class SweepPointResult:
    """单参数点结局：成功（含软失败）带 ``result``，硬失败带原因。"""

    point: FamilySweepPoint
    status: ConvergenceState
    cause: FailureCause
    message: str
    result: FamilyGenerationResult | None
    exception: Exception | None = None

    def __post_init__(self) -> None:
        if self.result is not None:
            assert self.status is self.result.status
            assert self.cause is self.result.cause


def run_family_sweep(points: Iterable[FamilySweepPoint]) -> list[SweepPointResult]:
    """逐点执行族生成。单点失败不中断，顺序与输入一致。

    能量窗口点先按（族、平动点、成员上限、生成参数）分组，同组一次
    Rust 调用按窗口序返回各结果。其余点逐点独立执行。
    """
    indexed = list(points)
    outcomes: list[SweepPointResult | None] = [None] * len(indexed)
    for indices in _window_groups(indexed):
        _run_window_group(indexed, indices, outcomes)
    for index, point in enumerate(indexed):
        if outcomes[index] is None:
            outcomes[index] = _run_single_point(point)
    assert all(outcome is not None for outcome in outcomes)
    return [outcome for outcome in outcomes if outcome is not None]


def _window_groups(points: list[FamilySweepPoint]) -> list[list[int]]:
    """把能量窗口点按共享键分组，返回各组输入下标（保持首现顺序）。"""
    groups: dict[tuple, list[int]] = {}
    for index, point in enumerate(points):
        if (
            point.jacobi_window is None
            or point.libration_point is None
            or point.seed_orbit is not None
        ):
            # 无平动点、无能量窗口或带显式起点：留给 _run_single_point 处理
            continue
        key = (
            point.orbit_type,
            point.libration_point,
            point.n_orbits,
            tuple(sorted(point.kwargs.items())),
        )
        groups.setdefault(key, []).append(index)
    return list(groups.values())


def _run_window_group(
    points: list[FamilySweepPoint],
    indices: list[int],
    outcomes: list[SweepPointResult | None],
) -> None:
    """同组窗口点共享一次延拓 trace，各窗口结果按点序回填。"""
    head = points[indices[0]]
    assert head.libration_point is not None  # 能量窗口只适用于绑定平动点的族
    windows: list[tuple[float, float]] = []
    for index in indices:
        window = points[index].jacobi_window
        assert window is not None
        windows.append(window)
    try:
        results = generate_rust_family_windows(
            head.orbit_type.lower(),
            head.libration_point,
            head.n_orbits,
            windows,
            **head.kwargs,
        )
    except Exception as exc:
        for index in indices:
            outcomes[index] = SweepPointResult(
                point=points[index],
                status=getattr(exc, "status", ConvergenceState.FAILED),
                cause=getattr(exc, "cause", FailureCause.UNKNOWN),
                message=str(exc),
                result=None,
                exception=exc,
            )
        return
    if len(results) != len(indices):
        for index in indices:
            outcomes[index] = SweepPointResult(
                point=points[index],
                status=ConvergenceState.FAILED,
                cause=FailureCause.BACKEND_FAILURE,
                message=(
                    f"能量窗口批量生成返回 {len(results)} 条结果，与窗口数 {len(indices)} 不符"
                ),
                result=None,
            )
        return
    for index, result in zip(indices, results, strict=True):
        outcomes[index] = SweepPointResult(
            point=points[index],
            status=result.status,
            cause=result.cause,
            message=result.message,
            result=result,
        )


def _run_seed_point(point: FamilySweepPoint) -> SweepPointResult:
    """从显式起点继续生成族，异常捕获为带标记的硬失败结局。"""
    from .family.seed_continuation import continue_family_from_seed

    assert point.seed_orbit is not None
    try:
        result = continue_family_from_seed(
            point.orbit_type,
            point.seed_orbit,
            libration_point=point.libration_point,
            n_orbits=point.n_orbits,
            **point.kwargs,
        )
    except Exception as exc:
        return SweepPointResult(
            point=point,
            status=getattr(exc, "status", ConvergenceState.FAILED),
            cause=getattr(exc, "cause", FailureCause.UNKNOWN),
            message=str(exc),
            result=None,
            exception=exc,
        )
    return SweepPointResult(
        point=point,
        status=result.status,
        cause=result.cause,
        message=result.message,
        result=result,
    )


def _run_single_point(point: FamilySweepPoint) -> SweepPointResult:
    """逐点执行族生成，异常捕获为带标记的硬失败结局。"""
    if point.seed_orbit is not None:
        if point.jacobi_window is not None:
            return SweepPointResult(
                point=point,
                status=ConvergenceState.FAILED,
                cause=FailureCause.INVALID_INPUT,
                message="带显式起点的族延拓不支持能量窗口",
                result=None,
            )
        return _run_seed_point(point)
    if point.jacobi_window is not None and point.libration_point is None:
        return SweepPointResult(
            point=point,
            status=ConvergenceState.FAILED,
            cause=FailureCause.INVALID_INPUT,
            message="能量窗口扫描需要绑定平动点的族",
            result=None,
        )
    try:
        entry = _ENTRIES[point.orbit_type]
    except KeyError:
        return SweepPointResult(
            point=point,
            status=ConvergenceState.FAILED,
            cause=FailureCause.INVALID_INPUT,
            message=f"orbit_sweep 不支持族 {point.orbit_type!r}",
            result=None,
        )
    try:
        if point.libration_point is None:
            raw = entry(n_orbits=point.n_orbits, **point.kwargs)
        else:
            raw = entry(point.libration_point, n_orbits=point.n_orbits, **point.kwargs)
    except Exception as exc:
        return SweepPointResult(
            point=point,
            status=getattr(exc, "status", ConvergenceState.FAILED),
            cause=getattr(exc, "cause", FailureCause.UNKNOWN),
            message=str(exc),
            result=None,
            exception=exc,
        )
    if isinstance(raw, FamilyGenerationResult):
        result = raw
    else:  # Halo 旧约定：成功时直接返回 OrbitFamily
        assert isinstance(raw, OrbitFamily)
        result = FamilyGenerationResult(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="轨道族生成完成",
            family=raw,
            requested_members=point.n_orbits,
            generated_members=len(raw),
        )
    return SweepPointResult(
        point=point,
        status=result.status,
        cause=result.cause,
        message=result.message,
        result=result,
    )
