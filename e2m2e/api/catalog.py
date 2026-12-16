"""轨道库接口类：轨道记录管理与术语清单。


``Catalog`` 承担轨道记录管理与术语清单。驻留轨道族延拓和参数扫描通过
``Facade.design_orbit`` 的对象任务提交。
MCP/CLI/sidecar 经单一工具清单到达这些方法。进程内调用方从
``Facade().catalog`` 取实例或直接构造。
"""

from __future__ import annotations

import dataclasses
from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
from pydantic import ValidationError

from e2m2e.algorithm.results import FamilyGenerationResult
from e2m2e.data.catalog import (
    CatalogError,
    CatalogFilter,
    CatalogStore,
    RecordNotFoundError,
    ephemeris_from_arrays,
    geometric_amplitude_km,
    numeric_or_none,
)
from e2m2e.data.templates import SEGMENTED_CORRECTION_ORBIT_TYPES
from e2m2e.data.types.orbit import Orbit, OrbitFamily
from e2m2e.exceptions import RustExtensionUnavailableError
from e2m2e.status import ConvergenceState, FailureCause

from . import catalog_ingest
from .config import Config
from .facade import ProgressCallback, _emit_progress, mcp_exposed
from .models import (
    CatalogDeleteRequest,
    CatalogDeleteResponse,
    CatalogExportRequest,
    CatalogExportResponse,
    CatalogGetRequest,
    CatalogQueryRequest,
    CatalogQueryResponse,
    CatalogRecordResponse,
    CatalogRecordSummary,
    CatalogTagRequest,
    CatalogTagResponse,
    CatalogTerminologyResponse,
    FamilyStopReason,
    OrbitDesignMember,
    OrbitDesignTrajectory,
    OrbitError,
    OrbitFamilyDesignResponse,
    OrbitFamilyTaskRequest,
    OrbitSweepDesignResponse,
    OrbitSweepTaskRequest,
)
from .models.catalog import OrbitSweepPointOutcome
from .models.family import (
    _FAMILY_DEFAULT_LIBRATION_POINT,
    _FAMILY_LIBRATION_POINT_RANGES,
    OrbitFamilyDetails,
    OrbitFamilySpec,
    ResolvedOrbitFamilySpec,
)
from .serialization import exception_details, invalid_params_orbit_error, tool_failure_orbit_error

__all__ = ["Catalog"]

if TYPE_CHECKING:
    # 仅类型检查用：算法/数据层结果类型（运行时懒加载，见各方法内 import）。
    from e2m2e.data.types.trajectory import EphemerisTable


# ---------------------------------------------------------------------------
# 记录与响应的相互翻译、过滤构造、sweep 网格展开
# ---------------------------------------------------------------------------


def _record_not_found(exc: RecordNotFoundError) -> OrbitError:
    return OrbitError(
        "RECORD_NOT_FOUND",
        str(exc),
        status=ConvergenceState.FAILED,
        cause=FailureCause.INVALID_INPUT,
    )


def _catalog_read_failed(exc: Exception) -> OrbitError:
    return OrbitError(
        "CATALOG_READ_FAILED",
        str(exc),
        details=exception_details(exc),
        status=ConvergenceState.FAILED,
        cause=FailureCause.BACKEND_FAILURE,
    )


def _catalog_write_failed(exc: Exception) -> OrbitError:
    return OrbitError(
        "CATALOG_WRITE_FAILED",
        str(exc),
        details=exception_details(exc),
        status=ConvergenceState.FAILED,
        cause=FailureCause.BACKEND_FAILURE,
    )


def _to_catalog_filter(request: CatalogQueryRequest) -> CatalogFilter:
    """把查询请求模型翻译为数据层过滤条件。"""
    return CatalogFilter(
        orbit_family=request.orbit_family,
        family_id=request.family_id,
        libration_point=request.libration_point,
        jacobi_min=request.jacobi_min,
        jacobi_max=request.jacobi_max,
        amplitude_min_km=request.amplitude_min_km,
        amplitude_max_km=request.amplitude_max_km,
        has_cr3bp=request.has_cr3bp,
        has_ephemeris=request.has_ephemeris,
        status=None if request.status is None else request.status.value,
        tags=None if request.tags is None else tuple(request.tags),
        transfer_type=request.transfer_type,
        delta_v_min_km_s=request.delta_v_min_km_s,
        delta_v_max_km_s=request.delta_v_max_km_s,
        tli_epoch_min=request.tli_epoch_min,
        tli_epoch_max=request.tli_epoch_max,
    )


def _summary_kwargs(
    *,
    identity: dict[str, Any],
    classification: dict[str, Any],
) -> dict[str, Any]:
    """摘要公共字段（索引行与记录元数据两种来源共用）。

    transfer 维度（#574）两种来源都归一在 identity 顶层：索引行直接带
    列值。记录元数据经 ``_summary_from_meta`` 从 ``scalars`` 提取后合入。
    分类学标签（#581）随 ``classification`` 走，未打标记录为 None。
    轨道类别同走 ``classification``，未分类记录为 None。
    族维度：``family_id``/``member_index`` 随 identity 顶层走。
    """
    return {
        "record_id": identity["record_id"],
        "created_at": identity["created_at"],
        "source_tool": identity["source_tool"],
        "source_record_id": identity["source_record_id"],
        "family_id": identity.get("family_id"),
        "member_index": identity.get("member_index"),
        "orbit_family": classification["orbit_family"],
        "libration_point": classification["libration_point"],
        "orbit_class": classification.get("orbit_class"),
        "jacobi": classification["jacobi"],
        "amplitude": classification["amplitude"],
        "has_cr3bp": classification["has_cr3bp"],
        "has_ephemeris": classification["has_ephemeris"],
        "taxonomy_labels": classification.get("taxonomy_labels"),
        "transfer_type": identity.get("transfer_type"),
        "delta_v_km_s": identity.get("delta_v_km_s"),
        "tli_epoch": identity.get("tli_epoch"),
        "status": identity["status"],
        "cause": identity["cause"],
        "message": identity["message"],
        "tags": identity["tags"],
        "note": identity["note"],
    }


def _summary_from_index(summary: dict[str, Any]) -> CatalogRecordSummary:
    """把索引行摘要翻译为响应模型。"""
    return CatalogRecordSummary(
        **_summary_kwargs(
            identity=summary,
            classification=summary["classification"],
        )
    )


def _summary_from_meta(meta: dict[str, Any]) -> CatalogRecordSummary:
    """把记录元数据翻译为摘要响应模型（族维度与索引用同一份顶层推导）。

    transfer 维度从 ``scalars`` 提取归一到 identity 顶层（与索引行同形）。
    """
    scalars = meta.get("scalars", {})
    identity = {
        **meta,
        "transfer_type": scalars.get("transfer_type"),
        "delta_v_km_s": numeric_or_none(scalars.get("delta_v_km_s")),
        "tli_epoch": numeric_or_none(scalars.get("tli_epoch")),
    }
    return CatalogRecordSummary(
        **_summary_kwargs(
            identity=identity,
            classification=meta["classification"],
        )
    )


def _record_to_response(record: Any) -> CatalogRecordResponse:
    """把完整记录翻译为响应模型（含数组段，numpy 值）。"""
    meta = record.meta
    summary = _summary_from_meta(meta)
    return CatalogRecordResponse(
        **summary.model_dump(),
        scalars=meta["scalars"],
        request=meta["request"],
        details=meta.get("details"),
        arrays=record.arrays,
    )


#: sweep 各族一维扫描的主延拓参数字段（OrbitFamilySpec 术语）。
#: lissajous 不在表中：其一维扫描不成立，走 amplitude_ins_km ×
#: amplitude_outs_km 二维振幅网格（能量窗口扫描同理不适用）。
_SWEEP_GRID_FIELD = {
    "halo": "max_amplitude_km",
    "nrho": "perilune_height_max_km",
    "axial": "max_amplitude_km",
    "lyapunov": "max_amplitude_km",
    "vertical": "max_amplitude_km",
    "short_period_orbit": "max_amplitude_km",
    "long_period_orbit": "max_amplitude_km",
    "horseshoe": "max_amplitude_km",
    "direct_prograde_orbit": "max_amplitude_km",
}


@dataclasses.dataclass(frozen=True)
class _SweepPlanPoint:
    """展开后的扫描参数点：族请求（已校验、含默认值）与主参数标签。"""

    family_request: OrbitFamilySpec
    libration_point: int | None
    parameter_km: float | None = None
    jacobi_window: tuple[float, float] | None = None
    amplitudes_km: tuple[float, float] | None = None


def _sweep_grid_mode(request: OrbitSweepTaskRequest, selection: str) -> str:
    """按请求网格字段与族返回扫描主参数维度（维度互斥已在请求模型拒绝）。

    族 × 可用维度的适用性只经 ``OrbitSweepTaskRequest.supported_grid_dimensions``
    判断（条件取值域公开且同源），本函数不另立规则。
    """
    dimensions = OrbitSweepTaskRequest.supported_grid_dimensions(selection)
    if request.amplitude_ins_km is not None:
        if "amplitude_ins_km" not in dimensions:
            raise invalid_params_orbit_error(
                "amplitude_ins_km/amplitude_outs_km 二维振幅网格仅 lissajous 用"
            )
        return "lissajous"
    if "amplitude_ins_km" in dimensions:
        raise invalid_params_orbit_error(
            "lissajous 振幅为面内/面外二维，只支持 amplitude_ins_km × "
            "amplitude_outs_km 二维振幅网格（不支持一维振幅或能量窗口）"
        )
    if request.jacobi_windows is not None:
        if "jacobi_windows" not in dimensions:
            raise invalid_params_orbit_error(f"{selection} 不支持 jacobi_windows 能量窗口扫描")
        return "jacobi"
    dimension = "perilune_heights_max_km" if selection == "nrho" else "max_amplitudes_km"
    if dimension not in dimensions:
        raise invalid_params_orbit_error(
            f"{selection} 不支持一维网格，请用 family_requests 给出完整族参数"
        )
    return "amplitude"


def _sweep_family_request(
    selection: str, libration_point: int | None, **kwargs: Any
) -> OrbitFamilySpec:
    """构造扫描点请求。不绑定平动点的族不携带 ``libration_point`` 字段。"""
    if libration_point is not None:
        kwargs["libration_point"] = libration_point
    return OrbitFamilySpec.model_validate({"orbit_type": selection, **kwargs})


def _expand_sweep_points(request: OrbitSweepTaskRequest) -> list[_SweepPlanPoint]:
    """把扫描参数空间展开为参数点序列（族请求 + 主参数标签）。

    网格 = 族 × 平动点 × 主参数维度：nrho 一维扫 perilune_heights_max_km，
    其余共线/三角族扫 max_amplitudes_km。能量窗口维扫 jacobi_windows（族
    延拓范围取各族默认值，不叠振幅网格）。lissajous 扫面内×面外二维振幅
    笛卡尔积（相位取请求默认值）。每点经 ``OrbitFamilySpec`` 校验，
    非法点在此抛 ``INVALID_PARAMS`` 的 ``OrbitError``（#892），模型校验失败照常
    经 ``ValidationError`` 上浮。
    """
    if request.family_requests is not None:
        return [
            _SweepPlanPoint(
                family_request=family,
                libration_point=family.libration_point,
            )
            for family in request.family_requests
        ]
    points: list[_SweepPlanPoint] = []
    for orbit_type in request.orbit_types:
        selection = orbit_type
        try:
            OrbitSweepTaskRequest.supported_grid_dimensions(selection)
        except ValueError as exc:
            raise invalid_params_orbit_error(
                f"orbit_sweep 不支持的 orbit_type: {orbit_type!r}"
            ) from exc
        allowed = _FAMILY_LIBRATION_POINT_RANGES[selection]
        libration_points: Sequence[int | None]
        if allowed:
            libration_points = request.libration_points or [
                _FAMILY_DEFAULT_LIBRATION_POINT[selection]
            ]
            for libration_point in libration_points:
                if libration_point not in allowed:
                    raise invalid_params_orbit_error(
                        f"{selection} libration_point 必须为 {sorted(allowed)}，"
                        f"当前 {libration_point!r}"
                    )
        else:
            # 月心族（direct_prograde_orbit）不绑定平动点：扫描点不带平动点维度
            if request.libration_points:
                raise invalid_params_orbit_error(
                    f"{selection} 不绑定平动点，libration_points 不得给出"
                )
            libration_points = [None]
        mode = _sweep_grid_mode(request, selection)
        for libration_point in libration_points:
            if mode == "jacobi":
                for window in request.jacobi_windows or ():
                    points.append(
                        _SweepPlanPoint(
                            family_request=_sweep_family_request(
                                selection,
                                libration_point,
                                n_orbits=request.n_orbits,
                            ),
                            libration_point=libration_point,
                            jacobi_window=(float(window[0]), float(window[1])),
                        )
                    )
                continue
            if mode == "lissajous":
                for amplitude_in in request.amplitude_ins_km or ():
                    for amplitude_out in request.amplitude_outs_km or ():
                        points.append(
                            _SweepPlanPoint(
                                family_request=_sweep_family_request(
                                    selection,
                                    libration_point,
                                    n_orbits=request.n_orbits,
                                    amplitude_in_km=amplitude_in,
                                    amplitude_out_km=amplitude_out,
                                ),
                                libration_point=libration_point,
                                amplitudes_km=(float(amplitude_in), float(amplitude_out)),
                            )
                        )
                continue
            grid = (
                request.perilune_heights_max_km
                if selection == "nrho"
                else request.max_amplitudes_km
            )
            grid_name = "perilune_heights_max_km" if selection == "nrho" else "max_amplitudes_km"
            if not grid:
                raise invalid_params_orbit_error(f"{selection} 扫描需要 {grid_name} 网格")
            field_name = _SWEEP_GRID_FIELD[selection]
            for value in grid:
                overrides: dict[str, Any] = {field_name: value}
                points.append(
                    _SweepPlanPoint(
                        family_request=_sweep_family_request(
                            selection,
                            libration_point,
                            n_orbits=request.n_orbits,
                            **overrides,
                        ),
                        libration_point=libration_point,
                        parameter_km=float(value),
                    )
                )
    return points


def _family_entry_kwargs(request: ResolvedOrbitFamilySpec) -> dict[str, Any]:
    """把族请求模型翻译为算法层族生成入口的关键字参数。"""
    selection = request.orbit_type
    if selection == "halo":
        return {"max_amplitude_km": request.max_amplitude_km}
    if selection == "nrho":
        return {
            "north_south": request.north_south,
            "perilune_height_max_km": request.perilune_height_max_km,
            "continuation_direction": request.continuation_direction,
        }
    if selection in ("axial", "vertical"):
        return {
            "max_amplitude_km": request.max_amplitude_km,
            "continuation_direction": request.continuation_direction,
        }
    if selection == "lyapunov":
        return {
            "min_amplitude_km": request.min_amplitude_km,
            "max_amplitude_km": request.max_amplitude_km,
            "continuation_direction": request.continuation_direction,
        }
    if selection == "lissajous":
        return {
            "amplitude_in_km": request.amplitude_in_km,
            "amplitude_out_km": request.amplitude_out_km,
            "phase_in": request.phase_in,
            "phase_out": request.phase_out,
        }
    if selection == "direct_prograde_orbit":
        return {
            "min_amplitude_km": request.min_amplitude_km,
            "max_amplitude_km": request.max_amplitude_km,
            "continuation_direction": request.continuation_direction,
        }
    if selection == "dro":
        return {
            "min_amplitude_km": request.min_amplitude_km,
            "max_amplitude_km": request.max_amplitude_km,
        }
    if selection == "low_lunar_orbit":
        return {
            "min_amplitude_km": request.min_amplitude_km,
            "max_amplitude_km": request.max_amplitude_km,
            "direction": request.direction,
        }
    if selection == "resonant_orbit":
        return {
            "p": request.resonance_p,
            "q": request.resonance_q,
            "min_amplitude_km": request.min_amplitude_km,
            "max_amplitude_km": request.max_amplitude_km,
            "direction": request.resonance_direction,
        }
    if selection in ("figure_eight", "ring"):
        return {
            "north_south": request.north_south,
            "min_x0_km": request.min_x0_km,
            "max_x0_km": request.max_x0_km,
            "continuation_direction": request.continuation_direction,
        }
    return {
        "min_amplitude_km": request.min_amplitude_km,
        "max_amplitude_km": request.max_amplitude_km,
        "continuation_direction": request.continuation_direction,
        "match_tolerance_km": request.match_tolerance_km,
    }


def _family_generation_payload(
    result: OrbitFamily | FamilyGenerationResult,
    *,
    requested_members: int | None = None,
    direction: str | None = None,
    resonance_direction: str | None = None,
) -> OrbitFamilyDetails:
    """把算法层成功或软失败统一投影为接口层专属响应。

    分类学标签（#581）对全体成员实测打标后去重。拟周期
    （lissajous）与不在分类学内的族按映射表为空表。
    """
    from .catalog_ingest import stamp_taxonomy_labels

    if isinstance(result, FamilyGenerationResult):
        family = result.family
        status = result.status
        cause = result.cause
        message = result.message
        requested_members = result.requested_members
        generated_members = result.generated_members
    else:
        family = result
        status = ConvergenceState.CONVERGED
        cause = FailureCause.NONE
        message = "轨道族生成完成"
        requested_members = requested_members or len(family)
        generated_members = len(family)
    taxonomy_labels, member_taxonomy_labels = stamp_taxonomy_labels(
        family.family_type,
        family.orbits,
        periodicity=family.metadata.get("periodicity", "periodic"),
        context="design_orbit",
        resonance_direction=resonance_direction,
        direction=direction,
    )
    return OrbitFamilyDetails(
        status=status,
        cause=cause,
        message=message,
        orbits=family.orbits,
        family_type=family.family_type,
        system=family.system,
        metadata=family.metadata,
        taxonomy_labels=taxonomy_labels,
        member_taxonomy_labels=member_taxonomy_labels,
        requested_members=requested_members,
        generated_members=generated_members,
    )


@dataclasses.dataclass
class _FamilyMemberDesignRequest:
    """逐成员星历修正所需的扁平设计请求。"""

    orbit_type: str
    epoch: Any
    duration: float | None
    output_step: float
    perturbation: dict[str, int] | None
    dyb: list[float] | None
    earth_degree: int
    moon_degree: int
    correction_method: str
    correction_revolutions: int
    amplitude: float | None = None
    phase: float | None = 0.0
    collinear_point: int | None = None
    north_south: int | None = None
    perilune_height: float | None = None
    amplitude_in: float | None = None
    amplitude_out: float | None = None
    phase_in: float | None = None
    phase_out: float | None = None
    resonance_p: int | None = None
    resonance_q: int | None = None
    resonance_direction: str | None = None
    direction: str | None = None
    inclination: float | None = None
    arg_of_pericenter: float | None = None
    semi_major_axis: float | None = None
    eccentricity: float | None = None
    right_ascension_of_ascending_node: float | None = None
    argument_of_perigee: float | None = None
    true_anomaly: float | None = None


def _family_design_orbit_type(selection: str, libration_point: int | None) -> str:
    """把族类型与平动点映射为单轨设计类型。"""
    if selection == "lissajous" and libration_point in (4, 5):
        return f"l{libration_point}"
    if selection == "short_period_orbit":
        return f"l{libration_point}_short_period_orbit"
    if selection == "long_period_orbit":
        return f"l{libration_point}_long_period_orbit"
    if selection == "horseshoe":
        return f"l{libration_point}_horseshoe"
    return selection


def _validate_family_start_point(
    label: str,
    actual: Any,
    requested: int | None,
) -> None:
    """校验族延拓起点携带的平动点与请求一致。"""
    if actual is None or requested is None:
        return
    actual_point = int(actual)
    if actual_point != int(requested):
        raise OrbitError(
            "INVALID_PARAMS",
            f"{label} 的平动点为 L{actual_point}，与请求 L{int(requested)} 不一致",
            status=ConvergenceState.FAILED,
            cause=FailureCause.INVALID_INPUT,
        )


def _family_point_from_label(label: str | None) -> int | None:
    """从 l4、l5 或带前缀的单轨设计类型解析平动点。"""
    text = str(label or "").strip().lower()
    if (
        len(text) >= 2
        and text[0] == "l"
        and text[1] in "12345"
        and (len(text) == 2 or text[2] == "_")
    ):
        return int(text[1])
    return None


def _member_amplitude(member: Any, char_length_km: float | None) -> float | None:
    """从 Rust 成员参数或几何包络读取成员主振幅。"""
    parameters = getattr(member, "parameters", {}) or {}
    if "amplitude_z" in parameters:
        magnitude = abs(float(parameters["amplitude_z"]))
        return -magnitude if int(parameters.get("halo_class", 0)) == 1 else magnitude
    if parameters.get("amplitude_km") is not None:
        return float(parameters["amplitude_km"])
    return geometric_amplitude_km(member.states, char_length_km)


def _member_period(member: Any) -> float:
    """读取成员周期；缺失时退回状态时间跨度。"""
    period = getattr(member, "period", None)
    if period is not None and float(period) > 0.0:
        return float(period)
    times = getattr(member, "times", None)
    if times is not None and len(times) >= 2:
        span = float(times[-1] - times[0])
        if span > 0.0:
            return span
    raise ValueError("族成员缺少有效周期，无法执行星历修正")


def _family_member_design_request(
    spec: ResolvedOrbitFamilySpec,
    window: Any,
    advanced: Any,
    member: Any,
) -> tuple[str, _FamilyMemberDesignRequest]:
    """为单个族成员组装星历修正请求。"""
    from e2m2e.algorithm.family.orbits.walk import earth_moon_system

    selection = spec.orbit_type
    design_type = _family_design_orbit_type(selection, spec.libration_point)
    system = earth_moon_system()
    char_length = system.characteristic_length
    period = _member_period(member)
    t_c = system.characteristic_time
    if t_c is None:
        raise ValueError("CR3BP 系统缺少特征时间，无法执行星历修正")
    duration = float(window.duration) if window.duration is not None else period * float(t_c)
    direction = getattr(spec, "direction", None) if selection == "low_lunar_orbit" else None
    solver_type = design_type
    if design_type == "low_lunar_orbit":
        solver_type = "direct_prograde_orbit" if direction != "retrograde" else "dro"
    requested_method = str(getattr(advanced, "correction_method", "two_level"))
    if solver_type in SEGMENTED_CORRECTION_ORBIT_TYPES:
        correction_method = "segmented"
    elif requested_method == "segmented":
        correction_method = "two_level"
    else:
        correction_method = requested_method
    parameters = getattr(member, "parameters", {}) or {}
    perilune = parameters.get("perilune_height_km")
    member_amplitude_in = parameters.get("amplitude_in_km")
    member_amplitude_out = parameters.get("amplitude_out_km")
    member_phase_in = parameters.get("phase_in")
    member_phase_out = parameters.get("phase_out")
    request = _FamilyMemberDesignRequest(
        orbit_type=design_type,
        epoch=window.epoch,
        duration=duration,
        output_step=float(window.output_step),
        perturbation=advanced.perturbation,
        dyb=advanced.dyb,
        earth_degree=advanced.earth_degree,
        moon_degree=advanced.moon_degree,
        correction_method=correction_method,
        correction_revolutions=advanced.correction_revolutions,
        amplitude=_member_amplitude(member, char_length),
        phase=0.0,
        collinear_point=spec.libration_point,
        north_south=getattr(spec, "north_south", None),
        perilune_height=(
            float(perilune)
            if perilune is not None
            else getattr(spec, "perilune_height_max_km", None)
        ),
        amplitude_in=(
            float(member_amplitude_in)
            if member_amplitude_in is not None
            else getattr(spec, "amplitude_in_km", None)
        ),
        amplitude_out=(
            float(member_amplitude_out)
            if member_amplitude_out is not None
            else getattr(spec, "amplitude_out_km", None)
        ),
        phase_in=(
            float(member_phase_in)
            if member_phase_in is not None
            else getattr(spec, "phase_in", None)
        ),
        phase_out=(
            float(member_phase_out)
            if member_phase_out is not None
            else getattr(spec, "phase_out", None)
        ),
        resonance_p=getattr(spec, "resonance_p", None),
        resonance_q=getattr(spec, "resonance_q", None),
        resonance_direction=getattr(spec, "resonance_direction", None),
        direction=direction,
    )
    return design_type, request


def _family_stop_reason(
    status: ConvergenceState,
    cause: FailureCause,
    *,
    requested: int,
    generated: int,
    succeeded: int,
    failed: int,
) -> FamilyStopReason:
    """按生成结局与星历修正失败数判定族延拓停止原因。"""
    if failed > 0:
        return FamilyStopReason.EPHEMERIS_CORRECTION_FAILED
    if status is ConvergenceState.CONVERGED:
        if generated >= requested:
            return FamilyStopReason.MEMBER_LIMIT
        return FamilyStopReason.FAMILY_FOLD
    if generated > 0 and cause in {
        FailureCause.STAGNATION_DETECTED,
        FailureCause.MAX_ITERATIONS_REACHED,
        FailureCause.CONSTRAINT_VIOLATION,
        FailureCause.NO_INTERSECTION,
    }:
        return FamilyStopReason.FAMILY_FOLD
    return FamilyStopReason.CONTINUATION_FAILED


class Catalog:
    """轨道库接口类：数据管理 + 批量生成。

    ``Catalog(config=Config(...))`` 构造注入配置。进程内调用方通常经
    ``Facade().catalog`` 取同一实例。``auto_ingest`` 与
    ``load_record_ephemeris`` 是同包任务方法（Facade 的 design/control/
    transfer 自动入库与 input_record_id 输入解析）的接口，非 MCP 工具。
    """

    def __init__(self, config: Config | None = None) -> None:
        """构造 Catalog。

        Args:
            config: 运行配置（api/config.py Config），缺省从环境变量读。
        """
        self._config = config or Config()
        self._catalog_store: CatalogStore | None = None

    @property
    def config(self) -> Config:
        """运行配置（只读视图）。"""
        return self._config

    # ---- 库目录与自动入库（Facade 任务方法的接口）----

    def _open_catalog(self) -> CatalogStore:
        """懒打开库目录（首次使用时才产生目录副作用）。

        未显式指定目录（``Config(catalog_dir=...)`` 或 $E2M2E_CATALOG_DIR）
        时报 ``CATALOG_NOT_CONFIGURED``，不建目录、不猜路径。
        """
        if self._config.catalog_dir is None:
            raise OrbitError(
                "CATALOG_NOT_CONFIGURED",
                "未指定轨道库目录：请以 Config(catalog_dir=...) 构造注入，"
                "或设环境变量 E2M2E_CATALOG_DIR（库不维护默认数据库）",
                status=ConvergenceState.FAILED,
                cause=FailureCause.INVALID_INPUT,
            )
        if self._catalog_store is None:
            self._catalog_store = CatalogStore(self._config.catalog_dir)
        return self._catalog_store

    def auto_ingest(self, builder: Callable[[], tuple[dict, dict[str, Any]] | None]) -> str | None:
        """单条结果数据自动入库（Facade 任务方法经此接口入库）。

        无结果数据（站保星历缺失）返回 None。入库失败抛
        ``CATALOG_WRITE_FAILED``，不静默降级、不冒名为计算失败。
        """
        if not self._config.catalog_enabled:
            return None
        try:
            built = builder()
            if built is None:
                return None
            meta, arrays = built
            return self._open_catalog().put(meta, arrays)
        except OrbitError:
            raise
        except Exception as exc:
            raise _catalog_write_failed(exc) from exc

    def auto_ingest_family(
        self,
        builder: Callable[[], tuple[str, list[tuple[dict, dict[str, Any]]]] | None],
    ) -> str | None:
        family_id, _ = self.auto_ingest_family_records(builder)
        return family_id

    def auto_ingest_family_records(
        self,
        builder: Callable[[], tuple[str, list[tuple[dict, dict[str, Any]]]] | None],
    ) -> tuple[str | None, list[str]]:
        """族结果数据逐成员自动入库（一轨一记录），返回 family_id。

        无结果数据（零成员）返回 None。逐条写入、无跨记录事务：
        中途失败时已写成员保留（诚实的部分结果）并抛
        ``CATALOG_WRITE_FAILED``。运行级溯源元数据随每条成员写入，同一 builder
        单点写入，不会漂移。
        """
        if not self._config.catalog_enabled:
            return None, []
        try:
            built = builder()
            if built is None:
                return None, []
            family_id, records = built
            record_ids: list[str] = []
            for meta, arrays in records:
                record_ids.append(self._open_catalog().put(meta, arrays))
            return family_id, record_ids
        except OrbitError:
            raise
        except Exception as exc:
            raise _catalog_write_failed(exc) from exc

    def load_record_ephemeris(self, record_id: str) -> tuple[dict, EphemerisTable]:
        """取库中记录的元数据与星历段（control_orbit 的 input_record_id 输入源）。"""
        try:
            record = self._open_catalog().get(record_id)
        except RecordNotFoundError as exc:
            raise OrbitError(
                "RECORD_NOT_FOUND",
                str(exc),
                status=ConvergenceState.FAILED,
                cause=FailureCause.INVALID_INPUT,
            ) from exc
        try:
            table = ephemeris_from_arrays(record.arrays)
        except CatalogError as exc:
            raise OrbitError(
                "INVALID_PARAMS",
                f"记录 {record_id} 无星历段，不能作为站保输入：{exc}",
                status=ConvergenceState.FAILED,
                cause=FailureCause.INVALID_INPUT,
            ) from exc
        return record.meta, table

    def _get_record(self, record_id: str) -> Any:
        """取完整记录。不存在抛 ``RECORD_NOT_FOUND``，记录损坏抛 ``CATALOG_READ_FAILED``。"""
        try:
            return self._open_catalog().get(record_id)
        except RecordNotFoundError as exc:
            raise _record_not_found(exc) from exc
        except CatalogError as exc:
            raise _catalog_read_failed(exc) from exc

    def _ingest_sweep_outcome(
        self,
        outcome: Any,
        family_request: Any,
        member_rows: list[dict[str, Any]] | None = None,
    ) -> tuple[str | None, list[str]]:
        """扫描单点结果逐成员入库，返回批次和成员记录标识。"""
        result = outcome.result
        if result is None:
            return None, []
        return self.auto_ingest_family_records(
            lambda: catalog_ingest.build_family_records(
                family_request,
                family=result.family,
                status=outcome.status,
                cause=outcome.cause,
                message=outcome.message,
                requested_members=result.requested_members,
                generated_members=result.generated_members,
                rows=member_rows,
            )
        )

    # ---- 族生成与轨道库工具（mcp_exposed=True）----

    def _resolve_family_start(
        self,
        start: Any,
        selection: str,
        libration_point: int | None = None,
    ) -> Orbit | None:
        """解析族延拓起点：内置初猜、已设计轨道结果或轨道库记录。"""
        source = getattr(start, "source", "builtin")
        if source == "builtin":
            return None
        from e2m2e.algorithm.family.orbits.walk import earth_moon_system

        system = earth_moon_system()
        if source == "catalog_record":
            record = self._get_record(start.record_id)
            states = record.arrays.get("cr3bp/states")
            times = record.arrays.get("cr3bp/times")
            if states is None or times is None:
                raise OrbitError(
                    "INVALID_PARAMS",
                    f"记录 {start.record_id} 不含 CR3BP 轨迹，不能作为族延拓起点",
                    status=ConvergenceState.FAILED,
                    cause=FailureCause.INVALID_INPUT,
                )
            classification = record.meta.get("classification", {})
            family = classification.get("orbit_family")
            if family is not None and family != selection:
                raise OrbitError(
                    "INVALID_PARAMS",
                    f"记录 {start.record_id} 的族为 {family!r}，与请求族 {selection!r} 不一致",
                    status=ConvergenceState.FAILED,
                    cause=FailureCause.INVALID_INPUT,
                )
            scalars = record.meta.get("scalars", {})
            parameters = dict(scalars.get("parameters") or {})
            record_point = classification.get("libration_point")
            if record_point is None:
                for key in ("libration_point", "collinear_point", "point"):
                    record_point = parameters.get(key)
                    if record_point is not None:
                        break
            _validate_family_start_point(
                f"记录 {start.record_id}",
                record_point,
                libration_point,
            )
            period = scalars.get("period")
            orbit = Orbit(states=states, times=times, system=system)
            orbit.family_type = selection
            orbit.period = (
                float(period)
                if period is not None
                else (float(times[-1] - times[0]) if len(times) >= 2 else None)
            )
            orbit.parameters = parameters
            if record_point is not None:
                orbit.parameters.setdefault("libration_point", int(record_point))
            return orbit
        if source == "design_result":
            declared = getattr(start, "family_type", None) or getattr(start, "orbit_type", None)
            compatible = declared == selection
            if not compatible and selection == "lissajous":
                compatible = declared in {"l4", "l5", "lissajous"}
            if not compatible and selection in {
                "short_period_orbit",
                "long_period_orbit",
                "horseshoe",
            }:
                compatible = bool(declared) and str(declared).endswith(selection)
            if declared is not None and not compatible:
                raise OrbitError(
                    "INVALID_PARAMS",
                    f"起点轨道族为 {declared!r}，与请求族 {selection!r} 不一致",
                    status=ConvergenceState.FAILED,
                    cause=FailureCause.INVALID_INPUT,
                )
            times = np.asarray(start.times, dtype=float)
            states = np.asarray(start.states, dtype=float)
            orbit = Orbit(states=states, times=times, system=system)
            orbit.family_type = selection
            orbit.period = (
                float(start.period)
                if start.period is not None
                else (float(times[-1] - times[0]) if len(times) >= 2 else None)
            )
            orbit.parameters = dict(start.parameters)
            start_point = None
            for key in ("libration_point", "collinear_point", "point"):
                start_point = orbit.parameters.get(key)
                if start_point is not None:
                    break
            if start_point is None:
                for label in (
                    getattr(start, "orbit_type", None),
                    getattr(start, "family_type", None),
                    declared,
                ):
                    start_point = _family_point_from_label(label)
                    if start_point is not None:
                        break
            _validate_family_start_point("族延拓起点", start_point, libration_point)
            if start_point is not None:
                orbit.parameters.setdefault("libration_point", int(start_point))
            return orbit
        raise OrbitError(
            "INVALID_PARAMS",
            f"未知族延拓起点来源：{source!r}",
            status=ConvergenceState.FAILED,
            cause=FailureCause.INVALID_INPUT,
        )

    def _run_orbit_family_task(
        self,
        request: OrbitFamilySpec | OrbitFamilyTaskRequest,
        progress_callback: ProgressCallback | None = None,
    ) -> OrbitFamilyDesignResponse:
        """轨道族延拓：生成 CR3BP 成员并逐成员执行星历修正。

        十五个族共用算法层的族分派表。每个生成成员同时保留 CR3BP 参考
        轨道与星历修正后的任务轨道。单个成员的星历修正失败写入该成员的
        状态三元组，不中断其他成员。成功成员按一轨一记录写入轨道库，
        每条记录同时保存 CR3BP 与星历数组段。
        """
        from .models.design import DesignWindow, OrbitDesignAdvanced
        from .models.task_sources import BuiltinFamilyStart

        if isinstance(request, OrbitFamilyTaskRequest):
            spec = request.resolved_spec
            window = request.window
            advanced = request.advanced
            start = request.start
        elif isinstance(request, OrbitFamilySpec):
            spec = request.resolved
            window = DesignWindow()
            advanced = OrbitDesignAdvanced()
            start = BuiltinFamilyStart()
        else:
            spec = request
            window = DesignWindow()
            advanced = OrbitDesignAdvanced()
            start = BuiltinFamilyStart()
        try:
            _emit_progress(progress_callback, 0.0, f"轨道族生成开始：{spec.orbit_type}")
            seed = self._resolve_family_start(start, spec.orbit_type, spec.libration_point)
            from e2m2e.algorithm.catalog_sweep import FamilySweepPoint, run_family_sweep

            outcome = run_family_sweep(
                [
                    FamilySweepPoint(
                        orbit_type=spec.orbit_type,
                        libration_point=spec.libration_point,
                        n_orbits=spec.n_orbits,
                        kwargs=_family_entry_kwargs(spec),
                        seed_orbit=seed,
                    )
                ]
            )[0]
            if outcome.result is None:
                if isinstance(outcome.exception, OrbitError):
                    raise outcome.exception
                if outcome.exception is not None:
                    raise tool_failure_orbit_error(
                        outcome.exception, "FAMILY_GENERATION_FAILED"
                    ) from outcome.exception
                raise OrbitError(
                    "FAMILY_GENERATION_FAILED",
                    outcome.message,
                    status=outcome.status,
                    cause=outcome.cause,
                )
            response = _family_generation_payload(
                outcome.result,
                direction=(spec.direction if spec.orbit_type == "low_lunar_orbit" else None),
                resonance_direction=(
                    spec.resonance_direction if spec.orbit_type == "resonant_orbit" else None
                ),
            )
        except OrbitError:
            raise
        except Exception as exc:
            raise tool_failure_orbit_error(exc, "FAMILY_GENERATION_FAILED") from exc

        orbits = list(response.orbits)
        if orbits:
            _emit_progress(progress_callback, 0.1, "轨道族参考成员生成完成，开始逐成员星历修正")
        from e2m2e.algorithm.design import DesignKernelCache, design_cr3bp_orbit_from_reference

        from .facade import _design_result_to_details

        kernel_cache = DesignKernelCache(self._config.kernel_dir)
        mission_results: list[Any | None] = [None] * len(orbits)
        member_statuses: list[tuple[ConvergenceState, FailureCause, str]] = []
        succeeded = 0
        failed = 0
        for index, member in enumerate(orbits):
            try:
                design_type, member_request = _family_member_design_request(
                    spec, window, advanced, member
                )
                result = design_cr3bp_orbit_from_reference(
                    member_request,
                    member,
                    orbit_type=design_type,
                    spice=kernel_cache,
                    kernel_dir=self._config.kernel_dir,
                )
                status = result.status
                if not isinstance(status, ConvergenceState):
                    status = ConvergenceState(status)
                cause = result.cause
                if not isinstance(cause, FailureCause):
                    cause = FailureCause(cause)
                message = str(getattr(result, "message", ""))
                has_ephemeris = getattr(result, "ephemeris", None) is not None
                if status is ConvergenceState.CONVERGED and has_ephemeris:
                    succeeded += 1
                    mission_results[index] = result
                else:
                    failed += 1
                    if has_ephemeris:
                        mission_results[index] = result
                    elif status is ConvergenceState.CONVERGED:
                        status = ConvergenceState.FAILED
                        cause = FailureCause.LEVEL1_CORRECTION_FAILED
                        message = message or "星历修正未产出星历"
                member_statuses.append((status, cause, message))
            except RustExtensionUnavailableError as exc:
                raise tool_failure_orbit_error(exc, "FAMILY_GENERATION_FAILED") from exc
            except FileNotFoundError as exc:
                raise tool_failure_orbit_error(exc, "FAMILY_GENERATION_FAILED") from exc
            except OrbitError:
                raise
            except Exception as exc:
                status = getattr(exc, "status", ConvergenceState.FAILED)
                if not isinstance(status, ConvergenceState):
                    status = ConvergenceState(status)
                cause = getattr(exc, "cause", FailureCause.LEVEL1_CORRECTION_FAILED)
                if not isinstance(cause, FailureCause):
                    cause = FailureCause(cause)
                message = str(exc) or type(exc).__name__
                failed += 1
                member_statuses.append((status, cause, message))
            if orbits:
                _emit_progress(
                    progress_callback,
                    0.1 + 0.8 * (index + 1) / len(orbits),
                    f"成员星历修正 {index + 1}/{len(orbits)}",
                )

        task_status = response.status
        task_cause = response.cause
        task_message = response.message
        if task_status is ConvergenceState.CONVERGED and succeeded == 0 and failed > 0:
            task_status = ConvergenceState.FAILED
            task_cause = FailureCause.LEVEL1_CORRECTION_FAILED
            task_message = f"族生成 {len(orbits)} 个 CR3BP 成员，全部星历修正失败"
        elif task_status is ConvergenceState.CONVERGED and failed > 0:
            task_message = f"{task_message}，星历修正成功 {succeeded}，失败 {failed}"
        stop_reason = _family_stop_reason(
            response.status,
            response.cause,
            requested=spec.n_orbits,
            generated=len(orbits),
            succeeded=succeeded,
            failed=failed,
        )

        family_id, record_ids = self.auto_ingest_family_records(
            lambda: catalog_ingest.build_family_records(
                request,
                family=response,
                status=response.status,
                cause=response.cause,
                message=response.message,
                requested_members=spec.n_orbits,
                generated_members=len(orbits),
                mission_results=mission_results,
            )
        )
        record_by_index: dict[int, str] = {}
        record_indices = [index for index, item in enumerate(mission_results) if item is not None]
        for index, record_id in zip(record_indices, record_ids, strict=False):
            record_by_index[index] = record_id

        members: list[OrbitDesignMember] = []
        for index, orbit in enumerate(orbits):
            status, cause, message = member_statuses[index]
            mission = mission_results[index]
            details = _design_result_to_details(mission) if mission is not None else None
            label = (
                response.member_taxonomy_labels[index]
                if index < len(response.member_taxonomy_labels)
                else None
            )
            parameters = dict(getattr(orbit, "parameters", {}) or {})
            if spec.libration_point is not None:
                parameters.setdefault("libration_point", spec.libration_point)
            trajectory = OrbitDesignTrajectory(
                states=np.asarray(orbit.states, dtype=float).tolist(),
                times=np.asarray(orbit.times, dtype=float).tolist(),
                period=getattr(orbit, "period", None),
                family_type=getattr(orbit, "family_type", spec.orbit_type),
                closure_error=getattr(orbit, "closure_error", None),
            )
            members.append(
                OrbitDesignMember(
                    status=status,
                    cause=cause,
                    message=message,
                    orbit_type=spec.orbit_type,
                    libration_point=spec.libration_point,
                    record_id=record_by_index.get(index),
                    family_id=family_id,
                    member_index=index,
                    taxonomy_labels=[label] if label is not None else [],
                    parameters=parameters,
                    orbit=details if details is not None else trajectory,
                )
            )
        _emit_progress(progress_callback, 1.0, "轨道族延拓完成")
        return OrbitFamilyDesignResponse(
            status=task_status,
            cause=task_cause,
            message=task_message,
            members=members,
            requested_members=spec.n_orbits,
            generated_members=len(orbits),
            succeeded_members=succeeded,
            failed_members=failed,
            stop_reason=stop_reason,
            family_id=family_id,
            family_type=response.family_type,
            taxonomy_labels=response.taxonomy_labels,
            system={"mu": getattr(response.system, "mu", None)},
            metadata=response.metadata,
        )

    @mcp_exposed(request_model=CatalogQueryRequest)
    def catalog_query(self, **params) -> CatalogQueryResponse:
        """多维过滤查询，返回摘要列表（不含数组段与请求快照）。"""
        try:
            request = CatalogQueryRequest(**params)
        except ValidationError as exc:
            raise invalid_params_orbit_error(str(exc)) from exc
        try:
            summaries = self._open_catalog().query(_to_catalog_filter(request))
        except CatalogError as exc:
            raise _catalog_read_failed(exc) from exc
        records = [_summary_from_index(summary) for summary in summaries]
        return CatalogQueryResponse(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message=f"查询完成：{len(records)} 条记录",
            records=records,
        )

    @mcp_exposed(request_model=CatalogGetRequest)
    def catalog_get(self, **params) -> CatalogRecordResponse:
        """按 record_id 取完整记录（含数组段）。不存在抛 ``RECORD_NOT_FOUND``。"""
        try:
            request = CatalogGetRequest(**params)
        except ValidationError as exc:
            raise invalid_params_orbit_error(str(exc)) from exc
        record = self._get_record(request.record_id)
        return _record_to_response(record)

    @mcp_exposed(request_model=CatalogDeleteRequest)
    def catalog_delete(self, **params) -> CatalogDeleteResponse:
        """按 record_id 删除记录（文件与索引条目）。删除不可撤销。"""
        try:
            request = CatalogDeleteRequest(**params)
            self._open_catalog().delete(request.record_id)
        except RecordNotFoundError as exc:
            raise _record_not_found(exc) from exc
        except (CatalogError, OSError) as exc:
            raise _catalog_write_failed(exc) from exc
        except ValidationError as exc:
            raise invalid_params_orbit_error(str(exc)) from exc
        return CatalogDeleteResponse(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message=f"记录已删除：{request.record_id}",
            record_id=request.record_id,
            deleted=True,
        )

    @mcp_exposed(request_model=CatalogTagRequest)
    def catalog_tag(self, **params) -> CatalogTagResponse:
        """写教学标注入 JSON 记录（随文件走）。tags 整体替换，note=None 保留。"""
        try:
            request = CatalogTagRequest(**params)
            meta = self._open_catalog().tag(request.record_id, request.tags, request.note)
        except RecordNotFoundError as exc:
            raise _record_not_found(exc) from exc
        except (CatalogError, OSError) as exc:
            raise _catalog_write_failed(exc) from exc
        except ValidationError as exc:
            raise invalid_params_orbit_error(str(exc)) from exc
        return CatalogTagResponse(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message=f"标注已写入：{request.record_id}",
            record=_summary_from_meta(meta),
        )

    @mcp_exposed(request_model=CatalogExportRequest)
    def catalog_export(self, **params) -> CatalogExportResponse:
        """把查询子集打包导出（标注随包）。包可直接作为库打开。"""
        try:
            request = CatalogExportRequest(**params)
        except ValidationError as exc:
            raise invalid_params_orbit_error(str(exc)) from exc
        try:
            record_ids = self._open_catalog().export(_to_catalog_filter(request), request.dest)
        except (CatalogError, OSError) as exc:
            raise _catalog_write_failed(exc) from exc
        return CatalogExportResponse(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message=f"导出完成：{len(record_ids)} 条记录，写入 {request.dest}",
            dest=request.dest,
            record_ids=record_ids,
            exported_count=len(record_ids),
        )

    @mcp_exposed
    def catalog_terminology(self) -> CatalogTerminologyResponse:
        """术语清单：分类学标签图例 + orbit_class 闭值集 +
        orbit_family 闭值集 + transfer_type 闭值集，无参数。包版本即术语
        版本：调用方每会话取一次、升级后刷新，未知标签按可读规范串原样
        渲染。"""
        from e2m2e.data.catalog.terminology import (
            ORBIT_CLASSES,
            RECORD_ORBIT_FAMILIES,
            TRANSFER_TYPES,
            label_legend,
        )

        legend = label_legend()
        return CatalogTerminologyResponse(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message=(
                f"术语清单：{len(legend)} 标签 / "
                f"{len(ORBIT_CLASSES)} 类别 / "
                f"{len(RECORD_ORBIT_FAMILIES)} 族名 / {len(TRANSFER_TYPES)} 转移类型"
            ),
            taxonomy_labels=legend,
            orbit_classes=list(ORBIT_CLASSES),
            orbit_families=list(RECORD_ORBIT_FAMILIES),
            transfer_types=list(TRANSFER_TYPES),
        )

    def _run_orbit_sweep_task(
        self,
        request: OrbitSweepTaskRequest,
        progress_callback: ProgressCallback | None = None,
    ) -> OrbitSweepDesignResponse:
        """参数空间扫描批量生成并入库（编排复用 Rust 族生成）。

        网格 = 族 × 平动点 × 主参数维度（一维振幅/近月点高度、能量窗口、
        lissajous 二维振幅，三选一）。月心族 direct_prograde_orbit 不带平动点维度。部分
        参数点失败时已产出的记录保留，失败原因逐点可查（软失败
        语义）。
        """
        try:
            points = _expand_sweep_points(request)
        except ValidationError as exc:
            raise invalid_params_orbit_error(str(exc)) from exc
        from e2m2e.algorithm.catalog_sweep import FamilySweepPoint, run_family_sweep

        sweep_points = [
            FamilySweepPoint(
                orbit_type=plan.family_request.orbit_type,
                libration_point=plan.libration_point,
                n_orbits=plan.family_request.n_orbits,
                kwargs=_family_entry_kwargs(plan.family_request.resolved),
                jacobi_window=plan.jacobi_window,
            )
            for plan in points
        ]
        raw_outcomes = run_family_sweep(sweep_points)

        outcomes: list[OrbitSweepPointOutcome] = []
        members: list[OrbitDesignMember] = []
        family_ids: list[str] = []
        failed = 0
        for plan, outcome in zip(points, raw_outcomes, strict=True):
            member_rows = None
            if outcome.result is not None:
                family = outcome.result.family
                _, member_rows = catalog_ingest.family_member_rows(
                    family,
                    list(family.orbits),
                    periodicity=family.metadata.get("periodicity", "periodic"),
                    context="design_orbit",
                    resonance_direction=(
                        plan.family_request.resonance_direction
                        if family.family_type == "resonant_orbit"
                        else None
                    ),
                    direction=(
                        plan.family_request.direction
                        if family.family_type == "low_lunar_orbit"
                        else None
                    ),
                )
            family_id, record_ids = self._ingest_sweep_outcome(
                outcome, plan.family_request, member_rows
            )
            if family_id is not None:
                family_ids.append(family_id)
            if outcome.result is None:
                failed += 1
                members.append(
                    OrbitDesignMember(
                        status=outcome.status,
                        cause=outcome.cause,
                        message=outcome.message,
                        orbit_type=plan.family_request.orbit_type,
                        libration_point=plan.libration_point,
                        parameters={
                            "parameter_km": plan.parameter_km,
                            "jacobi_window": plan.jacobi_window,
                            "amplitudes_km": plan.amplitudes_km,
                        },
                    )
                )
            else:
                family = outcome.result.family
                assert member_rows is not None
                for index, orbit in enumerate(family.orbits):
                    label = member_rows[index]["taxonomy_label"]
                    members.append(
                        OrbitDesignMember(
                            status=ConvergenceState.CONVERGED,
                            cause=FailureCause.NONE,
                            message="扫描成员生成完成",
                            orbit_type=plan.family_request.orbit_type,
                            libration_point=plan.libration_point,
                            record_id=record_ids[index] if index < len(record_ids) else None,
                            family_id=family_id,
                            member_index=index,
                            taxonomy_labels=[label] if label is not None else [],
                            parameters=dict(getattr(orbit, "parameters", {})),
                            orbit=OrbitDesignTrajectory(
                                states=orbit.states.tolist(),
                                times=orbit.times.tolist(),
                                period=orbit.period,
                                family_type=orbit.family_type,
                                closure_error=getattr(orbit, "closure_error", None),
                            ),
                        )
                    )
            outcomes.append(
                OrbitSweepPointOutcome(
                    orbit_type=plan.family_request.orbit_type,
                    libration_point=plan.libration_point,
                    parameter_km=plan.parameter_km,
                    jacobi_window=(
                        [plan.jacobi_window[0], plan.jacobi_window[1]]
                        if plan.jacobi_window is not None
                        else None
                    ),
                    amplitudes_km=(
                        [plan.amplitudes_km[0], plan.amplitudes_km[1]]
                        if plan.amplitudes_km is not None
                        else None
                    ),
                    status=outcome.status,
                    cause=outcome.cause,
                    message=outcome.message,
                    family_id=family_id,
                    generated_members=(
                        outcome.result.generated_members if outcome.result is not None else 0
                    ),
                )
            )
        succeeded = len(family_ids)
        soft_empty = len(points) - succeeded - failed
        message = (
            f"扫描完成：{succeeded} 个参数点入库（逐成员记录），"
            f"{failed} 点失败，共 {len(points)} 点"
        )
        if soft_empty:
            message += f"（{soft_empty} 点软失败无成员产出）"
        return OrbitSweepDesignResponse(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message=message,
            members=members,
            points=outcomes,
            requested_points=len(points),
            family_ids=family_ids,
            succeeded=succeeded,
            failed=failed,
        )
