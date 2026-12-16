"""轨道设计任务（design_orbit）公开入口与任务编排。

`design_orbit` 是轨道设计任务的唯一公开入口，按请求的 ``kind`` 分派
驻留单轨设计、轨道族延拓、参数扫描、拟 DRO 单条设计与分支延拓、转移设计
与相对运动轨道设计。
轨道库只负责记录查询与写入，不承担设计任务编排。
"""

from __future__ import annotations

import dataclasses
import math
from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING, Any, Literal, cast

import numpy as np
from pydantic import ValidationError

from e2m2e.algorithm.results import FamilyGenerationResult
from e2m2e.data.catalog import geometric_amplitude_km
from e2m2e.data.constants.bodies import MOON
from e2m2e.data.templates import SEGMENTED_CORRECTION_ORBIT_TYPES
from e2m2e.data.types.orbit import Orbit, OrbitFamily
from e2m2e.exceptions import RustExtensionUnavailableError
from e2m2e.status import ConvergenceState, FailureCause

from . import catalog_ingest
from .catalog import Catalog
from .config import Config
from .models import (
    BplaneInfo,
    BuiltinFamilyStart,
    DepartureAsymptote,
    DesignOrbitRequest,
    DesignOrbitResult,
    DesignWindow,
    FamilyStopReason,
    ManeuverEvent,
    OrbitDesignAdvanced,
    OrbitDesignMember,
    OrbitDesignTaskRequest,
    OrbitError,
    OrbitFamilyDesignResponse,
    OrbitFamilySpec,
    OrbitFamilyTaskRequest,
    OrbitSweepDesignResponse,
    OrbitSweepPointOutcome,
    OrbitSweepTaskRequest,
    QuasiDroBranch,
    QuasiDroContinuationRequest,
    QuasiDroContinuationResponse,
    QuasiDroDesignRequest,
    QuasiDroDesignResponse,
    QuasiDroStopReason,
    QuasiDroTorus,
    RelativeManeuver,
    RelativeMotionDesignRequest,
    RelativeMotionDesignResponse,
    SingleOrbitDesignResponse,
    TransferCandidate,
    TransferDesignRequest,
    TransferDesignResponse,
)
from .models.design import OrbitDesignDetails
from .models.design_results import OrbitDesignTrajectory
from .models.family import (
    _FAMILY_DEFAULT_LIBRATION_POINT,
    _FAMILY_LIBRATION_POINT_RANGES,
    OrbitFamilyDetails,
    ResolvedOrbitFamilySpec,
)
from .serialization import (
    details_to_dict,
    ephemeris_to_dict,
    finite_or_none,
    invalid_params_orbit_error,
    result_triplet,
    serialize_value,
    tool_failure_orbit_error,
)
from .tooling import ProgressCallback, emit_progress, mcp_exposed

__all__ = ["design_orbit"]

if TYPE_CHECKING:
    from e2m2e.algorithm.design import OrbitDesignResult

# ---- 设计结果转换与进度适配 ----


def _design_result_to_details(result: OrbitDesignResult) -> OrbitDesignDetails:
    """把 ``OrbitDesignResult`` 翻译为 ``OrbitDesignDetails``（含几何字段）。

    纯翻译、无副作用、不依赖 SPICE。elliptical_lunar_frozen_orbit 场景下 ``cr3bp_orbit`` /
    ``correction`` 为 None，对应字段输出默认值（mu=None、states/times 空、
    correction_iterations=0）。CR3BP 场景下从 ``cr3bp_orbit`` 提取
    ``states`` / ``times`` / ``mu``，并对参考周期轨道做分类学实测打标
    （#581，使用整条轨迹，无额外传播）。
    """
    from e2m2e.algorithm.orbit_taxonomy import classify_orbit

    cr3bp_orbit = result.cr3bp_orbit
    correction = result.correction
    taxonomy_labels: list[str] = []
    parameters: dict[str, Any] = {}
    if cr3bp_orbit is not None:
        mu = getattr(cr3bp_orbit.system, "mu", None)
        states = cr3bp_orbit.states.tolist()
        times = cr3bp_orbit.times.tolist()
        parameters = {
            key: serialize_value(value)
            for key, value in (getattr(cr3bp_orbit, "parameters", {}) or {}).items()
        }
        taxonomy_labels = list(
            classify_orbit(cr3bp_orbit.states, cr3bp_orbit.times, mu=mu).canonical_labels
        )
    else:
        mu = None
        states = []
        times = []
    return OrbitDesignDetails(
        orbit_type=result.orbit_type,
        epoch_utc=result.epoch_utc,
        duration_day=result.duration_day,
        initial_state=result.initial_state.tolist(),
        cr3bp_jacobi=result.cr3bp_jacobi,
        status=result.status,
        cause=result.cause,
        message=result.message,
        correction_iterations=correction.iterations if correction else 0,
        correction_method=result.correction_method,
        force_config=result.force_config,
        mu=mu,
        period=getattr(cr3bp_orbit, "period", None) if cr3bp_orbit is not None else None,
        closure_error=(
            getattr(cr3bp_orbit, "closure_error", None) if cr3bp_orbit is not None else None
        ),
        states=states,
        times=times,
        parameters=parameters,
        taxonomy_labels=taxonomy_labels,
        orbit_class=result.orbit_class,
        ephemeris=ephemeris_to_dict(result.ephemeris),
        drift_e=result.drift_e,
        drift_aop_deg=result.drift_aop_deg,
        drift_rp_km=result.drift_rp_km,
        secular_aop_rate_deg_per_year=result.secular_aop_rate_deg_per_year,
    )


def _single_design_response(details: OrbitDesignDetails) -> SingleOrbitDesignResponse:
    """把单轨详细结果放入三类任务共享的成员响应。"""
    return SingleOrbitDesignResponse(
        status=details.status,
        cause=details.cause,
        message=details.message,
        members=[
            OrbitDesignMember(
                status=details.status,
                cause=details.cause,
                message=details.message,
                orbit_type=details.orbit_type,
                record_id=details.record_id,
                parameters=dict(details.parameters),
                taxonomy_labels=details.taxonomy_labels,
                orbit=details,
            )
        ],
    )


def _grid_progress(
    callback: ProgressCallback | None, total: int, label: str
) -> Callable[[int], None] | None:
    """网格搜索 delta 回调转 fraction 回调的适配器（#576）。

    搜索内核每完成一个网格任务发一次 ``delta``。映射到 (0.1, 0.9) 区间，起止两端
    由调用方上报。无回调返回 None（零开销直通）。WSB 网格搜索使用此实现。
    """
    if callback is None:
        return None
    total = max(total, 1)
    seen = [0]

    def on_delta(delta: int) -> None:
        seen[0] += delta
        done = min(seen[0], total)
        emit_progress(callback, 0.1 + 0.8 * done / total, f"{label} {done}/{total}")

    return on_delta


def _wsb_search_progress(
    callback: ProgressCallback | None, request: TransferDesignRequest
) -> Callable[[int], None] | None:
    """weak_stability_boundary 网格搜索 delta 回调转 fraction 回调的适配器（#576）。

    WSB 是首个暴露搜索进度回调的转移路径（Rust 侧每完成一个
    ``(sun_phase, tof)`` 网格任务发一次 delta）。非 WSB 或无回调返回 None
    （零开销直通）。
    """
    if callback is None or request.transfer_type != "weak_stability_boundary":
        return None
    params = request.wsb_search_params
    if params is None:
        from e2m2e.algorithm.transfer import WsbSearchParams

        params = WsbSearchParams()
    return _grid_progress(
        callback,
        params.n_sun_phase * params.n_tof,
        "weak_stability_boundary 网格搜索",
    )


# ---- 族延拓与参数扫描编排 ----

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
    """读取成员周期，缺失时退回状态时间跨度。"""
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


# ---- 轨道库交互与设计任务执行 ----


def _ingest_sweep_outcome(
    catalog: Catalog,
    outcome: Any,
    family_request: Any,
    member_rows: list[dict[str, Any]] | None = None,
) -> tuple[str | None, list[str]]:
    """扫描单点结果逐成员入库，返回批次和成员记录标识。"""
    result = outcome.result
    if result is None:
        return None, []
    return catalog.auto_ingest_family_records(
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


def _resolve_family_start(
    catalog: Catalog,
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
        record = catalog.get_record(start.record_id)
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


def _resolve_quasi_dro_seed(catalog: Catalog, seed: Any) -> Orbit:
    """解析拟 DRO 的平面 DRO 种子。"""
    source = getattr(seed, "source", None)
    if source == "builtin_dro":
        from e2m2e.algorithm.family.orbits.dro import design_dro

        try:
            orbit = design_dro(float(seed.amplitude_km))
        except OrbitError:
            raise
        except Exception as exc:
            raise tool_failure_orbit_error(exc, "QUASI_DRO_SEED_FAILED") from exc
    else:
        resolved = _resolve_family_start(catalog, seed, "dro")
        if resolved is None:
            raise invalid_params_orbit_error("无法解析拟 DRO 种子轨道")
        orbit = resolved
    if orbit.period is None or float(orbit.period) <= 0.0:
        raise invalid_params_orbit_error("拟 DRO 种子轨道缺少有效周期")
    states = np.asarray(orbit.states, dtype=float)
    if states.ndim != 2 or states.shape[1] != 6 or states.shape[0] == 0:
        raise invalid_params_orbit_error("拟 DRO 种子轨道状态须为非空的 (N, 6) 数组")
    if float(np.max(np.abs(states[:, [2, 5]]))) > 1e-8:
        raise invalid_params_orbit_error("拟 DRO 种子须为平面 DRO，z 与 vz 应接近零")
    return orbit


def _quasi_dro_torus_model(result: Any) -> QuasiDroTorus:
    """把算法层拟 DRO 结果翻译为可序列化响应模型。"""
    optional = finite_or_none
    return QuasiDroTorus(
        branch=QuasiDroBranch(result.branch.value),
        surface_states=np.asarray(result.surface_states, dtype=float).tolist(),
        phases_xy=np.asarray(result.phases_xy, dtype=float).tolist(),
        phases_z=np.asarray(result.phases_z, dtype=float).tolist(),
        rotation_numbers=[optional(value) for value in result.rotation_numbers],
        second_periods=[optional(value) for value in result.second_periods],
        second_period_days=[
            optional(value) if value is not None else None for value in result.second_period_days
        ],
        mean_amplitudes=[optional(value) for value in result.mean_amplitudes],
        max_deviations=[optional(value) for value in result.max_deviations],
        strobe_period=float(result.strobe_period),
        invariance_residual=optional(result.invariance_residual),
        conjugacy_residual=optional(result.conjugacy_residual),
        lunar_distance_min=optional(result.lunar_distance_min),
        lunar_distance_max=optional(result.lunar_distance_max),
        lunar_distance_min_km=optional(result.lunar_distance_min_km),
        lunar_distance_max_km=optional(result.lunar_distance_max_km),
        newton_iterations=int(result.newton_iterations),
        residual_history=[
            float(value) for value in result.residual_history if math.isfinite(float(value))
        ],
        trajectory_states=(
            np.asarray(result.trajectory_states, dtype=float).tolist()
            if result.trajectory_states is not None
            else []
        ),
        trajectory_times=(
            np.asarray(result.trajectory_times, dtype=float).tolist()
            if result.trajectory_times is not None
            else []
        ),
        trajectory_phases_xy=(
            np.asarray(result.trajectory_phases_xy, dtype=float).tolist()
            if result.trajectory_phases_xy is not None
            else []
        ),
        trajectory_phases_z=(
            np.asarray(result.trajectory_phases_z, dtype=float).tolist()
            if result.trajectory_phases_z is not None
            else []
        ),
        phase_xy=optional(result.phase_xy) if result.phase_xy is not None else None,
        phase_z=optional(result.phase_z) if result.phase_z is not None else None,
    )


def _quasi_dro_member(result: Any) -> OrbitDesignMember:
    """把算法层拟 DRO 结果投影为共享成员模型。"""
    return OrbitDesignMember(
        status=result.status,
        cause=result.cause,
        message=result.message,
        orbit_type="quasi_dro",
        parameters={
            "branch": result.branch.value,
            "w_xy": finite_or_none(result.mean_amplitudes[0]),
            "w_z": finite_or_none(result.mean_amplitudes[1]),
            "strobe_period": finite_or_none(result.strobe_period),
        },
        orbit=_quasi_dro_torus_model(result),
    )


def _run_quasi_dro_design_task(
    task: QuasiDroDesignRequest, catalog: Catalog
) -> QuasiDroDesignResponse:
    """执行单条 CRTBP 拟 DRO 设计。"""
    from e2m2e.algorithm.torus import TorusError, design_quasi_dro

    seed_orbit = _resolve_quasi_dro_seed(catalog, task.seed)
    try:
        result = design_quasi_dro(
            seed_orbit,
            w_xy=task.w_xy,
            w_z=task.w_z,
            strobe_period=task.strobe_period,
            n_xy=task.n_xy,
            n_z=task.n_z,
            phase_xy=task.phase_xy,
            phase_z=task.phase_z,
            sample_periods=task.sample_periods,
            samples_per_period=task.samples_per_period,
            tolerance=task.tolerance,
            max_iterations=task.max_iterations,
        )
    except OrbitError:
        raise
    except TorusError as exc:
        raise invalid_params_orbit_error(str(exc)) from exc
    except Exception as exc:
        raise tool_failure_orbit_error(exc, "QUASI_DRO_DESIGN_FAILED") from exc
    return QuasiDroDesignResponse(
        status=result.status,
        cause=result.cause,
        message=result.message,
        branch=QuasiDroBranch(result.branch.value),
        w_xy=task.w_xy,
        w_z=task.w_z,
        members=[_quasi_dro_member(result)],
    )


def _run_quasi_dro_continuation_task(
    task: QuasiDroContinuationRequest, catalog: Catalog
) -> QuasiDroContinuationResponse:
    """执行固定频闪周期下的拟 DRO 单分支延拓。"""
    from e2m2e.algorithm.torus import TorusError, continue_quasi_dro

    seed_orbit = _resolve_quasi_dro_seed(catalog, task.seed)
    try:
        result = continue_quasi_dro(
            seed_orbit,
            direction=task.direction,
            start_amplitudes=task.start_amplitudes,
            target_amplitudes=task.target_amplitudes,
            max_members=task.max_members,
            n_xy=task.n_xy,
            n_z=task.n_z,
            strobe_period=task.strobe_period,
            tolerance=task.tolerance,
            max_iterations=task.max_iterations,
            initial_step=task.initial_step,
            min_step=task.min_step,
            max_step=task.max_step,
        )
    except OrbitError:
        raise
    except TorusError as exc:
        raise invalid_params_orbit_error(str(exc)) from exc
    except Exception as exc:
        raise tool_failure_orbit_error(exc, "QUASI_DRO_CONTINUATION_FAILED") from exc
    members = [_quasi_dro_member(member) for member in result.members]
    return QuasiDroContinuationResponse(
        status=result.status,
        cause=result.cause,
        message=result.message,
        requested_members=task.max_members,
        generated_members=len(members),
        stop_reason=QuasiDroStopReason(result.stop_reason.value),
        members=members,
    )


def _run_orbit_family_task(
    request: OrbitFamilySpec | OrbitFamilyTaskRequest,
    catalog: Catalog,
    config: Config,
    progress_callback: ProgressCallback | None = None,
) -> OrbitFamilyDesignResponse:
    """轨道族延拓：生成 CR3BP 成员并逐成员执行星历修正。

    十五个族共用算法层的族分派表。每个生成成员同时保留 CR3BP 参考
    轨道与星历修正后的任务轨道。单个成员的星历修正失败写入该成员的
    状态三元组，不中断其他成员。成功成员按一轨一记录写入轨道库，
    每条记录同时保存 CR3BP 与星历数组段。
    """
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
        emit_progress(progress_callback, 0.0, f"轨道族生成开始：{spec.orbit_type}")
        seed = _resolve_family_start(catalog, start, spec.orbit_type, spec.libration_point)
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
        emit_progress(progress_callback, 0.1, "轨道族参考成员生成完成，开始逐成员星历修正")
    from e2m2e.algorithm.design import DesignKernelCache, design_cr3bp_orbit_from_reference

    kernel_cache = DesignKernelCache(config.kernel_dir)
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
                kernel_dir=config.kernel_dir,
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
            emit_progress(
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

    family_id, record_ids = catalog.auto_ingest_family_records(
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
    emit_progress(progress_callback, 1.0, "轨道族延拓完成")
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


def _run_orbit_sweep_task(
    request: OrbitSweepTaskRequest,
    catalog: Catalog,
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
        family_id, record_ids = _ingest_sweep_outcome(
            catalog, outcome, plan.family_request, member_rows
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
        f"扫描完成：{succeeded} 个参数点入库（逐成员记录），{failed} 点失败，共 {len(points)} 点"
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


# ---- 转移与相对运动设计 ----


def _run_transfer_task(
    request: TransferDesignRequest,
    catalog: Catalog,
    progress_callback: ProgressCallback | None = None,
) -> TransferDesignResponse:
    """执行转移设计任务并写入轨道库。"""
    try:
        from e2m2e.algorithm.transfer import (
            AsymptoteParams,
            EngineConfig,
            PcnBplaneTarget,
            TliParams,
            transfer_orbit,
        )

        tli_params = TliParams(
            epoch=request.tli_epoch,
            parking_alt_km=request.parking_alt_km,
            inclination_deg=request.incl_deg,
            flight_path_angle_deg=request.flight_path_deg,
        )
        tof_range = (
            (float(request.tof_range[0]), float(request.tof_range[1]))
            if request.tof_range
            else None
        )
        engine_config = (
            EngineConfig(**request.engine_config) if request.engine_config is not None else None
        )
        pcn_bplane_target = (
            PcnBplaneTarget(**request.bplane_target.model_dump())
            if request.bplane_target is not None
            else None
        )
        pcn_departure_asymptote = (
            AsymptoteParams(**request.departure_asymptote.model_dump())
            if request.departure_asymptote is not None
            else None
        )
        if request.transfer_type == "patched_conic":
            if (pcn_bplane_target is None) == (pcn_departure_asymptote is None):
                raise invalid_params_orbit_error(
                    "patched_conic 转移须在 bplane_target 与 departure_asymptote 中恰给一个"
                )
        elif pcn_bplane_target is not None or pcn_departure_asymptote is not None:
            raise invalid_params_orbit_error(
                "bplane_target/departure_asymptote 仅适用于 transfer_type='patched_conic'"
            )
        emit_progress(progress_callback, 0.0, f"转移设计开始：{request.transfer_type}")
        result = transfer_orbit(
            request.transfer_type,
            target_ephemeris=request.target_ephemeris,
            tli_params=tli_params,
            tof_range=tof_range,
            target_orbit_radius_km=request.target_orbit_radius_km,
            lga_search_params=request.lga_search_params,
            wsb_search_params=request.wsb_search_params,
            engine_config=engine_config,
            initial_mass=request.initial_mass,
            n_segments=request.n_segments,
            target_oe=(
                (request.target_oe[0], request.target_oe[1], request.target_oe[2])
                if request.target_oe is not None
                else None
            ),
            solver_method=request.solver_method,
            duration_days=request.duration_days,
            departure_state=(
                np.asarray(request.departure_state, dtype=np.float64)
                if request.departure_state is not None
                else None
            ),
            target_state=(
                np.asarray(request.target_state, dtype=np.float64)
                if request.target_state is not None
                else None
            ),
            progress_callback=_wsb_search_progress(progress_callback, request),
            top_n=request.top_n,
            bplane_target=pcn_bplane_target,
            departure_asymptote=pcn_departure_asymptote,
        )
        trajectory = (
            result.trajectory.tolist()
            if result.trajectory is not None and isinstance(result.trajectory, np.ndarray)
            else result.trajectory
        )
        trajectory_times = (
            result.trajectory_times.tolist()
            if result.trajectory_times is not None
            and isinstance(result.trajectory_times, np.ndarray)
            else result.trajectory_times
        )
        gcrs_segment = getattr(result, "trajectory_gcrs_km", None)
        trajectory_gcrs_km = (
            gcrs_segment.tolist() if isinstance(gcrs_segment, np.ndarray) else gcrs_segment
        )
        status, cause, message = result_triplet(result)
        bplane_block = getattr(result, "bplane", None)
        departure_asym_block = getattr(result, "departure_asymptote", None)
        bplane_info = (
            BplaneInfo(
                v_inf_km_s=bplane_block.v_inf_km_s,
                c3_km2_s2=bplane_block.c3_km2_s2,
                rha_deg=bplane_block.rha_deg,
                dha_deg=bplane_block.dha_deg,
                bdot_r_km=bplane_block.bdot_r_km,
                bdot_t_km=bplane_block.bdot_t_km,
                b_mag_km=bplane_block.b_mag_km,
                theta_deg=bplane_block.theta_deg,
                perilune_alt_km=bplane_block.perilune_radius_km - MOON.require_mean_radius_km(),
            )
            if bplane_block is not None
            else None
        )
        departure_asym_info = (
            DepartureAsymptote(
                rha_deg=departure_asym_block.rha_deg,
                dha_deg=departure_asym_block.dha_deg,
                c3_km2_s2=departure_asym_block.c3_km2_s2,
            )
            if departure_asym_block is not None
            else None
        )
        response = TransferDesignResponse(
            status=status,
            cause=cause,
            message=message,
            transfer_type=result.transfer_type,
            delta_v=result.delta_v,
            trajectory=trajectory,
            trajectory_times=trajectory_times,
            trajectory_gcrs_km=trajectory_gcrs_km,
            state_frame=cast(
                Literal["synodic_barycentric_km", "force_model_state"],
                result.state_frame,
            ),
            maneuver_events=[
                ManeuverEvent(
                    kind=event.kind,
                    t_sec=event.t_sec,
                    dv_km_s=event.dv_km_s,
                    note=event.note,
                )
                for event in result.maneuver_events
            ],
            candidates=[
                TransferCandidate(
                    delta_v_km_s=cand.delta_v_km_s,
                    tli_epoch=cand.tli_epoch,
                    tof_sec=cand.tof_sec,
                    trajectory=(
                        cand.trajectory.tolist()
                        if isinstance(cand.trajectory, np.ndarray)
                        else cand.trajectory
                    ),
                    trajectory_times=(
                        cand.trajectory_times.tolist()
                        if isinstance(cand.trajectory_times, np.ndarray)
                        else cand.trajectory_times
                    ),
                    state_frame=cand.state_frame,
                    selected=cand.selected,
                    refined=cand.refined,
                )
                for cand in (getattr(result, "candidates", ()) or ())
            ]
            or None,
            bplane=bplane_info,
            departure_asymptote=departure_asym_info,
            details=details_to_dict(result.details),
        )
    except OrbitError:
        raise
    except NotImplementedError as exc:
        raise OrbitError(
            "NOT_IMPLEMENTED",
            str(exc),
            status=ConvergenceState.FAILED,
            cause=FailureCause.BACKEND_FAILURE,
            details={"exception": type(exc).__name__},
        ) from exc
    except Exception as exc:
        raise tool_failure_orbit_error(exc, "TRANSFER_FAILED") from exc
    emit_progress(progress_callback, 1.0, "转移设计完成")
    response.record_id = catalog.auto_ingest(
        lambda: catalog_ingest.build_transfer_record(request, result)
    )
    for member in response.members:
        member.record_id = response.record_id
    return response


def _run_relative_motion_task(
    request: RelativeMotionDesignRequest,
    catalog: Catalog,
) -> RelativeMotionDesignResponse:
    """执行相对运动轨道设计：由名义轨道与相对位置节点求解多脉冲轨迹。"""
    try:
        from e2m2e.algorithm.dynamics import CR3BPDynamics
        from e2m2e.algorithm.family.orbits.walk import earth_moon_system
        from e2m2e.algorithm.proximity import multi_impulse_relative
        from e2m2e.algorithm.proximity.multi_impulse import circular_reference_nodes
        from e2m2e.algorithm.proximity.relative_dynamics import DynamicsLike
        from e2m2e.data.templates.enums import LVLHReference
        from e2m2e.data.types.orbit import Orbit

        system = earth_moon_system()
        source = request.nominal_orbit
        if source.source == "catalog_record":
            record = catalog.get_record(source.record_id)
            states = record.arrays.get("cr3bp/states")
            times = record.arrays.get("cr3bp/times")
            if states is None or times is None:
                raise invalid_params_orbit_error(
                    f"记录 {source.record_id} 不含 CR3BP 轨迹，不能作为名义轨道"
                )
        else:
            states = np.asarray(source.states, dtype=float)
            times = np.asarray(source.times, dtype=float)
        nominal = Orbit(states=states, times=times, system=system)
        nominal.period = (
            float(source.period)
            if source.source == "design_result" and source.period is not None
            else float(times[-1] - times[0])
        )
        dynamics = CR3BPDynamics(system)
        dynamics_like = cast(DynamicsLike, dynamics)
        times_requested = np.asarray(request.times, dtype=float)
        if request.nodes is not None:
            nodes = np.asarray(request.nodes, dtype=float)
        else:
            circular = request.circular
            assert circular is not None
            nodes = circular_reference_nodes(
                nominal,
                dynamics_like,
                times_requested,
                normal=np.asarray(circular.normal, dtype=float),
                radius=circular.radius,
                center=np.asarray(circular.center, dtype=float),
                phase=circular.phase,
                reference=LVLHReference(circular.reference),
            )
        solution = multi_impulse_relative(
            nominal,
            nodes,
            times_requested,
            dynamics_like,
            include_endpoint_impulses=request.include_endpoint_impulses,
        )
        status, cause, message = result_triplet(solution)
        raw_total_dv = float(solution.total_dv)
        total_dv = raw_total_dv if math.isfinite(raw_total_dv) else None
        maneuvers = [
            RelativeManeuver(t=float(item.t), dv=np.asarray(item.dv, dtype=float).tolist())
            for item in solution.maneuvers
        ]
        trajectory = None
        if status is ConvergenceState.CONVERGED:
            out_times, out_states = solution.trajectory(
                samples_per_segment=request.samples_per_segment
            )
            trajectory = OrbitDesignTrajectory(
                states=np.asarray(out_states, dtype=float).tolist(),
                times=np.asarray(out_times, dtype=float).tolist(),
                frame="synodic_barycentric_nd",
                units="DU and TU relative to the nominal orbit",
            )
        parameters: dict[str, Any] = {
            "include_endpoint_impulses": request.include_endpoint_impulses,
        }
        if total_dv is not None:
            parameters["total_dv_du_tu"] = total_dv
        member = OrbitDesignMember(
            status=status,
            cause=cause,
            message=message,
            orbit_type="relative_motion",
            parameters=parameters,
            orbit=trajectory,
        )
        return RelativeMotionDesignResponse(
            status=status,
            cause=cause,
            message=message,
            total_dv=total_dv,
            maneuvers=maneuvers,
            nominal_orbit_source=source.source,
            members=[member],
        )
    except OrbitError:
        raise
    except Exception as exc:
        raise tool_failure_orbit_error(exc, "RELATIVE_MOTION_FAILED") from exc


@mcp_exposed(request_model=DesignOrbitRequest, long_running=True)
def design_orbit(
    request: (
        DesignOrbitRequest
        | OrbitDesignTaskRequest
        | OrbitFamilyTaskRequest
        | OrbitSweepTaskRequest
        | TransferDesignRequest
        | RelativeMotionDesignRequest
        | QuasiDroDesignRequest
        | QuasiDroContinuationRequest
    ),
    *,
    config: Config | None = None,
    catalog: Catalog | None = None,
    progress_callback: ProgressCallback | None = None,
) -> DesignOrbitResult:
    """按任务对象设计驻留轨道、延拓轨道族、设计拟 DRO、转移或相对运动轨道。

    请求用 ``kind`` 选择任务：驻留单轨设计、驻留轨道族延拓、参数扫描、拟 DRO
    单条设计、拟 DRO 单分支延拓、转移轨道设计与相对运动轨道设计。``config``
    与 ``catalog`` 由进程内调用方显式传入或由传输层注入，不进请求模型。
    """
    resolved_config = config or (catalog.config if catalog is not None else Config())
    resolved_catalog = catalog if catalog is not None else Catalog(resolved_config)
    task = request.root if isinstance(request, DesignOrbitRequest) else request
    if isinstance(task, QuasiDroDesignRequest):
        return _run_quasi_dro_design_task(task, resolved_catalog)
    if isinstance(task, QuasiDroContinuationRequest):
        return _run_quasi_dro_continuation_task(task, resolved_catalog)
    if isinstance(task, OrbitFamilyTaskRequest):
        return _run_orbit_family_task(task, resolved_catalog, resolved_config, progress_callback)
    if isinstance(task, OrbitSweepTaskRequest):
        return _run_orbit_sweep_task(task, resolved_catalog, progress_callback)
    if isinstance(task, TransferDesignRequest):
        return _run_transfer_task(task, resolved_catalog, progress_callback)
    if isinstance(task, RelativeMotionDesignRequest):
        return _run_relative_motion_task(task, resolved_catalog)
    if not isinstance(task, OrbitDesignTaskRequest):
        raise TypeError(f"未知轨道设计任务：{type(task).__name__}")
    resolved = task.resolved
    try:
        from e2m2e.algorithm.design import design_orbit as _design

        result = _design(resolved, kernel_dir=resolved_config.kernel_dir)
        details = _design_result_to_details(result)
    except OrbitError:
        raise
    except Exception as exc:
        raise tool_failure_orbit_error(exc, "DESIGN_FAILED") from exc
    details.record_id = resolved_catalog.auto_ingest(
        lambda: catalog_ingest.build_design_record(resolved, result)
    )
    return _single_design_response(details)
