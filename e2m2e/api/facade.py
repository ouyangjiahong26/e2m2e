"""Facade 门面：任务级入口与暴露类组合根。

``Facade`` 留四个任务级方法（design_orbit/control_orbit/orbit_propagation/
spacetime_transform）。`design_orbit` 用对象任务统一驻留单轨设计、族延拓、参数扫描、
转移设计与相对运动轨道设计。
``e2m2e.api.catalog.Catalog`` 承担轨道库数据管理与术语清单。
``Facade`` 是组合根：``Facade().catalog`` 向进程内调用方交出轨道库类。
唯一工具清单扫描 ``Facade().exposed_apis``，
MCP/CLI/sidecar 都从这一份清单派生（扫描根覆盖全部暴露类）。方法带
``mcp_exposed`` 元数据。算法层保留细粒度 API
（专家用）。
"""

from __future__ import annotations

import contextlib
import dataclasses
import math
from collections.abc import Callable
from typing import TYPE_CHECKING, Any, Literal, cast

import numpy as np
from pydantic import ValidationError

from e2m2e.data.constants import SECONDS_PER_DAY
from e2m2e.data.constants.bodies import MOON
from e2m2e.status import ConvergenceState, FailureCause

from . import catalog_ingest
from .config import Config
from .models import (
    BplaneInfo,
    ControlOrbitRequest,
    ControlOrbitResponse,
    DepartureAsymptote,
    DesignOrbitRequest,
    DesignOrbitResult,
    ManeuverEvent,
    OrbitDesignMember,
    OrbitError,
    OrbitFamilyTaskRequest,
    OrbitSweepTaskRequest,
    PropagationRequest,
    PropagationResponse,
    RangeSpec,
    RelativeManeuver,
    RelativeMotionDesignRequest,
    RelativeMotionDesignResponse,
    SingleOrbitDesignResponse,
    SpacetimeTransformRequest,
    SpacetimeTransformResponse,
    TransferCandidate,
    TransferDesignRequest,
    TransferDesignResponse,
    ValidRangesResponse,
    propagation_failure_details,
)
from .models.design import OrbitDesignDetails, OrbitDesignTaskRequest
from .models.design_results import OrbitDesignTrajectory
from .models.family import OrbitFamilySpec
from .serialization import (
    exception_triplet,
    invalid_params_orbit_error,
    serialize_value,
    tool_failure_orbit_error,
)

__all__ = [
    "Facade",
    "ProgressCallback",
    "ToolInfo",
    "mcp_exposed",
    "mcp_tools",
    "resolve_tool_method",
    "tool_inventory",
]

if TYPE_CHECKING:
    # 仅类型检查用：算法/数据层结果类型（运行时懒加载，见各 Facade 方法内 import）。
    from e2m2e.algorithm.design import OrbitDesignResult
    from e2m2e.algorithm.station_keeping import ControlOrbitResult
    from e2m2e.data.types.trajectory import EphemerisTable


@dataclasses.dataclass(frozen=True)
class ToolInfo:
    """Facade 工具的机器可读元数据。"""

    name: str
    mcp_exposed: bool
    status: Literal["implemented", "placeholder"]
    request_model: type[Any] | None = None
    long_running: bool = False


def mcp_exposed(
    func: Callable[..., Any] | None = None,
    *,
    status: Literal["implemented", "placeholder"] = "implemented",
    request_model: type[Any] | None = None,
    long_running: bool = False,
) -> Callable[..., Any]:
    """标记 Facade 方法对 MCP 暴露并记录其实现状态和请求模型。

    ``long_running`` 标记分钟级任务（worker 子进程执行策略，与
    ``execution.LONG_RUNNING_TOOLS`` 对账见 ``tests/_meta``）。
    """

    def decorate(function: Callable[..., Any]) -> Callable[..., Any]:
        function.mcp_exposed = True  # type: ignore[attr-defined]
        function.tool_status = status  # type: ignore[attr-defined]
        function.request_model = request_model  # type: ignore[attr-defined]
        function.long_running = long_running  # type: ignore[attr-defined]
        return function

    return decorate(func) if func is not None else decorate


def _result_triplet(result: Any) -> tuple[ConvergenceState, FailureCause, str]:
    """读取算法任务结果的最终状态三元组。"""
    try:
        if isinstance(result, dict):
            triplet = result["status"], result["cause"], result["message"]
        else:
            triplet = result.status, result.cause, result.message
    except (AttributeError, KeyError) as exc:
        raise OrbitError(
            "RESULT_CONTRACT_FAILED",
            "算法任务结果缺少 status/cause/message 约定",
            status=ConvergenceState.FAILED,
            cause=FailureCause.BACKEND_FAILURE,
        ) from exc
    return triplet


def _details_to_dict(details: Any) -> dict[str, Any]:
    """把 details dataclass 转为 JSON 兼容 dict（ndarray 转 list）。"""
    if details is None:
        return {}
    if isinstance(details, dict):
        return {k: serialize_value(v) for k, v in details.items()}
    if dataclasses.is_dataclass(details) and not isinstance(details, type):
        return {
            f.name: serialize_value(getattr(details, f.name)) for f in dataclasses.fields(details)
        }
    return {"value": serialize_value(details)}


# ---- 长任务进度（#576 Phase 1）----

#: 长任务 Facade 进度回调形状：``cb(fraction, message=None)``，fraction in
#: [0, 1] 单调不减（0.0 = 开始，1.0 = 完成）。MCP 层经 progressToken 把
#: 它桥接到 ``notifications/progress``。进度语义按任务定义：转移搜索按
#: 网格任务（WSB 搜索暴露 delta 回调），族生成为阶段级（单次
#: Rust 调用，逐成员进度待 Rust 侧通道，见 #576 Phase 2 记录）。
ProgressCallback = Callable[[float, str | None], None]


def _emit_progress(
    callback: ProgressCallback | None, fraction: float, message: str | None = None
) -> None:
    """进度上报安全垫：无回调直通。回调异常吞掉（进度失败不中断计算）。"""
    if callback is None:
        return
    with contextlib.suppress(Exception):
        callback(fraction, message)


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
        _emit_progress(callback, 0.1 + 0.8 * done / total, f"{label} {done}/{total}")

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


def _ephemeris_to_dict(ephemeris: EphemerisTable | None) -> dict[str, Any] | None:
    """把 ``EphemerisTable`` 序列化为 JSON 兼容 dict（ndarray 转 list）。

    迭代 ``dataclasses.fields(EphemerisTable)`` 取全字段（自动跟随容器
    演进），跳过 ``raw_text`` （原始文件文本，程序生成时为空串、读入时为
    大字符串，下游重建容器不需要）。``times_jd_tdb`` 设计流程不填，取 None。
    下游过滤 None 值即可重建 ``EphemerisTable``。``None`` 输入返回 ``None``
    （control 全样本失败时受控星历缺失）。
    """
    if ephemeris is None:
        return None
    return {
        f.name: serialize_value(getattr(ephemeris, f.name))
        for f in dataclasses.fields(ephemeris)
        if f.name != "raw_text"
    }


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
        ephemeris=_ephemeris_to_dict(result.ephemeris),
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


def _control_result_to_response(
    result: ControlOrbitResult, *, mu: float | None
) -> ControlOrbitResponse:
    """把 ``ControlOrbitResult`` 翻译为 ``ControlOrbitResponse``（含几何字段）。

    ``controlled_ephemeris`` 来自最后一次蒙特卡洛样本（全失败时 None）。
    ``mu`` 由请求原样传递，算法层不产 mu，design 与 control 链式调用时由调用方注入。
    """
    return ControlOrbitResponse(
        status=result.status,
        cause=result.cause,
        message=result.message,
        num_failed=result.num_failed,
        sk_statistic={
            "rows": result.sk_statistic.rows.tolist(),
            "num_failed": result.sk_statistic.num_failed,
        },
        maneuvers={
            "mjd_tdb": result.maneuvers.mjd_tdb.tolist(),
            "delta_v_mps": result.maneuvers.delta_v_mps.tolist(),
        },
        controlled_ephemeris=_ephemeris_to_dict(result.controlled_ephemeris),
        mu=mu,
    )


class Facade:
    """任务级入口与暴露类组合根。

    ``Facade(config=Config(...))`` 构造注入配置，只承载
    任务级方法。轨道库经 ``self.catalog`` 暴露，工具清单经 ``exposed_apis``
    跨类扫描。分区分析已迁出到独立包。
    """

    def __init__(self, config: Config | None = None) -> None:
        """构造 Facade。

        Args:
            config: 运行配置（api/config.py Config），缺省从环境变量读。
        """
        self._config = config or Config()
        # 懒导入避免 facade 与 catalog 之间的模块级循环
        # （轨道库类从本模块取 mcp_exposed 与共享翻译小件）。
        from .catalog import Catalog

        self.catalog = Catalog(self._config)

    @property
    def config(self) -> Config:
        """运行配置（只读视图）。

        长任务工具经 worker 子进程执行时，配置经
        :meth:`Config.to_payload` 随请求下发（#601），子进程用它重建
        Facade，因此构造注入对全部工具生效，不再从环境变量静默重建。
        """
        return self._config

    @property
    def exposed_apis(self) -> tuple[Any, ...]:
        """暴露类实例全集（``tool_inventory`` 的扫描根）。"""
        return (self, self.catalog)

    # ---- 一档任务（mcp_exposed=True）----

    @mcp_exposed(request_model=DesignOrbitRequest, long_running=True)
    def design_orbit(
        self,
        request: (
            DesignOrbitRequest
            | OrbitDesignTaskRequest
            | OrbitFamilyTaskRequest
            | OrbitSweepTaskRequest
            | TransferDesignRequest
            | RelativeMotionDesignRequest
        ),
        progress_callback: ProgressCallback | None = None,
    ) -> DesignOrbitResult:
        """按任务对象设计驻留轨道、延拓轨道族、设计转移或相对运动轨道。

        请求用 `kind` 选择五类任务：驻留单轨设计、驻留轨道族延拓、参数扫描、
        转移轨道设计与相对运动轨道设计。响应共享状态三元组、成员列表与任务
        摘要。族延拓逐成员执行星历修正并保留 CR3BP 参考轨道。
        """
        task = request.root if isinstance(request, DesignOrbitRequest) else request
        if isinstance(task, OrbitFamilyTaskRequest):
            return self.catalog._run_orbit_family_task(task, progress_callback)
        if isinstance(task, OrbitSweepTaskRequest):
            return self.catalog._run_orbit_sweep_task(task, progress_callback)
        if isinstance(task, TransferDesignRequest):
            return self._run_transfer_task(task, progress_callback)
        if isinstance(task, RelativeMotionDesignRequest):
            return self._run_relative_motion_task(task)
        if not isinstance(task, OrbitDesignTaskRequest):
            raise TypeError(f"未知轨道设计任务：{type(task).__name__}")
        resolved = task.resolved
        try:
            from e2m2e.algorithm.design import design_orbit as _design

            result = _design(resolved, kernel_dir=self._config.kernel_dir)
            details = _design_result_to_details(result)
        except OrbitError:
            raise
        except Exception as exc:
            raise tool_failure_orbit_error(exc, "DESIGN_FAILED") from exc
        details.record_id = self.catalog.auto_ingest(
            lambda: catalog_ingest.build_design_record(resolved, result)
        )
        return _single_design_response(details)

    def _run_transfer_task(
        self,
        request: TransferDesignRequest,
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
            _emit_progress(progress_callback, 0.0, f"转移设计开始：{request.transfer_type}")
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
            status, cause, message = _result_triplet(result)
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
                details=_details_to_dict(result.details),
            )
        except OrbitError:
            raise
        except NotImplementedError as exc:
            raise OrbitError(
                "NOT_IMPLEMENTED",
                str(exc),
                status=ConvergenceState.FAILED,
                cause=FailureCause.BACKEND_FAILURE,
            ) from exc
        except Exception as exc:
            raise tool_failure_orbit_error(exc, "TRANSFER_FAILED") from exc
        _emit_progress(progress_callback, 1.0, "转移设计完成")
        response.record_id = self.catalog.auto_ingest(
            lambda: catalog_ingest.build_transfer_record(request, result)
        )
        for member in response.members:
            member.record_id = response.record_id
        return response

    def _run_relative_motion_task(
        self,
        request: RelativeMotionDesignRequest,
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
                record = self.catalog._get_record(source.record_id)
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
            status, cause, message = _result_triplet(solution)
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

    @mcp_exposed(request_model=ControlOrbitRequest)
    def control_orbit(self, **params) -> ControlOrbitResponse:
        """Station-keeping Monte Carlo simulation (tier 1). / 轨道保持（一档）。

        薄封装 ``algorithm/station_keeping/control_orbit``。
        """
        try:
            request = ControlOrbitRequest(**params)
        except ValidationError as exc:
            raise invalid_params_orbit_error(str(exc)) from exc
        try:
            from e2m2e.algorithm.station_keeping import control_orbit as _control

            source_meta: dict[str, Any] | None = None
            input_ephemeris = request.input_ephemeris
            if request.input_record_id is not None:
                source_meta, input_ephemeris = self.catalog.load_record_ephemeris(
                    request.input_record_id
                )

            result = _control(
                input_ephemeris,
                control_mode=request.control_mode,
                is_nrho=request.is_nrho,
                special_mode=request.special_mode,
                control_interval=request.control_interval,
                feedback_arc=request.feedback_arc,
                special_crossings=request.special_crossings,
                num_controls=request.num_controls,
                num_monte_carlo=request.num_monte_carlo,
                output_step=request.output_step,
                position_accuracy=request.position_accuracy,
                velocity_accuracy=request.velocity_accuracy,
                thrust_angle_err=request.thrust_angle_err,
                thrust_mean=request.thrust_mean,
                thrust_rel_err=request.thrust_rel_err,
                thrust_abs_err=request.thrust_abs_err,
                thrust_min=request.thrust_min,
                thrust_max=request.thrust_max,
                thrust_total=request.thrust_total,
                srp_error_level=request.srp_error_level,
                perturbation=request.perturbation,
                dyb=request.dyb,
                earth_degree=request.earth_degree,
                moon_degree=request.moon_degree,
                real_perturbation=request.real_perturbation,
                real_dyb=request.real_dyb,
                real_earth_degree=request.real_earth_degree,
                real_moon_degree=request.real_moon_degree,
                kernel_dir=self._config.kernel_dir,
                engine_layout=request.engine_layout,
                momentum_interval=request.momentum_interval,
                srp_offset_m=request.srp_offset_m,
                spacecraft_mass=request.spacecraft_mass,
                srp_torque=request.srp_torque,
                tight_tolerance_km=request.tight_tolerance_km,
                tight_max_iter=request.tight_max_iter,
                special_damping_factor=request.special_damping_factor,
            )
            response = _control_result_to_response(result, mu=request.mu)
        except OrbitError:
            raise
        except Exception as exc:
            raise tool_failure_orbit_error(exc, "CONTROL_FAILED") from exc
        response.record_id = self.catalog.auto_ingest(
            lambda: catalog_ingest.build_control_record(request, result, source_meta=source_meta)
        )
        return response

    @mcp_exposed(request_model=PropagationRequest)
    def orbit_propagation(self, **params) -> PropagationResponse:
        """Orbit prediction (tier 1). / 轨道预报（一档）。

        薄封装 ``algorithm/propagation/propagate_orbit``：先做 Pydantic 校验，再传播，
        最后把 EphemerisTable 翻译为 Response。
        """
        try:
            request = PropagationRequest(**params)
        except ValidationError as exc:
            raise invalid_params_orbit_error(str(exc)) from exc
        try:
            from e2m2e.algorithm.propagation import propagate_orbit

            result = propagate_orbit(
                initial_state=request.initial_state,
                epoch=request.epoch,
                duration=request.duration,
                force_config=request.force_config,
                output_step=request.output_step,
                direction=request.direction,
                kernel_dir=self._config.kernel_dir,
            )
            ephemeris = result.ephemeris
            times_jd = ephemeris.times_jd_tdb
            assert times_jd is not None  # propagate_orbit 始终填充
            status, cause, message = _result_triplet(result)
            vel_km_s = ephemeris.velocity_mps / 1000.0
            return PropagationResponse(
                status=status,
                cause=cause,
                message=message,
                epoch_utc=str(request.epoch) if isinstance(request.epoch, str) else "",
                duration_sec=float(request.duration),
                direction=request.direction,
                output_step=float(request.output_step),
                n_points=len(ephemeris.year),
                time_sec=((times_jd - times_jd[0]) * SECONDS_PER_DAY).tolist(),
                times_jd_tdb=times_jd.tolist(),
                position_km=ephemeris.position_km.tolist(),
                velocity_km_s=vel_km_s.tolist(),
                final_state=ephemeris.position_km[-1].tolist() + vel_km_s[-1].tolist(),
            )
        except OrbitError:
            raise
        except NotImplementedError as exc:
            raise OrbitError(
                "NOT_IMPLEMENTED",
                str(exc),
                status=ConvergenceState.FAILED,
                cause=FailureCause.BACKEND_FAILURE,
            ) from exc
        except Exception as exc:
            status, cause, message = exception_triplet(exc)
            raise tool_failure_orbit_error(
                exc,
                "PROPAGATION_FAILED",
                details=propagation_failure_details(message, status, cause),
            ) from exc

    @mcp_exposed(request_model=SpacetimeTransformRequest)
    def spacetime_transform(self, **params) -> SpacetimeTransformResponse:
        """Spacetime coordinate conversion (tier 1). / 时空坐标转换（一档）。

        薄封装 ``algorithm/coordinate/spacetime_convert``：先做 Pydantic 校验，再
        逐条转换，最后把结果翻译为 Response。
        """
        try:
            request = SpacetimeTransformRequest(**params)
        except ValidationError as exc:
            raise invalid_params_orbit_error(str(exc)) from exc
        try:
            from e2m2e.algorithm.coordinate import spacetime_convert

            if len(request.states) != len(request.times):
                raise invalid_params_orbit_error("states 与 times 长度必须一致")

            converted_states: list[list[float]] = []
            converted_times: list[float] = []
            for state, t in zip(request.states, request.times, strict=True):
                result = spacetime_convert(
                    request.transform_type,
                    state,
                    float(t),
                    et0_jd=request.et0_jd,
                    ephemeris_path=request.ephemeris_path,
                    kernel_dir=self._config.kernel_dir,
                )
                converted_states.append(result["state"].tolist())
                converted_times.append(float(result["time"]))

            status, cause, message = _result_triplet(result)
            return SpacetimeTransformResponse(
                status=status,
                cause=cause,
                message=message,
                states=converted_states,
                times=converted_times,
                transform_type=request.transform_type,
                details={
                    "n_states": len(converted_states),
                    "et0_jd": request.et0_jd,
                },
            )
        except OrbitError:
            raise
        except NotImplementedError as exc:
            raise OrbitError(
                "NOT_IMPLEMENTED",
                str(exc),
                status=ConvergenceState.FAILED,
                cause=FailureCause.BACKEND_FAILURE,
            ) from exc
        except Exception as exc:
            raise tool_failure_orbit_error(exc, "TRANSFORM_FAILED") from exc

    @mcp_exposed
    def valid_ranges(self) -> ValidRangesResponse:
        """请求侧条件值域清单：design_orbit 与族生成的
        合法参数区间及族生成离散选项，无参数。包版本即值域版本：调用方每
        会话取一次、升级后刷新。区间与校验器同源（直接使用请求模型的
        valid_ranges/valid_options，不另存副本）。键为 orbit_type 或 族_Ln
        （lissajous 逐点拆分，lyapunov 另拆出 L3，dro 不带后缀）。区间携带字段单位
        （unit，如 km，缺省为无量纲或计数值）。"""

        def context_key(orbit_type: str, point: int | None) -> str:
            return orbit_type if point is None else f"{orbit_type}_L{point}"

        design_units = OrbitDesignTaskRequest.field_units()
        design_orbit = {
            context_key(orbit_type, point): {
                field: RangeSpec.from_numeric_range(numeric_range, unit=design_units.get(field))
                for field, numeric_range in OrbitDesignTaskRequest.valid_ranges(
                    orbit_type, collinear_point=point
                ).items()
            }
            for orbit_type, point in OrbitDesignTaskRequest.valid_range_contexts()
        }
        family_contexts = OrbitFamilySpec.valid_range_contexts()
        family_units = OrbitFamilySpec.field_units()
        orbit_family_ranges = {
            context_key(orbit_type, point): {
                field: RangeSpec.from_numeric_range(numeric_range, unit=family_units.get(field))
                for field, numeric_range in OrbitFamilySpec.valid_ranges(
                    orbit_type, libration_point=point
                ).items()
            }
            for orbit_type, point in family_contexts
        }
        orbit_family_options = {
            orbit_type: {
                field: list(values)
                for field, values in OrbitFamilySpec.valid_options(orbit_type).items()
            }
            for orbit_type, _ in family_contexts
        }
        return ValidRangesResponse(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message=(
                f"条件值域：design_orbit {len(design_orbit)} 类 / "
                f"族生成 {len(orbit_family_ranges)} 组 / "
                f"离散选项 {len(orbit_family_options)} 族"
            ),
            design_orbit=design_orbit,
            orbit_family_ranges=orbit_family_ranges,
            orbit_family_options=orbit_family_options,
        )


def mcp_tools(facade: Any) -> list[str]:
    """返回单个接口类实例上对 MCP 暴露的方法名（纯派生）。"""
    names: list[str] = []
    for name in dir(facade):
        if name.startswith("_"):
            continue
        attr = getattr(facade, name)
        if callable(attr) and getattr(attr, "mcp_exposed", False):
            names.append(name)
    return names


def tool_inventory(facade: Any) -> list[ToolInfo]:
    """返回对 MCP 暴露的工具及其元数据（多类扫描）。

    扫描根是暴露类实例全集：组合根（``Facade``）经 ``exposed_apis`` 给出
    任务入口与轨道库类。无该属性的单一对象（测试桩、单独构造的领域类）按自身扫描。
    清单仍单一来源，MCP/CLI/sidecar 的用法不变。
    """
    apis = getattr(facade, "exposed_apis", None) or (facade,)
    inventory: list[ToolInfo] = []
    for api in apis:
        for name in mcp_tools(api):
            method = getattr(api, name)
            inventory.append(
                ToolInfo(
                    name=name,
                    mcp_exposed=True,
                    status=method.tool_status,
                    request_model=method.request_model,
                    long_running=getattr(method, "long_running", False),
                )
            )
    return inventory


def resolve_tool_method(api_root: Any, name: str) -> Any | None:
    """把工具名解析为属主实例上的绑定方法（扫描根与 ``tool_inventory`` 同规则）。

    跨暴露类解析的唯一入口：MCP 规格、CLI 子命令派生
    都经它找方法，不各自再写一份属主搜索。无属主返回 None。
    """
    for api in getattr(api_root, "exposed_apis", None) or (api_root,):
        attr = getattr(api, name, None)
        if attr is not None and getattr(attr, "mcp_exposed", False):
            return attr
    return None
