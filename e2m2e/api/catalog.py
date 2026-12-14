"""轨道库接口类：轨道记录管理与术语清单（ADR 0043、ADR 0087）。


``Catalog`` 承担轨道记录管理与术语清单。驻留轨道族延拓和参数扫描通过
``Facade.design_orbit`` 的对象任务提交。
MCP/CLI/sidecar 经单一工具清单到达这些方法。进程内调用方从
``Facade().catalog`` 取实例或直接构造（ADR 0043，ADR 0014 决策 2 的
类拆分）。
"""

from __future__ import annotations

import dataclasses
from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING, Any

from pydantic import ValidationError

from e2m2e.algorithm.results import FamilyGenerationResult
from e2m2e.data.catalog import (
    CatalogError,
    CatalogFilter,
    CatalogStore,
    RecordNotFoundError,
    ephemeris_from_arrays,
    numeric_or_none,
)
from e2m2e.data.types.orbit import OrbitFamily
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
    OrbitDesignMember,
    OrbitDesignTrajectory,
    OrbitError,
    OrbitFamilyDesignResponse,
    OrbitSweepDesignResponse,
    OrbitSweepTaskRequest,
)
from .models.catalog import OrbitSweepPointOutcome
from .models.family import (
    _FAMILY_DEFAULT_LIBRATION_POINT,
    _FAMILY_LIBRATION_POINT_RANGES,
    OrbitFamilyDetails,
    OrbitFamilySpec,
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
    轨道类别（ADR 0068）同走 ``classification``，未分类记录为 None。
    族维度（ADR 0045）：``family_id``/``member_index`` 随 identity 顶层走。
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
    判断（条件取值域公开且同源，ADR 0014 决策 8），本函数不另立规则。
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
    return OrbitFamilySpec(orbit_type=selection, **kwargs)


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


def _family_entry_kwargs(request: OrbitFamilySpec) -> dict[str, Any]:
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

    分类学标签（#581，ADR 0042）对全体成员实测打标后去重。拟周期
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


class Catalog:
    """轨道库接口类（ADR 0043 决策 2）：数据管理 + 批量生成。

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

    # ---- 库目录与自动入库（ADR 0031、ADR 0047，Facade 任务方法的接口）----

    def _open_catalog(self) -> CatalogStore:
        """懒打开库目录（首次使用时才产生目录副作用）。

        未显式指定目录（``Config(catalog_dir=...)`` 或 $E2M2E_CATALOG_DIR）
        时报 ``CATALOG_NOT_CONFIGURED``，不建目录、不猜路径（ADR 0047）。
        """
        if self._config.catalog_dir is None:
            raise OrbitError(
                "CATALOG_NOT_CONFIGURED",
                "未指定轨道库目录：请以 Config(catalog_dir=...) 构造注入，"
                "或设环境变量 E2M2E_CATALOG_DIR（ADR 0047：库不维护默认数据库）",
                status=ConvergenceState.FAILED,
                cause=FailureCause.INVALID_INPUT,
            )
        if self._catalog_store is None:
            self._catalog_store = CatalogStore(self._config.catalog_dir)
        return self._catalog_store

    def auto_ingest(self, builder: Callable[[], tuple[dict, dict[str, Any]] | None]) -> str | None:
        """单条结果数据自动入库（ADR 0031 决策 8，Facade 任务方法经此接口入库）。

        无结果数据（站保星历缺失）返回 None。入库失败抛
        ``CATALOG_WRITE_FAILED``，不静默降级、不冒名为计算失败（ADR 0020）。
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
        """族结果数据逐成员自动入库（ADR 0045：一轨一记录），返回 family_id。

        无结果数据（零成员）返回 None。逐条写入、无跨记录事务（决策 7）：
        中途失败时已写成员保留（诚实的部分结果）并抛
        ``CATALOG_WRITE_FAILED``。运行级溯源随每条成员走，同一 builder
        单点写入，不会漂移（决策 2）。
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

    # ---- 族生成与轨道库工具（ADR 0043 决策 2，mcp_exposed=True）----

    def _run_orbit_family_task(
        self,
        request: OrbitFamilySpec,
        progress_callback: ProgressCallback | None = None,
    ) -> OrbitFamilyDesignResponse:
        """轨道族生成（二档）。

        先做 Pydantic 模型校验，再按 orbit_type 分派到算法层族生成入口，失败
        以结构化错误报出。十五族均已实现，成功返回统一容器
        ``OrbitFamilyDetails``（兼容 ``OrbitFamily`` 读取接口）。
        Lissajous 是拟周期参数采样，族上显式标注
        ``periodicity=quasi-periodic``。软失败使用同一响应保留部分族。
        ``progress_callback(fraction, message)`` 上报阶段级进度。多数族
        是单次 Rust 调用，周期倍化两族由 Python 分岔定位、起链加多次
        PAL 调用组成，两类都只报起止两端。逐成员进度待 Rust 侧通道。
        """
        try:
            _emit_progress(progress_callback, 0.0, f"轨道族生成开始：{request.orbit_type}")
            from e2m2e.algorithm.catalog_sweep import FamilySweepPoint, run_family_sweep

            outcome = run_family_sweep(
                [
                    FamilySweepPoint(
                        orbit_type=request.orbit_type,
                        libration_point=request.libration_point,
                        n_orbits=request.n_orbits,
                        kwargs=_family_entry_kwargs(request),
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
                direction=(request.direction if request.orbit_type == "low_lunar_orbit" else None),
                resonance_direction=(
                    request.resonance_direction if request.orbit_type == "resonant_orbit" else None
                ),
            )
        except OrbitError:
            raise
        except Exception as exc:
            raise tool_failure_orbit_error(exc, "FAMILY_GENERATION_FAILED") from exc
        _emit_progress(progress_callback, 1.0, "轨道族生成完成")
        response.family_id, response.record_ids = self.auto_ingest_family_records(
            lambda: catalog_ingest.build_family_records(
                request,
                family=response,
                status=response.status,
                cause=response.cause,
                message=response.message,
                requested_members=response.requested_members,
                generated_members=response.generated_members,
            )
        )
        members: list[OrbitDesignMember] = []
        for index, orbit in enumerate(response.orbits):
            taxonomy_label = (
                response.member_taxonomy_labels[index]
                if index < len(response.member_taxonomy_labels)
                else None
            )
            members.append(
                OrbitDesignMember(
                    status=ConvergenceState.CONVERGED,
                    cause=FailureCause.NONE,
                    message="轨道族成员生成完成",
                    orbit_type=request.orbit_type,
                    libration_point=request.libration_point,
                    record_id=(
                        response.record_ids[index] if index < len(response.record_ids) else None
                    ),
                    family_id=response.family_id,
                    member_index=index,
                    taxonomy_labels=[taxonomy_label] if taxonomy_label is not None else [],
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
        failed_members = int(
            response.status is not ConvergenceState.CONVERGED
            or response.cause is not FailureCause.NONE
        )
        if failed_members:
            members.append(
                OrbitDesignMember(
                    status=response.status,
                    cause=response.cause,
                    message=response.message,
                    orbit_type=request.orbit_type,
                    libration_point=request.libration_point,
                    family_id=response.family_id,
                    parameters={"scope": "task_failure"},
                )
            )
        return OrbitFamilyDesignResponse(
            status=response.status,
            cause=response.cause,
            message=response.message,
            members=members,
            requested_members=response.requested_members,
            generated_members=response.generated_members,
            failed_members=failed_members,
            family_id=response.family_id,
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
        """术语清单（ADR 0044）：分类学标签图例 + orbit_class 闭值集 +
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
        """参数空间扫描批量生成并入库（编排复用 ADR 0029 的 Rust 族生成）。

        网格 = 族 × 平动点 × 主参数维度（一维振幅/近月点高度、能量窗口、
        lissajous 二维振幅，三选一）。月心族 direct_prograde_orbit 不带平动点维度。部分
        参数点失败时已产出的记录保留，失败原因逐点可查（ADR 0020 软失败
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
                kwargs=_family_entry_kwargs(plan.family_request),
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
            f"扫描完成：{succeeded} 个参数点入库（逐成员记录，ADR 0045），"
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
