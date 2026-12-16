"""轨道库接口类：轨道记录管理与术语清单。

``Catalog`` 是独立构造的顶层轨道库接口类，承担轨道记录的查询、读取、
写入、标注、导出与术语清单。驻留轨道族延拓、参数扫描、转移设计和
相对运动设计由 ``design_orbit`` 任务入口编排，``Catalog`` 只向任务提供
记录读取和自动入库接口。
"""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING, Any

from pydantic import ValidationError

from e2m2e.data.catalog import (
    CatalogError,
    CatalogFilter,
    CatalogStore,
    RecordNotFoundError,
    ephemeris_from_arrays,
    numeric_or_none,
)
from e2m2e.status import ConvergenceState, FailureCause

from .config import Config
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
    OrbitError,
)
from .serialization import exception_details, invalid_params_orbit_error
from .tooling import mcp_exposed

__all__ = ["Catalog"]

if TYPE_CHECKING:
    from e2m2e.data.types.trajectory import EphemerisTable


# ---------------------------------------------------------------------------
# 记录与响应的相互翻译、过滤构造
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


class Catalog:
    """轨道库接口类：记录管理与术语清单。

    ``Catalog(config=Config(...))`` 独立构造并注入配置。``auto_ingest``、
    ``auto_ingest_family_records``、``load_record_ephemeris`` 与 ``get_record``
    供轨道设计、站保等任务组合轨道库能力，不是 MCP 工具。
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

    # ---- 库目录与自动入库（任务组合接口）----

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
        """单条结果数据自动入库（任务经此接口写入轨道库）。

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

    def get_record(self, record_id: str) -> Any:
        """取完整记录。不存在抛 ``RECORD_NOT_FOUND``，记录损坏抛 ``CATALOG_READ_FAILED``。

        该方法是设计任务读取轨道库记录的内部接口，不是 MCP 工具。
        """
        try:
            return self._open_catalog().get(record_id)
        except RecordNotFoundError as exc:
            raise _record_not_found(exc) from exc
        except CatalogError as exc:
            raise _catalog_read_failed(exc) from exc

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
        record = self.get_record(request.record_id)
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
