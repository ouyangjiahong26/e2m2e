"""轨道库管理模型。"""

from __future__ import annotations

from typing import Any

from pydantic import ConfigDict, Field, model_validator

from e2m2e._core.models.shared import ResultResponse, _ApiModel
from e2m2e.status import ConvergenceState, FailureCause

__all__ = [
    "CatalogQueryRequest",
    "CatalogRecordSummary",
    "CatalogQueryResponse",
    "CatalogGetRequest",
    "CatalogRecordResponse",
    "CatalogDeleteRequest",
    "CatalogDeleteResponse",
    "CatalogTagRequest",
    "CatalogTagResponse",
    "CatalogTerminologyResponse",
    "CatalogExportRequest",
    "CatalogExportResponse",
]

# ---------------------------------------------------------------------------
# 轨道库 catalog：查询/读取/删除/标注/提升/导出/批量生成。
# 分类六维度可组合过滤。区间维度（jacobi/amplitude）与记录的 [min, max]
# 包络做相交匹配。
# ---------------------------------------------------------------------------


class CatalogQueryRequest(_ApiModel):
    """轨道库多维查询过滤，各维度可独立组合（逻辑与）。"""

    orbit_family: str | None = Field(
        default=None,
        description="轨道族（dro/direct_prograde_orbit/nrho/halo/lissajous/axial/"
        "short_period_orbit/long_period_orbit/horseshoe/elliptical_lunar_frozen_orbit 等）",
    )
    family_id: str | None = Field(
        default=None,
        description="生成批次标识：整族查询的句柄，即返回该次生成的全部成员记录",
    )
    libration_point: int | None = Field(default=None, ge=1, le=5, description="平动点编号 1–5")
    jacobi_min: float | None = Field(default=None, description="Jacobi 常数区间下界")
    jacobi_max: float | None = Field(default=None, description="Jacobi 常数区间上界")
    amplitude_min_km: float | None = Field(default=None, ge=0.0, description="主振幅区间下界（km）")
    amplitude_max_km: float | None = Field(default=None, ge=0.0, description="主振幅区间上界（km）")
    has_cr3bp: bool | None = Field(default=None, description="是否含 CR3BP 段")
    has_ephemeris: bool | None = Field(default=None, description="是否含星历段")
    status: ConvergenceState | None = Field(
        default=None, description="按结果状态筛（如筛掉软失败的记录）"
    )
    tags: list[str] | None = Field(default=None, description="按标签筛，命中任一即匹配")
    transfer_type: str | None = Field(
        default=None,
        description="转移类型等值过滤（hohmann/lunar_gravity_assist/weak_stability_boundary"
        "/low_thrust/patched_conic。#574 transfer record）",
    )
    delta_v_min_km_s: float | None = Field(
        default=None, ge=0.0, description="转移总 Delta v 区间下界（km/s）"
    )
    delta_v_max_km_s: float | None = Field(
        default=None, ge=0.0, description="转移总 Delta v 区间上界（km/s）"
    )
    tli_epoch_min: float | None = Field(
        default=None,
        description=(
            "TLI 历元区间下界（JD_TDB 数值）。仅数值历元入索引。UTC 字符串历元记录不匹配区间过滤"
        ),
    )
    tli_epoch_max: float | None = Field(
        default=None,
        description="TLI 历元区间上界（JD_TDB 数值）",
    )

    @model_validator(mode="after")
    def _validate_ranges(self) -> CatalogQueryRequest:
        if (
            self.jacobi_min is not None
            and self.jacobi_max is not None
            and self.jacobi_min > self.jacobi_max
        ):
            raise ValueError(
                f"jacobi_min 不得大于 jacobi_max：{self.jacobi_min} > {self.jacobi_max}"
            )
        if (
            self.amplitude_min_km is not None
            and self.amplitude_max_km is not None
            and self.amplitude_min_km > self.amplitude_max_km
        ):
            raise ValueError(
                f"amplitude_min_km 不得大于 amplitude_max_km："
                f"{self.amplitude_min_km} > {self.amplitude_max_km}"
            )
        if (
            self.delta_v_min_km_s is not None
            and self.delta_v_max_km_s is not None
            and self.delta_v_min_km_s > self.delta_v_max_km_s
        ):
            raise ValueError(
                f"delta_v_min_km_s 不得大于 delta_v_max_km_s："
                f"{self.delta_v_min_km_s} > {self.delta_v_max_km_s}"
            )
        if (
            self.tli_epoch_min is not None
            and self.tli_epoch_max is not None
            and self.tli_epoch_min > self.tli_epoch_max
        ):
            raise ValueError(
                f"tli_epoch_min 不得大于 tli_epoch_max：{self.tli_epoch_min} > {self.tli_epoch_max}"
            )
        return self


class CatalogRecordSummary(_ApiModel):
    """记录摘要：浏览大量记录时轻量，不含数组段与请求快照。"""

    record_id: str
    created_at: str
    source_tool: str
    source_record_id: str | None
    orbit_family: str | None
    libration_point: int | None
    orbit_class: str | None = Field(
        default=None,
        description="实测轨道类别（low_earth_orbit 等六类之一）。未分类记录为 None",
    )
    jacobi: list[float] | None = Field(
        description="记录 Jacobi 包络 [min, max]。无 CR3BP 段为 None"
    )
    amplitude: list[float] | None = Field(
        description="主振幅包络 [min, max]（km）。无 CR3BP 段为 None"
    )
    has_cr3bp: bool
    has_ephemeris: bool
    taxonomy_labels: list[str] | None = Field(
        default=None,
        description="分类学标签（多标签规范字符串）。未打标为 None",
    )
    transfer_type: str | None = Field(
        default=None,
        description="转移类型（hohmann/lunar_gravity_assist/weak_stability_boundary"
        "/low_thrust/patched_conic）。非 transfer 记录为 None",
    )
    delta_v_km_s: float | None = Field(
        default=None, description="转移总 Delta v（km/s）。非 transfer 记录为 None"
    )
    tli_epoch: float | None = Field(
        default=None, description="TLI 历元（JD_TDB 数值）。UTC 字符串历元或非 transfer 记录为 None"
    )
    status: ConvergenceState
    cause: FailureCause
    message: str
    family_id: str | None = Field(
        default=None,
        description="生成批次标识（族标签之一）。整族经 catalog_query(family_id=…) 查询。"
        "单条设计/受控/转移记录为 None",
    )
    member_index: int | None = Field(
        default=None, description="族内成员序号（自 0 起，延续走行顺序）。非族成员记录为 None"
    )
    tags: list[str]
    note: str


class CatalogQueryResponse(ResultResponse):
    """catalog_query 输出。"""

    records: list[CatalogRecordSummary]


class CatalogGetRequest(_ApiModel):
    """按 record_id 取完整记录。"""

    record_id: str = Field(
        min_length=1,
        description="记录标识，即 catalog_query 返回的 record_id（文件名即 record_id）",
    )


class CatalogRecordResponse(CatalogRecordSummary):
    """完整记录：元数据全文 + 数组段（numpy 值，键含 ``/`` 段前缀）。"""

    model_config = ConfigDict(extra="forbid", arbitrary_types_allowed=True)

    scalars: dict[str, Any] = Field(description="任务标量（历元、时长、mu、迭代次数等）")
    request: dict[str, Any] = Field(description="原始请求快照（族成员各自携带同一份生成请求）")
    details: dict[str, Any] | None = Field(
        default=None,
        description="设计细节块（transfer 记录：后端 details + maneuver_events，其余为 None）",
    )
    arrays: dict[str, Any] = Field(
        description="数组段：cr3bp/ 与 eph/ 前缀的 numpy 数组。一条记录只载一条轨迹"
    )

    def to_ephemeris_table(self) -> Any | None:
        """把星历段重建为 ``EphemerisTable`` 实例（供接续计算）。无星历段返回 None。"""
        from e2m2e.data.catalog import ephemeris_from_arrays

        if not self.has_ephemeris:
            return None
        return ephemeris_from_arrays(self.arrays)

    def to_orbit(self) -> Any | None:
        """把单轨道 CR3BP 段重建为 ``Orbit``。纯星历/转移记录返回 None。"""
        import numpy as np

        from e2m2e.data.types.orbit import Orbit

        states = self.arrays.get("cr3bp/states")
        times = self.arrays.get("cr3bp/times")
        if states is None or times is None:
            return None
        return Orbit(states=np.asarray(states), times=np.asarray(times))


class CatalogDeleteRequest(_ApiModel):
    """按 record_id 删除记录。"""

    record_id: str = Field(
        min_length=1, description="要删除的记录标识，即 catalog_query 返回的 record_id"
    )


class CatalogDeleteResponse(ResultResponse):
    """catalog_delete 输出。"""

    record_id: str
    deleted: bool


class CatalogTagRequest(_ApiModel):
    """写教学标注（随 JSON 记录走）。``tags`` 整体替换，``note=None`` 保留原注释。"""

    record_id: str = Field(
        min_length=1, description="要写标注的记录标识，即 catalog_query 返回的 record_id"
    )
    tags: list[str] = Field(default_factory=list, description="标签列表（整体替换）")
    note: str | None = Field(default=None, description="自由文本注释，None 保留原注释")


class CatalogTagResponse(ResultResponse):
    """catalog_tag 输出：更新后的记录摘要。"""

    record: CatalogRecordSummary


class CatalogTerminologyResponse(ResultResponse):
    """catalog_terminology 输出：调用方渲染结果所需的全部闭值集。

    无参数。包版本即术语版本（清单随发布冻结，调用方每会话取一次、
    升级后刷新，未知标签按可读规范串原样渲染）。
    """

    taxonomy_labels: dict[str, dict[str, Any]] = Field(
        description="分类学标签图例：规范字符串对应结构化字段"
        "（category/family/libration_point/hemisphere/resonance_p/resonance_q/"
        "resonance_direction）"
    )
    orbit_classes: list[str] = Field(
        description="记录侧 orbit_class 闭值集（low_earth_orbit、"
        "medium_earth_orbit、highly_elliptical_orbit、elliptical_lunar_frozen_orbit、"
        "low_lunar_orbit、distant_lunar_orbit）"
    )
    orbit_families: list[str] = Field(description="记录侧 orbit_family 闭值集（族名清单）")
    transfer_types: list[str] = Field(
        description="转移类型闭值集：hohmann/lunar_gravity_assist"
        "/weak_stability_boundary/low_thrust/patched_conic"
    )


class CatalogExportRequest(CatalogQueryRequest):
    """子集打包导出：过滤条件同 catalog_query，外加目标路径。"""

    dest: str = Field(
        min_length=1,
        description="目标路径。以 .zip 结尾产出 zip 包，否则产出目录（records/ + manifest.json）",
    )


class CatalogExportResponse(ResultResponse):
    """catalog_export 输出。"""

    dest: str
    record_ids: list[str]
    exported_count: int
