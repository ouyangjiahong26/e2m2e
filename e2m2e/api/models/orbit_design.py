"""对象化轨道设计任务、共享成员结果与任务响应。"""

from __future__ import annotations

import enum
from typing import Annotated, Any, Literal

from pydantic import Field, RootModel, model_validator

from .catalog import OrbitSweepPointOutcome as OrbitSweepPointOutcome
from .catalog import OrbitSweepTaskRequest
from .design import DesignWindow, OrbitDesignAdvanced, OrbitDesignTaskRequest
from .design_results import OrbitDesignMember, OrbitDesignTaskResponse, OrbitDesignTrajectory
from .family import (
    _FAMILY_LIBRATION_POINT_RANGES,
    _FAMILY_SHAPE_MODEL_BY_TYPE,
    OrbitFamilyShape,
    ResolvedOrbitFamilySpec,
)
from .quasi_dro import (
    QuasiDroContinuationRequest,
    QuasiDroContinuationResponse,
    QuasiDroDesignRequest,
    QuasiDroDesignResponse,
)
from .relative_motion import RelativeMotionDesignRequest, RelativeMotionDesignResponse
from .shared import _ApiModel
from .task_sources import BuiltinFamilyStart, FamilyStart, _coerce_orbit_source
from .transfer import TransferDesignRequest, TransferDesignResponse

__all__ = [
    "DesignOrbitRequest",
    "DesignOrbitResponse",
    "DesignOrbitResult",
    "OrbitDesignMember",
    "OrbitDesignTrajectory",
    "FamilyStopReason",
    "OrbitDesignTaskRequest",
    "OrbitFamilyTaskRequest",
    "OrbitSweepTaskRequest",
    "SingleOrbitDesignResponse",
    "OrbitFamilyDesignResponse",
    "OrbitSweepDesignResponse",
    "TransferDesignRequest",
    "TransferDesignResponse",
    "QuasiDroContinuationRequest",
    "QuasiDroContinuationResponse",
    "QuasiDroDesignRequest",
    "QuasiDroDesignResponse",
    "RelativeMotionDesignRequest",
    "RelativeMotionDesignResponse",
]


class FamilyStopReason(enum.Enum):
    """轨道族延拓的停止原因。"""

    MEMBER_LIMIT = "member_limit"
    FAMILY_FOLD = "family_fold"
    CONTINUATION_FAILED = "continuation_failed"
    EPHEMERIS_CORRECTION_FAILED = "ephemeris_correction_failed"


_WINDOW_FIELDS = frozenset({"epoch", "duration", "output_step"})
_ADVANCED_FIELDS = frozenset(
    {
        "perturbation",
        "dyb",
        "earth_degree",
        "moon_degree",
        "correction_method",
        "correction_revolutions",
    }
)


class OrbitFamilyTaskRequest(_ApiModel):
    """驻留轨道族延拓任务。

    族形状由 ``family`` 中按 orbit_type 判别的独立模型表达。``window`` 与
    ``advanced`` 是每个成员星历修正共用的设计窗口和高级设置；``start`` 指定
    内置初猜、已设计轨道结果或轨道库记录作为延拓起点。
    """

    kind: Literal["orbit_family"] = Field(
        default="orbit_family",
        description="设计任务种类：驻留轨道族延拓",
    )
    family: OrbitFamilyShape = Field(description="按 orbit_type 判别的族形状参数")
    n_orbits: int = Field(
        default=50,
        ge=1,
        description="族成员数量上限",
    )
    window: DesignWindow = Field(
        default_factory=DesignWindow,
        description="全部成员共用的设计时间窗口与星历输出设置",
    )
    advanced: OrbitDesignAdvanced = Field(
        default_factory=OrbitDesignAdvanced,
        description="全部成员共用的摄动、力模型与星历修正设置",
    )
    start: FamilyStart = Field(
        default_factory=BuiltinFamilyStart,
        description="延拓起点来源：内置初猜、已设计轨道结果或轨道库记录",
    )

    @model_validator(mode="before")
    @classmethod
    def _pack_flat_input(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        values = dict(data)
        if "start" in values:
            values["start"] = _coerce_orbit_source(values["start"])
        if "family" in values:
            top_shape = set(values) - {"kind", "family", "n_orbits", "window", "advanced", "start"}
            if top_shape:
                names = ", ".join(sorted(top_shape))
                raise ValueError(f"不能同时给出 family 与顶层族字段：{names}")
            return values
        if "orbit_type" not in values:
            raise ValueError("缺少 orbit_type 或 family")
        selection = values.get("orbit_type")
        if not isinstance(selection, str) or selection not in _FAMILY_SHAPE_MODEL_BY_TYPE:
            raise ValueError(f"orbit_type 不受支持：{selection!r}")
        if not _FAMILY_LIBRATION_POINT_RANGES[selection] and "libration_point" in values:
            raise ValueError(f"{selection} 不绑定平动点，请求不得携带 libration_point")
        shape_fields = set(_FAMILY_SHAPE_MODEL_BY_TYPE[selection].model_fields) - {"orbit_type"}
        shape_data: dict[str, Any] = {"orbit_type": selection}
        for field in shape_fields:
            if field in values:
                shape_data[field] = values.pop(field)
        window_data: dict[str, Any] = {}
        for field in _WINDOW_FIELDS:
            if field in values:
                window_data[field] = values.pop(field)
        advanced_data: dict[str, Any] = {}
        for field in _ADVANCED_FIELDS:
            if field in values:
                advanced_data[field] = values.pop(field)
        values.pop("orbit_type", None)
        allowed = {"kind", "n_orbits", "start", "window", "advanced"}
        unknown = set(values) - allowed
        if unknown:
            names = ", ".join(sorted(unknown))
            raise ValueError(f"{selection} 不适用字段：{names}")
        values["family"] = shape_data
        if window_data:
            existing_window = values.get("window")
            values["window"] = (
                {**existing_window, **window_data}
                if isinstance(existing_window, dict)
                else window_data
            )
        if advanced_data:
            existing_advanced = values.get("advanced")
            values["advanced"] = (
                {**existing_advanced, **advanced_data}
                if isinstance(existing_advanced, dict)
                else advanced_data
            )
        return values

    @model_validator(mode="after")
    def _resolve_and_sync(self) -> OrbitFamilyTaskRequest:
        spec = self.resolved_spec
        shape_values = spec.model_dump(include=set(type(self.family).model_fields))
        self.family = type(self.family).model_validate(shape_values)
        return self

    @property
    def resolved_spec(self) -> ResolvedOrbitFamilySpec:
        """展开成算法层与轨道库共用的扁平族请求。"""
        family_data = self.family.model_dump()
        return ResolvedOrbitFamilySpec(
            orbit_type=self.family.orbit_type,
            n_orbits=self.n_orbits,
            **{key: value for key, value in family_data.items() if key != "orbit_type"},
        )

    def __getattr__(self, name: str) -> Any:
        if name in _WINDOW_FIELDS:
            return getattr(self.window, name)
        if name in _ADVANCED_FIELDS:
            return getattr(self.advanced, name)
        if name in ResolvedOrbitFamilySpec.model_fields:
            return getattr(self.resolved_spec, name)
        raise AttributeError(name)

    @classmethod
    def valid_ranges(cls, orbit_type: str, *, libration_point: int | None = None) -> dict[str, Any]:
        return ResolvedOrbitFamilySpec.valid_ranges(orbit_type, libration_point=libration_point)

    @classmethod
    def valid_options(cls, orbit_type: str) -> dict[str, tuple[str, ...]]:
        return ResolvedOrbitFamilySpec.valid_options(orbit_type)

    @classmethod
    def valid_range_contexts(cls) -> tuple[tuple[str, int | None], ...]:
        return ResolvedOrbitFamilySpec.valid_range_contexts()

    @classmethod
    def field_units(cls) -> dict[str, str]:
        return dict(ResolvedOrbitFamilySpec.field_units())


OrbitDesignTask = Annotated[
    OrbitDesignTaskRequest
    | OrbitFamilyTaskRequest
    | OrbitSweepTaskRequest
    | TransferDesignRequest
    | RelativeMotionDesignRequest
    | QuasiDroDesignRequest
    | QuasiDroContinuationRequest,
    Field(discriminator="kind"),
]


class DesignOrbitRequest(RootModel[OrbitDesignTask]):
    """传给 `design_orbit` 的判别式任务请求。"""

    root: OrbitDesignTask = Field(
        description=(
            "带 kind 字段的设计任务：驻留单轨设计、驻留轨道族延拓、参数扫描、"
            "拟 DRO 单条设计、拟 DRO 单分支延拓、转移轨道设计或相对运动轨道设计"
        )
    )


class SingleOrbitDesignResponse(OrbitDesignTaskResponse):
    """单轨驻留轨道设计响应，包含一个成员。"""

    kind: Literal["orbit_design"] = "orbit_design"


class OrbitFamilyDesignResponse(OrbitDesignTaskResponse):
    """驻留轨道族延拓响应及批次摘要。"""

    kind: Literal["orbit_family"] = "orbit_family"
    requested_members: int
    generated_members: int
    succeeded_members: int = Field(
        default=0,
        description="完成星历修正的成员数量。轨道库关闭时成员没有 record_id",
    )
    failed_members: int = Field(
        default=0,
        description="星历修正失败或未能产出任务轨道的成员数量",
    )
    stop_reason: FamilyStopReason = Field(
        default=FamilyStopReason.MEMBER_LIMIT,
        description="延拓停止原因：成员上限、族端折叠、延拓失败或星历修正失败",
    )
    family_id: str | None = None
    family_type: str | None = None
    taxonomy_labels: list[str] = Field(
        default_factory=list,
        description="全体生成成员的 CR3BP 分类标签集合。",
    )
    system: dict[str, Any] = Field(
        default_factory=dict,
        description="族生成所用的系统标量，至少包含质量比 mu。",
    )
    metadata: dict[str, Any] = Field(
        default_factory=dict,
        description="族级采样与有界性元数据。",
    )


class OrbitSweepDesignResponse(OrbitDesignTaskResponse):
    """批量参数扫描响应及逐参数点摘要。"""

    kind: Literal["orbit_sweep"] = "orbit_sweep"
    points: list[OrbitSweepPointOutcome]
    requested_points: int
    succeeded: int
    failed: int
    family_ids: list[str]


class DesignOrbitResponse(
    RootModel[
        Annotated[
            SingleOrbitDesignResponse
            | OrbitFamilyDesignResponse
            | OrbitSweepDesignResponse
            | TransferDesignResponse
            | RelativeMotionDesignResponse
            | QuasiDroDesignResponse
            | QuasiDroContinuationResponse,
            Field(discriminator="kind"),
        ]
    ]
):
    """按任务种类判别的一次轨道设计响应。"""


DesignOrbitResult = (
    SingleOrbitDesignResponse
    | OrbitFamilyDesignResponse
    | OrbitSweepDesignResponse
    | TransferDesignResponse
    | RelativeMotionDesignResponse
    | QuasiDroDesignResponse
    | QuasiDroContinuationResponse
)
