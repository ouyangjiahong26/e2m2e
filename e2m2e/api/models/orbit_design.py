"""对象化轨道设计任务、共享成员结果与任务响应。"""

from __future__ import annotations

from typing import Annotated, Any, Literal

from pydantic import Field, RootModel

from .catalog import OrbitSweepPointOutcome as OrbitSweepPointOutcome
from .catalog import OrbitSweepTaskRequest
from .design import OrbitDesignDetails, OrbitDesignTaskRequest
from .family import OrbitFamilySpec
from .shared import ResultResponse, _ApiModel

__all__ = [
    "DesignOrbitRequest",
    "DesignOrbitResponse",
    "DesignOrbitResult",
    "OrbitDesignMember",
    "OrbitDesignTrajectory",
    "OrbitDesignTaskRequest",
    "OrbitFamilyTaskRequest",
    "OrbitSweepTaskRequest",
    "SingleOrbitDesignResponse",
    "OrbitFamilyDesignResponse",
    "OrbitSweepDesignResponse",
]


class OrbitFamilyTaskRequest(OrbitFamilySpec):
    """驻留轨道族延拓任务。"""

    kind: Literal["orbit_family"] = Field(
        default="orbit_family",
        description="设计任务种类：驻留轨道族延拓",
    )


OrbitDesignTask = Annotated[
    OrbitDesignTaskRequest | OrbitFamilyTaskRequest | OrbitSweepTaskRequest,
    Field(discriminator="kind"),
]


class DesignOrbitRequest(RootModel[OrbitDesignTask]):
    """传给 `design_orbit` 的判别式任务请求。"""

    root: OrbitDesignTask = Field(description="带 kind 字段的单轨、族延拓或扫描任务")


class OrbitDesignTrajectory(_ApiModel):
    """族延拓或扫描生成的 CR3BP 轨迹。"""

    states: list[list[float]] = Field(
        default_factory=list,
        description="无量纲会合系状态序列，每行是六维状态。",
    )
    times: list[float] = Field(
        default_factory=list,
        description="与状态对应的无量纲时间序列。",
    )
    period: float | None = Field(default=None, description="名义周期，无量纲时间单位。")
    family_type: str | None = Field(default=None, description="生成该轨迹的驻留轨道族。")
    closure_error: float | None = Field(default=None, description="整周期闭合误差。")


class OrbitDesignMember(ResultResponse):
    """一次设计或生成产生的一条轨道及其状态。"""

    orbit_type: str
    libration_point: int | None = None
    record_id: str | None = None
    family_id: str | None = None
    member_index: int | None = None
    taxonomy_labels: list[str] = Field(
        default_factory=list,
        description="成员实测得到的规范分类标签。",
    )
    parameters: dict[str, Any] = Field(
        default_factory=dict,
        description="生成成员所用的族参数与平动点。",
    )
    orbit: OrbitDesignDetails | OrbitDesignTrajectory | None = Field(
        default=None,
        description="单轨设计的完整结果，或族与扫描成员的 CR3BP 轨迹。",
    )


class OrbitDesignTaskResponse(ResultResponse):
    """三类轨道设计任务共有的响应字段。"""

    kind: Literal["orbit_design", "orbit_family", "orbit_sweep"]
    members: list[OrbitDesignMember]


class SingleOrbitDesignResponse(OrbitDesignTaskResponse):
    """单轨驻留轨道设计响应，包含一个成员。"""

    kind: Literal["orbit_design"] = "orbit_design"


class OrbitFamilyDesignResponse(OrbitDesignTaskResponse):
    """驻留轨道族延拓响应及批次摘要。"""

    kind: Literal["orbit_family"] = "orbit_family"
    requested_members: int
    generated_members: int
    failed_members: int
    family_id: str | None = None
    family_type: str | None = None
    taxonomy_labels: list[str] = Field(
        default_factory=list,
        description="全体成功成员的分类标签集合。",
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
            SingleOrbitDesignResponse | OrbitFamilyDesignResponse | OrbitSweepDesignResponse,
            Field(discriminator="kind"),
        ]
    ]
):
    """按任务种类判别的一次轨道设计响应。"""


DesignOrbitResult = SingleOrbitDesignResponse | OrbitFamilyDesignResponse | OrbitSweepDesignResponse
