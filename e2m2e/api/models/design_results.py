"""设计任务共用成员与任务响应基类。"""

from __future__ import annotations

from typing import Any

from pydantic import Field

from .design import OrbitDesignDetails
from .shared import ResultResponse, _ApiModel

__all__ = [
    "OrbitDesignMember",
    "OrbitDesignTaskResponse",
    "OrbitDesignTrajectory",
]


class OrbitDesignTrajectory(_ApiModel):
    """设计任务生成的参考或转移轨迹。"""

    states: list[list[float]] = Field(
        default_factory=list,
        description="状态序列，每行是六维状态。",
    )
    times: list[float] = Field(
        default_factory=list,
        description="与状态对应的无量纲时间序列，或任务定义的时间坐标。",
    )
    period: float | None = Field(default=None, description="名义周期，无量纲时间单位。")
    family_type: str | None = Field(default=None, description="生成该轨迹的驻留轨道族。")
    closure_error: float | None = Field(default=None, description="整周期闭合误差。")
    frame: str | None = Field(
        default=None,
        description="轨迹数据系标签。CR3BP 参考轨道为空，转移或相对轨迹按任务填写。",
    )
    units: str | None = Field(
        default=None,
        description="轨迹位置与速度单位说明。CR3BP 参考轨道为空。",
    )


class OrbitDesignMember(ResultResponse):
    """一次设计或生成产生的一条轨道及其状态。"""

    orbit_type: str | None = None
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
        description="生成成员所用的族参数与平动点，或任务特定的成员参数。",
    )
    orbit: OrbitDesignDetails | OrbitDesignTrajectory | None = Field(
        default=None,
        description="单轨设计或星历修正后的完整结果，或参考与转移轨迹。",
    )


class OrbitDesignTaskResponse(ResultResponse):
    """全部设计任务共有的响应框架：状态三元组、成员列表与任务摘要。"""

    kind: str = Field(description="设计任务种类")
    members: list[OrbitDesignMember] = Field(
        default_factory=list,
        description="任务产生的成员列表，每项携带状态三元组与轨道结果",
    )
