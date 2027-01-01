"""相对运动轨道设计任务请求与响应模型。"""

from __future__ import annotations

import math
from typing import Literal

from pydantic import Field, model_validator

from e2m2e._core.models.shared import _ApiModel

from .design_results import OrbitDesignMember, OrbitDesignTaskResponse, OrbitDesignTrajectory
from .task_sources import NominalOrbitSource, _coerce_orbit_source

__all__ = [
    "CircularRelativeOrbit",
    "RelativeManeuver",
    "RelativeMotionDesignRequest",
    "RelativeMotionDesignResponse",
]


class CircularRelativeOrbit(_ApiModel):
    """在名义轨道 LVLH 系内定义空间圆相对运动轨道。"""

    normal: list[float] = Field(
        min_length=3,
        max_length=3,
        description="圆平面法向量（LVLH 系，无量纲），非零",
    )
    radius: float = Field(gt=0.0, description="圆半径，LVLH 长度单位（CR3BP 为 DU）")
    center: list[float] = Field(
        default_factory=lambda: [0.0, 0.0, 0.0],
        min_length=3,
        max_length=3,
        description="圆心（LVLH 系，CR3BP 为 DU）",
    )
    phase: float = Field(default=0.0, description="首个时刻的圆相位（rad）")
    reference: Literal["barycenter", "primary", "secondary"] = Field(
        default="secondary", description="LVLH 径向参考体：地月质心、地球或月球"
    )


class RelativeMotionDesignRequest(_ApiModel):
    """相对运动轨道设计任务。

    给定名义轨道与相对位置节点，用多脉冲相对运动编排求分段转移及其脉冲。
    节点可以直接给出，也可以由 LVLH 系内的空间圆参考轨迹生成。名义轨道
    可来自轨道库记录，或直接携带前一次设计结果中的 CR3BP 轨迹。
    """

    kind: Literal["relative_motion_design", "relative_motion"] = Field(
        default="relative_motion_design",
        description="设计任务种类：相对运动轨道设计",
    )
    nominal_orbit: NominalOrbitSource = Field(
        description="名义轨道来源：轨道库记录或已设计轨道结果中的 CR3BP 参考轨道",
    )
    times: list[float] = Field(
        min_length=2,
        description="相对运动节点时刻，CR3BP 时间坐标，严格递增",
    )
    nodes: list[list[float]] | None = Field(
        default=None,
        description="会合系相对位置节点，形状 (n, 3)，CR3BP 无量纲单位",
    )
    circular: CircularRelativeOrbit | None = Field(
        default=None,
        description="空间圆相对轨道定义。与 nodes 二选一",
    )
    include_endpoint_impulses: bool = Field(
        default=True,
        description="总脉冲是否计入首末停泊脉冲",
    )
    samples_per_segment: int = Field(
        default=50,
        ge=2,
        description="输出相对轨迹时每段采样点数",
    )

    @model_validator(mode="before")
    @classmethod
    def _coerce_nominal(cls, data):
        if isinstance(data, dict) and "nominal_orbit" in data:
            values = dict(data)
            values["nominal_orbit"] = _coerce_orbit_source(values["nominal_orbit"])
            return values
        return data

    @model_validator(mode="after")
    def _validate_relative_orbit(self) -> RelativeMotionDesignRequest:
        if self.kind == "relative_motion":
            self.kind = "relative_motion_design"
        if not all(math.isfinite(value) for value in self.times):
            raise ValueError("times 必须为有限数")
        if self.times != sorted(self.times) or any(
            b <= a for a, b in zip(self.times, self.times[1:], strict=False)
        ):
            raise ValueError("times 必须严格递增")
        if (self.nodes is None) == (self.circular is None):
            raise ValueError("nodes 与 circular 必须恰给一个")
        if self.nodes is not None:
            if len(self.nodes) != len(self.times):
                raise ValueError("nodes 数量必须与 times 一致")
            if any(len(node) != 3 for node in self.nodes):
                raise ValueError("nodes 每个节点必须包含三个分量")
            if not all(math.isfinite(value) for node in self.nodes for value in node):
                raise ValueError("nodes 必须为有限数")
        if self.circular is not None:
            if not all(math.isfinite(value) for value in self.circular.normal):
                raise ValueError("circular.normal 必须为有限数")
            if not any(abs(value) > 0.0 for value in self.circular.normal):
                raise ValueError("circular.normal 不能为零向量")
            if not all(math.isfinite(value) for value in self.circular.center):
                raise ValueError("circular.center 必须为有限数")
        return self


class RelativeManeuver(_ApiModel):
    """相对运动设计得到的单次脉冲。"""

    t: float = Field(description="脉冲时刻，CR3BP 时间坐标")
    dv: list[float] = Field(
        min_length=3,
        max_length=3,
        description="会合系相对速度增量（CR3BP DU/TU）",
    )


class RelativeMotionDesignResponse(OrbitDesignTaskResponse):
    """相对运动轨道设计输出。"""

    kind: Literal["relative_motion_design"] = "relative_motion_design"
    total_dv: float | None = Field(
        default=None,
        description="总相对速度增量（CR3BP DU/TU）。求解失败且没有有限结果时为 None",
    )
    maneuvers: list[RelativeManeuver] = Field(
        default_factory=list,
        description="按时刻升序的相对运动脉冲序列",
    )
    nominal_orbit_source: Literal["catalog_record", "design_result"]

    @model_validator(mode="after")
    def _ensure_member(self) -> RelativeMotionDesignResponse:
        if not self.members:
            trajectory = OrbitDesignTrajectory(
                states=[],
                times=[],
                frame="synodic_barycentric_nd",
                units="DU and TU, relative to the nominal orbit",
            )
            parameters: dict[str, object] = {}
            if self.total_dv is not None:
                parameters["total_dv_du_tu"] = self.total_dv
            self.members = [
                OrbitDesignMember(
                    status=self.status,
                    cause=self.cause,
                    message=self.message,
                    orbit_type="relative_motion",
                    parameters=parameters,
                    orbit=trajectory if self.status.value == "converged" else None,
                )
            ]
        return self
