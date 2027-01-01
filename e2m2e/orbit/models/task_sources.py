"""设计任务可复用的轨道起点引用。"""

from __future__ import annotations

import math
from typing import Annotated, Any, Literal

from pydantic import Field, model_validator

from e2m2e._core.models.shared import _ApiModel

__all__ = [
    "BuiltinFamilyStart",
    "CatalogOrbitSource",
    "DesignResultFamilyStart",
    "FamilyStart",
    "InlineOrbitSource",
    "NominalOrbitSource",
]


class BuiltinFamilyStart(_ApiModel):
    """族延拓使用族算法内置的初猜。"""

    source: Literal["builtin"] = Field(
        default="builtin",
        description="起点来源：按族算法内置初猜起链",
    )


class CatalogOrbitSource(_ApiModel):
    """从轨道库记录读取起点轨道。"""

    source: Literal["catalog_record"] = Field(
        default="catalog_record",
        description="起点来源：轨道库记录",
    )
    record_id: str = Field(min_length=1, description="轨道库记录标识")


class InlineOrbitSource(_ApiModel):
    """直接给出已设计轨道结果中的 CR3BP 参考轨道。"""

    source: Literal["design_result"] = Field(
        default="design_result",
        description="起点来源：已设计轨道结果中的 CR3BP 参考轨道",
    )
    orbit_type: str = Field(description="起点轨道的 orbit_type 或族名")
    states: list[list[float]] = Field(
        min_length=1,
        description="CR3BP 无量纲会合系状态序列，每行六维",
    )
    times: list[float] = Field(
        min_length=1,
        description="与状态序列对应的 CR3BP 无量纲时间序列",
    )
    period: float | None = Field(
        default=None,
        gt=0.0,
        description="CR3BP 周期（无量纲时间单位）。周期轨道应给出",
    )
    family_type: str | None = Field(
        default=None,
        description="起点轨道所属族名。None 时按 orbit_type 解释",
    )
    parameters: dict[str, Any] = Field(
        default_factory=dict,
        description="起点轨道的族参数摘要",
    )

    @model_validator(mode="after")
    def _validate_trajectory(self) -> InlineOrbitSource:
        if len(self.states) != len(self.times):
            raise ValueError("states 与 times 长度必须一致")
        if any(len(state) != 6 for state in self.states):
            raise ValueError("states 每行必须包含六个分量")
        if not all(math.isfinite(value) for value in self.times):
            raise ValueError("times 必须为有限数")
        if not all(math.isfinite(value) for state in self.states for value in state):
            raise ValueError("states 必须为有限数")
        return self


DesignResultFamilyStart = InlineOrbitSource

FamilyStart = Annotated[
    BuiltinFamilyStart | CatalogOrbitSource | InlineOrbitSource,
    Field(discriminator="source"),
]

NominalOrbitSource = Annotated[
    CatalogOrbitSource | InlineOrbitSource,
    Field(discriminator="source"),
]


def _coerce_orbit_source(value: Any) -> Any:
    """把进程内设计结果对象折叠为可序列化的起点来源。

    调用方可以把单轨设计响应、成员或 ``OrbitDesignDetails`` 直接作为族延拓
    起点或相对运动名义轨道；跨进程 JSON 输入仍使用 ``source`` 判别对象。
    """
    if value is None or isinstance(
        value, (dict, BuiltinFamilyStart, CatalogOrbitSource, InlineOrbitSource)
    ):
        return value
    candidate = getattr(value, "root", value)
    members = getattr(candidate, "members", None)
    if members:
        candidate = members[0]
    member = candidate
    nested = getattr(candidate, "orbit", None)
    if nested is not None and not hasattr(candidate, "states"):
        candidate = nested
    orbit_type = getattr(candidate, "orbit_type", None) or getattr(member, "orbit_type", None)
    family_type = getattr(candidate, "family_type", None) or getattr(member, "family_type", None)
    if orbit_type is None:
        orbit_type = family_type
    if not (hasattr(candidate, "states") and hasattr(candidate, "times") and orbit_type):
        return value
    if (
        getattr(candidate, "frame", None) is not None
        or getattr(candidate, "units", None) is not None
    ):
        raise ValueError("轨道来源必须是 CR3BP 参考轨迹，不能是转移或相对运动轨迹")
    times = [float(item) for item in candidate.times]
    states = [[float(item) for item in row] for row in candidate.states]
    period = getattr(candidate, "period", None)
    if period is None:
        period = getattr(member, "period", None)
    if period is None and len(times) >= 2 and times[-1] > times[0]:
        period = times[-1] - times[0]
    parameters = dict(getattr(member, "parameters", {}) or {})
    parameters.update(getattr(candidate, "parameters", {}) or {})
    for source in (member, candidate):
        point = getattr(source, "libration_point", None)
        if point is not None:
            parameters.setdefault("libration_point", int(point))
    return {
        "source": "design_result",
        "orbit_type": orbit_type,
        "states": states,
        "times": times,
        "period": float(period) if period is not None else None,
        "family_type": family_type,
        "parameters": parameters,
    }
