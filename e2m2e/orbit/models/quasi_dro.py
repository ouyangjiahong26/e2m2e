"""CR3BP 拟 DRO 单条设计与单分支延拓的请求与响应模型。"""

from __future__ import annotations

import enum
import math
from typing import Annotated, Any, Literal

from pydantic import Field, model_validator

from e2m2e._core.models.shared import _ApiModel

from .design_results import OrbitDesignTaskResponse, QuasiDroBranch
from .task_sources import CatalogOrbitSource, InlineOrbitSource, _coerce_orbit_source

__all__ = [
    "BuiltinDroSeed",
    "QuasiDroContinuationRequest",
    "QuasiDroContinuationResponse",
    "QuasiDroDesignRequest",
    "QuasiDroDesignResponse",
    "QuasiDroSeedSource",
    "QuasiDroStopReason",
]


_GRID_MIN = 9
_BUILTIN_DRO_MAX_AMPLITUDE_KM = 400000.0


class QuasiDroStopReason(enum.Enum):
    """单分支延拓的结构化停止原因。"""

    TARGET_REACHED = "target_reached"
    MEMBER_LIMIT = "member_limit"
    TARGET_UNREACHABLE = "target_unreachable"
    RESONANCE = "resonance"
    PARAMETER_BOUNDARY = "parameter_boundary"
    CONTINUATION_FAILED = "continuation_failed"
    ITERATION_FAILED = "iteration_failed"
    INTEGRATION_FAILED = "integration_failed"
    START_FAILED = "start_failed"


class BuiltinDroSeed(_ApiModel):
    """使用内置平面 DRO 设计作为拟 DRO 种子。"""

    source: Literal["builtin_dro"] = Field(
        default="builtin_dro",
        description="种子来源：按振幅构造内置平面 DRO",
    )
    amplitude_km: float = Field(
        gt=0.0,
        le=_BUILTIN_DRO_MAX_AMPLITUDE_KM,
        description="平面 DRO 一个周期内距月心距离最小最大值的均值，单位 km",
    )


QuasiDroSeedSource = Annotated[
    BuiltinDroSeed | CatalogOrbitSource | InlineOrbitSource,
    Field(discriminator="source"),
]


def _branch_for(w_xy: float, w_z: float) -> QuasiDroBranch:
    """按目标平均振幅推导分支类型。"""
    if w_xy == 0.0 and w_z == 0.0:
        raise ValueError("w_xy 与 w_z 不能同时为零")
    if w_xy == 0.0:
        return QuasiDroBranch.NORMAL
    if w_z == 0.0:
        return QuasiDroBranch.PLANAR
    return QuasiDroBranch.MIXED


def _validate_grid(branch: QuasiDroBranch, n_xy: int | None, n_z: int | None) -> None:
    """校验条件网格字段。"""
    if branch is QuasiDroBranch.PLANAR:
        if n_z is not None and n_z != 1:
            raise ValueError("平面分支的 n_z 只能省略或为 1")
        if n_xy is not None and (n_xy % 2 == 0 or n_xy < _GRID_MIN):
            raise ValueError("平面分支的 n_xy 须为不小于 9 的奇数")
    elif branch is QuasiDroBranch.NORMAL:
        if n_xy is not None and n_xy != 1:
            raise ValueError("法向分支的 n_xy 只能省略或为 1")
        if n_z is not None and (n_z % 2 == 0 or n_z < _GRID_MIN):
            raise ValueError("法向分支的 n_z 须为不小于 9 的奇数")
    else:
        for value, name in ((n_xy, "n_xy"), (n_z, "n_z")):
            if value is not None and (value % 2 == 0 or value < _GRID_MIN):
                raise ValueError(f"混合分支的 {name} 须为不小于 9 的奇数")


class QuasiDroDesignRequest(_ApiModel):
    """设计单条 CRTBP 拟 DRO 环面或采样轨迹。"""

    kind: Literal["quasi_dro_design"] = Field(
        default="quasi_dro_design",
        description="设计任务种类：拟 DRO 单条设计",
    )
    seed: QuasiDroSeedSource = Field(
        description="平面 DRO 种子来源：内置 DRO、已设计轨道结果或轨道库记录",
    )
    strobe_period: float | None = Field(
        default=None,
        gt=0.0,
        description="频闪周期（TU）。缺省取种子 DRO 周期，给定时必须与种子周期一致",
    )
    w_xy: float = Field(
        default=0.0,
        ge=0.0,
        description="目标面内切片平均振幅 w_xy（月球距离单位）",
    )
    w_z: float = Field(
        default=0.0,
        ge=0.0,
        description="目标法向切片平均振幅 w_z（月球距离单位）",
    )
    phase_xy: float = Field(
        default=0.0,
        description="采样轨迹的面内模态初相（rad）",
    )
    phase_z: float = Field(
        default=0.0,
        description="采样轨迹的法向模态初相（rad），按 phi = pi / 2 - phase_z 映射为截面相位",
    )
    n_xy: int | None = Field(
        default=None,
        ge=1,
        le=1001,
        description=(
            "面内相位网格点数。平面分支默认 33，混合分支默认 9。活动方向须为不小于 9 的奇数"
        ),
    )
    n_z: int | None = Field(
        default=None,
        ge=1,
        le=1001,
        description=(
            "法向相位网格点数。法向分支默认 33，混合分支默认 9。活动方向须为不小于 9 的奇数"
        ),
    )
    sample_periods: int = Field(
        default=0,
        ge=0,
        description="采样轨迹覆盖的频闪周期数。0 表示只返回环面截面",
    )
    samples_per_period: int = Field(
        default=100,
        ge=1,
        description="采样轨迹每个频闪周期的采样点数",
    )
    tolerance: float = Field(
        default=1e-9,
        gt=0.0,
        description="求解系统残差容差",
    )
    max_iterations: int = Field(
        default=50,
        ge=1,
        description="牛顿迭代上限",
    )

    @model_validator(mode="before")
    @classmethod
    def _coerce_seed(cls, data: Any) -> Any:
        if isinstance(data, dict) and "seed" in data:
            values = dict(data)
            values["seed"] = _coerce_orbit_source(values["seed"])
            return values
        return data

    @model_validator(mode="after")
    def _validate_design(self) -> QuasiDroDesignRequest:
        branch = _branch_for(self.w_xy, self.w_z)
        _validate_grid(branch, self.n_xy, self.n_z)
        if not math.isfinite(self.phase_xy) or not math.isfinite(self.phase_z):
            raise ValueError("phase_xy 与 phase_z 须为有限值")
        return self

    @property
    def branch(self) -> QuasiDroBranch:
        """请求对应的分支类型。"""
        return _branch_for(self.w_xy, self.w_z)

    @property
    def resolved_n_xy(self) -> int:
        """解析后的面内网格点数。"""
        branch = self.branch
        if branch is QuasiDroBranch.PLANAR:
            return self.n_xy or 33
        if branch is QuasiDroBranch.NORMAL:
            return 1
        return self.n_xy or 9

    @property
    def resolved_n_z(self) -> int:
        """解析后的法向网格点数。"""
        branch = self.branch
        if branch is QuasiDroBranch.NORMAL:
            return self.n_z or 33
        if branch is QuasiDroBranch.PLANAR:
            return 1
        return self.n_z or 9


class QuasiDroContinuationRequest(_ApiModel):
    """沿一个平均振幅方向延拓拟 DRO 分支。"""

    kind: Literal["quasi_dro_continuation"] = Field(
        default="quasi_dro_continuation",
        description="设计任务种类：拟 DRO 单分支延拓",
    )
    seed: QuasiDroSeedSource = Field(
        description="平面 DRO 种子来源：内置 DRO、已设计轨道结果或轨道库记录",
    )
    direction: tuple[float, float] = Field(
        description="平均振幅增量方向 (delta w_xy, delta w_z)，两分量非负且不能同时为零",
    )
    start_amplitudes: tuple[float, float] | None = Field(
        default=None,
        description="起始平均振幅 (w_xy, w_z)。缺省按分支取小振幅",
    )
    target_amplitudes: tuple[float, float] | None = Field(
        default=None,
        description="目标平均振幅 (w_xy, w_z)。缺省按 max_members 生成",
    )
    max_members: int = Field(
        default=10,
        ge=2,
        description="成员数上限，含起始成员",
    )
    strobe_period: float | None = Field(
        default=None,
        gt=0.0,
        description="频闪周期（TU）。缺省取种子 DRO 周期，给定时必须与种子周期一致",
    )
    n_xy: int | None = Field(
        default=None,
        ge=1,
        le=1001,
        description=(
            "面内相位网格点数。平面分支默认 33，混合分支默认 9。活动方向须为不小于 9 的奇数"
        ),
    )
    n_z: int | None = Field(
        default=None,
        ge=1,
        le=1001,
        description=(
            "法向相位网格点数。法向分支默认 33，混合分支默认 9。活动方向须为不小于 9 的奇数"
        ),
    )
    tolerance: float = Field(
        default=1e-9,
        gt=0.0,
        description="求解系统残差容差",
    )
    max_iterations: int = Field(
        default=50,
        ge=1,
        description="牛顿迭代上限",
    )
    initial_step: float = Field(
        default=1e-3,
        gt=0.0,
        description="伪弧长初始步长（月球距离单位）",
    )
    min_step: float = Field(
        default=1e-5,
        gt=0.0,
        description="伪弧长最小步长（月球距离单位）",
    )
    max_step: float = Field(
        default=5e-3,
        gt=0.0,
        description="伪弧长最大步长（月球距离单位）",
    )

    @model_validator(mode="before")
    @classmethod
    def _coerce_seed(cls, data: Any) -> Any:
        if isinstance(data, dict) and "seed" in data:
            values = dict(data)
            values["seed"] = _coerce_orbit_source(values["seed"])
            return values
        return data

    @model_validator(mode="after")
    def _validate_continuation(self) -> QuasiDroContinuationRequest:
        direction = self.direction
        if len(direction) != 2 or any(
            not math.isfinite(value) or value < 0.0 for value in direction
        ):
            raise ValueError("direction 须为两个非负有限值")
        if direction[0] == 0.0 and direction[1] == 0.0:
            raise ValueError("direction 不能同时为零")
        branch = _branch_for(
            0.0 if direction[0] == 0.0 else 1.0,
            0.0 if direction[1] == 0.0 else 1.0,
        )
        _validate_grid(branch, self.n_xy, self.n_z)
        for label, pair in (
            ("start_amplitudes", self.start_amplitudes),
            ("target_amplitudes", self.target_amplitudes),
        ):
            if pair is None:
                continue
            if len(pair) != 2 or any(not math.isfinite(value) or value < 0.0 for value in pair):
                raise ValueError(f"{label} 须为两个非负有限值")
            if pair[0] == 0.0 and pair[1] == 0.0:
                raise ValueError(f"{label} 不能同时为零")
        if not (0.0 < self.min_step <= self.initial_step <= self.max_step):
            raise ValueError("步长须满足 0 < min_step <= initial_step <= max_step")
        return self

    @property
    def branch(self) -> QuasiDroBranch:
        """请求对应的分支类型。"""
        return _branch_for(
            0.0 if self.direction[0] == 0.0 else 1.0,
            0.0 if self.direction[1] == 0.0 else 1.0,
        )

    @property
    def resolved_n_xy(self) -> int:
        """解析后的面内网格点数。"""
        branch = self.branch
        if branch is QuasiDroBranch.PLANAR:
            return self.n_xy or 33
        if branch is QuasiDroBranch.NORMAL:
            return 1
        return self.n_xy or 9

    @property
    def resolved_n_z(self) -> int:
        """解析后的法向网格点数。"""
        branch = self.branch
        if branch is QuasiDroBranch.NORMAL:
            return self.n_z or 33
        if branch is QuasiDroBranch.PLANAR:
            return 1
        return self.n_z or 9


class QuasiDroDesignResponse(OrbitDesignTaskResponse):
    """单条拟 DRO 设计响应。"""

    kind: Literal["quasi_dro_design"] = "quasi_dro_design"
    branch: QuasiDroBranch = Field(description="拟 DRO 分支类型")
    w_xy: float = Field(description="请求的面内平均振幅")
    w_z: float = Field(description="请求的法向平均振幅")


class QuasiDroContinuationResponse(OrbitDesignTaskResponse):
    """拟 DRO 单分支延拓响应。"""

    kind: Literal["quasi_dro_continuation"] = "quasi_dro_continuation"
    requested_members: int = Field(description="请求的成员数上限")
    generated_members: int = Field(description="实际返回的成员数")
    stop_reason: QuasiDroStopReason = Field(description="结构化停止原因")
