"""设计任务共用成员与任务响应基类。"""

from __future__ import annotations

import enum
from typing import Any

from pydantic import Field

from e2m2e._core.models.shared import ResultResponse, _ApiModel

from .design import OrbitDesignDetails

__all__ = [
    "OrbitDesignMember",
    "OrbitDesignTaskResponse",
    "OrbitDesignTrajectory",
    "QuasiDroBranch",
    "QuasiDroTorus",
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


class QuasiDroBranch(enum.Enum):
    """拟 DRO 分支类型。"""

    PLANAR = "planar"
    NORMAL = "normal"
    MIXED = "mixed"


class QuasiDroTorus(_ApiModel):
    """CR3BP 拟 DRO 环面或采样轨迹及定义级诊断。"""

    branch: QuasiDroBranch = Field(description="拟 DRO 分支：planar、normal 或 mixed")
    surface_states: list[list[list[float]]] = Field(
        description="theta0=0 频闪截面采样，形状 (N1, N2, 6)。二维分支的缺失方向长度为 1"
    )
    phases_xy: list[float] = Field(description="面内相角网格，单位 rad")
    phases_z: list[float] = Field(description="法向相角网格，单位 rad")
    rotation_numbers: list[float | None] = Field(
        description="两个旋转数 (rho_xy, rho_z)，单位 rad。不可用时为 None"
    )
    second_periods: list[float | None] = Field(
        description="两个第二周期，单位与频闪周期一致。不可用时为 None"
    )
    second_period_days: list[float | None] = Field(
        description="两个第二周期换算为天。系统未定尺度或不可用时为 None"
    )
    mean_amplitudes: list[float | None] = Field(
        description="切片平均振幅 (w_xy, w_z)，单位与状态位置一致"
    )
    max_deviations: list[float | None] = Field(
        description="切片均值下的最大偏离 (max_xy, max_z)，只作诊断"
    )
    strobe_period: float = Field(description="频闪周期，与种子 DRO 周期一致")
    invariance_residual: float | None = Field(description="不变性残差，不可用时为 None")
    conjugacy_residual: float | None = Field(description="共轭性残差，单位 rad，不可用时为 None")
    lunar_distance_min: float | None = Field(description="月心距最小值，单位与状态位置一致")
    lunar_distance_max: float | None = Field(description="月心距最大值，单位与状态位置一致")
    lunar_distance_min_km: float | None = Field(description="月心距最小值，单位 km")
    lunar_distance_max_km: float | None = Field(description="月心距最大值，单位 km")
    newton_iterations: int = Field(description="牛顿迭代次数")
    residual_history: list[float] = Field(
        default_factory=list,
        description="逐次求解系统残差无穷范数",
    )
    trajectory_states: list[list[float]] = Field(
        default_factory=list,
        description="采样轨迹状态，每行六维。未采样时为空表",
    )
    trajectory_times: list[float] = Field(
        default_factory=list,
        description="采样轨迹时间，与 trajectory_states 对齐",
    )
    trajectory_phases_xy: list[float] = Field(
        default_factory=list,
        description="采样轨迹的面内相位序列，单位 rad",
    )
    trajectory_phases_z: list[float] = Field(
        default_factory=list,
        description="采样轨迹的法向截面相位序列，单位 rad，按 phi = pi / 2 - phase_z 映射后推进",
    )
    phase_xy: float | None = Field(
        default=None,
        description="采样使用的面内模态初相，单位 rad",
    )
    phase_z: float | None = Field(
        default=None,
        description="采样使用的法向模态初相，单位 rad。截面相位按 phi = pi / 2 - phase_z 映射",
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
    orbit: OrbitDesignDetails | OrbitDesignTrajectory | QuasiDroTorus | None = Field(
        default=None,
        description="单轨设计或星历修正后的完整结果、参考与转移轨迹，或拟 DRO 环面与采样轨迹。",
    )


class OrbitDesignTaskResponse(ResultResponse):
    """全部设计任务共有的响应框架：状态三元组、成员列表与任务摘要。"""

    kind: str = Field(description="设计任务种类")
    members: list[OrbitDesignMember] = Field(
        default_factory=list,
        description="任务产生的成员列表，每项携带状态三元组与轨道结果",
    )
