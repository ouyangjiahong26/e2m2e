"""多体轨迹优化（optimize_trajectory）请求与响应模型。"""

from __future__ import annotations

from typing import Any, Literal

from pydantic import ConfigDict, Field, model_validator

from e2m2e._core.models.shared import ResultResponse, _ApiModel

__all__ = [
    "TrajectoryOptimizationHomotopyStep",
    "TrajectoryOptimizationRequest",
    "TrajectoryOptimizationResponse",
]


class TrajectoryOptimizationRequest(_ApiModel):
    """旋转脉动系同伦序列凸规划轨迹优化请求。"""

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    mode: Literal["impulsive", "low_thrust"] = Field(
        default="impulsive", description="任务模式：impulsive 脉冲机动或 low_thrust 连续推力"
    )
    dynamics_model: Literal["crtbp", "bcrfbp", "rpnbp"] = Field(
        default="crtbp",
        description="动力学模型：crtbp、bcrfbp 或由星历构造的 rpnbp",
    )
    mu: float = Field(
        gt=0.0,
        lt=1.0,
        description="质量比 mu = m2/(m1+m2)，rpnbp 模式下须与星历主天体 GM 比例一致",
    )
    initial_state: list[float] = Field(
        min_length=6,
        max_length=6,
        description="初始状态 [rho(3), drho/dtau(3)]，旋转脉动系无量纲坐标，物理速度等于 "
        "drho/dtau 乘以 velocity_unit_km_s(tau)（km/s），物理位置在 crtbp 与 bcrfbp "
        "下等于 rho 乘以 length_unit_km（km），rpnbp 下乘以随时间变化的脉动长度尺度",
    )
    target_state: list[float] = Field(
        min_length=6,
        max_length=6,
        description="目标状态 [rho(3), drho/dtau(3)]，旋转脉动系无量纲坐标，物理速度等于 "
        "drho/dtau 乘以 velocity_unit_km_s(tau)（km/s），物理位置在 crtbp 与 bcrfbp "
        "下等于 rho 乘以 length_unit_km（km），rpnbp 下乘以随时间变化的脉动长度尺度",
    )
    time_of_flight: float = Field(
        gt=0.0,
        description="飞行时间，crtbp 与 bcrfbp 为无量纲时间，rpnbp 为物理秒",
    )
    num_segments: int = Field(default=20, ge=2, le=200, description="时间网格离散段数")
    max_iterations: int = Field(default=25, ge=1, le=200, description="单次 SCP 最大迭代次数")
    tolerance: float = Field(default=1e-5, gt=0.0, description="SCP 约束收敛容差")
    trust_region: float = Field(default=0.3, gt=0.0, description="初始 L1 信任域半径")
    max_delta_v: float | None = Field(
        default=None,
        gt=0.0,
        description="单次脉冲速度增量上限，无量纲，impulsive 模式必填，物理速度增量等于"
        "该值乘以 velocity_unit_km_s(tau)（km/s）",
    )
    max_thrust_n: float | None = Field(
        default=None, gt=0.0, description="最大推力 (N)，low_thrust 模式必填"
    )
    initial_mass_kg: float | None = Field(
        default=None, gt=0.0, description="初始质量 (kg)，low_thrust 模式必填"
    )
    specific_impulse_s: float | None = Field(
        default=None, gt=0.0, description="比冲 (s)，low_thrust 模式必填"
    )
    homotopy_strategy: Literal["none", "fixed", "dynamic_resolution"] = Field(
        default="none",
        description="同伦策略：none 直接求解高精度模型，fixed 固定步长递归，"
        "dynamic_resolution 动态分辨率递归",
    )
    homotopy_step: float = Field(default=0.1, gt=0.0, le=1.0, description="同伦参数固定步长")
    homotopy_max_steps: int = Field(default=25, ge=1, le=200, description="同伦最大步数")
    homotopy_tolerance_guess: float = Field(
        default=1e-2, gt=0.0, description="动态分辨率同伦在 epsilon 为 0 处的容差"
    )
    sundman_enabled: bool = Field(default=False, description="是否启用 Sundman 时间变换")
    sundman_exponent: float = Field(default=2.0, gt=0.0, description="Sundman 加权有效距离的指数 n")
    sundman_smooth_weight: float = Field(
        default=1.0, gt=0.0, description="Sundman 加权有效距离在两主天体间的过渡指数 k"
    )
    min_distance_radius: float | None = Field(
        default=None,
        gt=0.0,
        description="最小飞越距离 (无量纲)，None 表示不启用，物理距离在 crtbp 与 bcrfbp "
        "下等于该值乘以 length_unit_km（km），rpnbp 下乘以随时间变化的脉动长度尺度",
    )
    min_distance_bodies: list[str] | None = Field(
        default=None,
        description="最小距离约束涉及的天体名列表，可用 primary、secondary 或模型中的实际天体名",
    )
    gravitational_parameter_km3_s2: float = Field(
        default=403503.2355022598,
        gt=0.0,
        description="crtbp 与 bcrfbp 的总引力参数 (km^3/s^2)，用于推力与质量换算",
    )
    length_unit_km: float = Field(
        default=384405.0, gt=0.0, description="crtbp 与 bcrfbp 的特征长度 (km)"
    )
    sun_mass: float | None = Field(
        default=None, gt=0.0, description="bcrfbp 太阳无量纲质量，None 用地球-月球默认值"
    )
    sun_distance: float | None = Field(
        default=None, gt=0.0, description="bcrfbp 太阳无量纲轨道半径，None 用默认值"
    )
    sun_angular_rate: float | None = Field(
        default=None, description="bcrfbp 太阳在会合系中的无量纲角速度，None 用默认值"
    )
    sun_phase0: float = Field(default=0.0, description="bcrfbp 初始太阳相位角 (rad)")
    epoch_utc: str = Field(
        default="2025-06-21T11:00:00",
        min_length=1,
        description="rpnbp 出发历元 UTC 字符串",
    )
    primary_body: str = Field(
        default="EARTH", min_length=1, description="rpnbp 第一主天体 SPICE 名称"
    )
    secondary_body: str = Field(
        default="MOON", min_length=1, description="rpnbp 第二主天体 SPICE 名称"
    )
    perturber_bodies: list[str] = Field(
        default_factory=lambda: ["SUN"],
        description="rpnbp 摄动天体 SPICE 名称列表",
    )
    ephemeris_grid_points: int = Field(
        default=201, ge=8, le=2001, description="rpnbp 星历插值网格点数"
    )

    @model_validator(mode="after")
    def _validate_mode_requirements(self) -> TrajectoryOptimizationRequest:
        if self.mode == "impulsive":
            if self.max_delta_v is None:
                raise ValueError("impulsive 模式需要正整数 max_delta_v")
        else:
            missing = [
                name
                for name in ("max_thrust_n", "initial_mass_kg", "specific_impulse_s")
                if getattr(self, name) is None
            ]
            if missing:
                raise ValueError(f"low_thrust 模式缺少字段：{', '.join(missing)}")
        if self.dynamics_model == "rpnbp":
            if self.primary_body.strip().upper() == self.secondary_body.strip().upper():
                raise ValueError("rpnbp 主天体 primary_body 与 secondary_body 不能相同")
            if len(self.perturber_bodies) != len(set(self.perturber_bodies)):
                raise ValueError("rpnbp 摄动天体列表不能包含重复名称")
        if self.min_distance_bodies is not None and (
            not self.min_distance_bodies
            or any(not name.strip() for name in self.min_distance_bodies)
        ):
            raise ValueError("min_distance_bodies 必须是非空非空白名称列表")
        return self


class TrajectoryOptimizationHomotopyStep(_ApiModel):
    """同伦步诊断记录。"""

    epsilon: float = Field(description="该步同伦参数")
    iterations: int = Field(description="该步 SCP 迭代次数")
    max_violation: float = Field(description="该步最大约束违反")
    objective: float = Field(description="该步目标值")
    trust_region: float = Field(description="该步结束时信任域半径")
    converged: bool = Field(description="该步是否收敛")
    message: str = Field(default="", description="该步诊断文本")


class TrajectoryOptimizationResponse(ResultResponse):
    """多体轨迹优化响应。"""

    mode: str = Field(description="任务模式回显")
    dynamics_model: str = Field(description="动力学模型回显")
    trajectory: list[list[float]] = Field(description="节点轨迹，列为状态分量")
    trajectory_times: list[float] = Field(description="节点无量纲时间 tau")
    physical_times_s: list[float] = Field(description="节点相对出发历元的物理秒数")
    impulses: list[list[float]] = Field(description="脉冲机动向量序列，非脉冲模式为空")
    controls: list[list[float]] = Field(
        description="连续推力控制 [u(3), Gamma] 序列，非连续推力模式为空"
    )
    final_mass_kg: float | None = Field(description="连续推力末质量 (kg)，脉冲模式为 None")
    homotopy_steps: list[TrajectoryOptimizationHomotopyStep] = Field(description="同伦步记录")
    sundman_s: list[float] | None = Field(description="Sundman 归一化独立变量节点")
    sundman_tau: list[float] | None = Field(description="Sundman 映射后的无量纲时间节点")
    solver_stats: dict[str, Any] = Field(description="求解器诊断信息")
    epsilon_final: float = Field(description="最终同伦参数")
    min_distance_margin: float | None = Field(description="最小距离余量，未启用约束时为 None")
