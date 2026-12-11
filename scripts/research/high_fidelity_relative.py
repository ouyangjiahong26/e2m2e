"""高保真相对 STM 与帧适配研究层（#953）。

本模块只服务 ``scripts/`` 下的研究复现，不进入 Facade、MCP、CLI 或 catalog，
也不修改 ``e2m2e/api`` 与公开模型。后续研究 issue 在 ``ForceModel`` 上取相对状态
转移矩阵、做目标 LVLH 变换时复用这里的能力。

坐标与单位
----------

``ForceModel`` 的状态是地心 J2000，位置单位 km，速度单位 km/s，时间单位是
SPICE ET 秒。会合系状态是 CR3BP 无量纲状态，时间以 TU 计，二者按
``et = et0 + t_syn * TU`` 对应。会合系与 J2000 的变换由
:class:`~e2m2e.algorithm.coordinate.synodic_j2000.SynodicJ2000System` 给出，
速度含 #950 修正后的长度尺度脉动项。

目标 LVLH
---------

LVLH 原点在目标质心，不是月球质心，也不是地月质心。三根基矢在 J2000 下
定义，取目标相对月球的状态：

- 径向 R：``(r_target - r_moon) / |r_target - r_moon|``，从月球指向目标。
- 面外 N：``((r_target - r_moon) x v_target) / |...|``，沿目标自身 J2000
  速度与相对月球径向的角动量方向。这里用目标自身速度，与 ``lvlh_basis``
  和 ``RelativeDynamics`` 的 ``gcrs_km`` 定义一致，不减去月球速度。
- 沿轨 T：``N x R``，垂直于径向与法向，指向目标运动方向的分量。

旋转矩阵的列为 ``[R, T, N]``。相对状态是追踪器减目标，因此 LVLH 相对位置
为 ``R^T rho_j2000``。相对速度还必须叠加基矢旋转项
``Rdot^T rho_j2000``，否则速度不是在旋转基下观察到的相对速度。

STM 约定
--------

绝对 STM ``Phi_j`` 满足 ``dx_j(t) = Phi_j(t, t0) dx_j(t0)``。会合系相对 STM
由同一时刻的线性映射 ``M(t) = d x_j / d x_syn`` 共轭得到：

    Phi_syn(t, t0) = M(t)^-1 Phi_j(t, t0) M(t0)

LVLH 相对 STM 再把相对状态换成 ``y = L x`` 的坐标，其中
``L = [[R^T, 0], [Rdot^T, R^T]]``。于是

    Phi_lvlh(t, t0) = L(t) Phi_j(t, t0) L(t0)^-1

基矢旋转率 ``Rdot`` 用目标状态在历元前后各传播一个短步长的中心差分求得。
默认步长 1 s 对月球尺度的轨道足够，调用方可用 ``rate_step`` 调整。
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

from e2m2e.algorithm.coordinate.coordinate_system import CoordinateSystem
from e2m2e.algorithm.coordinate.standard_axes import ICRSAxes
from e2m2e.algorithm.coordinate.standard_dynamic_axes import lvlh_basis
from e2m2e.algorithm.coordinate.standard_origins import CelestialBodyOrigin
from e2m2e.algorithm.coordinate.synodic_j2000 import SynodicJ2000System
from e2m2e.algorithm.dynamics.ephemeris_system import EphemerisSystem
from e2m2e.algorithm.forces import (
    ForceModel,
    GravityField,
    IndirectTerm,
    PhysicalModel,
    PointMassGravity,
    SolarRadiationPressure,
    ThirdBodyGravity,
)
from e2m2e.data.kernels.manager import SPICEManager

__all__ = [
    "RelativeStm",
    "RelativeTrajectory",
    "SynodicFrame",
    "build_force_model",
    "central_difference_stm",
    "make_synodic_relative_flow",
    "propagate_relative_stm",
    "propagate_relative_trajectory",
    "relative_state_to_lvlh",
    "relative_stm_to_lvlh",
    "relative_trajectory_to_target_lvlh",
    "target_lvlh_rotation",
    "target_lvlh_rotation_and_rate",
]

FloatArray = npt.NDArray[np.floating]


def build_force_model(
    spice: SPICEManager,
    *,
    earth_degree: int = 0,
    moon_degree: int = 0,
    include_sun: bool = True,
    extra_third_bodies: Sequence[str] = (),
    earth_tide: bool = False,
    moon_tide: bool = False,
    srp_area: float | None = None,
    srp_mass: float = 500.0,
    srp_cr: float = 1.5,
    rtol: float = 1e-12,
    atol: float = 1e-12,
    max_step: float = 600.0,
) -> ForceModel:
    """构造地心 J2000 传播用的高保真 ``ForceModel``。

    ``earth_degree`` 与 ``moon_degree`` 为 0 时分别用地球点质量与月球第三体
    引力，得到质点星历模型。大于 0 时改用球谐重力场，月球球谐自动补
    ``IndirectTerm``。``extra_third_bodies`` 接受 ``"VENUS"``、``"JUPITER"``
    等天体名。``earth_tide`` 与 ``moon_tide`` 只对相应球谐重力场生效。

    太阳光压按炮弹光压模型启用，``srp_area`` 为迎风截面积（m^2），``srp_mass``
    为质量（kg），``srp_cr`` 为反射系数。三者沿用 ``ForceModel`` 的物理
    单位约定。

    Args:
        spice: 已加载行星历内核的 SPICE 管理器。
        earth_degree: 地球球谐阶次，0 表示点质量。
        moon_degree: 月球球谐阶次，0 表示第三体引力。
        include_sun: 是否加入太阳第三体引力。
        extra_third_bodies: 额外第三体引力天体名。
        earth_tide: 地球球谐是否启用固体潮。
        moon_tide: 月球球谐是否启用固体潮。
        srp_area: 太阳光压迎风截面积，``None`` 表示不启用光压。
        srp_mass: 光压模型质量。
        srp_cr: 光压反射系数。
        rtol: 传播相对容差。
        atol: 传播绝对容差。
        max_step: 最大积分步长，单位 s。

    Returns:
        配置好容差与力项的地心 J2000 ``ForceModel``。

    Raises:
        ValueError: 潮汐开关与对应球谐阶次不匹配。

    Notes:
        ``ForceModel`` 的 STM 路径不支持 ``RelativisticCorrection`` 与
        ``VariableMassFiniteBurn``。相对 STM 研究不要把这些力放进模型。
    """
    if earth_tide and earth_degree <= 0:
        raise ValueError("earth_tide=True 需要 earth_degree > 0")
    if moon_tide and moon_degree <= 0:
        raise ValueError("moon_tide=True 需要 moon_degree > 0")

    bodies = ["EARTH", "MOON"]
    if include_sun:
        bodies.append("SUN")
    bodies.extend(str(body).upper() for body in extra_third_bodies)

    forces: list[PhysicalModel] = []
    if earth_degree > 0:
        forces.append(
            GravityField(
                "EARTH",
                degree=int(earth_degree),
                tide_mode="solid" if earth_tide else "none",
            )
        )
    else:
        forces.append(PointMassGravity("EARTH"))

    if moon_degree > 0:
        forces.append(
            GravityField(
                "MOON",
                degree=int(moon_degree),
                tide_mode="solid" if moon_tide else "none",
            )
        )
        forces.append(IndirectTerm("MOON"))
    else:
        forces.append(ThirdBodyGravity("MOON"))

    if include_sun:
        forces.append(ThirdBodyGravity("SUN"))
    for body in extra_third_bodies:
        forces.append(ThirdBodyGravity(str(body).upper()))

    if srp_area is not None:
        forces.append(
            SolarRadiationPressure(area=float(srp_area), mass=float(srp_mass), cr=float(srp_cr))
        )

    system = EphemerisSystem(bodies=bodies, spice=spice, origin="EARTH")
    system.coordinate_system = CoordinateSystem(
        axes=ICRSAxes(),
        origin=CelestialBodyOrigin("EARTH", spice=spice),
    )
    model = ForceModel(system, forces=forces)
    model.rtol = float(rtol)
    model.atol = float(atol)
    model.max_step = float(max_step)
    return model


@dataclass(frozen=True)
class SynodicFrame:
    """会合系与地心 J2000 之间的时间相关仿射映射。

    变换在固定历元下对状态是仿射的，线性部分由对单位基矢求值得到。速度
    部分包含长度尺度脉动项，因此 ``to_j2000_matrix`` 与
    ``from_j2000_matrix`` 在同一历元互为逆矩阵。

    Args:
        system: 已接入 SPICE 的会合系与 J2000 转换器。
        et0: 会合系时间零点的 SPICE ET 秒。
        time_unit: 一个 TU 对应的秒数，须与 ``system`` 内部取值一致。
    """

    system: SynodicJ2000System
    et0: float
    time_unit: float

    @classmethod
    def from_system(cls, system: SynodicJ2000System, et0: float) -> SynodicFrame:
        """由 ``SynodicJ2000System`` 与参考历元构造帧。

        Raises:
            ValueError: CR3BP 系统未设置特征时间。
        """
        time_unit = system.cr3bp_system.characteristic_time
        if time_unit is None:
            raise ValueError("CR3BP 系统未设置 characteristic_time，无法建立会合系帧")
        return cls(system=system, et0=float(et0), time_unit=float(time_unit))

    def t_syn(self, et: float) -> float:
        """把 SPICE ET 秒换成会合系时间 TU。"""
        return (float(et) - self.et0) / self.time_unit

    def et(self, t_syn: float) -> float:
        """把会合系时间 TU 换成 SPICE ET 秒。"""
        return self.et0 + float(t_syn) * self.time_unit

    def to_j2000(self, state_syn: npt.ArrayLike, et: float) -> FloatArray:
        """把一个会合系无量纲状态变换到地心 J2000。"""
        return np.asarray(
            self.system.synodic_to_j2000(state_syn, self.t_syn(et), self.et0),
            dtype=float,
        )

    def from_j2000(self, state_j2000: npt.ArrayLike, et: float) -> FloatArray:
        """把一个地心 J2000 状态变换到会合系无量纲状态。"""
        return np.asarray(
            self.system.j2000_to_synodic(state_j2000, self.t_syn(et), self.et0),
            dtype=float,
        )

    def to_j2000_matrix(self, et: float) -> FloatArray:
        """返回 ``d x_j2000 / d x_syn`` 在固定历元下的 6x6 线性部分。"""
        return _affine_matrix(lambda state: self.to_j2000(state, et))

    def from_j2000_matrix(self, et: float) -> FloatArray:
        """返回 ``d x_syn / d x_j2000`` 在固定历元下的 6x6 线性部分。"""
        return _affine_matrix(lambda state: self.from_j2000(state, et))

    def characteristic_length(self, et: float) -> float:
        """返回会合系的瞬时长度尺度 ``l_c(et)``，单位 km。"""
        return float(self.system.synodic_axes.characteristic_length(et))

    def velocity_unit(self, et: float) -> float:
        """返回会合系的速度尺度 ``l_c(et) / TU``，单位 km/s。"""
        length, _ = self.system.synodic_axes.characteristic_length_and_rate(et)
        return float(length / self.time_unit)


def _affine_matrix(mapping: Callable[[FloatArray], FloatArray]) -> FloatArray:
    """对固定历元的仿射状态映射求线性部分。"""
    offset = np.asarray(mapping(np.zeros(6)), dtype=float)
    matrix = np.empty((6, 6))
    for index in range(6):
        basis = np.zeros(6)
        basis[index] = 1.0
        matrix[:, index] = np.asarray(mapping(basis), dtype=float) - offset
    return matrix


@dataclass(frozen=True)
class RelativeStm:
    """目标邻域内的相对 STM 传播结果。

    Attributes:
        et: 输出历元，形状 ``(n,)``，单位 SPICE ET 秒。
        target_j2000: 目标 J2000 状态，形状 ``(n, 6)``。
        phi_j2000: 绝对 J2000 STM，形状 ``(n, 6, 6)``。
        stm_synodic: 会合系相对 STM，形状 ``(n, 6, 6)``。
    """

    et: FloatArray
    target_j2000: FloatArray
    phi_j2000: FloatArray
    stm_synodic: FloatArray


@dataclass(frozen=True)
class RelativeTrajectory:
    """目标与追踪器的相对传播结果。

    Attributes:
        et: 输出历元，形状 ``(n,)``，单位 SPICE ET 秒。
        et0: 传播起始历元，SPICE ET 秒。``et`` 不一定包含它。
        target_j2000_initial: 目标在 ``et0`` 的 J2000 状态，形状 ``(6,)``。
        target_j2000: 目标在各输出历元的 J2000 状态，形状 ``(n, 6)``。
        tracker_j2000: 追踪器在各输出历元的 J2000 状态，形状 ``(n, 6)``。
        phi_j2000: 目标绝对 J2000 STM，形状 ``(n, 6, 6)``。
        rho_synodic: 追踪器减目标的会合系相对状态，形状 ``(n, 6)``。
        rho_synodic_initial: 追踪器减目标在 ``et0`` 的会合系相对状态，
            形状 ``(6,)``。``et`` 不含 ``et0`` 时也能取到线性化初值。
        stm_synodic: 会合系相对 STM，形状 ``(n, 6, 6)``。
        rho_synodic_linear: 由 ``rho_synodic_initial`` 与相对 STM 线性
            外推的结果，形状 ``(n, 6)``，用于和 ``rho_synodic`` 对比线性
            有效域。
    """

    et: FloatArray
    et0: float
    target_j2000_initial: FloatArray
    target_j2000: FloatArray
    tracker_j2000: FloatArray
    phi_j2000: FloatArray
    rho_synodic: FloatArray
    rho_synodic_initial: FloatArray
    stm_synodic: FloatArray
    rho_synodic_linear: FloatArray


def propagate_relative_stm(
    model: ForceModel,
    frame: SynodicFrame,
    target_j2000: npt.ArrayLike,
    et_span: tuple[float, float],
    t_eval: npt.ArrayLike | None = None,
    *,
    max_steps: int = 100_000,
) -> RelativeStm:
    """传播目标绝对 STM，并共轭到会合系相对 STM。

    Args:
        model: 高保真力模型，STM 路径须可用。
        frame: 会合系与 J2000 的帧适配器。
        target_j2000: 目标初始 J2000 状态，形状 ``(6,)``。
        et_span: 传播区间 ``(t0, tf)``，单位 SPICE ET 秒。
        t_eval: 输出历元。``None`` 时只取区间两端。
        max_steps: 最大积分步数。

    Returns:
        ``RelativeStm``，``stm_synodic[i]`` 从 ``t0`` 映射到 ``et[i]``。

    Raises:
        ValueError: 初始状态形状不是 ``(6,)``。
    """
    target_j2000 = np.asarray(target_j2000, dtype=float)
    if target_j2000.shape != (6,):
        raise ValueError(f"target_j2000 形状须为 (6,), 得到 {target_j2000.shape}")
    t0, tf = float(et_span[0]), float(et_span[1])
    if t_eval is None:
        t_eval = np.array([t0, tf], dtype=float)

    result = model.propagate(
        target_j2000,
        (t0, tf),
        t_eval=t_eval,
        with_stm=True,
        max_steps=max_steps,
    )
    et = np.asarray(result["time"], dtype=float)
    states = np.asarray(result["states"], dtype=float)
    phi_j2000 = np.asarray(result["stm"], dtype=float)
    incoming = frame.to_j2000_matrix(t0)
    stm_synodic = np.empty_like(phi_j2000)
    for index, epoch in enumerate(et):
        stm_synodic[index] = frame.from_j2000_matrix(epoch) @ phi_j2000[index] @ incoming
    return RelativeStm(
        et=et,
        target_j2000=states,
        phi_j2000=phi_j2000,
        stm_synodic=stm_synodic,
    )


def propagate_relative_trajectory(
    model: ForceModel,
    frame: SynodicFrame,
    target_j2000: npt.ArrayLike,
    tracker_j2000: npt.ArrayLike,
    et_span: tuple[float, float],
    t_eval: npt.ArrayLike | None = None,
    *,
    max_steps: int = 100_000,
) -> RelativeTrajectory:
    """同时传播目标与追踪器，返回会合系相对状态与相对 STM。

    目标走 STM 路径，追踪器只传播状态。相对状态在每一输出历元由两个
    J2000 状态之差变换到会合系得到，相对 STM 是目标邻域的线性化。

    Args:
        model: 高保真力模型。
        frame: 会合系与 J2000 的帧适配器。
        target_j2000: 目标初始 J2000 状态，形状 ``(6,)``。
        tracker_j2000: 追踪器初始 J2000 状态，形状 ``(6,)``。
        et_span: 传播区间 ``(t0, tf)``，单位 SPICE ET 秒。
        t_eval: 输出历元。``None`` 时只取区间两端。
        max_steps: 最大积分步数。

    Returns:
        ``RelativeTrajectory``。``rho_synodic_linear`` 以 ``t0`` 时刻的
        相对状态为初值，即 ``stm_synodic[i] @ rho_synodic_initial``。
        ``t_eval`` 不含 ``t0`` 时该初值仍由传入的初始状态计算。

    Raises:
        ValueError: 任一初始状态形状不是 ``(6,)``。
    """
    target_j2000 = np.asarray(target_j2000, dtype=float)
    tracker_j2000 = np.asarray(tracker_j2000, dtype=float)
    if target_j2000.shape != (6,):
        raise ValueError(f"target_j2000 形状须为 (6,), 得到 {target_j2000.shape}")
    if tracker_j2000.shape != (6,):
        raise ValueError(f"tracker_j2000 形状须为 (6,), 得到 {tracker_j2000.shape}")

    t0 = float(et_span[0])
    rho_synodic_initial = frame.from_j2000_matrix(t0) @ (tracker_j2000 - target_j2000)

    stm = propagate_relative_stm(
        model,
        frame,
        target_j2000,
        et_span,
        t_eval=t_eval,
        max_steps=max_steps,
    )
    tracker_result = model.propagate(
        tracker_j2000,
        et_span,
        t_eval=stm.et,
        max_steps=max_steps,
    )
    tracker_states = np.asarray(tracker_result["states"], dtype=float)

    rho_synodic = np.empty((len(stm.et), 6))
    for index, epoch in enumerate(stm.et):
        relative = tracker_states[index] - stm.target_j2000[index]
        rho_synodic[index] = frame.from_j2000_matrix(epoch) @ relative

    rho_synodic_linear = np.empty_like(rho_synodic)
    for index in range(len(stm.et)):
        rho_synodic_linear[index] = stm.stm_synodic[index] @ rho_synodic_initial

    return RelativeTrajectory(
        et=stm.et,
        et0=t0,
        target_j2000_initial=target_j2000,
        target_j2000=stm.target_j2000,
        tracker_j2000=tracker_states,
        phi_j2000=stm.phi_j2000,
        rho_synodic=rho_synodic,
        rho_synodic_initial=rho_synodic_initial,
        stm_synodic=stm.stm_synodic,
        rho_synodic_linear=rho_synodic_linear,
    )


def make_synodic_relative_flow(
    model: ForceModel,
    frame: SynodicFrame,
    target_j2000: npt.ArrayLike,
    et_span: tuple[float, float],
    *,
    max_steps: int = 100_000,
) -> Callable[[FloatArray], FloatArray]:
    """返回会合系相对状态的终值映射，供有限差分数值比对使用。

    返回的闭包把 ``rho_syn(t0)`` 映射到 ``rho_syn(tf)``。实现方式是先把
    初始相对状态转到 J2000，叠加到目标状态上传播追踪器，再把终值差变换
    回会合系。目标的终值状态只传播一次并由闭包复用。

    Args:
        model: 高保真力模型。
        frame: 会合系与 J2000 的帧适配器。
        target_j2000: 目标初始 J2000 状态，形状 ``(6,)``。
        et_span: 传播区间 ``(t0, tf)``，单位 SPICE ET 秒。
        max_steps: 最大积分步数。

    Returns:
        接收 ``rho_syn(t0)`` 并返回 ``rho_syn(tf)`` 的闭包。
    """
    target_j2000 = np.asarray(target_j2000, dtype=float)
    t0, tf = float(et_span[0]), float(et_span[1])
    incoming = frame.to_j2000_matrix(t0)
    outgoing = frame.from_j2000_matrix(tf)
    target_end = np.asarray(
        model.propagate(target_j2000, (t0, tf), t_eval=[tf], max_steps=max_steps)["states"],
        dtype=float,
    )[-1]

    def flow(rho_synodic: FloatArray) -> FloatArray:
        tracker_start = target_j2000 + incoming @ np.asarray(rho_synodic, dtype=float)
        tracker_end = np.asarray(
            model.propagate(
                tracker_start,
                (t0, tf),
                t_eval=[tf],
                max_steps=max_steps,
            )["states"],
            dtype=float,
        )[-1]
        return outgoing @ (tracker_end - target_end)

    return flow


def central_difference_stm(
    flow: Callable[[FloatArray], FloatArray],
    state0: npt.ArrayLike,
    step: float | npt.ArrayLike,
) -> FloatArray:
    """用中心差分求终值映射在 ``state0`` 处的 6x6 雅可比。

    ``step`` 可以是标量或 6 分量数组，单位与状态相同。中心差分对光滑映射
    具有二阶精度，步长过小会被浮点舍入放大，调用方按状态尺度选取。

    Args:
        flow: 把 6 维初始状态映射为 6 维终值状态的函数。
        state0: 求导点，形状 ``(6,)``。
        step: 中心差分半宽，标量或形状 ``(6,)`` 的数组。

    Returns:
        雅可比矩阵，形状 ``(6, 6)``。

    Raises:
        ValueError: ``state0`` 形状不是 ``(6,)``，或步长不是正数。
    """
    state0 = np.asarray(state0, dtype=float)
    if state0.shape != (6,):
        raise ValueError(f"state0 形状须为 (6,), 得到 {state0.shape}")
    steps = np.broadcast_to(np.asarray(step, dtype=float), (6,))
    if np.any(steps <= 0.0):
        raise ValueError("差分步长必须为正数")

    columns = []
    for index in range(6):
        delta = np.zeros(6)
        delta[index] = steps[index]
        columns.append(
            (
                np.asarray(flow(state0 + delta), dtype=float)
                - np.asarray(flow(state0 - delta), dtype=float)
            )
            / (2.0 * steps[index])
        )
    return np.column_stack(columns)


def target_lvlh_rotation(
    target_j2000: npt.ArrayLike,
    moon_j2000: npt.ArrayLike,
) -> FloatArray:
    """由目标与月球 J2000 状态构造目标 LVLH 旋转矩阵。

    原点在目标质心。径向取目标相对月球的径向，面外取目标相对月球径向
    与目标自身 J2000 速度的角动量方向，沿轨 ``T = N x R`` 垂直于径向与
    法向，指向目标运动方向的分量。法向速度用目标自身速度，与
    ``lvlh_basis`` 及 ``RelativeDynamics`` 的 ``gcrs_km`` 定义一致。矩阵
    的列为 ``[R, T, N]``。

    Args:
        target_j2000: 目标 J2000 状态，形状 ``(6,)``。
        moon_j2000: 月球 J2000 状态，形状 ``(6,)``。

    Returns:
        旋转矩阵，形状 ``(3, 3)``。

    Raises:
        ValueError: 状态形状不是 ``(6,)``，或相对位置与角动量退化。
    """
    target_j2000 = np.asarray(target_j2000, dtype=float)
    moon_j2000 = np.asarray(moon_j2000, dtype=float)
    if target_j2000.shape != (6,):
        raise ValueError(f"target_j2000 形状须为 (6,), 得到 {target_j2000.shape}")
    if moon_j2000.shape != (6,):
        raise ValueError(f"moon_j2000 形状须为 (6,), 得到 {moon_j2000.shape}")
    return lvlh_basis(target_j2000[:3] - moon_j2000[:3], target_j2000[3:])


def relative_state_to_lvlh(
    rho_j2000: npt.ArrayLike,
    rotation: npt.ArrayLike,
    rotation_rate: npt.ArrayLike,
) -> FloatArray:
    """把 J2000 相对状态转换到目标 LVLH。

    相对状态是追踪器减目标。位置只做旋转，速度叠加基矢旋转项：

        rho_lvlh = R^T rho_j2000
        rho_dot_lvlh = R^T rho_dot_j2000 + Rdot^T rho_j2000

    Args:
        rho_j2000: J2000 相对状态 ``[dr, dv]``，形状 ``(6,)``。
        rotation: 目标 LVLH 旋转矩阵，形状 ``(3, 3)``。
        rotation_rate: 旋转矩阵时间导数，形状 ``(3, 3)``。

    Returns:
        LVLH 相对状态 ``[dr_lvlh, dv_lvlh]``，形状 ``(6,)``。

    Raises:
        ValueError: 输入形状不匹配。
    """
    rho_j2000 = np.asarray(rho_j2000, dtype=float)
    rotation = np.asarray(rotation, dtype=float)
    rotation_rate = np.asarray(rotation_rate, dtype=float)
    if rho_j2000.shape != (6,):
        raise ValueError(f"rho_j2000 形状须为 (6,), 得到 {rho_j2000.shape}")
    if rotation.shape != (3, 3) or rotation_rate.shape != (3, 3):
        raise ValueError("rotation 与 rotation_rate 形状须为 (3, 3)")
    position = rotation.T @ rho_j2000[:3]
    velocity = rotation.T @ rho_j2000[3:] + rotation_rate.T @ rho_j2000[:3]
    return np.concatenate([position, velocity])


def relative_stm_to_lvlh(
    stm_j2000: npt.ArrayLike,
    rotation0: npt.ArrayLike,
    rotation_rate0: npt.ArrayLike,
    rotation1: npt.ArrayLike,
    rotation_rate1: npt.ArrayLike,
) -> FloatArray:
    """把 J2000 相对 STM 共轭到目标 LVLH。

    相对状态坐标变换为 ``y = L x``，其中
    ``L = [[R^T, 0], [Rdot^T, R^T]]``。LVLH STM 为
    ``L(t1) Phi_j L(t0)^-1``。

    Args:
        stm_j2000: J2000 相对 STM，形状 ``(6, 6)``。
        rotation0: 起始时刻 LVLH 旋转矩阵。
        rotation_rate0: 起始时刻旋转矩阵时间导数。
        rotation1: 终止时刻 LVLH 旋转矩阵。
        rotation_rate1: 终止时刻旋转矩阵时间导数。

    Returns:
        LVLH 相对 STM，形状 ``(6, 6)``。

    Raises:
        ValueError: 输入形状不匹配。
    """
    stm_j2000 = np.asarray(stm_j2000, dtype=float)
    if stm_j2000.shape != (6, 6):
        raise ValueError(f"stm_j2000 形状须为 (6, 6), 得到 {stm_j2000.shape}")
    mapping0 = _lvlh_state_map(rotation0, rotation_rate0)
    mapping1 = _lvlh_state_map(rotation1, rotation_rate1)
    return mapping1 @ stm_j2000 @ np.linalg.inv(mapping0)


def _lvlh_state_map(rotation: npt.ArrayLike, rotation_rate: npt.ArrayLike) -> FloatArray:
    """构造 J2000 相对状态到 LVLH 相对状态的线性映射。"""
    rotation = np.asarray(rotation, dtype=float)
    rotation_rate = np.asarray(rotation_rate, dtype=float)
    if rotation.shape != (3, 3) or rotation_rate.shape != (3, 3):
        raise ValueError("rotation 与 rotation_rate 形状须为 (3, 3)")
    mapping = np.zeros((6, 6))
    mapping[:3, :3] = rotation.T
    mapping[3:, :3] = rotation_rate.T
    mapping[3:, 3:] = rotation.T
    return mapping


def target_lvlh_rotation_and_rate(
    model: ForceModel,
    frame: SynodicFrame,
    target_j2000: npt.ArrayLike,
    et: float,
    *,
    rate_step: float = 1.0,
    max_steps: int = 10_000,
) -> tuple[FloatArray, FloatArray]:
    """返回目标 LVLH 在给定历元的旋转矩阵与旋转率。

    旋转率用目标状态在 ``et - rate_step`` 与 ``et + rate_step`` 的中心差分
    求得，两端各做一次短传播。月球状态直接取自 SPICE。

    Args:
        model: 高保真力模型。
        frame: 会合系帧适配器，用于读取 SPICE 管理器。
        target_j2000: 目标在该历元的 J2000 状态，形状 ``(6,)``。
        et: 历元，SPICE ET 秒。
        rate_step: 中心差分半宽，单位 s，须为正数。
        max_steps: 短传播的最大积分步数。

    Returns:
        ``(rotation, rotation_rate)``，各形状 ``(3, 3)``。

    Raises:
        ValueError: 步长非正，或目标状态形状不是 ``(6,)``。
    """
    if rate_step <= 0.0:
        raise ValueError("rate_step 必须为正数")
    target_j2000 = np.asarray(target_j2000, dtype=float)
    if target_j2000.shape != (6,):
        raise ValueError(f"target_j2000 形状须为 (6,), 得到 {target_j2000.shape}")
    spice = frame.system.spice

    def moon_state(epoch: float) -> FloatArray:
        return np.asarray(
            spice.get_body_state("MOON", epoch, "J2000", "EARTH"),
            dtype=float,
        )

    rotation = target_lvlh_rotation(target_j2000, moon_state(et))
    before = np.asarray(
        model.propagate(
            target_j2000,
            (et, et - rate_step),
            t_eval=[et - rate_step],
            max_steps=max_steps,
        )["states"],
        dtype=float,
    )[-1]
    after = np.asarray(
        model.propagate(
            target_j2000,
            (et, et + rate_step),
            t_eval=[et + rate_step],
            max_steps=max_steps,
        )["states"],
        dtype=float,
    )[-1]
    rotation_before = target_lvlh_rotation(before, moon_state(et - rate_step))
    rotation_after = target_lvlh_rotation(after, moon_state(et + rate_step))
    rotation_rate = (rotation_after - rotation_before) / (2.0 * rate_step)
    return rotation, rotation_rate


def relative_trajectory_to_target_lvlh(
    model: ForceModel,
    frame: SynodicFrame,
    trajectory: RelativeTrajectory,
    *,
    index: int = -1,
    rate_step: float = 1.0,
    max_steps: int = 10_000,
) -> tuple[FloatArray, FloatArray]:
    """把相对轨迹在指定输出点的 J2000 相对状态与 STM 变换到目标 LVLH。

    起始基取 ``trajectory.et0`` 的目标状态，而不是 ``trajectory.et[0]``，
    因为 ``t_eval`` 可能不含 ``t0``。终止基取指定输出点。

    Args:
        model: 高保真力模型。
        frame: 会合系帧适配器。
        trajectory: :func:`propagate_relative_trajectory` 的结果。
        index: 输出点索引，默认最后一个。
        rate_step: 旋转率中心差分半宽，单位 s。
        max_steps: 短传播的最大积分步数。

    Returns:
        ``(rho_lvlh, stm_lvlh)``，前者形状 ``(6,)``，后者形状 ``(6, 6)``。

    Raises:
        IndexError: 索引越界。
        ValueError: 轨迹为空。
    """
    if len(trajectory.et) == 0:
        raise ValueError("相对轨迹为空")
    if index < -len(trajectory.et) or index >= len(trajectory.et):
        raise IndexError(f"index {index} 超出相对轨迹长度 {len(trajectory.et)}")

    start_state = trajectory.target_j2000_initial
    end_state = trajectory.target_j2000[index]
    rotation0, rate0 = target_lvlh_rotation_and_rate(
        model,
        frame,
        start_state,
        trajectory.et0,
        rate_step=rate_step,
        max_steps=max_steps,
    )
    rotation1, rate1 = target_lvlh_rotation_and_rate(
        model,
        frame,
        end_state,
        trajectory.et[index],
        rate_step=rate_step,
        max_steps=max_steps,
    )
    rho_j2000 = trajectory.tracker_j2000[index] - trajectory.target_j2000[index]
    rho_lvlh = relative_state_to_lvlh(rho_j2000, rotation1, rate1)
    stm_lvlh = relative_stm_to_lvlh(
        trajectory.phi_j2000[index],
        rotation0,
        rate0,
        rotation1,
        rate1,
    )
    return rho_lvlh, stm_lvlh
