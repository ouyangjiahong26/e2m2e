"""多脉冲相对运动编排与参考几何（主题 3）。

两脉冲调相（:mod:`e2m2e.algorithm.proximity.phasing`）的 N 段推广：
给定会合系相对位置节点序列与各节点时刻，逐段用相对 STM 解两点边值
（给定两端相对位置，求段初相对速度），在节点处拼接脉冲并累计燃耗。

单段两点边值（Phi 为段内相对 STM）：

    delta r_{i+1} = Phi_rr delta r_i + Phi_rv v_i^+
    v_i^+ = Phi_rv^-1 (delta r_{i+1} - Phi_rr delta r_i)

节点处的脉冲是脉冲后速度与脉冲前速度之差。首节点按相对速度为零
（相对静止于目标点附近）计算出发脉冲，末节点把到达相对速度清零计算
停泊脉冲，中间节点拼接相邻段的速度差。

脉冲是否计入由显式参数 ``include_endpoint_impulses`` 决定。计入首末停泊
脉冲时，总脉冲是各段转移加上从静止出发与到达后停泊的完整代价。不计
入时只统计中间节点的拼接脉冲。两种计入方式的数值差别取决于算例，与
文献对照时必须写明用了哪一种。默认计入。

参考几何在 LVLH 系内定义（``R`` 径向、``V`` 切向、``H`` 法向），由
:func:`circular_reference_nodes` 与 :func:`safe_transfer_reference_nodes`
生成会合系节点位置。参考体默认次天体（地月系为月球），与论文 L 系
一致。调用方转换速度时须传入同一参考体。

论文对照（杨驰航等，航空学报 2023 年 44 卷 5 期 326563 的 4.2 节）：
式(14) 是同向共线两点的直线参考轨迹，式(15) 是一般两点的安全转移
参考曲线，长度线性插值、方向绕两端点法向作罗德里格旋转，保证参考
轨迹上每点到原点的距离不小于两端点中较小者。论文算例从
(-3, 1, 2) km 到 (1, 2, -2) km，沿参考曲线参数均匀取 4 个变轨点，
总转移时间 2 d，报告总脉冲 0.097 m/s，燃耗最小值 0.046 m/s。论文
数值属于结果性对照（ADR 0055），不作为测试断言。仓库的复现值见
``tests/algorithm/proximity/test_multi_impulse.py``。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np
import numpy.typing as npt

from ...data.templates.enums import LVLHReference
from ...status import ConvergenceState, FailureCause, ResultStatus
from .relative_dynamics import DynamicsLike, RelativeDynamics, TargetOrbit

if TYPE_CHECKING:
    from ...data.types.orbit import Orbit

__all__ = [
    "MultiImpulseSolution",
    "RelativeManeuver",
    "circular_reference_nodes",
    "multi_impulse_relative",
    "safe_transfer_reference_nodes",
]


@dataclass
class RelativeManeuver:
    """相对运动脉冲。

    Attributes:
        t: 脉冲时刻（与目标轨道时间坐标一致）
        dv: 脉冲速度增量，形状 ``(3,)``，会合系，无量纲（CR3BP DU/TU）
    """

    t: float
    dv: np.ndarray


@dataclass
class MultiImpulseSolution:
    """多脉冲相对运动解。

    Attributes:
        maneuvers: 各节点脉冲（含首末停泊脉冲），按时刻升序
        total_dv: 总脉冲大小，无量纲（CR3BP DU/TU），按
            ``include_endpoint_impulses`` 指定的计入方式累计
        status: 收敛状态
        cause: 失败原因
        message: 说明
    """

    maneuvers: list[RelativeManeuver]
    total_dv: float
    status: ConvergenceState
    cause: FailureCause
    message: str
    _relative: RelativeDynamics | None = field(default=None, repr=False, compare=False)
    _times: np.ndarray | None = field(default=None, repr=False, compare=False)
    _nodes: np.ndarray | None = field(default=None, repr=False, compare=False)
    _segment_states: np.ndarray | None = field(default=None, repr=False, compare=False)

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)

    def trajectory(self, *, samples_per_segment: int = 50) -> tuple[np.ndarray, np.ndarray]:
        """按线性化相对模型逐段重建转移轨迹。

        每段以脉冲后状态为初值积分，节点时刻取脉冲后速度（右连续），
        末节点取停泊后的相对速度（零）。返回的是会合系相对状态，不在
        会合系的参考点上，也不含目标轨道的绝对状态。

        Args:
            samples_per_segment: 每段采样点数，至少 2

        Returns:
            ``(times, states)``：times 形状 ``(m,)``，states 形状 ``(m, 6)``

        Raises:
            ValueError: 求解未收敛，或采样点数小于 2
        """
        self._require_converged()
        if samples_per_segment < 2:
            raise ValueError(f"samples_per_segment 至少为 2，得到 {samples_per_segment}")
        assert self._relative is not None
        assert self._times is not None
        assert self._nodes is not None
        assert self._segment_states is not None

        times_all: list[np.ndarray] = []
        states_all: list[np.ndarray] = []
        n_segments = self._times.shape[0] - 1
        for i in range(n_segments):
            t_a = float(self._times[i])
            t_b = float(self._times[i + 1])
            step = (t_b - t_a) / (samples_per_segment - 1)
            times, states = self._relative.propagate(
                self._segment_states[i], (t_a, t_b), max_step=step
            )
            # 段末节点由下一段的脉冲后状态或末尾的停泊状态给出，丢弃本段
            # 到达速度，节点时刻保持右连续且不重复。
            times, states = times[:-1], states[:-1]
            times_all.append(times)
            states_all.append(states)

        # 末节点停泊：位置为末端节点，相对速度为零。
        times_all.append(np.array([self._times[-1]]))
        states_all.append(np.concatenate([self._nodes[-1], np.zeros(3)])[None, :])
        return np.concatenate(times_all), np.concatenate(states_all)

    def state_at(self, t: float) -> np.ndarray:
        """取 t 时刻的会合系相对状态。

        节点时刻取脉冲后速度（右连续），末节点取停泊后的零相对速度。

        Args:
            t: 时刻（与求解时的时间坐标一致）

        Returns:
            相对状态 ``[delta r, delta v]``，形状 ``(6,)``

        Raises:
            ValueError: 求解未收敛，或 t 超出转移时间范围
        """
        self._require_converged()
        assert self._relative is not None
        assert self._times is not None
        assert self._nodes is not None
        assert self._segment_states is not None

        t = float(t)
        if t < self._times[0] or t > self._times[-1]:
            raise ValueError(f"查询时间 {t} 超出转移范围 [{self._times[0]}, {self._times[-1]}]")
        if t == self._times[-1]:
            return np.concatenate([self._nodes[-1], np.zeros(3)])
        index = int(np.searchsorted(self._times, t, side="right")) - 1
        index = min(index, self._times.shape[0] - 2)
        if t == self._times[index]:
            # 节点时刻取脉冲后状态，避免零时长传播。
            return self._segment_states[index].copy()
        _, states, _ = self._relative.propagate_with_stm(
            self._segment_states[index], (float(self._times[index]), t)
        )
        return states[-1]

    def _require_converged(self) -> None:
        if self.status is not ConvergenceState.CONVERGED:
            raise ValueError(f"多脉冲求解未收敛（{self.status.value}）：{self.message}")


def circular_reference_nodes(
    orbit: Orbit,
    dynamics: DynamicsLike,
    times: npt.ArrayLike,
    *,
    normal: npt.ArrayLike,
    radius: float,
    center: npt.ArrayLike = (0.0, 0.0, 0.0),
    phase: float = 0.0,
    reference: LVLHReference = LVLHReference.SECONDARY,
) -> np.ndarray:
    """在 LVLH 系内生成空间圆参考轨迹的会合系节点。

    圆由法向量 ``normal``、圆心 ``center`` 与半径 ``radius`` 确定。圆的
    参数随时间线性推进：``times`` 首末时刻对应完整一圈，节点在圈上的
    相位为 ``phase + 2 pi (t - t_0) / (t_f - t_0)``。相位为零时的方向取 z 轴在
    圆平面上的投影，法向量接近 z 轴时改用 x 轴。需要固定起点时用
    ``phase`` 调整。

    Args:
        orbit: 目标轨道，时间坐标与 ``times`` 一致
        dynamics: CR3BP 动力学
        times: 节点时刻，形状 ``(n,)``，严格递增，n 至少 2
        normal: 圆平面法向量，形状 ``(3,)``，LVLH 系，非零
        radius: 圆半径，LVLH 长度单位
        center: 圆心，形状 ``(3,)``，LVLH 长度单位
        phase: ``times[0]`` 处的圆相位（rad）
        reference: LVLH 参考体，默认次天体（地月系为月球）

    Returns:
        会合系相对位置节点，形状 ``(n, 3)``

    Raises:
        ValueError: 时间、法向量、半径或圆心不合法
    """
    times = _validate_times(times)
    center = _as_vector(center, "center")
    unit_normal = _as_unit_vector(normal, "normal")
    radius = float(radius)
    if not np.isfinite(radius) or radius <= 0.0:
        raise ValueError(f"半径必须为正的有限值，得到 {radius!r}")

    # 构造与法向量正交的右手基：u × v = normal。
    helper = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(unit_normal, helper))) > 0.9:
        helper = np.array([1.0, 0.0, 0.0])
    u = helper - np.dot(helper, unit_normal) * unit_normal
    u = u / np.linalg.norm(u)
    v = np.cross(unit_normal, u)

    fractions = (times - times[0]) / (times[-1] - times[0])
    angles = float(phase) + 2.0 * np.pi * fractions
    lvlh_positions = (
        center[None, :]
        + radius * np.cos(angles)[:, None] * u[None, :]
        + radius * np.sin(angles)[:, None] * v[None, :]
    )
    return _lvlh_positions_to_synodic(orbit, dynamics, lvlh_positions, times, reference)


def safe_transfer_reference_nodes(
    orbit: Orbit,
    dynamics: DynamicsLike,
    times: npt.ArrayLike,
    r0: npt.ArrayLike,
    rf: npt.ArrayLike,
    *,
    reference: LVLHReference = LVLHReference.SECONDARY,
) -> np.ndarray:
    """生成两点安全转移参考曲线的会合系节点（论文式(14)(15)）。

    参考轨迹的位置矢量为 ``r1(p) = ((1 - p)|r0| + p|rf|) u_hat(p)``，其中
    ``p`` 随 ``times`` 从 0 线性变化到 1。长度线性插值保证轨迹上每点到
    原点的距离不小于两端点中较小者。方向 ``u_hat(p)`` 由 ``u_hat(0)`` 绕
    ``u_hat(0) × u_hat(1)`` 作罗德里格旋转 ``p theta`` 得到，``theta`` 为两端点夹角。
    两端点同向共线时退化为直线（论文式(14)）。

    Args:
        orbit: 目标轨道，时间坐标与 ``times`` 一致
        dynamics: CR3BP 动力学
        times: 节点时刻，形状 ``(n,)``，严格递增，n 至少 2
        r0: 初始点，形状 ``(3,)``，LVLH 长度单位，非零
        rf: 目标点，形状 ``(3,)``，LVLH 长度单位，非零
        reference: LVLH 参考体，默认次天体（地月系为月球）

    Returns:
        会合系相对位置节点，形状 ``(n, 3)``

    Raises:
        ValueError: 时间不合法、端点为非有限值或零向量，或两端点反向共线
            （参考曲线不唯一）
    """
    times = _validate_times(times)
    r0 = _as_vector(r0, "r0")
    rf = _as_vector(rf, "rf")
    length0 = float(np.linalg.norm(r0))
    length_f = float(np.linalg.norm(rf))
    if length0 == 0.0 or length_f == 0.0:
        raise ValueError("两端点位置矢量必须非零")

    u0 = r0 / length0
    u_f = rf / length_f
    cross = np.cross(u0, u_f)
    sin_theta = float(np.linalg.norm(cross))
    cos_theta = float(np.clip(np.dot(u0, u_f), -1.0, 1.0))
    if sin_theta < 1e-12:
        if cos_theta < 0.0:
            raise ValueError("两端点反向共线，安全转移参考曲线不唯一")
        directions = np.repeat(u0[None, :], times.shape[0], axis=0)
    else:
        axis = cross / sin_theta
        theta = float(np.arctan2(sin_theta, cos_theta))
        fractions = (times - times[0]) / (times[-1] - times[0])
        angles = fractions * theta
        directions = (
            np.cos(angles)[:, None] * u0[None, :]
            + np.sin(angles)[:, None] * np.cross(axis, u0)[None, :]
            + (1.0 - np.cos(angles))[:, None] * np.dot(axis, u0) * axis[None, :]
        )

    fractions = (times - times[0]) / (times[-1] - times[0])
    lengths = (1.0 - fractions) * length0 + fractions * length_f
    lvlh_positions = lengths[:, None] * directions
    return _lvlh_positions_to_synodic(orbit, dynamics, lvlh_positions, times, reference)


def multi_impulse_relative(
    orbit: Orbit,
    nodes: npt.ArrayLike,
    times: npt.ArrayLike,
    dynamics: DynamicsLike,
    *,
    include_endpoint_impulses: bool = True,
) -> MultiImpulseSolution:
    """多脉冲相对运动编排：逐段解两点边值，节点处拼接脉冲。

    ``nodes`` 是各节点时刻的会合系相对位置，段内用相对 STM 求段初相对
    速度使末端位置命中下一节点。首节点按相对速度为零计算出发脉冲，
    末节点把到达相对速度清零计算停泊脉冲，中间节点拼接相邻段的速度差。

    ``include_endpoint_impulses`` 控制总脉冲的计入方式。``maneuvers``
    始终列出全部节点脉冲，两种计入方式只在 ``total_dv`` 的累计上不同。

    Args:
        orbit: 目标轨道，时间坐标与 ``times`` 一致
        nodes: 会合系相对位置节点，形状 ``(n, 3)``，无量纲（CR3BP DU）
        times: 节点时刻，形状 ``(n,)``，严格递增，n 至少 2
        dynamics: CR3BP 动力学
        include_endpoint_impulses: 是否把首末停泊脉冲计入总脉冲，
            默认 True。只有两个节点时，不计入的合计为零（没有中间节点）

    Returns:
        :class:`MultiImpulseSolution`。段内 STM 奇异时返回失败解
    """
    times = _validate_times(times)
    nodes = np.asarray(nodes, dtype=float)
    if nodes.ndim != 2 or nodes.shape[1] != 3 or nodes.shape[0] != times.shape[0]:
        raise ValueError(f"nodes 形状须为 ({times.shape[0]}, 3)，得到 {nodes.shape}")
    if not np.all(np.isfinite(nodes)):
        raise ValueError("nodes 含非有限值")

    relative = RelativeDynamics(TargetOrbit(orbit), dynamics)
    n_nodes = times.shape[0]
    segment_states = np.empty((n_nodes - 1, 6))
    v_plus = np.empty((n_nodes - 1, 3))
    v_minus = np.zeros((n_nodes - 1, 3))

    for i in range(n_nodes - 1):
        _, _, stms = relative.propagate_with_stm(
            np.zeros(6), (float(times[i]), float(times[i + 1]))
        )
        phi = stms[-1]
        phi_rr = phi[:3, :3]
        phi_rv = phi[:3, 3:]
        try:
            v_plus[i] = np.linalg.solve(phi_rv, nodes[i + 1] - phi_rr @ nodes[i])
        except np.linalg.LinAlgError:
            return MultiImpulseSolution(
                maneuvers=[],
                total_dv=np.inf,
                status=ConvergenceState.FAILED,
                cause=FailureCause.SINGULAR_JACOBIAN,
                message=f"第 {i + 1} 段相对 STM 位置-速度块奇异",
            )
        segment_states[i] = np.concatenate([nodes[i], v_plus[i]])
        if i + 1 < n_nodes - 1:
            v_minus[i + 1] = phi[3:, :3] @ nodes[i] + phi[3:, 3:] @ v_plus[i]

    # 循环末次迭代的 phi 即最后一段的 STM，末节点到达速度直接用它计算。
    v_arrival = phi[3:, :3] @ nodes[-2] + phi[3:, 3:] @ v_plus[-1]

    impulses = np.empty((n_nodes, 3))
    impulses[0] = v_plus[0]
    impulses[1:-1] = v_plus[1:] - v_minus[1:]
    impulses[-1] = -v_arrival

    included = np.ones(n_nodes, dtype=bool)
    if not include_endpoint_impulses:
        included[0] = False
        included[-1] = False
    total_dv = float(np.linalg.norm(impulses[included], axis=1).sum())

    maneuvers = [RelativeManeuver(t=float(times[i]), dv=impulses[i].copy()) for i in range(n_nodes)]
    return MultiImpulseSolution(
        maneuvers=maneuvers,
        total_dv=total_dv,
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message="多脉冲求解完成",
        _relative=relative,
        _times=times,
        _nodes=nodes,
        _segment_states=segment_states,
    )


def _validate_times(times: npt.ArrayLike) -> np.ndarray:
    """校验节点时刻并返回浮点数组。"""
    times = np.asarray(times, dtype=float)
    if times.ndim != 1 or times.shape[0] < 2:
        raise ValueError(f"times 须为一维且至少 2 个点，得到形状 {times.shape}")
    if not np.all(np.isfinite(times)):
        raise ValueError("times 含非有限值")
    if np.any(np.diff(times) <= 0.0):
        raise ValueError("times 须严格递增")
    return times


def _as_vector(value: npt.ArrayLike, name: str) -> np.ndarray:
    """校验三元素矢量。"""
    vector = np.asarray(value, dtype=float)
    if vector.shape != (3,):
        raise ValueError(f"{name} 形状须为 (3,)，得到 {vector.shape}")
    if not np.all(np.isfinite(vector)):
        raise ValueError(f"{name} 含非有限值")
    return vector


def _as_unit_vector(value: npt.ArrayLike, name: str) -> np.ndarray:
    """校验并归一化非零矢量。"""
    vector = _as_vector(value, name)
    norm = float(np.linalg.norm(vector))
    if norm == 0.0:
        raise ValueError(f"{name} 不能为零向量")
    return vector / norm


def _lvlh_positions_to_synodic(
    orbit: Orbit,
    dynamics: DynamicsLike,
    positions: np.ndarray,
    times: np.ndarray,
    reference: LVLHReference,
) -> np.ndarray:
    """把 LVLH 位置节点（逐时刻）旋转到会合系。"""
    relative = RelativeDynamics(TargetOrbit(orbit), dynamics)
    nodes = np.empty_like(positions)
    for i, (position, t) in enumerate(zip(positions, times, strict=True)):
        rotation = relative.lvlh_rotation(float(t), reference)
        nodes[i] = rotation @ position
    return nodes
