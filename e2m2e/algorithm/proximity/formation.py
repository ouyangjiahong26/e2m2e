"""拟 DRO 远距离有界编队设计（#869）。

把不变环面族、多脉冲相对运动编排与 Encke 非线性重传播连成一条算法层
入口：给定已经收敛的环面族与目标相对距离，在族内挑成员承载各星，按相
位分布在环面截面上布点，从种子周期轨道的同一历元向各星目标点求解插入
转移，并用 Encke 差分修正消掉线性 STM 的段内误差。

参考载体是环面族的不同成员，每颗星各由一条成员承载。构型参数是成员振幅
与截面相位，目标是让星对相对距离落在调用方给定的量级。全部成员共享
种子频闪周期，跨成员相位有定义。

远距离判据以种子 DRO 的月心距为尺度 L（``design_dro`` 的振幅定义，
一个周期内月心距离最小与最大值的均值）。星对相对距离 d 按 d/L 分三档，
近距小于 1e-3 L，中距从 1e-3 L 到 1e-2 L，远距不小于 1e-2 L。档位只
用于报告，不决定是否做非线性修正。

有界性验收有两个量。每颗星从插入到达状态出发，在长时窗口内按频闪截
面采样比对到承载环面的距离。星对距离在插入到达之后的名义环面轨迹上
取包络，与解析界比较，解析界取两星到种子轨道的最大偏离之和。

插入脉冲从种子轨道同一历元的同一相位出发，逐星做多脉冲转移。段内模
型是相对 STM 的线性解，随后逐段用 Encke 非线性传播做有限差分打靶修正。
相对运动的参考点取种子周期轨道，环面点以相对种子轨道的节点位置进入
多脉冲编排。不把环面直接当目标轨道，因为多脉冲入口的首节点约定是相
对速度为零，这只在种子轨道上成立。
缺省两脉冲，总转移时间取 0.1 个种子周期，调用方可覆盖转移时间或直接
给节点，给节点时中间节点取线性转移轨迹上的采样点。

长期保持量按修正预算报告，即线性解直接飞行到长时窗口末端的偏差折算
的修正脉冲占插入总脉冲的比例。CR3BP 内严格在环面上的运动不需要保持
脉冲，这个量度的是线性设计不经修正时的代价。

四颗星、60 天长时窗口的完整算例与逐星数值输出见
``scripts/diagnose_bounded_formation.py``。
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
import numpy.typing as npt

from ...data.types.orbit import Orbit
from ...exceptions import E2M2EError, PropagationFailure
from ...status import ConvergenceState, FailureCause, ResultStatus
from ..torus import InvariantTorus, TorusContinuationResult, evaluate_torus_curve
from .multi_impulse import MultiImpulseSolution, RelativeManeuver, multi_impulse_relative
from .relative_dynamics import DynamicsLike, RelativeDynamics, TargetOrbit

if TYPE_CHECKING:
    from typing import Any

__all__ = [
    "BoundedFormationDesign",
    "FormationError",
    "FormationPair",
    "FormationSatellite",
    "TorusReference",
    "design_bounded_formation",
    "relative_distance_tier",
]

#: 近距与中距的分界（d/L）。
_NEAR_DISTANCE_LIMIT = 1e-3

#: 中距与远距的分界（d/L）。
_MID_DISTANCE_LIMIT = 1e-2

#: 长时窗口缺省天数。
DEFAULT_HORIZON_DAYS = 60.0

#: 缺省总转移时间占种子周期的比例。
DEFAULT_TRANSFER_FRACTION = 0.1

#: Encke 修正的转移目标重采样密度（每周期点数）。
_TRANSFER_SAMPLES_PER_PERIOD = 10000

#: 修正预算用的种子轨道重采样密度（每周期点数）。
_BUDGET_SAMPLES_PER_PERIOD = 2000


class FormationError(E2M2EError, ValueError):
    """编队设计的确定性输入错误（环面未收敛、周期不一致、形状非法）。"""


def relative_distance_tier(distance_ratio: float) -> str:
    """按 d/L 返回距离档位。

    Args:
        distance_ratio: 星对相对距离除以种子 DRO 月心距尺度（无量纲）。

    Returns:
        ``"near"``（小于 1e-3）、``"mid"``（1e-3 到 1e-2）、``"far"``
        （不小于 1e-2）。

    Raises:
        FormationError: 比值非有限或为负。
    """
    ratio = float(distance_ratio)
    if not np.isfinite(ratio) or ratio < 0.0:
        raise FormationError(f"距离比值须为非负有限数，得到 {distance_ratio!r}")
    if ratio < _NEAR_DISTANCE_LIMIT:
        return "near"
    if ratio < _MID_DISTANCE_LIMIT:
        return "mid"
    return "far"


@dataclass(frozen=True)
class FormationSatellite:
    """单颗星的编队设计结果。

    Attributes:
        index: 星序号，与相位分布同序。
        torus: 承载该星的环面成员。
        phase: 截面相位（rad），构型参数。
        amplitude: 成员振幅，环面相对种子轨道的最大法向偏离（DU）。
        reference_times: 参考轨迹时间网格。
        reference_states: 参考轨迹状态采样，形状 ``(n, 6)``。
        maneuvers: 插入转移脉冲（首节点为出发脉冲，末节点为到达脉冲），按时刻升序。
        insertion_dv: 插入总脉冲（DU/TU）。
        torus_distance: 从插入到达状态出发，长时窗口内频闪落点到承载
            环面的最大距离（六维状态空间 2 范数）。窗口不足一个频闪周期
            时为 NaN，表示未测量。
        tube_radius: 长时窗口内相对种子轨道的最大位置偏离（DU）。
        linear_residual: 线性解在 Encke 重传播下的最大节点位置残差（DU）。
        correction_residual: 差分修正后的最大节点位置残差（DU）。
    """

    index: int
    torus: InvariantTorus
    phase: float
    amplitude: float
    reference_times: np.ndarray
    reference_states: np.ndarray
    maneuvers: tuple[RelativeManeuver, ...]
    insertion_dv: float
    torus_distance: float
    tube_radius: float
    linear_residual: float
    correction_residual: float


@dataclass(frozen=True)
class _CorrectionFailure:
    """逐段修正的失败结局，保留真实原因码。"""

    status: ConvergenceState
    cause: FailureCause
    message: str


@dataclass(frozen=True)
class FormationPair:
    """一对星的相对距离统计。

    Attributes:
        first: 第一颗星序号。
        second: 第二颗星序号。
        min_distance: 插入到达之后的名义环面参考轨迹上相对距离最小值（DU）。
        max_distance: 插入到达之后的名义环面参考轨迹上相对距离最大值（DU）。
        analytic_bound: 解析界，两星到种子轨道的最大偏离之和（DU）。
        distance_ratio: ``max_distance / scale_length``（无量纲）。
        tier: 远距离档位，取 ``"near"`` / ``"mid"`` / ``"far"``。
    """

    first: int
    second: int
    min_distance: float
    max_distance: float
    analytic_bound: float
    distance_ratio: float
    tier: str

    @property
    def ratio_to_bound(self) -> float:
        """实测包络对解析界的比值。"""
        return self.max_distance / self.analytic_bound


@dataclass
class BoundedFormationDesign:
    """多星有界编队设计结果。

    Attributes:
        status: 收敛状态。
        cause: 失败原因码，成功时为 NONE。
        message: 结局说明。
        satellites: 逐星结果，失败时保留已算出的成员。
        pairs: 星对统计。
        scale_length: 远距离判据的尺度 L，种子 DRO 月心距（DU）。
        target_distance: 调用方给出的目标相对距离量级（DU）。
        achieved_span: 实际选中的成员振幅跨度（DU）。失败时为族内振幅跨度，
            仅用于说明可达范围，不代表已选出成员。
        horizon: 长时窗口长度（TU）。
        transfer_time: 实际使用的总转移时间（TU）。
        correction_budget: 修正预算，线性解长时偏差折算的修正脉冲占
            插入总脉冲的比例。
    """

    status: ConvergenceState
    cause: FailureCause
    message: str
    satellites: tuple[FormationSatellite, ...] = ()
    pairs: tuple[FormationPair, ...] = ()
    scale_length: float = 0.0
    target_distance: float = 0.0
    achieved_span: float = 0.0
    horizon: float = 0.0
    transfer_time: float = 0.0
    correction_budget: float = 0.0

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)


class TorusReference:
    """把不变环面成员适配成可按历元查询状态的参考轨迹。

    历元状态取给定相位处的频闪截面采样，此后按绝对 CR3BP 动力学精确
    推进，不引入插值误差。频闪一个周期后的状态落在旋转数推进后的截
    面采样上，这是环面不变性的直接推论。

    Attributes:
        torus: 环面成员。
        orbit: 构造该环面的种子周期轨道。
        dynamics: CR3BP 动力学。
        phase: 截面相位（rad），取模到 ``[0, 2 pi)``。
        epoch: 时间零点，缺省取种子轨道首点时刻。
    """

    def __init__(
        self,
        torus: InvariantTorus,
        orbit: Orbit,
        *,
        dynamics: DynamicsLike,
        phase: float = 0.0,
        epoch: float | None = None,
    ) -> None:
        if torus.status is not ConvergenceState.CONVERGED:
            raise FormationError(f"环面未收敛（{torus.status.value}），不能作为编队参考")
        if orbit.period is None or float(orbit.period) <= 0.0:
            raise FormationError("种子轨道周期未设置或非正")
        if not math.isclose(
            float(orbit.period), float(torus.strobe_period), rel_tol=1e-12, abs_tol=0.0
        ):
            raise FormationError(
                f"轨道周期（{float(orbit.period):.6f}）与环面频闪周期"
                f"（{float(torus.strobe_period):.6f}）不一致"
            )
        self.torus = torus
        self.orbit = orbit
        self.dynamics = dynamics
        self.phase = float(phase) % (2.0 * np.pi)
        self.epoch = float(orbit.times[0]) if epoch is None else float(epoch)
        self._initial = evaluate_torus_curve(torus.curve_states, np.array([self.phase]))[0].copy()

    @property
    def period(self) -> float:
        """频闪周期（TU）。"""
        return float(self.torus.strobe_period)

    def state_at(self, t: float) -> np.ndarray:
        """返回任意历元的环面状态。

        Args:
            t: 时刻，与种子轨道时间坐标一致，不早于历元。

        Returns:
            状态 ``[x, y, z, vx, vy, vz]``，形状 ``(6,)``。

        Raises:
            FormationError: t 早于历元。
        """
        t = float(t)
        if t < self.epoch:
            raise FormationError(f"查询时间 {t} 早于环面历元 {self.epoch}")
        if t == self.epoch:
            return self._initial.copy()
        result = self.dynamics.propagate(self._initial, (self.epoch, t), t_eval=np.array([t]))
        return np.asarray(result["states"][-1], dtype=float)

    def trajectory(self, times: npt.ArrayLike) -> np.ndarray:
        """按给定时间网格采样环面轨迹。

        Args:
            times: 严格递增的时间网格，不早于历元。

        Returns:
            状态采样，形状 ``(len(times), 6)``。

        Raises:
            FormationError: 网格为空、非递增或早于历元。
        """
        grid = np.asarray(times, dtype=float)
        if grid.ndim != 1 or grid.shape[0] < 1:
            raise FormationError("时间网格须为一维非空数组")
        if not np.all(np.isfinite(grid)):
            raise FormationError("时间网格含非有限值")
        if grid[0] < self.epoch:
            raise FormationError(f"时间网格起点 {grid[0]} 早于环面历元 {self.epoch}")
        if np.any(np.diff(grid) <= 0.0):
            raise FormationError("时间网格须严格递增")
        if grid.shape[0] == 1 and grid[0] == self.epoch:
            return self._initial[None, :].copy()
        evaluate = np.concatenate([[self.epoch], grid]) if grid[0] > self.epoch else grid
        result = self.dynamics.propagate(
            self._initial, (self.epoch, float(grid[-1])), t_eval=evaluate
        )
        states = np.asarray(result["states"], dtype=float)
        return states if grid[0] == self.epoch else states[1:]


def design_bounded_formation(
    family: TorusContinuationResult | Sequence[InvariantTorus],
    orbit: Orbit,
    *,
    n_satellites: int,
    target_distance: float,
    dynamics: DynamicsLike,
    phases: npt.ArrayLike | None = None,
    transfer_time: float | None = None,
    node_times: npt.ArrayLike | None = None,
    horizon: float | None = None,
    samples: int = 200,
    correction_tolerance: float = 1e-9,
    max_iterations: int = 20,
) -> BoundedFormationDesign:
    """设计以环面族为参考的多星有界编队。

    族由调用方预先生成，入口从中挑选成员承载各星，按相位分布在环面截
    面上布点，从种子轨道同一历元向各星目标点求插入转移，再用 Encke
    非线性传播逐段修正线性 STM 的末端残差。

    Args:
        family: 已收敛的环面族，接受 ``TorusContinuationResult`` 或
            ``InvariantTorus`` 序列。
        orbit: 构造该族的种子周期轨道，历元与周期以它为准。
        n_satellites: 卫星数量，至少 2。
        target_distance: 目标相对距离量级（DU），决定所选成员的振幅跨度。
        dynamics: 地月 CR3BP 动力学。
        phases: 各星的截面相位（rad），长度等于星数，缺省在 ``[0, 2 pi)``
            上均分。
        transfer_time: 总转移时间（TU），缺省取 0.1 个种子周期。
        node_times: 转移节点时刻（TU），首点须为种子轨道历元，末点决定
            总转移时间。给定中间节点时走多脉冲，中间节点位置取线性转
            移轨迹上的采样点。
        horizon: 长时窗口长度（TU），缺省为 60 天。
        samples: 长时窗口的采样区间数，网格含 samples+1 个点，至少为 2。
        correction_tolerance: 差分修正的节点位置残差容差（DU）。
        max_iterations: 逐段牛顿修正的迭代上限。

    Returns:
        :class:`BoundedFormationDesign`。域内不可行与修正不收敛以状态三
        元组返回，不抛未捕获异常。

    Raises:
        FormationError: 环面族容器类型非法，系统缺少缺省窗口所需的特征时间，
            或缺少远距离判据所需的 CR3BP 质量比。
    """
    members = _converged_members(family)
    t0 = float(orbit.times[0])
    scale_length = _seed_scale(orbit, dynamics)

    resolved_horizon = _resolve_horizon(horizon, dynamics)
    if resolved_horizon is None:
        return _failure(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            f"长时窗口须为正有限数，得到 {horizon!r}",
            scale_length=scale_length,
            target_distance=float(target_distance),
        )
    horizon_value = resolved_horizon
    if samples < 2:
        return _failure(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            f"samples 至少为 2，得到 {samples}",
            scale_length=scale_length,
            target_distance=float(target_distance),
            horizon=horizon_value,
        )
    if not members:
        return _failure(
            ConvergenceState.INFEASIBLE,
            FailureCause.CONSTRAINT_VIOLATION,
            "环面族没有收敛成员",
            scale_length=scale_length,
            target_distance=float(target_distance),
            horizon=horizon_value,
        )
    if orbit.period is None or float(orbit.period) <= 0.0:
        return _failure(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            "种子轨道周期未设置或非正",
            scale_length=scale_length,
            target_distance=float(target_distance),
            horizon=horizon_value,
        )
    period = float(orbit.period)
    if int(n_satellites) < 2:
        return _failure(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            f"卫星数量至少为 2，得到 {n_satellites}",
            scale_length=scale_length,
            target_distance=float(target_distance),
            horizon=horizon_value,
        )
    n_satellites = int(n_satellites)

    distance_value = float(target_distance)
    if not np.isfinite(distance_value) or distance_value <= 0.0:
        return _failure(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            f"目标相对距离须为正有限数，得到 {target_distance!r}",
            scale_length=scale_length,
            target_distance=distance_value,
            horizon=horizon_value,
        )

    phase_values = _resolve_phases(phases, n_satellites)
    if phase_values is None:
        return _failure(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            f"相位分布须为长度 {n_satellites} 的有限一维数组",
            scale_length=scale_length,
            target_distance=distance_value,
            horizon=horizon_value,
        )

    timing = _resolve_transfer(transfer_time, node_times, t0, period)
    if timing is None:
        return _failure(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            "转移时间或节点时刻非法：节点须严格递增、首点为种子历元、末点与总转移时间一致",
            scale_length=scale_length,
            target_distance=distance_value,
            horizon=horizon_value,
        )
    transfer_value, node_grid = timing

    for member in members:
        if not math.isclose(float(member.strobe_period), period, rel_tol=1e-12, abs_tol=0.0):
            return _failure(
                ConvergenceState.FAILED,
                FailureCause.INVALID_INPUT,
                "族内环面的频闪周期与种子轨道周期不一致",
                scale_length=scale_length,
                target_distance=distance_value,
                horizon=horizon_value,
            )
    selection = _select_members(members, n_satellites, distance_value)
    if selection is None:
        span = _amplitude_span(members)
        return _failure(
            ConvergenceState.INFEASIBLE,
            FailureCause.CONSTRAINT_VIOLATION,
            f"环面族无法承载 {n_satellites} 颗星或达不到目标距离，族内振幅跨度 {span:.6g} DU",
            scale_length=scale_length,
            target_distance=distance_value,
            achieved_span=span,
            horizon=horizon_value,
            transfer_time=transfer_value,
        )
    chosen, achieved_span = selection

    times = np.linspace(t0, t0 + horizon_value, samples + 1)
    if int(np.count_nonzero(times >= t0 + transfer_value)) < 2:
        return _failure(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            "长时窗口须在插入到达之后覆盖至少两个采样点",
            scale_length=scale_length,
            target_distance=distance_value,
            achieved_span=achieved_span,
            horizon=horizon_value,
            transfer_time=transfer_value,
        )
    try:
        seed_states = _propagate_state(orbit, dynamics, t0, times)
    except PropagationFailure as exc:
        return _failure(
            ConvergenceState.FAILED,
            FailureCause.INTEGRATION_FAILED,
            f"种子轨道长时传播失败：{exc}",
            scale_length=scale_length,
            target_distance=distance_value,
            achieved_span=achieved_span,
            horizon=horizon_value,
        )

    # Encke 积分器在段末会多评估一步右端（实测约 0.01 TU），转移目标的
    # 状态表须比转移窗口多覆盖一个周期的一成，避免查询越界被截断。
    target_span = transfer_value + 0.1 * period
    try:
        transfer_orbit = _resample_orbit(
            orbit,
            dynamics,
            t0,
            t0 + target_span,
            points=max(64, int(_TRANSFER_SAMPLES_PER_PERIOD * target_span / period) + 1),
        )
    except PropagationFailure as exc:
        return _failure(
            ConvergenceState.FAILED,
            FailureCause.INTEGRATION_FAILED,
            f"转移目标轨道重采样失败：{exc}",
            scale_length=scale_length,
            target_distance=distance_value,
            achieved_span=achieved_span,
            horizon=horizon_value,
            transfer_time=transfer_value,
        )
    transfer_target = TargetOrbit(transfer_orbit)
    relative = RelativeDynamics(transfer_target, dynamics)

    satellites: list[FormationSatellite] = []
    uncorrected_ends: list[np.ndarray] = []
    reference_ends: list[np.ndarray] = []
    linear_dvs: list[float] = []

    for index, (member, phase) in enumerate(zip(chosen, phase_values, strict=True)):
        try:
            reference = TorusReference(member, orbit, dynamics=dynamics, phase=phase, epoch=t0)
            reference_states = reference.trajectory(times)
            tube_radius = float(
                np.max(np.linalg.norm(reference_states[:, :3] - seed_states[:, :3], axis=1))
            )

            node_positions = _node_positions(
                reference, transfer_target, t0, node_grid, transfer_orbit, dynamics
            )
            if isinstance(node_positions, MultiImpulseSolution):
                return _failure(
                    node_positions.status,
                    node_positions.cause,
                    f"第 {index} 星的插入参考轨迹未收敛：{node_positions.message}",
                    satellites=tuple(satellites),
                    scale_length=scale_length,
                    target_distance=distance_value,
                    achieved_span=achieved_span,
                    horizon=horizon_value,
                    transfer_time=transfer_value,
                )

            linear = multi_impulse_relative(transfer_orbit, node_positions, node_grid, dynamics)
            if linear.status is not ConvergenceState.CONVERGED:
                return _failure(
                    linear.status,
                    linear.cause,
                    f"第 {index} 星的线性插入转移未收敛：{linear.message}",
                    satellites=tuple(satellites),
                    scale_length=scale_length,
                    target_distance=distance_value,
                    achieved_span=achieved_span,
                    horizon=horizon_value,
                    transfer_time=transfer_value,
                )

            final_relative_velocity = (
                reference.state_at(float(node_grid[-1]))[3:]
                - transfer_target.state_at(float(node_grid[-1]))[3:]
            )
            correction = _correct_segments(
                relative,
                linear,
                node_positions,
                node_grid,
                final_relative_velocity,
                correction_tolerance,
                max_iterations,
            )
            if isinstance(correction, _CorrectionFailure):
                return _failure(
                    correction.status,
                    correction.cause,
                    f"第 {index} 星：{correction.message}",
                    satellites=tuple(satellites),
                    scale_length=scale_length,
                    target_distance=distance_value,
                    achieved_span=achieved_span,
                    horizon=horizon_value,
                    transfer_time=transfer_value,
                )
            maneuvers, insertion_dv, linear_residual, correction_residual = correction
            arrival_state = _replay_absolute(
                orbit,
                dynamics,
                t0,
                t0 + transfer_value,
                maneuvers,
            )
            torus_distance = _strobe_distance(
                dynamics, arrival_state, t0 + transfer_value, reference, member, horizon_value
            )

            satellites.append(
                FormationSatellite(
                    index=index,
                    torus=member,
                    phase=float(phase),
                    amplitude=float(member.amplitude),
                    reference_times=times.copy(),
                    reference_states=reference_states,
                    maneuvers=tuple(maneuvers),
                    insertion_dv=insertion_dv,
                    torus_distance=torus_distance,
                    tube_radius=tube_radius,
                    linear_residual=linear_residual,
                    correction_residual=correction_residual,
                )
            )
            uncorrected_ends.append(
                _replay_absolute(
                    orbit,
                    dynamics,
                    t0,
                    t0 + horizon_value,
                    _with_arrival_velocity(linear.maneuvers, final_relative_velocity),
                )
            )
            reference_ends.append(reference.state_at(t0 + horizon_value))
            linear_dvs.append(insertion_dv)

        except PropagationFailure as exc:
            return _failure(
                ConvergenceState.FAILED,
                FailureCause.INTEGRATION_FAILED,
                f"第 {index} 星的计算传播失败：{exc}",
                satellites=tuple(satellites),
                scale_length=scale_length,
                target_distance=distance_value,
                achieved_span=achieved_span,
                horizon=horizon_value,
                transfer_time=transfer_value,
            )

    pairs = _pair_statistics(satellites, scale_length, t0 + transfer_value)
    try:
        correction_budget = _correction_budget(
            orbit,
            dynamics,
            t0,
            horizon_value,
            period,
            uncorrected_ends,
            reference_ends,
            linear_dvs,
        )
    except PropagationFailure as exc:
        return _failure(
            ConvergenceState.FAILED,
            FailureCause.INTEGRATION_FAILED,
            f"修正预算传播失败：{exc}",
            satellites=tuple(satellites),
            scale_length=scale_length,
            target_distance=distance_value,
            achieved_span=achieved_span,
            horizon=horizon_value,
            transfer_time=transfer_value,
        )

    return BoundedFormationDesign(
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message=f"多星有界编队设计完成，{n_satellites} 颗星",
        satellites=tuple(satellites),
        pairs=pairs,
        scale_length=scale_length,
        target_distance=distance_value,
        achieved_span=achieved_span,
        horizon=horizon_value,
        transfer_time=transfer_value,
        correction_budget=correction_budget,
    )


# ---------------------------------------------------------------------------
# 内部步骤
# ---------------------------------------------------------------------------


def _converged_members(
    family: TorusContinuationResult | Sequence[InvariantTorus],
) -> list[InvariantTorus]:
    """从族容器取出收敛成员，保持原有顺序。"""
    if isinstance(family, TorusContinuationResult):
        members = list(family.members)
    elif isinstance(family, Sequence):
        members = list(family)
    else:
        raise FormationError(
            f"环面族须为 TorusContinuationResult 或 InvariantTorus 序列，得到 {type(family)!r}"
        )
    return [member for member in members if member.status is ConvergenceState.CONVERGED]


def _seed_scale(orbit: Orbit, dynamics: DynamicsLike) -> float:
    """种子 DRO 的月心距尺度：一个周期内月心距离最小与最大值的均值。"""
    mu_value = getattr(dynamics.system, "mu", None)
    if mu_value is None:
        raise FormationError("远距离判据需要 CR3BP 质量比，当前动力学系统未提供 mu")
    mu = float(mu_value)
    moon = np.array([1.0 - mu, 0.0, 0.0])
    states = np.asarray(orbit.states, dtype=float)
    distances = np.linalg.norm(states[:, :3] - moon[None, :], axis=1)
    return float(0.5 * (distances.min() + distances.max()))


def _resolve_horizon(horizon: float | None, dynamics: DynamicsLike) -> float | None:
    """解析长时窗口长度，缺省换算 60 天，非法值返回 None。"""
    if horizon is not None:
        value = float(horizon)
        if not np.isfinite(value) or value <= 0.0:
            return None
        return value
    characteristic_time = getattr(dynamics.system, "characteristic_time", None)
    if characteristic_time is None or float(characteristic_time) <= 0.0:
        raise FormationError("缺省长时窗口需要系统特征时间，当前系统未设置")
    return DEFAULT_HORIZON_DAYS * 86400.0 / float(characteristic_time)


def _resolve_phases(phases: npt.ArrayLike | None, n: int) -> np.ndarray | None:
    """解析相位分布，缺省在 [0, 2 pi) 上均分。"""
    if phases is None:
        return np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    values = np.asarray(phases, dtype=float)
    if values.ndim != 1 or values.shape[0] != n or not np.all(np.isfinite(values)):
        return None
    return np.mod(values, 2.0 * np.pi)


def _resolve_transfer(
    transfer_time: float | None,
    node_times: npt.ArrayLike | None,
    t0: float,
    period: float,
) -> tuple[float, np.ndarray] | None:
    """解析总转移时间与节点时刻网格。"""
    if node_times is None:
        duration = (
            DEFAULT_TRANSFER_FRACTION * period if transfer_time is None else float(transfer_time)
        )
        if not np.isfinite(duration) or duration <= 0.0:
            return None
        return duration, np.array([t0, t0 + duration])
    grid = np.asarray(node_times, dtype=float)
    if grid.ndim != 1 or grid.shape[0] < 2 or not np.all(np.isfinite(grid)):
        return None
    if np.any(np.diff(grid) <= 0.0) or not math.isclose(grid[0], t0, rel_tol=1e-12, abs_tol=1e-12):
        return None
    duration = float(grid[-1] - grid[0])
    if duration <= 0.0:
        return None
    if transfer_time is not None and not math.isclose(
        float(transfer_time), duration, rel_tol=1e-12, abs_tol=1e-12
    ):
        return None
    return duration, grid


def _amplitude_span(members: Sequence[InvariantTorus]) -> float:
    """成员振幅跨度。"""
    amplitudes = [float(member.amplitude) for member in members]
    return float(max(amplitudes) - min(amplitudes))


def _select_members(
    members: Sequence[InvariantTorus],
    n: int,
    target_distance: float,
) -> tuple[list[InvariantTorus], float] | None:
    """按目标距离在族内挑 n 个成员，返回成员与振幅跨度。"""
    if len(members) < n:
        return None
    ordered = sorted(members, key=lambda member: float(member.amplitude))
    amplitudes = np.array([float(member.amplitude) for member in ordered])
    span = float(amplitudes[-1] - amplitudes[0])
    if span <= 0.0 or target_distance > span:
        return None
    targets = np.linspace(amplitudes[0], amplitudes[0] + target_distance, n)
    used: set[int] = set()
    chosen: list[InvariantTorus] = []
    for target in targets:
        for index in np.argsort(np.abs(amplitudes - target)):
            candidate = int(index)
            if candidate not in used:
                used.add(candidate)
                chosen.append(ordered[candidate])
                break
    chosen.sort(key=lambda member: float(member.amplitude))
    achieved = float(chosen[-1].amplitude) - float(chosen[0].amplitude)
    return chosen, achieved


def _propagate_state(
    orbit: Orbit, dynamics: DynamicsLike, t0: float, times: np.ndarray
) -> np.ndarray:
    """从种子轨道首点推进到给定时间网格。"""
    result = dynamics.propagate(
        np.asarray(orbit.states[0], dtype=float), (t0, float(times[-1])), t_eval=times
    )
    return np.asarray(result["states"], dtype=float)


def _resample_orbit(
    orbit: Orbit,
    dynamics: DynamicsLike,
    t0: float,
    t1: float,
    *,
    points: int,
) -> Orbit:
    """把种子轨道在给定窗口重采样成等间距状态表。"""
    grid = np.linspace(t0, t1, points)
    states = _propagate_state(orbit, dynamics, t0, grid)
    resampled = Orbit(states=states, times=grid, system=orbit.system)
    resampled.period = orbit.period
    return resampled


def _strobe_distance(
    dynamics: DynamicsLike,
    state: np.ndarray,
    start_time: float,
    reference: TorusReference,
    member: InvariantTorus,
    horizon: float,
) -> float:
    """从插入到达状态出发，长时窗口内频闪落点到承载环面的最大距离。

    窗口内没有晚于到达时刻的频闪点时返回 NaN：没有落点就没有定义级读
    数，不能用零表示通过。
    """
    period = reference.period
    first = int(np.ceil((start_time - reference.epoch) / period - 1e-9))
    last = int(np.floor(horizon / period + 1e-9))
    if first > last:
        return math.nan
    steps = np.arange(first, last + 1)
    strobe_times = reference.epoch + steps * period
    result = dynamics.propagate(
        np.asarray(state, dtype=float), (start_time, float(strobe_times[-1])), t_eval=strobe_times
    )
    states = np.asarray(result["states"], dtype=float)
    phases = reference.phase + steps * float(member.rotation_number)
    expected = evaluate_torus_curve(member.curve_states, phases)
    return float(np.max(np.linalg.norm(states - expected, axis=1)))


def _node_positions(
    reference: TorusReference,
    transfer_target: TargetOrbit,
    t0: float,
    node_grid: np.ndarray,
    transfer_orbit: Orbit,
    dynamics: DynamicsLike,
) -> np.ndarray | MultiImpulseSolution:
    """构造相对种子轨道的插入节点位置。

    首节点取种子轨道上的零相对位置，末节点取目标环面点在末时刻相对
    种子轨道的位置。只有首末两点时直接返回这对节点，中间节点存在时
    先解两脉冲线性转移，再取线性轨迹在中间时刻的采样点。线性转移不
    收敛时返回该解，由调用方带出真实状态与原因码。
    """
    final_time = float(node_grid[-1])
    target_state = reference.state_at(final_time)
    final_offset = target_state[:3] - transfer_target.state_at(final_time)[:3]
    nodes = np.empty((node_grid.shape[0], 3))
    nodes[0] = 0.0
    nodes[-1] = final_offset
    if node_grid.shape[0] == 2:
        return nodes
    base = multi_impulse_relative(
        transfer_orbit,
        np.vstack([np.zeros(3), final_offset]),
        np.array([t0, final_time]),
        dynamics,
    )
    if base.status is not ConvergenceState.CONVERGED:
        return base
    for index in range(1, node_grid.shape[0] - 1):
        nodes[index] = base.state_at(float(node_grid[index]))[:3]
    return nodes


def _correct_segments(
    relative: RelativeDynamics,
    linear: MultiImpulseSolution,
    nodes: np.ndarray,
    node_grid: np.ndarray,
    final_relative_velocity: np.ndarray,
    tolerance: float,
    max_iterations: int,
) -> tuple[list[RelativeManeuver], float, float, float] | _CorrectionFailure:
    """逐段用 Encke 传播做有限差分打靶修正。

    每段以线性解的段初速度为初值，把段末相对位置命中下一节点。首节点
    的相对速度为零，出发脉冲就是修正后的段初速度。末节点的目标不是
    相对静止，而是目标环面点相对种子轨道的速度，到达脉冲按这个速度
    计算，使到达状态落在环面上。
    """
    segment_count = node_grid.shape[0] - 1
    v_plus = np.empty((segment_count, 3))
    v_minus = np.zeros((segment_count, 3))
    linear_residual = 0.0
    correction_residual = 0.0

    def propagate_segment(start: np.ndarray, velocity: np.ndarray, index: int) -> np.ndarray:
        _, states = relative.propagate_nonlinear(
            np.concatenate([start, velocity]),
            (float(node_grid[index]), float(node_grid[index + 1])),
            method="encke",
        )
        return states[-1]

    for index in range(segment_count):
        start = nodes[index]
        target = nodes[index + 1]
        velocity = linear.state_at(float(node_grid[index]))[3:].copy()
        final = propagate_segment(start, velocity, index)
        if not np.all(np.isfinite(final)):
            return _CorrectionFailure(
                ConvergenceState.DIVERGED,
                FailureCause.DIVERGENCE_DETECTED,
                f"第 {index} 段的 Encke 传播出现非有限状态",
            )
        residual = float(np.linalg.norm(final[:3] - target))
        linear_residual = max(linear_residual, residual)
        for _ in range(max_iterations):
            residual = float(np.linalg.norm(final[:3] - target))
            if residual <= tolerance:
                break
            jacobian = np.empty((3, 3))
            step = 1e-7 * max(1.0, float(np.linalg.norm(velocity)))
            for column in range(3):
                perturbation = np.zeros(3)
                perturbation[column] = step
                shifted = propagate_segment(start, velocity + perturbation, index)
                jacobian[:, column] = (shifted[:3] - final[:3]) / step
            try:
                update = np.linalg.solve(jacobian, -(final[:3] - target))
            except np.linalg.LinAlgError:
                return _CorrectionFailure(
                    ConvergenceState.FAILED,
                    FailureCause.SINGULAR_JACOBIAN,
                    f"第 {index} 段的相对 STM 位置-速度块奇异",
                )
            velocity = velocity + update
            final = propagate_segment(start, velocity, index)
            if not np.all(np.isfinite(final)):
                return _CorrectionFailure(
                    ConvergenceState.DIVERGED,
                    FailureCause.DIVERGENCE_DETECTED,
                    f"第 {index} 段的 Encke 传播出现非有限状态",
                )
        else:
            residual = float(np.linalg.norm(final[:3] - target))
            if not np.isfinite(residual) or residual > tolerance:
                return _CorrectionFailure(
                    ConvergenceState.MAX_ITERATIONS,
                    FailureCause.MAX_ITERATIONS_REACHED,
                    f"Encke 差分修正在 {max_iterations} 次迭代内未收敛",
                )
        v_plus[index] = velocity
        v_minus[index] = final[3:]
        correction_residual = max(correction_residual, float(np.linalg.norm(final[:3] - target)))

    if not (np.all(np.isfinite(v_plus)) and np.all(np.isfinite(v_minus))):
        return _CorrectionFailure(
            ConvergenceState.DIVERGED,
            FailureCause.DIVERGENCE_DETECTED,
            "差分修正的速度出现非有限值",
        )
    impulses = np.empty((segment_count + 1, 3))
    impulses[0] = v_plus[0]
    for index in range(1, segment_count):
        impulses[index] = v_plus[index] - v_minus[index - 1]
    impulses[-1] = np.asarray(final_relative_velocity, dtype=float) - v_minus[-1]
    maneuvers = [
        RelativeManeuver(t=float(node_grid[index]), dv=impulses[index].copy())
        for index in range(impulses.shape[0])
    ]
    total_dv = float(np.sum(np.linalg.norm(impulses, axis=1)))
    return maneuvers, total_dv, linear_residual, correction_residual


def _with_arrival_velocity(
    maneuvers: Sequence[RelativeManeuver], final_relative_velocity: np.ndarray
) -> tuple[RelativeManeuver, ...]:
    """把线性解的末脉冲补齐到目标环面点的相对速度。

    多脉冲线性解的末脉冲把相对速度清零，而环面点在相对种子轨道的会合
    系里不是静止的，需再加上目标相对速度才构成完整到达脉冲。
    """
    last = maneuvers[-1]
    return (
        *maneuvers[:-1],
        RelativeManeuver(t=last.t, dv=last.dv + np.asarray(final_relative_velocity, dtype=float)),
    )


def _replay_absolute(
    orbit: Orbit,
    dynamics: DynamicsLike,
    t0: float,
    end_time: float,
    maneuvers: Sequence[RelativeManeuver],
) -> np.ndarray:
    """按脉冲序列在绝对动力学下重新传播到给定末端时刻。

    maneuvers 的末脉冲须是完整到达脉冲，修正后的解已含目标相对速度，
    线性解经 :func:`_with_arrival_velocity` 补齐后再传入。
    """
    state = np.asarray(orbit.states[0], dtype=float).copy()
    state[3:] = state[3:] + maneuvers[0].dv
    previous = t0
    for index in range(1, len(maneuvers)):
        node_time = float(maneuvers[index].t)
        if node_time > end_time:
            break
        if node_time > previous:
            state = np.asarray(
                dynamics.propagate(state, (previous, node_time), t_eval=np.array([node_time]))[
                    "states"
                ][-1],
                dtype=float,
            )
            previous = node_time
        state[3:] = state[3:] + maneuvers[index].dv
    if previous < end_time:
        state = np.asarray(
            dynamics.propagate(state, (previous, end_time), t_eval=np.array([end_time]))["states"][
                -1
            ],
            dtype=float,
        )
    return state


def _pair_statistics(
    satellites: Sequence[FormationSatellite], scale_length: float, start_time: float
) -> tuple[FormationPair, ...]:
    """插入到达之后的名义环面轨迹上的星对距离包络、解析界与档位。"""
    pairs: list[FormationPair] = []
    for first in range(len(satellites)):
        for second in range(first + 1, len(satellites)):
            left = satellites[first]
            right = satellites[second]
            mask = left.reference_times >= start_time
            distances = np.linalg.norm(
                left.reference_states[mask, :3] - right.reference_states[mask, :3], axis=1
            )
            maximum = float(distances.max())
            pairs.append(
                FormationPair(
                    first=left.index,
                    second=right.index,
                    min_distance=float(distances.min()),
                    max_distance=maximum,
                    analytic_bound=left.tube_radius + right.tube_radius,
                    distance_ratio=maximum / scale_length,
                    tier=relative_distance_tier(maximum / scale_length),
                )
            )
    return tuple(pairs)


def _correction_budget(
    orbit: Orbit,
    dynamics: DynamicsLike,
    t0: float,
    horizon: float,
    period: float,
    uncorrected_ends: Sequence[np.ndarray],
    reference_ends: Sequence[np.ndarray],
    insertion_dvs: Sequence[float],
) -> float:
    """线性解长时偏差折算的修正脉冲占插入总脉冲的比例。"""
    if not uncorrected_ends:
        return 0.0
    window = min(period, horizon)
    budget_orbit = _resample_orbit(
        orbit,
        dynamics,
        t0,
        t0 + horizon,
        points=max(64, int(_BUDGET_SAMPLES_PER_PERIOD * horizon / period) + 1),
    )
    relative = RelativeDynamics(TargetOrbit(budget_orbit), dynamics)
    _, _, stms = relative.propagate_with_stm(np.zeros(6), (t0 + horizon - window, t0 + horizon))
    phi_rv = stms[-1][:3, 3:]
    ratios: list[float] = []
    for end, reference_end, insertion_dv in zip(
        uncorrected_ends, reference_ends, insertion_dvs, strict=True
    ):
        if insertion_dv <= 0.0:
            continue
        delta = end[:3] - reference_end[:3]
        correction, *_ = np.linalg.lstsq(phi_rv, delta, rcond=None)
        ratios.append(float(np.linalg.norm(correction)) / insertion_dv)
    return float(max(ratios)) if ratios else 0.0


def _failure(
    status: ConvergenceState,
    cause: FailureCause,
    message: str,
    **fields: Any,
) -> BoundedFormationDesign:
    """构造结构化失败结果。"""
    return BoundedFormationDesign(status=status, cause=cause, message=message, **fields)
