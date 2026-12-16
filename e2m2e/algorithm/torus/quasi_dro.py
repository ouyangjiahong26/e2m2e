"""二维法向拟 DRO 的不变环面构造、延拓与采样（#947）。

以 2:1 DRO 为种子，构造研究级二维法向分支。这里的 ``w_z`` 是该研究
入口的最大法向偏离目标，不是公开拟 DRO 设计入口的切片平均法向振幅。
构造入口把环面相对种子的最大法向偏离固定为 ``w_z``，结果的
``InvariantTorus.amplitude`` 是达成的最大法向偏离。
``phase_z`` 是调用方的法向模态初相，与现有曲线相位的映射为
``phi = pi/2 - phase_z``。现有 ``phases`` 的相位 0 沿 ``_initial_curve``
的 gauge 方向取法向偏离峰值，物理 z 符号由中心特征向量的相位决定。
对本仓 2:1 DRO 种子，``phase_z=1.5 pi`` 落在物理 +z 峰值。

构造先按固定 1.25 倍阶梯做自适应同伦，某级失败时把振幅增量折半重试，
阶梯仍失败时从最后收敛成员接伪弧长延拓。网格密度须随目标振幅放大：
2:1 DRO 种子在 33 点目标 0.029 未收敛，通用固定阶梯构造的末迭代在
0.02647，新入口的自适应同伦停在约 0.025575，在 153 点与 161 点可由
自适应同伦或延拓到达 0.029，161 点是默认验收网格。
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING

import numpy as np

from e2m2e.algorithm.torus.construction import (
    _HOMOTOPY_START,
    _MIN_POINTS,
    CenterMultiplier,
    InvariantTorus,
    TorusError,
    _amplitude_monitor,
    _center_directions,
    _finalize_result,
    _initial_curve,
    _InPlaneGauge,
    _interpolation_matrix,
    _interpolation_row,
    _make_in_plane_gauge,
    _newton,
    _Outcome,
    _Problem,
    _wrap_angle,
    construct_invariant_torus,
    evaluate_torus_curve,
)
from e2m2e.algorithm.torus.continuation import (
    TorusContinuationResult,
    continue_invariant_torus,
)
from e2m2e.data.types.orbit import Orbit
from e2m2e.exceptions import E2M2EError
from e2m2e.status import ConvergenceState, FailureCause, ResultStatus

if TYPE_CHECKING:
    from e2m2e.algorithm.dynamics import CR3BPDynamics

__all__ = [
    "QuasiDroContinuationResult",
    "QuasiDroTrajectory",
    "construct_normal_quasi_dro",
    "continue_normal_quasi_dro",
    "evaluate_quasi_dro",
    "sample_normal_quasi_dro",
]

#: 自适应同伦的默认种子振幅（月球距离单位）。该振幅下现有二维构造在
#: 33 点及以上网格稳定收敛，作为向目标振幅逐级增大的热启动点。
_DEFAULT_SEED_AMPLITUDE = 0.024

#: 自适应同伦的初始振幅增量（月球距离单位）。
_DEFAULT_INCREMENT = 1e-3

#: 自适应同伦的逐级放大倍数。
_INCREMENT_GROWTH = 1.25

#: 增量折半下限：低于此值仍失败时交给伪弧长延拓。
_MIN_INCREMENT = 1e-6

#: 每个振幅阶梯级允许的锚点刷新次数（与自然构造相同）。
_ANCHOR_REFRESH = 3

#: 默认法向初相：调用方阴影规避算例取 1.5 pi。
_DEFAULT_PHASE_Z = 1.5 * math.pi


@dataclass(frozen=True)
class _Context:
    """构造系统的不可变上下文（与 construction 的 _Problem 同一套定义）。"""

    state0: np.ndarray
    period: float
    matrix: np.ndarray
    flow: np.ndarray
    n_points: int
    os_count: int
    os_phases: np.ndarray
    interp: np.ndarray
    center: CenterMultiplier
    in_plane_gauge: _InPlaneGauge | None
    gauge: np.ndarray
    position_projection: np.ndarray
    free_directions: int
    fine_amplitude: Callable[[np.ndarray], tuple[float, float]]
    dynamics: CR3BPDynamics
    tolerance: float
    max_iterations: int


@dataclass(frozen=True)
class QuasiDroContinuationResult:
    """二维法向拟 DRO 族的延拓结果：状态三元组与目标、达成振幅。

    Attributes:
        status: 收敛状态（CAUSE_STATUS 约定）。
        cause: 失败原因码，收敛时为 NONE。
        message: 结局说明。
        target_w_z: 目标最大法向偏离（月球距离单位），沿用本入口定义。
        achieved_w_z: 沿途成员的最大法向振幅（月球距离单位）。
        members: 沿途已接受成员（总含传入种子）。失败时保留全部已接
            受成员，不追加失败点。
    """

    status: ConvergenceState
    cause: FailureCause
    message: str
    target_w_z: float
    achieved_w_z: float
    members: tuple[InvariantTorus, ...]

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)
        if not self.members:
            raise ValueError("members 不能为空")


@dataclass(frozen=True)
class QuasiDroTrajectory:
    """从环面截面出发的轨迹采样：状态、时间、相位与法向几何。

    Attributes:
        status: 采样状态（CAUSE_STATUS 约定）。
        cause: 失败原因码，成功时为 NONE。
        message: 结局说明。
        states: 轨迹状态采样，形状 (n_samples, 6)。
        times: 采样时间（TU），从 0 到 n_periods 乘频闪周期。
        phases: 各采样点在现有曲线规范下的快相位（rad）。
        phase_z: 调用方法向模态初相（rad）。
        strobe_period: 频闪周期（TU）。
        normal_amplitude: 轨迹的最大法向偏离（max |z|，月球距离单位）。
            它不等于环面截面振幅，标定同时记录两者。
        lunar_distance_min: 轨迹到月心距离的最小值（月球距离单位）。
        lunar_distance_max: 轨迹到月心距离的最大值（月球距离单位）。
        normal_amplitude_km: 最大法向偏离换算物理长度（km），系统未定
            尺度时为 NaN。
        lunar_distance_min_km: 最小月心距换算物理长度（km）。
        lunar_distance_max_km: 最大月心距换算物理长度（km）。
    """

    status: ConvergenceState
    cause: FailureCause
    message: str
    states: np.ndarray
    times: np.ndarray
    phases: np.ndarray
    phase_z: float
    strobe_period: float
    normal_amplitude: float
    lunar_distance_min: float
    lunar_distance_max: float
    normal_amplitude_km: float
    lunar_distance_min_km: float
    lunar_distance_max_km: float

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)


def _setup_context(
    orbit: Orbit,
    dynamics: CR3BPDynamics,
    n_points: int,
    tolerance: float,
    max_iterations: int,
) -> _Context:
    """建立与 construction.construct_invariant_torus 同一套定义的求解上下文。"""
    from e2m2e.algorithm.family.resonant_branch import monodromy

    state0 = np.asarray(orbit.states[0], dtype=float).copy()
    period = float(orbit.period)  # type: ignore[arg-type]
    matrix = monodromy(dynamics, state0, period)
    flow = np.asarray(dynamics.equations_of_motion(0.0, state0), dtype=float)
    os_count = 2 * n_points
    os_phases = np.arange(os_count) * (2.0 * math.pi / os_count)
    interp = _interpolation_matrix(os_phases, n_points)
    center, in_plane_center, unit_pairs = _center_directions(matrix, flow)
    in_plane_gauge = _make_in_plane_gauge(center, in_plane_center, flow, n_points)
    _, projection, gauge = _initial_curve(state0, center, _HOMOTOPY_START, n_points)
    position_projection = projection[:3, :]
    free_directions = max(0, unit_pairs - 1 - int(in_plane_gauge is not None))
    return _Context(
        state0=state0,
        period=period,
        matrix=matrix,
        flow=flow,
        n_points=n_points,
        os_count=os_count,
        os_phases=os_phases,
        interp=interp,
        center=center,
        in_plane_gauge=in_plane_gauge,
        gauge=gauge,
        position_projection=position_projection,
        free_directions=free_directions,
        fine_amplitude=_amplitude_monitor(state0, n_points, position_projection),
        dynamics=dynamics,
        tolerance=tolerance,
        max_iterations=max_iterations,
    )


def _make_problem(context: _Context, amplitude: float, phi_star: float) -> _Problem:
    """按目标振幅与当前锚点相位组装牛顿系统。"""
    return _Problem(
        state0=context.state0,
        amplitude=amplitude,
        n=context.n_points,
        free_directions=context.free_directions,
        m=context.os_count,
        strobe_period=context.period,
        sin_phi=np.sin(context.os_phases),
        gauge=context.gauge,
        flow=context.flow,
        position_projection=context.position_projection,
        weights=_interpolation_row(phi_star, context.n_points),
        os_phases=context.os_phases,
        interp=context.interp,
        tolerance=context.tolerance,
        dynamics=context.dynamics,
        in_plane_gauge=context.in_plane_gauge,
    )


def _polish(
    context: _Context,
    q: np.ndarray,
    amplitude: float,
    phi_star: float,
) -> tuple[_Outcome, np.ndarray, float, _Problem]:
    """在给定振幅处求解并刷新锚点，返回结局、未知量、锚点与最后一次的求解系统。"""
    q = np.asarray(q, dtype=float).copy()
    star = float(phi_star)
    outcome: _Outcome | None = None
    problem: _Problem | None = None
    total_iterations = 0
    total_history: list[float] = []
    for _ in range(_ANCHOR_REFRESH):
        problem = _make_problem(context, amplitude, star)
        outcome = _newton(problem, q, context.max_iterations)
        total_iterations += outcome.iterations
        total_history.extend(outcome.history)
        q = outcome.q
        if outcome.status is not ConvergenceState.CONVERGED:
            return (
                replace(outcome, iterations=total_iterations, history=total_history),
                q,
                star,
                problem,
            )
        curve = q[: 6 * context.n_points].reshape(context.n_points, 6)
        _, new_star = context.fine_amplitude(curve)
        if abs(_wrap_angle(new_star - star)) <= 2.0 * math.pi / (8 * context.n_points):
            return (
                replace(outcome, iterations=total_iterations, history=total_history),
                q,
                star,
                problem,
            )
        star = new_star
    assert outcome is not None and problem is not None
    return (
        replace(outcome, iterations=total_iterations, history=total_history),
        q,
        star,
        problem,
    )


def _failure_torus(
    orbit: Orbit,
    dynamics: CR3BPDynamics,
    n_points: int,
    message: str,
) -> InvariantTorus:
    """中心结构不可判时的确定性失败结果（与通用二维入口约定相同）。"""
    from e2m2e.algorithm.family.resonant_branch import monodromy

    state0 = np.asarray(orbit.states[0], dtype=float).copy()
    period = float(orbit.period)  # type: ignore[arg-type]
    matrix = monodromy(dynamics, state0, period)
    return InvariantTorus(
        status=ConvergenceState.FAILED,
        cause=FailureCause.INVALID_INPUT,
        message=message,
        curve_states=np.tile(state0, (n_points, 1)),
        phases=np.arange(n_points) * (2.0 * math.pi / n_points),
        rotation_number=0.0,
        strobe_period=period,
        second_period=float("nan"),
        second_period_days=None,
        amplitude=float("nan"),
        multiplier=complex("nan"),
        multiplier_argument=float("nan"),
        monodromy=matrix,
        invariance_residual=float("nan"),
        conjugacy_residual=float("nan"),
        newton_iterations=0,
        residual_history=[],
    )


def construct_normal_quasi_dro(
    orbit: Orbit,
    w_z: float,
    *,
    n_points: int = 161,
    dynamics: CR3BPDynamics | None = None,
    tolerance: float = 1e-9,
    max_iterations: int = 50,
    seed_amplitude: float = _DEFAULT_SEED_AMPLITUDE,
    initial_increment: float = _DEFAULT_INCREMENT,
) -> InvariantTorus:
    """构造 2:1 DRO 的二维法向拟 DRO 不变环面。

    以种子轨道邻域的法向中心对为生长方向，把环面相对种子的最大法向
    偏离固定为 ``w_z``。先以 ``seed_amplitude`` 热启动，再按固定 1.25 倍
    阶梯做自适应同伦，某级失败时把振幅增量折半重试。增量降到下限仍
    未到目标时，从最后收敛成员调用伪弧长延拓。``w_z`` 不大于
    ``seed_amplitude`` 时直接走通用二维构造。

    网格密度须随目标振幅放大。2:1 DRO 种子在 33 点目标 0.029 未收敛，
    通用固定阶梯构造的末迭代在 0.02647，新入口的自适应同伦停在约
    0.025575，在 153 点与 161 点可到达 0.029，161 点是默认验收网格。
    目标不可达时按状态三元组如实报告，不把未达容差的解标为收敛。

    Args:
        orbit: 带单圈周期真值的 2:1 DRO 周期轨道，只读取首点状态与周期。
        w_z: 目标最大法向偏离（月球距离单位）。公开 ``design_orbit`` 的
            ``quasi_dro_design`` 使用切片平均法向振幅，与本入口不是同一度量。
        n_points: 相位网格点数（奇数，不小于 9）。默认 161 是 0.029 的
            验收网格，更小的目标可用更密的网格。
        dynamics: 地月 CR3BP 动力学，缺省用标准地月系统。
        tolerance: 收敛容差：全部残差行的无穷范数上限。
        max_iterations: 每一振幅阶梯级的牛顿迭代上限。
        seed_amplitude: 自适应同伦的热启动振幅（月球距离单位）。
        initial_increment: 自适应同伦的初始振幅增量（月球距离单位）。

    Returns:
        :class:`InvariantTorus`，不可行或未收敛以状态三元组如实报告。

    Raises:
        TorusError: 周期未设、``w_z`` 非正、网格点数不合、增量为非正等
            确定性输入错误。中心结构不可判时以状态三元组拒绝。
    """
    from e2m2e.algorithm.dynamics import CR3BPDynamics
    from e2m2e.algorithm.family.orbits.walk import earth_moon_system

    if orbit.period is None or float(orbit.period) <= 0.0:
        raise TorusError("orbit.period 未设置或非正，须先给出单圈周期真值")
    if not math.isfinite(w_z) or w_z <= 0.0:
        raise TorusError(f"w_z 须为正有限值，当前 {w_z}")
    if n_points % 2 == 0 or n_points < _MIN_POINTS:
        raise TorusError(f"n_points 须为不小于 {_MIN_POINTS} 的奇数，当前 {n_points}")
    if not math.isfinite(seed_amplitude) or seed_amplitude <= 0.0:
        raise TorusError(f"seed_amplitude 须为正有限值，当前 {seed_amplitude}")
    if not math.isfinite(initial_increment) or initial_increment <= 0.0:
        raise TorusError(f"initial_increment 须为正有限值，当前 {initial_increment}")
    if max_iterations < 1:
        raise TorusError(f"max_iterations 须为正，当前 {max_iterations}")
    if dynamics is None:
        dynamics = CR3BPDynamics(earth_moon_system())

    if w_z <= seed_amplitude:
        return construct_invariant_torus(
            orbit,
            w_z,
            n_points=n_points,
            dynamics=dynamics,
            tolerance=tolerance,
            max_iterations=max_iterations,
        )

    try:
        context = _setup_context(orbit, dynamics, n_points, tolerance, max_iterations)
    except TorusError as error:
        return _failure_torus(orbit, dynamics, n_points, str(error))

    seed = construct_invariant_torus(
        orbit,
        seed_amplitude,
        n_points=n_points,
        dynamics=dynamics,
        tolerance=tolerance,
        max_iterations=max_iterations,
    )
    if seed.status is not ConvergenceState.CONVERGED:
        return seed

    q = np.concatenate([np.asarray(seed.curve_states, dtype=float).ravel(), [seed.rotation_number]])
    achieved = float(seed.amplitude)
    _, phi_star = context.fine_amplitude(np.asarray(seed.curve_states, dtype=float))
    delta = float(initial_increment)
    last_good: tuple[_Problem, np.ndarray, _Outcome, float, float] | None = None
    total_iterations = int(seed.newton_iterations)
    total_history = list(seed.residual_history)
    while achieved < w_z - 1e-12:
        next_amplitude = min(achieved + delta, w_z)
        outcome, q_try, phi_try, problem = _polish(context, q, next_amplitude, phi_star)
        total_iterations += outcome.iterations
        total_history.extend(outcome.history)
        if outcome.status is ConvergenceState.CONVERGED:
            achieved = next_amplitude
            q = q_try
            phi_star = phi_try
            last_good = (problem, q.copy(), outcome, achieved, phi_star)
            delta = min(delta * _INCREMENT_GROWTH, 0.25 * achieved)
        else:
            delta *= 0.5
            if delta < _MIN_INCREMENT:
                break

    if last_good is None:
        continuation = continue_normal_quasi_dro(
            seed,
            orbit,
            w_z,
            dynamics=dynamics,
            tolerance=tolerance,
            max_iterations=max_iterations,
        )
        if (
            continuation.status is ConvergenceState.CONVERGED
            and continuation.achieved_w_z >= w_z - 1e-12
        ):
            return continuation.members[-1]
        best = max(continuation.members, key=lambda member: float(member.amplitude))
        return replace(
            best,
            status=continuation.status,
            cause=continuation.cause,
            message=continuation.message,
        )

    problem, q_last, outcome_last, achieved_last, _ = last_good
    final_outcome = replace(outcome_last, iterations=total_iterations, history=total_history)
    torus = _finalize_result(
        problem, q_last, final_outcome, context.center, context.matrix, context.fine_amplitude
    )
    if achieved_last >= w_z - 1e-12:
        return torus

    continuation = continue_normal_quasi_dro(
        torus,
        orbit,
        w_z,
        dynamics=dynamics,
        tolerance=tolerance,
        max_iterations=max_iterations,
    )
    if (
        continuation.status is ConvergenceState.CONVERGED
        and continuation.achieved_w_z >= w_z - 1e-12
    ):
        return continuation.members[-1]
    best = max(continuation.members, key=lambda member: float(member.amplitude))
    return replace(
        best,
        status=continuation.status,
        cause=continuation.cause,
        message=continuation.message,
    )


def continue_normal_quasi_dro(
    seed: InvariantTorus,
    orbit: Orbit,
    target_w_z: float,
    *,
    dynamics: CR3BPDynamics | None = None,
    tolerance: float = 1e-9,
    max_iterations: int = 50,
    initial_step: float = 1e-3,
    min_step: float = 1e-7,
    max_step: float = 5e-3,
    max_members: int = 200,
) -> QuasiDroContinuationResult:
    """沿二维法向拟 DRO 族做伪弧长延拓，直到达成目标振幅。

    以收敛的二维环面为种子，沿族行走并接受收敛成员。第一个最大法向
    振幅不低于 ``target_w_z`` 的成员到达目标，其余参数与
    :func:`e2m2e.algorithm.torus.continue_invariant_torus` 同一套定义。

    Args:
        seed: 收敛的二维不变环面。
        orbit: 种子周期轨道，周期须与 ``seed.strobe_period`` 一致。
        target_w_z: 目标最大法向振幅（月球距离单位）。
        dynamics: 地月 CR3BP 动力学，缺省用标准地月系统。
        tolerance: 每步牛顿修正的残差容差。
        max_iterations: 每步牛顿迭代上限。
        initial_step: 初始伪弧长步长。
        min_step: 最小步长，修正失败时逐次减半，仍失败则返回部分族。
        max_step: 最大步长。
        max_members: 成员数上限（含种子）。

    Returns:
        :class:`QuasiDroContinuationResult`，members 总含种子。

    Raises:
        TorusError: 目标振幅非正、种子未收敛、周期不一致、步长或成员数
            配置不合等确定性输入错误。
    """
    if not math.isfinite(target_w_z) or target_w_z <= 0.0:
        raise TorusError(f"target_w_z 须为正有限值，当前 {target_w_z}")
    if seed.status is not ConvergenceState.CONVERGED:
        raise TorusError(f"种子环面未收敛（{seed.status.value}），延拓要求收敛种子")
    result: TorusContinuationResult = continue_invariant_torus(
        seed,
        orbit,
        target_amplitude=target_w_z,
        dynamics=dynamics,
        tolerance=tolerance,
        max_iterations=max_iterations,
        initial_step=initial_step,
        min_step=min_step,
        max_step=max_step,
        max_members=max_members,
    )
    achieved = max(float(member.amplitude) for member in result.members)
    return QuasiDroContinuationResult(
        status=result.status,
        cause=result.cause,
        message=result.message,
        target_w_z=float(target_w_z),
        achieved_w_z=achieved,
        members=result.members,
    )


def evaluate_quasi_dro(torus: InvariantTorus, phase_z: float) -> np.ndarray:
    """在调用方法向初相处求环面截面的状态。

    调用方相位 ``phase_z`` 与现有曲线相位的映射为 ``phi = pi/2 -
    phase_z``。现有 ``phases`` 的相位 0 沿 gauge 方向取法向偏离峰值，
    物理 z 符号由中心特征向量的相位决定。``phase_z`` 取 1.5 pi 时对应
    ``phi = pi``，即本仓 2:1 DRO 种子的物理 +z 峰值。

    Args:
        torus: 二维不变环面结果。
        phase_z: 调用方法向模态初相（rad）。

    Returns:
        形状 (6,) 的状态向量。

    Raises:
        TorusError: 曲线采样不是不小于 9 的奇数行网格。
    """
    phi = 0.5 * math.pi - float(phase_z)
    return evaluate_torus_curve(torus.curve_states, [phi])[0]


def sample_normal_quasi_dro(
    torus: InvariantTorus,
    orbit: Orbit,
    *,
    phase_z: float = _DEFAULT_PHASE_Z,
    n_periods: int = 10,
    dynamics: CR3BPDynamics | None = None,
    samples_per_period: int = 200,
) -> QuasiDroTrajectory:
    """从环面截面的调用方相位出发，采样给定频闪周期数的轨迹。

    起点由 :func:`evaluate_quasi_dro` 给出。轨迹按环面频闪周期传播，
    记录状态、时间、快相位、最大法向偏离与月心距范围。``normal_amplitude``
    是轨迹的瞬时 max |z|，与环面截面振幅 ``torus.amplitude`` 不是同一
    定义，标定同时记录两者。

    Args:
        torus: 收敛的二维不变环面结果。
        orbit: 种子周期轨道，周期须与 ``torus.strobe_period`` 一致。
        phase_z: 调用方法向模态初相（rad），默认 1.5 pi。
        n_periods: 采样的频闪周期数。
        dynamics: 地月 CR3BP 动力学，缺省用标准地月系统。
        samples_per_period: 每个频闪周期的采样点数。

    Returns:
        :class:`QuasiDroTrajectory`，传播失败时以状态三元组报告。

    Raises:
        TorusError: 环面未收敛、周期不一致、周期数或采样密度非正等确定
            性输入错误。
    """
    from e2m2e.algorithm.dynamics import CR3BPDynamics
    from e2m2e.algorithm.family.orbits.walk import earth_moon_system

    if torus.status is not ConvergenceState.CONVERGED:
        raise TorusError(f"环面未收敛（{torus.status.value}），采样要求收敛环面")
    if orbit.period is None or not math.isclose(
        float(orbit.period), float(torus.strobe_period), rel_tol=1e-12, abs_tol=0.0
    ):
        raise TorusError("orbit.period 与 torus.strobe_period 不一致，须用构造环面的同一轨道")
    if n_periods < 1:
        raise TorusError(f"n_periods 须为正，当前 {n_periods}")
    if samples_per_period < 1:
        raise TorusError(f"samples_per_period 须为正，当前 {samples_per_period}")
    if dynamics is None:
        dynamics = CR3BPDynamics(earth_moon_system())

    state = evaluate_quasi_dro(torus, phase_z)
    period = float(torus.strobe_period)
    count = n_periods * samples_per_period
    times = np.linspace(0.0, n_periods * period, count + 1)
    try:
        out = dynamics.propagate(state, (0.0, n_periods * period), t_eval=times)
    except E2M2EError as error:
        empty = np.empty((0, 6))
        return QuasiDroTrajectory(
            status=ConvergenceState.FAILED,
            cause=FailureCause.INTEGRATION_FAILED,
            message=f"采样传播失败：{error}",
            states=empty,
            times=np.empty(0),
            phases=np.empty(0),
            phase_z=float(phase_z),
            strobe_period=period,
            normal_amplitude=float("nan"),
            lunar_distance_min=float("nan"),
            lunar_distance_max=float("nan"),
            normal_amplitude_km=float("nan"),
            lunar_distance_min_km=float("nan"),
            lunar_distance_max_km=float("nan"),
        )
    states = np.asarray(out["states"], dtype=float)
    phi = 0.5 * math.pi - float(phase_z)
    phases = (phi + float(torus.rotation_number) * times / period) % (2.0 * math.pi)
    x_moon = 1.0 - float(dynamics.system.mu)
    distance = np.sqrt((states[:, 0] - x_moon) ** 2 + states[:, 1] ** 2 + states[:, 2] ** 2)
    normal = float(np.max(np.abs(states[:, 2])))
    distance_min = float(np.min(distance))
    distance_max = float(np.max(distance))
    characteristic_length = dynamics.system.characteristic_length
    scale = float(characteristic_length) if characteristic_length is not None else float("nan")
    return QuasiDroTrajectory(
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message=f"采样 {n_periods} 个频闪周期，初相 {float(phase_z):.6f} rad",
        states=states,
        times=times,
        phases=phases,
        phase_z=float(phase_z),
        strobe_period=period,
        normal_amplitude=normal,
        lunar_distance_min=distance_min,
        lunar_distance_max=distance_max,
        normal_amplitude_km=normal * scale,
        lunar_distance_min_km=distance_min * scale,
        lunar_distance_max_km=distance_max * scale,
    )
