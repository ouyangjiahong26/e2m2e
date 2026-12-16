"""环面族的伪弧长延拓（#842 第二阶段）。

以收敛的不变环面为种子，沿环面族行走：每步在族切向上做欧拉预测，
把构造系统的振幅约束行替换为伪弧长约束（未知量在切向上的投影偏离
参考点一个步长），复用 construction 的同一份高斯牛顿内核与结果收尾
求解修正量。族切向取删除参数行后的最小右奇异向量：慢相位与流截面
规范行把非族零方向抬出最小奇异子空间，面内规范行固定平面双中心对
种子从属的面内振幅方向，谱隙判定确认唯一族方向。

自由变量与闭合残差同周期轨道 PAL（solver/continuation.py）不同，
不共用其内核，只对照欧拉预测、切向同向与失败缩步的结构。不改动
solver/continuation.py 与 Rust pal_core。
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING

import numpy as np

from e2m2e.algorithm.torus.construction import (
    _OVERSAMPLE,
    InvariantTorus,
    TorusError,
    _amplitude_monitor,
    _ArcLength,
    _center_directions,
    _finalize_result,
    _initial_curve,
    _interpolation_matrix,
    _interpolation_row,
    _jacobian,
    _make_in_plane_gauge,
    _newton,
    _Outcome,
    _Problem,
    _strobe_images,
    _wrap_angle,
)
from e2m2e.data.types.orbit import Orbit
from e2m2e.exceptions import E2M2EError
from e2m2e.status import ConvergenceState, FailureCause, ResultStatus

from .amplitude import CurveAmplitudeMetric, CurveMaxMetric

if TYPE_CHECKING:
    from e2m2e.algorithm.dynamics import CR3BPDynamics

#: 族切向谱隙判定：次小奇异值至少是最小奇异值的该倍数，才认唯一族方向。
_TANGENT_GAP_FACTOR = 10.0

#: 共振流规范触发阈值：k·rho 的旋转因子弦长低于此值时，k 阶流模式是
#: 不变性块的近零方向（rho = m/k·2 pi 处精确零化，其整数倍同样回卷），
#: 须加规范行移出最小奇异子空间，否则族切向谱隙消失（3:8 穿越处 8
#: 与 16、24、32 阶弦长 0.003 至 0.012）。高阶误触发的代价只是把曲线
#: 偏离中量级约 1e-13 的该阶流分量固定为零，可忽略。DRO 面内族种子处
#: 触发 13 阶（距 5:13 共振 5.9e-4 rad，弦长 7.6e-3），无害。
_RESONANCE_GAUGE_TOL = 2e-2

#: 步长放大触发迭代数上限（不超过则下一步放大）与缩小触发下限。
_STEP_GROW_AT = 5
_STEP_SHRINK_AT = 12
_STEP_GROW_FACTOR = 1.25

#: 共振跃步的尝试步长（从大到小）：谱隙失败发生在共振碎裂带内时，
#: 按末切向跃过 KAM 间隙，落点仍须通过同容差牛顿修正。步长显著超
#: 出常规 max_step，只在共振模式激活的成员上使用。
_RESONANCE_LEAP_STEPS = (4e-2, 2e-2, 1e-2, 5e-3)

__all__ = [
    "TorusContinuationResult",
    "continue_invariant_torus",
]


@dataclass(frozen=True)
class TorusContinuationResult:
    """环面族延拓结果：状态三元组加沿途已接受成员。

    Attributes:
        status: 收敛状态（CAUSE_STATUS 约定）。
        cause: 失败原因码，收敛时为 NONE。
        message: 结局说明。
        members: 沿途已接受成员（总含传入种子）。失败时保留全部已接
            受成员，不追加失败点。
    """

    status: ConvergenceState
    cause: FailureCause
    message: str
    members: tuple[InvariantTorus, ...]

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)
        if not self.members:
            raise ValueError("members 不能为空")


def _resonance_modes(rho: float, n_points: int) -> tuple[int, ...]:
    """检测 rho 贴近 m/k·2 pi 的共振模式（k 从 2 到网格带边）。

    rho 精确落在共振上时该模式及其整数倍的流分量都是不变性块的精确
    零方向（k·rho 与 j·k·rho 同时回卷），贴近时为近零方向、逐个顶替
    成为次小奇异方向。穿越低阶共振（如 3:8）必须约束全部命中模式才
    能保住唯一族切向。自然构造不调用（共振流规范只在延拓走行中激
    活）。
    """
    band = n_points // 2

    def chord(mode: int) -> float:
        angle = (mode * rho) % (2.0 * np.pi)
        return 2.0 * abs(math.sin(min(angle, 2.0 * np.pi - angle) / 2.0))

    return tuple(mode for mode in range(2, band + 1) if chord(mode) < _RESONANCE_GAUGE_TOL)


def _family_tangent(problem: _Problem, q: np.ndarray) -> np.ndarray:
    """当前点的族切向：删除参数行后的最小右奇异向量。

    谱隙不足（次小奇异值不足最小值的 _TANGENT_GAP_FACTOR 倍）或
    SVD 非有限时确定性报错，由调用方翻译为 SINGULAR_JACOBIAN 部分
    族。频闪传播失败以 E2M2EError 形式原样抛出，由调用方翻译为
    INTEGRATION_FAILED。
    """
    n = problem.n
    curve = q[: 6 * n].reshape(n, 6)
    _, stms = _strobe_images(
        problem.dynamics, problem.interp @ curve, problem.strobe_period, with_stm=True
    )
    assert stms is not None
    jac = _jacobian(problem, q, stms)
    reduced = np.delete(jac, 6 * problem.m, axis=0)
    _, singular, right_t = np.linalg.svd(reduced, full_matrices=False)
    if not np.all(np.isfinite(singular)) or not np.all(np.isfinite(right_t)):
        raise TorusError("族切向 SVD 出现非有限值")
    if singular[-2] < _TANGENT_GAP_FACTOR * singular[-1]:
        raise TorusError(
            f"族切向谱隙不足（sigma_(-2)={singular[-2]:.3e} < "
            f"{_TANGENT_GAP_FACTOR:g}×sigma_(-1)={singular[-1]:.3e}），族方向不唯一"
        )
    return right_t.T[:, -1]


def continue_invariant_torus(
    seed: InvariantTorus,
    orbit: Orbit,
    *,
    target_rotation_number: float | None = None,
    target_amplitude: float | None = None,
    target_mean_amplitude: float | None = None,
    amplitude_metric: CurveAmplitudeMetric | None = None,
    max_metric: CurveMaxMetric | None = None,
    dynamics: CR3BPDynamics | None = None,
    tolerance: float = 1e-9,
    max_iterations: int = 50,
    initial_step: float = 1e-3,
    min_step: float = 1e-5,
    max_step: float = 5e-3,
    max_members: int = 200,
) -> TorusContinuationResult:
    """沿环面族做伪弧长延拓，生成相邻收敛成员。

    首步方向按法向振幅增长定向（曲线偏离种子轨道的方向），此后各步
    切向与上一步同向，跨折叠不重新定向。目标旋转数按连续未取模的
    求解值判定，避免 2 pi 卷绕造成假跨越。振幅同伦不重跑：直接从收
    敛种子出发，振幅只作监控量。

    Args:
        seed: 收敛的不变环面（status 须为 CONVERGED）。
        orbit: 种子周期轨道，周期须与 seed.strobe_period 一致。
        target_rotation_number: 目标旋转数（rad，(0, 2 pi) 内且不同于种
            子旋转数）。None 时生成满 max_members 个成员即成功。
        target_amplitude: 目标最大法向振幅（月球距离单位）。到达第一个
            振幅不低于该值的收敛成员即成功。种子已达目标时直接返回种子。
            None 时不按振幅判定。
        target_mean_amplitude: 目标平均振幅（月球距离单位）。到达第一个
            平均振幅不低于该值的收敛成员即成功。种子已达目标时直接返回
            种子。None 时不按平均振幅判定。
        amplitude_metric: 可选的平均振幅度量，用于计算每个成员的平均
            振幅。None 时成员的平均振幅为 NaN。
        max_metric: 可选的最大偏离诊断回调。None 时沿用细网格最大偏离
            监控。
        dynamics: 地月 CR3BP 动力学，缺省用标准地月系统。
        tolerance: 每步牛顿修正的残差容差。
        max_iterations: 每步牛顿迭代上限。
        initial_step: 初始伪弧长步长。
        min_step: 最小步长，修正失败时逐次减半，仍失败则返回部分族。
        max_step: 最大步长，顺利步逐步放大不超过此值。
        max_members: 成员数上限（含种子）。

    Returns:
        :class:`TorusContinuationResult`，members 总含种子。

    Raises:
        TorusError: 种子未收敛、周期不一致、步长或成员数配置不合、
            目标旋转数非法等确定性输入错误。
    """
    from e2m2e.algorithm.dynamics import CR3BPDynamics
    from e2m2e.algorithm.family.orbits.walk import earth_moon_system

    if seed.status is not ConvergenceState.CONVERGED:
        raise TorusError(f"种子环面未收敛（{seed.status.value}），延拓要求收敛种子")
    if orbit.period is None or float(orbit.period) <= 0.0:
        raise TorusError("orbit.period 未设置或非正，无法核对频闪周期")
    if not math.isclose(float(orbit.period), seed.strobe_period, rel_tol=1e-12, abs_tol=0.0):
        raise TorusError(
            f"orbit.period（{float(orbit.period):.6f}）与 seed.strobe_period"
            f"（{seed.strobe_period:.6f}）不一致，须用构造种子的同一轨道"
        )
    if not (0.0 < min_step <= initial_step <= max_step):
        raise TorusError(
            f"步长须满足 0 < min_step <= initial_step <= max_step，"
            f"当前 {min_step:g}/{initial_step:g}/{max_step:g}"
        )
    if max_members < 2:
        raise TorusError(f"max_members 须不小于 2，当前 {max_members}")
    if max_iterations < 1:
        raise TorusError(f"max_iterations 须为正，当前 {max_iterations}")
    if target_rotation_number is not None:
        target = float(target_rotation_number)
        if not math.isfinite(target) or not 0.0 < target < 2.0 * math.pi:
            raise TorusError(
                f"target_rotation_number 须为 (0, 2 pi) 内的有限值，当前 {target_rotation_number}"
            )
        if target == seed.rotation_number:
            raise TorusError(f"target_rotation_number（{target:.6f}）与种子旋转数相同，无须延拓")
    else:
        target = None
    if amplitude_metric is not None and not math.isfinite(float(seed.mean_amplitude)):
        seed_mean, _ = amplitude_metric(seed.curve_states)
        seed = replace(seed, mean_amplitude=float(seed_mean))
    target_mean = None
    if target_mean_amplitude is not None:
        target_mean = float(target_mean_amplitude)
        if not math.isfinite(target_mean) or target_mean <= 0.0:
            raise TorusError(f"target_mean_amplitude 须为正有限值，当前 {target_mean_amplitude}")
        if (
            math.isfinite(float(seed.mean_amplitude))
            and target_mean <= float(seed.mean_amplitude) + tolerance
        ):
            return TorusContinuationResult(
                ConvergenceState.CONVERGED,
                FailureCause.NONE,
                f"种子平均振幅 {float(seed.mean_amplitude):.6f} 已达目标 "
                f"{target_mean:.6f}，无须延拓",
                (seed,),
            )
    if target_amplitude is not None:
        target_amp = float(target_amplitude)
        if not math.isfinite(target_amp) or target_amp <= 0.0:
            raise TorusError(f"target_amplitude 须为正有限值，当前 {target_amplitude}")
        if target_amp <= float(seed.amplitude):
            return TorusContinuationResult(
                ConvergenceState.CONVERGED,
                FailureCause.NONE,
                f"种子振幅 {float(seed.amplitude):.6f} 已达目标 {target_amp:.6f}，无须延拓",
                (seed,),
            )
    else:
        target_amp = None
    if dynamics is None:
        dynamics = CR3BPDynamics(earth_moon_system())

    state0 = np.asarray(orbit.states[0], dtype=float).copy()
    n_points = seed.curve_states.shape[0]
    flow = np.asarray(dynamics.equations_of_motion(0.0, state0), dtype=float)
    normal_center, other_center, unit_pairs = _center_directions(seed.monodromy, flow)
    center, in_plane_center = normal_center, other_center
    if other_center is not None and (
        abs(_wrap_angle(seed.multiplier_argument - other_center.alpha))
        < abs(_wrap_angle(seed.multiplier_argument - normal_center.alpha))
    ):
        # 延拓跟随种子的族：面内生长种子（growth_direction="in_plane" 构
        # 造）把两对中心对角色互换，规范与投影随所选对重建。
        center, in_plane_center = other_center, normal_center
    in_plane_gauge = _make_in_plane_gauge(center, in_plane_center, flow, n_points)
    _, projection, gauge = _initial_curve(state0, center, seed.amplitude, n_points)
    position_projection = projection[:3, :]
    os_count = _OVERSAMPLE * n_points
    os_phases = np.arange(os_count) * (2.0 * np.pi / os_count)
    interp = _interpolation_matrix(os_phases, n_points)
    fine_amplitude = _amplitude_monitor(state0, n_points, position_projection)

    q_ref = np.concatenate(
        [np.asarray(seed.curve_states, dtype=float).ravel(), [seed.rotation_number]]
    )
    _, phi_anchor = fine_amplitude(q_ref[: 6 * n_points].reshape(n_points, 6))
    problem = _Problem(
        state0=state0,
        amplitude=seed.amplitude,
        n=n_points,
        free_directions=max(0, unit_pairs - 1 - int(in_plane_gauge is not None)),
        m=os_count,
        strobe_period=seed.strobe_period,
        sin_phi=np.sin(os_phases),
        gauge=gauge,
        flow=flow,
        position_projection=position_projection,
        weights=_interpolation_row(phi_anchor, n_points),
        os_phases=os_phases,
        interp=interp,
        tolerance=tolerance,
        dynamics=dynamics,
        in_plane_gauge=in_plane_gauge,
        resonance_modes=_resonance_modes(seed.rotation_number, n_points),
        amplitude_metric=amplitude_metric,
        max_metric=max_metric,
    )
    members: list[InvariantTorus] = [seed]
    tangent: np.ndarray | None = None
    step = initial_step
    two_pi = 2.0 * math.pi

    def _target_reached(rho_now: float) -> bool:
        """连续旋转数沿实际行进方向走过目标的前向回绕距离即到达。

        连续值可越过 2 pi 继续累积，也可为负，不能与 (0, 2 pi) 内的目标直
        接比差。按行进方向取回绕前向距离比较，向上与向下两个方向各自
        处理，跨 2 pi 与跨 0 都不会漏判或提前触发。
        """
        if target is None:
            return False
        delta = rho_now - seed.rotation_number
        if delta >= 0.0:
            return (delta % two_pi) >= ((target - seed.rotation_number) % two_pi)
        return ((-delta) % two_pi) >= ((seed.rotation_number - target) % two_pi)

    def accept(outcome: _Outcome, arc_problem: _Problem) -> TorusContinuationResult | None:
        """接受收敛成员：收尾入列、刷新锚与共振模式、调步长、判目标。"""
        nonlocal q_ref, problem, step
        member = _finalize_result(
            arc_problem, outcome.q, outcome, center, seed.monodromy, fine_amplitude
        )
        members.append(member)
        q_ref = outcome.q
        _, new_anchor = fine_amplitude(q_ref[: 6 * n_points].reshape(n_points, 6))
        problem = replace(
            problem,
            weights=_interpolation_row(new_anchor, n_points),
            resonance_modes=_resonance_modes(float(q_ref[-1]), n_points),
        )
        if outcome.iterations <= _STEP_GROW_AT:
            step = min(step * _STEP_GROW_FACTOR, max_step)
        elif outcome.iterations >= _STEP_SHRINK_AT:
            step = max(step * 0.5, min_step)
        if target_amp is not None and float(member.amplitude) >= target_amp:
            return TorusContinuationResult(
                ConvergenceState.CONVERGED,
                FailureCause.NONE,
                f"到达目标振幅 {target_amp:.6f}，共 {len(members)} 个成员（含种子）",
                tuple(members),
            )
        if target_mean is not None and float(member.mean_amplitude) >= target_mean - tolerance:
            return TorusContinuationResult(
                ConvergenceState.CONVERGED,
                FailureCause.NONE,
                f"到达目标平均振幅 {target_mean:.6f}，共 {len(members)} 个成员（含种子）",
                tuple(members),
            )
        if _target_reached(float(q_ref[-1])):
            return TorusContinuationResult(
                ConvergenceState.CONVERGED,
                FailureCause.NONE,
                f"到达目标旋转数 {target:.6f} rad，共 {len(members)} 个成员（含种子）",
                tuple(members),
            )
        return None

    while len(members) < max_members:
        try:
            candidate = _family_tangent(problem, q_ref)
        except TorusError as error:
            if tangent is not None and problem.resonance_modes:
                # 已检测共振处的谱隙失败：不变曲线族在低阶共振的碎裂带
                # 内断开（KAM 间隙），按末切向以递减大步跃过间隙。落点
                # 仍须通过同容差的牛顿修正才是成员，不伪造穿越。
                for leap_step in _RESONANCE_LEAP_STEPS:
                    leap_problem = replace(
                        problem, arc_length=_ArcLength(q_ref, tangent, leap_step)
                    )
                    leap_outcome = _newton(
                        leap_problem, q_ref + leap_step * tangent, max_iterations
                    )
                    if leap_outcome.status is not ConvergenceState.CONVERGED:
                        continue
                    reached = accept(leap_outcome, leap_problem)
                    if reached is not None:
                        return reached
                    break
                else:
                    return TorusContinuationResult(
                        ConvergenceState.FAILED,
                        FailureCause.SINGULAR_JACOBIAN,
                        f"{error}。共振跃步（{_RESONANCE_LEAP_STEPS}）未找到对侧收"
                        f"敛成员，已接受 {len(members)} 个成员",
                        tuple(members),
                    )
                continue
            return TorusContinuationResult(
                ConvergenceState.FAILED,
                FailureCause.SINGULAR_JACOBIAN,
                f"{error}。已接受 {len(members)} 个成员",
                tuple(members),
            )
        except E2M2EError as error:
            return TorusContinuationResult(
                ConvergenceState.FAILED,
                FailureCause.INTEGRATION_FAILED,
                f"族切向求解的频闪传播失败：{error}。已接受 {len(members)} 个成员",
                tuple(members),
            )
        if tangent is None:
            normal_direction = np.concatenate([(seed.curve_states - state0).ravel(), [0.0]])
            if float(candidate @ normal_direction) < 0.0:
                candidate = -candidate
        elif float(candidate @ tangent) < 0.0:
            candidate = -candidate
        tangent = candidate

        while True:
            arc_problem = replace(problem, arc_length=_ArcLength(q_ref, tangent, step))
            outcome = _newton(arc_problem, q_ref + step * tangent, max_iterations)
            if outcome.status is ConvergenceState.CONVERGED:
                break
            if step <= min_step:
                if outcome.cause is FailureCause.INTEGRATION_FAILED:
                    return TorusContinuationResult(
                        ConvergenceState.FAILED,
                        FailureCause.INTEGRATION_FAILED,
                        f"最小步长 {min_step:.3e} 修正仍失败（频闪传播）：{outcome.message}。"
                        f"已接受 {len(members)} 个成员",
                        tuple(members),
                    )
                return TorusContinuationResult(
                    outcome.status,
                    outcome.cause,
                    f"最小步长 {min_step:.3e} 修正仍不收敛：{outcome.message}。"
                    f"已接受 {len(members)} 个成员",
                    tuple(members),
                )
            step = max(step * 0.5, min_step)

        reached = accept(outcome, arc_problem)
        if reached is not None:
            return reached

    if target is None and target_amp is None and target_mean is None:
        return TorusContinuationResult(
            ConvergenceState.CONVERGED,
            FailureCause.NONE,
            f"已沿族生成 {max_members} 个成员（含种子）",
            tuple(members),
        )
    goals: list[str] = []
    if target is not None:
        goals.append(f"目标旋转数 {target:.6f} rad")
    if target_amp is not None:
        goals.append(f"目标振幅 {target_amp:.6f}")
    if target_mean is not None:
        goals.append(f"目标平均振幅 {target_mean:.6f}")
    mean_note = ""
    if math.isfinite(float(members[-1].mean_amplitude)):
        mean_note = f"，达成平均振幅 {float(members[-1].mean_amplitude):.6f}"
    return TorusContinuationResult(
        ConvergenceState.MAX_ITERATIONS,
        FailureCause.MAX_ITERATIONS_REACHED,
        f"耗尽 {max_members} 个成员仍未到达{'、'.join(goals)}"
        f"（终止旋转数 {float(q_ref[-1]):.6f} rad，"
        f"达成振幅 {float(members[-1].amplitude):.6f}{mean_note}）",
        tuple(members),
    )
