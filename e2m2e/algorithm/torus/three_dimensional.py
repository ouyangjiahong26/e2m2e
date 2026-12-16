"""三维不变环面的频闪构造与双振幅族延拓（#884）。

在频闪截面（以种子周期轨道周期为间隔）上构造二维不变曲面：曲面用两个
相角参数化，网格形状为 N1 乘 N2，两条角方向都取奇数。未知量为网格采样
与两个旋转数，不变性条件在两倍过采样相位上求值，带限插值沿用一维构造
的单一份实现。方程组还包括两条平均振幅约束、两条相位参数化原点规范与
一条曲面沿种子流平移的截面规范。

曲面由两个中心乘子对张成：面内对（w_xy）与法向对（w_z）。面内平均振
幅取曲面偏离在面内中心平面内的位置分量范数的格点平均，法向平均振幅取
法向中心平面内的位置分量范数的格点平均。最大偏离只作诊断量。

构造目标大于 1e-3 时按振幅阶梯从小振幅热启动，逐级复用上一级解，避免
线性种子一次落到牛顿收敛域外。延拓只做振幅平面内的一维方向行走：固定
频闪周期，把两条振幅约束行换成方向约束与伪弧长行，复用同一份高斯牛顿
内核生成相邻收敛成员。完整三参数族扫描、种子成员维变化与 Floquet 分类
不在本模块范围内。

术语见 GLOSSARY.md 的拟周期不变环面一节。
"""

from __future__ import annotations

import math
import operator
import os
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING

import numpy as np

from e2m2e.algorithm.torus.construction import (
    _DIVERGENCE_LIMIT,
    _FINE_OVERSAMPLE,
    _MAX_LINE_SEARCH,
    _OVERSAMPLE,
    _STAGNATION_LIMIT,
    CenterMultiplier,
    TorusError,
    _center_multiplier,
    _interpolation_matrix,
    _Outcome,
    _unit_complex_pairs,
    _wrap_angle,
)
from e2m2e.algorithm.torus.continuation import (
    _STEP_GROW_AT,
    _STEP_GROW_FACTOR,
    _STEP_SHRINK_AT,
    _TANGENT_GAP_FACTOR,
)
from e2m2e.exceptions import E2M2EError
from e2m2e.status import ConvergenceState, FailureCause, ResultStatus

from .amplitude import SurfaceAmplitudeMetric, SurfaceMaxMetric

if TYPE_CHECKING:
    from e2m2e.algorithm.dynamics import CR3BPDynamics
    from e2m2e.data.types.orbit import Orbit

__all__ = [
    "InvariantTorus3D",
    "TorusContinuation3DResult",
    "conjugacy_residual_3d",
    "construct_invariant_torus_3d",
    "continue_invariant_torus_3d",
    "invariance_residual_3d",
    "torus3d_long_time_distance",
]

#: 网格最小点数：带限双角网格至少要分辨每条方向的 k=±1 主模，且须为奇数。
_MIN_POINTS_3D = 9

#: 批量传播的线程上限。Rust 积分释放 GIL，线程并行显著缩短构造时间。
#: 上限压低避免与 pytest-xdist 的进程并行叠加造成超订。
_PROPAGATION_THREADS = 8

#: 最近点相位搜索的粗扫描倍数（每格点再加密的相位数）。
_COARSE_OVERSAMPLE = 8

#: 二维最近点相位的牛顿加细次数。
_REFINE_ITERATIONS = 4

#: 振幅阶梯的起始量级与逐级放大倍数。三维线性种子在 1e-3 以内直接落入
#: 牛顿收敛域。更大目标从小振幅逐级热启动，避免一次大步修正落到域外。
#: 倍数取 1.5：三维双参数映射的曲率比一维小，级差可以比一维的 1.25 更陡。
_HOMOTOPY_START_3D = 1e-3
_HOMOTOPY_FACTOR_3D = 1.5


@dataclass(frozen=True)
class _CenterFrame:
    """一个中心乘子对张成的中心平面与振幅投影。

    Attributes:
        center: 中心乘子对。
        seed_a: 相位规范旋转后的特征向量实部，用于线性种子。
        seed_b: 相位规范旋转后的特征向量虚部，用于线性种子。
        amplitude_map: 面内或法向位置投影乘中心平面投影，形状 (3, 6)，
            把状态偏离映到该对的位置分量。
        gauge: 相位参数化原点的规范方向（位置单位向量）。
    """

    center: CenterMultiplier
    seed_a: np.ndarray
    seed_b: np.ndarray
    amplitude_map: np.ndarray
    gauge: np.ndarray


@dataclass
class InvariantTorus3D:
    """三维不变环面构造结果：状态三元组加二维曲面数据。

    Attributes:
        status: 收敛状态（CAUSE_STATUS 约定）。
        cause: 失败原因码，收敛时为 NONE。
        message: 结局说明。
        surface_states: 频闪截面二维不变曲面采样，形状 (N1, N2, 6)。
        phases_xy: 面内相角网格，0 到 2 pi 等间距（不含端点）。
        phases_z: 法向相角网格，0 到 2 pi 等间距（不含端点）。
        rotation_numbers: 两个旋转数（rad），按 (面内, 法向) 排列。
        strobe_period: 频闪周期（TU），固定为种子周期。
        second_periods: 两个第二周期 T·2 pi/rho（TU），按 (面内, 法向) 排列。
        second_period_days: 两个第二周期换算物理时间（天），系统未定尺度
            时为 None。
        mean_amplitudes: 两个平均振幅（月球距离单位），按 (面内, 法向)
            排列。
        max_deviations: 两个最大偏离诊断值（月球距离单位），按 (面内,
            法向) 排列。
        multiplier_arguments: 两个中心乘子辐角（rad），按 (面内, 法向)
            排列，是旋转数的零振幅极限。
        monodromy: 种子周期轨道的单值矩阵。
        invariance_residual: 不变性残差（曲面各格点频闪像落回旋转曲面的
            最大偏离）。
        conjugacy_residual: 共轭性残差（各格点相位推进与两个旋转数偏离
            的最大绝对值），收敛时随结果一并给出。
        newton_iterations: 牛顿迭代次数。
        residual_history: 逐次迭代的求解系统残差无穷范数（含振幅约束与规范行）。
    """

    status: ConvergenceState
    cause: FailureCause
    message: str
    surface_states: np.ndarray
    phases_xy: np.ndarray
    phases_z: np.ndarray
    rotation_numbers: tuple[float, float]
    strobe_period: float
    second_periods: tuple[float, float]
    second_period_days: tuple[float | None, float | None]
    mean_amplitudes: tuple[float, float]
    max_deviations: tuple[float, float]
    multiplier_arguments: tuple[float, float]
    monodromy: np.ndarray
    invariance_residual: float
    conjugacy_residual: float
    newton_iterations: int
    residual_history: list[float]

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)


@dataclass(frozen=True)
class TorusContinuation3DResult:
    """三维环面族延拓结果：状态三元组加沿途已接受成员。

    Attributes:
        status: 收敛状态（CAUSE_STATUS 约定）。
        cause: 失败原因码，收敛时为 NONE。
        message: 结局说明。
        members: 沿途已接受成员（总含传入种子）。失败时保留全部已接受
            成员，不追加失败点。
    """

    status: ConvergenceState
    cause: FailureCause
    message: str
    members: tuple[InvariantTorus3D, ...]

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)
        if not self.members:
            raise ValueError("members 不能为空")


@dataclass(frozen=True)
class _Continuation3D:
    """延拓上下文：方向约束与伪弧长行的参数。

    Attributes:
        direction: 归一化振幅增量方向 (delta w_xy, delta w_z)。
        reference: 上一步已接受成员的未知量。
        tangent: 族切向（单位化，含两个旋转数列）。
        step: 伪弧长步长。
    """

    direction: np.ndarray
    reference: np.ndarray
    tangent: np.ndarray
    step: float


@dataclass(frozen=True)
class _Problem3D:
    """三维牛顿系统的不可变上下文。"""

    state0: np.ndarray
    targets: np.ndarray
    n1: int
    n2: int
    m1: int
    m2: int
    strobe_period: float
    interp: np.ndarray
    os_phases1: np.ndarray
    os_phases2: np.ndarray
    frames: tuple[_CenterFrame, _CenterFrame]
    flow: np.ndarray
    tolerance: float
    dynamics: CR3BPDynamics
    continuation: _Continuation3D | None = None
    amplitude_metric: SurfaceAmplitudeMetric | None = None
    max_metric: SurfaceMaxMetric | None = None


def _center_frame(center: CenterMultiplier) -> _CenterFrame:
    """中心乘子对转中心平面基与位置振幅投影。

    中心平面基先把特征向量实部单位化，再把虚部对实部正交化，两列构成
    正交基，``basis @ basis.T`` 因此是中心平面的正交投影。复特征向量的
    实部一般不是单位向量，不先单位化会让振幅度量沿实部方向被压缩。

    相位规范方向取特征向量实部的位置分量，实部无位置支撑时取虚部。
    gauge 方向的选取与一维构造一致：特征向量绕规范方向旋转后，一阶
    正弦系数过零，线性种子在相位 0 处偏离峰值落在规范方向上。
    """
    a, b = center.a, center.b
    a_norm = float(np.linalg.norm(a))
    if a_norm < 1e-12:
        raise TorusError("中心乘子对特征向量实部为零，无法张成中心平面")
    a_unit = a / a_norm
    b_perp = b - float(b @ a_unit) * a_unit
    b_perp_norm = float(np.linalg.norm(b_perp))
    if b_perp_norm < 1e-12:
        raise TorusError("中心乘子对特征向量实部与虚部共线，无法张成中心平面")
    basis = np.column_stack([a_unit, b_perp / b_perp_norm])
    projector = basis @ basis.T
    position = a[:3] if float(np.linalg.norm(a[:3])) > 1e-8 else b[:3]
    position_norm = float(np.linalg.norm(position))
    if position_norm < 1e-12:
        raise TorusError("中心乘子对无位置分量，无法按位置振幅参数化")
    gauge = np.zeros(6)
    gauge[:3] = position / position_norm
    turn = math.atan2(-float(b @ gauge), float(a @ gauge))
    seed_a = a * math.cos(turn) - b * math.sin(turn)
    seed_b = a * math.sin(turn) + b * math.cos(turn)
    amplitude_map = projector[:3, :]
    if float(np.linalg.norm(amplitude_map)) < 1e-12:
        raise TorusError("中心乘子对的位置投影为零，无法定义平均振幅")
    return _CenterFrame(
        center=center,
        seed_a=seed_a,
        seed_b=seed_b,
        amplitude_map=amplitude_map,
        gauge=gauge,
    )


def _center_frames(matrix: np.ndarray, flow: np.ndarray) -> tuple[_CenterFrame, _CenterFrame]:
    """筛选恰好两个非平凡中心对，按 (面内, 法向) 返回中心平面。

    法向对取 z、vz 分量支撑较大的一对（平面种子的分块结构），另一对为
    面内对。候选数不为二时确定性报错，由构造入口翻译为 INVALID_INPUT
    状态三元组。
    """
    from e2m2e.algorithm.family.resonant_branch import classify_multiplier_pairs

    pairs = classify_multiplier_pairs(matrix, flow, flow)
    candidates = _unit_complex_pairs(pairs)
    if len(candidates) != 2:
        raise TorusError(f"三维不变环面须恰有两个非平凡单位模乘子对，当前 {len(candidates)} 个")
    centers = [_center_multiplier(pair) for pair in candidates]
    support = [
        max(
            float(np.linalg.norm(center.a[[2, 5]])),
            float(np.linalg.norm(center.b[[2, 5]])),
        )
        for center in centers
    ]
    if support[0] >= support[1]:
        normal, in_plane = centers[0], centers[1]
    else:
        normal, in_plane = centers[1], centers[0]
    return _center_frame(in_plane), _center_frame(normal)


def _strobe_images_3d(
    dynamics: CR3BPDynamics,
    states: np.ndarray,
    tau: float,
    *,
    with_stm: bool,
) -> tuple[np.ndarray, np.ndarray | None]:
    """把曲面各采样点传播一个频闪周期，返回终点状态与（可选）单值矩阵。

    Rust 积分路径释放 GIL，按点用线程池并行，终止状态的顺序与输入一致。
    各传播只读动力学参数，共享的 last_trajectory 与 last_stm 诊断字段不
    参与本模块计算。
    """

    def propagate(index: int) -> np.ndarray | tuple[np.ndarray, np.ndarray]:
        out = dynamics.propagate(states[index], (0.0, tau), t_eval=[tau], with_stm=with_stm)
        state = np.asarray(out["states"])[-1]
        if with_stm:
            return state, np.asarray(out["stm"])[-1]
        return state

    count = states.shape[0]
    workers = min(_PROPAGATION_THREADS, os.cpu_count() or 1, count)
    if workers <= 1:
        results = [propagate(index) for index in range(count)]
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(propagate, range(count)))
    if not with_stm:
        return np.asarray(results, dtype=float), None
    images = np.empty((count, 6))
    stms = np.empty((count, 6, 6))
    for index, (state, stm) in enumerate(results):
        images[index] = state
        stms[index] = stm
    return images, stms


def _mean_amplitudes(
    surface: np.ndarray,
    state0: np.ndarray,
    frames: tuple[_CenterFrame, _CenterFrame],
) -> tuple[tuple[float, float], tuple[float, float]]:
    """两条平均振幅与两条最大偏离诊断值。

    平均振幅取曲面偏离在对应中心平面内的位置分量范数的格点平均，最大
    偏离取同一分量的格点最大值。两个值都按 (面内, 法向) 排列。
    """
    deviation = surface - state0
    means: list[float] = []
    maxima: list[float] = []
    for frame in frames:
        radial = np.linalg.norm(deviation @ frame.amplitude_map.T, axis=-1)
        means.append(float(np.mean(radial)))
        maxima.append(float(np.max(radial)))
    return (means[0], means[1]), (maxima[0], maxima[1])


def _amplitude_rows(
    surface: np.ndarray,
    state0: np.ndarray,
    frames: tuple[_CenterFrame, _CenterFrame],
) -> tuple[tuple[float, float], tuple[np.ndarray, np.ndarray]]:
    """两条平均振幅值及其对未知量采样的梯度行。

    Returns:
        (values, rows)：values 为平均振幅，rows 为对曲面采样的导数行，
        形状均为 (格点数乘 6,)。奇异半径处梯度取零，避免除零。
    """
    deviation = surface - state0
    values: list[float] = []
    rows: list[np.ndarray] = []
    for frame in frames:
        radial = deviation @ frame.amplitude_map.T
        radii = np.linalg.norm(radial, axis=-1)
        values.append(float(np.mean(radii)))
        safe = np.where(radii > 1e-300, radii, 1.0)
        unit = radial / safe[:, None]
        rows.append(((unit @ frame.amplitude_map) / radii.shape[0]).ravel())
    return (float(values[0]), float(values[1])), (rows[0], rows[1])


def _surface_amplitude_rows(
    problem: _Problem3D, surface: np.ndarray
) -> tuple[tuple[float, float], tuple[np.ndarray, np.ndarray]]:
    """按问题配置返回两条平均振幅与梯度行。"""
    if problem.amplitude_metric is not None:
        return problem.amplitude_metric(surface)
    return _amplitude_rows(surface, problem.state0, problem.frames)


def _surface_mean_amplitudes(problem: _Problem3D, surface: np.ndarray) -> tuple[float, float]:
    """按问题配置返回两条平均振幅。"""
    if problem.amplitude_metric is not None:
        return problem.amplitude_metric(np.asarray(surface, dtype=float).reshape(-1, 6))[0]
    return _mean_amplitudes(surface, problem.state0, problem.frames)[0]


def _surface_max_deviations(problem: _Problem3D, surface: np.ndarray) -> tuple[float, float]:
    """按问题配置返回两条最大偏离诊断值。"""
    if problem.max_metric is not None:
        return problem.max_metric(surface)
    return _mean_amplitudes(surface, problem.state0, problem.frames)[1]


def _surface_values_2d(surface: np.ndarray, phases1: np.ndarray, phases2: np.ndarray) -> np.ndarray:
    """二维带限插值：在两个相角网格处求曲面采样。"""
    n1, n2 = surface.shape[0], surface.shape[1]
    interp1 = _interpolation_matrix(np.atleast_1d(phases1), n1)
    interp2 = _interpolation_matrix(np.atleast_1d(phases2), n2)
    return np.einsum("ka,abc,lb->klc", interp1, surface, interp2)


def _surface_derivatives_2d(
    surface: np.ndarray, phase1: float, phase2: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """二维带限插值在单个相位对处的曲面值与两个相位导数。"""
    n1, n2 = surface.shape[0], surface.shape[1]
    interp1 = _interpolation_matrix(np.array([phase1]), n1)
    interp2 = _interpolation_matrix(np.array([phase2]), n2)
    dinterp1 = _interpolation_matrix(np.array([phase1]), n1, derivative=True)
    dinterp2 = _interpolation_matrix(np.array([phase2]), n2, derivative=True)
    value = np.einsum("ka,abc,lb->klc", interp1, surface, interp2)[0, 0]
    d1 = np.einsum("ka,abc,lb->klc", dinterp1, surface, interp2)[0, 0]
    d2 = np.einsum("ka,abc,lb->klc", interp1, surface, dinterp2)[0, 0]
    return value, d1, d2


def _closest_phases_2d(surface: np.ndarray, point: np.ndarray) -> tuple[float, float]:
    """曲面上距 point 最近的相位对：粗扫描定初猜，牛顿加细。"""
    n1, n2 = surface.shape[0], surface.shape[1]
    coarse1 = np.arange(_COARSE_OVERSAMPLE * n1) * (2.0 * np.pi / (_COARSE_OVERSAMPLE * n1))
    coarse2 = np.arange(_COARSE_OVERSAMPLE * n2) * (2.0 * np.pi / (_COARSE_OVERSAMPLE * n2))
    values = _surface_values_2d(surface, coarse1, coarse2)
    difference = values - point[None, None, :]
    index = np.unravel_index(
        int(np.argmin(np.einsum("ijc,ijc->ij", difference, difference))),
        difference.shape[:2],
    )
    phase1 = float(coarse1[index[0]])
    phase2 = float(coarse2[index[1]])
    for _ in range(_REFINE_ITERATIONS):
        value, d1, d2 = _surface_derivatives_2d(surface, phase1, phase2)
        residual = value - point
        hessian = np.column_stack([d1, d2])
        gradient = hessian.T @ residual
        normal = hessian.T @ hessian
        try:
            step = np.linalg.solve(normal, -gradient)
        except np.linalg.LinAlgError:
            break
        if not np.all(np.isfinite(step)):
            break
        phase1 += float(step[0])
        phase2 += float(step[1])
    return phase1 % (2.0 * np.pi), phase2 % (2.0 * np.pi)


def _gauges(problem: _Problem3D, surface_on_oversampled: np.ndarray) -> tuple[float, float, float]:
    """三条规范行：两条相位参数化原点与一条沿种子流的截面规范。"""
    deviation = surface_on_oversampled - problem.state0
    gauge1 = deviation @ problem.frames[0].gauge
    gauge2 = deviation @ problem.frames[1].gauge
    weight = 2.0 / (problem.m1 * problem.m2)
    row1 = weight * float(
        np.sum(np.sin(problem.os_phases1)[:, None] * gauge1.reshape(problem.m1, problem.m2))
    )
    row2 = weight * float(
        np.sum(np.sin(problem.os_phases2)[None, :] * gauge2.reshape(problem.m1, problem.m2))
    )
    return row1, row2, float(np.mean(deviation @ problem.flow))


def _residual3d(problem: _Problem3D, q: np.ndarray, images: np.ndarray | None = None) -> np.ndarray:
    """三维牛顿系统残差：不变性配点、参数行与三条规范行。"""
    n = problem.n1 * problem.n2
    surface = q[: 6 * n].reshape(n, 6)
    rotation1, rotation2 = float(q[-2]), float(q[-1])
    surface_oversampled = problem.interp @ surface
    if images is None:
        images, _ = _strobe_images_3d(
            problem.dynamics, surface_oversampled, problem.strobe_period, with_stm=False
        )
    shift1 = _interpolation_matrix(problem.os_phases1 + rotation1, problem.n1)
    shift2 = _interpolation_matrix(problem.os_phases2 + rotation2, problem.n2)
    shifted = (np.kron(shift1, shift2) @ surface).ravel()
    invariance = images.ravel() - shifted
    amplitudes, _ = _surface_amplitude_rows(problem, surface)
    if problem.continuation is None:
        parameters = [
            amplitudes[0] - float(problem.targets[0]),
            amplitudes[1] - float(problem.targets[1]),
        ]
    else:
        continuation = problem.continuation
        reference = continuation.reference
        reference_surface = reference[: 6 * n].reshape(n, 6)
        reference_amplitudes, _ = _surface_amplitude_rows(problem, reference_surface)
        direction = continuation.direction
        parameters = [
            float(direction[1]) * (amplitudes[0] - reference_amplitudes[0])
            - float(direction[0]) * (amplitudes[1] - reference_amplitudes[1]),
            float((q - reference) @ continuation.tangent) - continuation.step,
        ]
    gauge_rows = _gauges(problem, surface_oversampled)
    return np.concatenate([invariance, parameters, gauge_rows])


def _jacobian3d(problem: _Problem3D, q: np.ndarray, stms: np.ndarray) -> np.ndarray:
    """三维牛顿系统雅可比：解析组装（传播 STM、带限插值）。"""
    n = problem.n1 * problem.n2
    m = problem.m1 * problem.m2
    surface = q[: 6 * n].reshape(n, 6)
    rotation1, rotation2 = float(q[-2]), float(q[-1])
    shift1 = _interpolation_matrix(problem.os_phases1 + rotation1, problem.n1)
    shift2 = _interpolation_matrix(problem.os_phases2 + rotation2, problem.n2)
    shift = np.kron(shift1, shift2)
    jacobian = np.zeros((6 * m + 5, 6 * n + 2))
    for index in range(m):
        jacobian[6 * index : 6 * index + 6, : 6 * n] = np.kron(
            problem.interp[index], stms[index]
        ) - np.kron(shift[index], np.eye(6))
    dshift1 = np.kron(
        _interpolation_matrix(problem.os_phases1 + rotation1, problem.n1, derivative=True),
        shift2,
    )
    dshift2 = np.kron(
        shift1,
        _interpolation_matrix(problem.os_phases2 + rotation2, problem.n2, derivative=True),
    )
    jacobian[: 6 * m, 6 * n] = -(dshift1 @ surface).ravel()
    jacobian[: 6 * m, 6 * n + 1] = -(dshift2 @ surface).ravel()
    _, amplitude_rows = _surface_amplitude_rows(problem, surface)
    if problem.continuation is None:
        jacobian[6 * m, : 6 * n] = amplitude_rows[0]
        jacobian[6 * m + 1, : 6 * n] = amplitude_rows[1]
    else:
        continuation = problem.continuation
        direction = continuation.direction
        jacobian[6 * m, : 6 * n] = (
            float(direction[1]) * amplitude_rows[0] - float(direction[0]) * amplitude_rows[1]
        )
        jacobian[6 * m + 1, :] = continuation.tangent
    weight1 = np.repeat(np.sin(problem.os_phases1), problem.m2)
    weight1 = (2.0 / (problem.m1 * problem.m2)) * weight1
    weight2 = np.tile(np.sin(problem.os_phases2), problem.m1)
    weight2 = (2.0 / (problem.m1 * problem.m2)) * weight2
    column1 = problem.interp.T @ weight1
    column2 = problem.interp.T @ weight2
    column_slice = problem.interp.T @ np.full(
        problem.m1 * problem.m2, 1.0 / (problem.m1 * problem.m2)
    )
    jacobian[6 * m + 2, : 6 * n] = np.outer(column1, problem.frames[0].gauge).ravel()
    jacobian[6 * m + 3, : 6 * n] = np.outer(column2, problem.frames[1].gauge).ravel()
    jacobian[6 * m + 4, : 6 * n] = np.outer(column_slice, problem.flow).ravel()
    return jacobian


def _newton3d(problem: _Problem3D, q0: np.ndarray, max_iterations: int) -> _Outcome:
    """高斯牛顿迭代加 Armijo 回溯线搜索（做法与一维构造相同）。

    迭代开始时一次传播同时给出状态与单值矩阵，残差与雅可比共用该次
    传播结果。线搜索的每次试探只做纯状态传播。所有残差行（不变性、振幅
    约束或弧长、规范）共同判定收敛。
    """
    n = problem.n1 * problem.n2
    q = q0.copy()
    history: list[float] = []
    residual: np.ndarray | None = None
    for iteration in range(1, max_iterations + 1):
        surface = q[: 6 * n].reshape(n, 6)
        try:
            images, stms = _strobe_images_3d(
                problem.dynamics,
                problem.interp @ surface,
                problem.strobe_period,
                with_stm=True,
            )
            if residual is None:
                residual = _residual3d(problem, q, images=images)
        except E2M2EError as error:
            return _Outcome(
                q,
                ConvergenceState.FAILED,
                FailureCause.INTEGRATION_FAILED,
                f"频闪传播失败：{error}",
                iteration - 1,
                history,
            )
        assert stms is not None
        norm = float(np.max(np.abs(residual)))
        history.append(norm)
        if norm <= problem.tolerance:
            return _Outcome(
                q,
                ConvergenceState.CONVERGED,
                FailureCause.NONE,
                f"求解系统残差 {norm:.2e} 达容差",
                iteration,
                history,
            )
        if norm > _DIVERGENCE_LIMIT:
            return _Outcome(
                q,
                ConvergenceState.DIVERGED,
                FailureCause.DIVERGENCE_DETECTED,
                f"残差发散到 {norm:.2e}",
                iteration,
                history,
            )
        if norm < _STAGNATION_LIMIT:
            return _Outcome(
                q,
                ConvergenceState.STAGNATED,
                FailureCause.STAGNATION_DETECTED,
                f"残差 {norm:.2e} 已低于积分噪声水平",
                iteration,
                history,
            )
        jacobian = _jacobian3d(problem, q, stms)
        left, singular, right_t = np.linalg.svd(jacobian, full_matrices=False)
        filter_ = np.where(singular > singular[0] * 1e-12, singular / (singular**2), 0.0)
        step = right_t.T @ (filter_ * (left.T @ (-residual)))
        base_square = float(residual @ residual)
        accepted = False
        for attempt in range(_MAX_LINE_SEARCH):
            factor = 0.5**attempt
            trial = q + factor * step
            usable = np.all(np.isfinite(trial))
            trial_residual = None
            if usable:
                try:
                    trial_residual = _residual3d(problem, trial)
                except E2M2EError:
                    trial_residual = None
            if (
                trial_residual is not None
                and float(trial_residual @ trial_residual) <= (1.0 - 1e-4 * factor) * base_square
            ):
                q = trial
                residual = trial_residual
                accepted = True
                break
        if not accepted:
            return _Outcome(
                q,
                ConvergenceState.STAGNATED,
                FailureCause.STAGNATION_DETECTED,
                f"回溯线搜索 {_MAX_LINE_SEARCH} 次折半未能充分下降残差（{norm:.2e}）",
                iteration,
                history,
            )
    assert residual is not None
    final = float(np.max(np.abs(residual)))
    if final <= problem.tolerance:
        return _Outcome(
            q,
            ConvergenceState.CONVERGED,
            FailureCause.NONE,
            f"求解系统残差 {final:.2e} 达容差",
            max_iterations,
            history,
        )
    return _Outcome(
        q,
        ConvergenceState.MAX_ITERATIONS,
        FailureCause.MAX_ITERATIONS_REACHED,
        f"达到迭代上限 {max_iterations}，残差 {history[-1]:.2e}",
        max_iterations,
        history,
    )


def _linear_surface(
    state0: np.ndarray,
    frames: tuple[_CenterFrame, _CenterFrame],
    amplitudes: tuple[float, float],
    n1: int,
    n2: int,
    amplitude_values: Callable[[np.ndarray], tuple[float, float]] | None = None,
) -> np.ndarray:
    """线性化种子曲面：两个中心模的叠加，振幅按目标平均振幅标定。

    两个中心平面的位置投影按主次近似正交（平面种子的分块结构），先按
    单位振幅组合算一次平均振幅，再按目标值缩放。位置投影为零的输入在
    中心平面构造阶段已拒绝。
    """
    phase1 = np.arange(n1) * (2.0 * np.pi / n1)
    phase2 = np.arange(n2) * (2.0 * np.pi / n2)
    frame1, frame2 = frames
    term1 = (
        np.cos(phase1)[:, None] * frame1.seed_a[None, :]
        - np.sin(phase1)[:, None] * frame1.seed_b[None, :]
    )
    term2 = (
        np.cos(phase2)[:, None] * frame2.seed_a[None, :]
        - np.sin(phase2)[:, None] * frame2.seed_b[None, :]
    )
    unit = state0[None, None, :] + term1[:, None, :] + term2[None, :, :]
    unit_means = (
        amplitude_values(unit)
        if amplitude_values is not None
        else _mean_amplitudes(unit, state0, frames)[0]
    )
    scales = [
        float(amplitudes[0]) / unit_means[0] if unit_means[0] > 1e-14 else 0.0,
        float(amplitudes[1]) / unit_means[1] if unit_means[1] > 1e-14 else 0.0,
    ]
    if scales[0] <= 0.0 or scales[1] <= 0.0:
        raise TorusError("线性种子曲面的平均振幅为零，无法按目标振幅标定")
    return state0[None, None, :] + scales[0] * term1[:, None, :] + scales[1] * term2[None, :, :]


def _period_days(period: float, dynamics: CR3BPDynamics) -> float | None:
    """TU 周期换算物理时间（天），系统未定尺度时返回 None。"""
    characteristic_time = getattr(dynamics.system, "characteristic_time", None)
    if characteristic_time is None or not math.isfinite(period):
        return None
    return float(period) * float(characteristic_time) / 86400.0


def _failure_result(
    state0: np.ndarray,
    strobe_period: float,
    monodromy: np.ndarray,
    n1: int,
    n2: int,
    message: str,
) -> InvariantTorus3D:
    """输入阶段的软失败结果：以状态三元组如实报告 INVALID_INPUT。"""
    return InvariantTorus3D(
        status=ConvergenceState.FAILED,
        cause=FailureCause.INVALID_INPUT,
        message=message,
        surface_states=np.tile(state0, (n1, n2, 1)),
        phases_xy=np.arange(n1) * (2.0 * np.pi / n1),
        phases_z=np.arange(n2) * (2.0 * np.pi / n2),
        rotation_numbers=(float("nan"), float("nan")),
        strobe_period=strobe_period,
        second_periods=(float("nan"), float("nan")),
        second_period_days=(None, None),
        mean_amplitudes=(float("nan"), float("nan")),
        max_deviations=(float("nan"), float("nan")),
        multiplier_arguments=(float("nan"), float("nan")),
        monodromy=monodromy,
        invariance_residual=float("nan"),
        conjugacy_residual=float("nan"),
        newton_iterations=0,
        residual_history=[],
    )


def _finalize_result(
    problem: _Problem3D,
    q: np.ndarray,
    outcome: _Outcome,
    frames: tuple[_CenterFrame, _CenterFrame],
    monodromy: np.ndarray,
) -> InvariantTorus3D:
    """构造与延拓共用的结果收尾：诊断、周期换算与结果组装。"""
    n1, n2 = problem.n1, problem.n2
    surface = q[: 6 * n1 * n2].reshape(n1, n2, 6).copy()
    raw_rotations = (float(q[-2]), float(q[-1]))
    converged = outcome.status is ConvergenceState.CONVERGED
    reported_rotations = (
        (raw_rotations[0] % (2.0 * np.pi), raw_rotations[1] % (2.0 * np.pi))
        if converged
        else raw_rotations
    )
    mean_amplitudes = _surface_mean_amplitudes(problem, surface)
    fine1 = np.arange(_FINE_OVERSAMPLE * n1) * (2.0 * np.pi / (_FINE_OVERSAMPLE * n1))
    fine2 = np.arange(_FINE_OVERSAMPLE * n2) * (2.0 * np.pi / (_FINE_OVERSAMPLE * n2))
    fine_surface = _surface_values_2d(surface, fine1, fine2)
    max_deviations = _surface_max_deviations(problem, fine_surface)
    try:
        invariance = invariance_residual_3d(
            surface,
            raw_rotations,
            problem.strobe_period,
            problem.dynamics,
        )
    except E2M2EError:
        invariance = float("nan")
    conjugacy = float("nan")
    if converged:
        try:
            conjugacy = conjugacy_residual_3d(
                surface,
                raw_rotations,
                problem.strobe_period,
                problem.dynamics,
            )
        except E2M2EError:
            conjugacy = float("nan")
    second_periods = tuple(
        problem.strobe_period * 2.0 * np.pi / rotation
        if math.isfinite(rotation) and rotation > 0.0
        else float("nan")
        for rotation in raw_rotations
    )
    second_period_days = tuple(
        _period_days(float(period), problem.dynamics) if math.isfinite(period) else None
        for period in second_periods
    )
    return InvariantTorus3D(
        status=outcome.status,
        cause=outcome.cause,
        message=outcome.message,
        surface_states=surface,
        phases_xy=np.arange(n1) * (2.0 * np.pi / n1),
        phases_z=np.arange(n2) * (2.0 * np.pi / n2),
        rotation_numbers=reported_rotations,
        strobe_period=problem.strobe_period,
        second_periods=(float(second_periods[0]), float(second_periods[1])),
        second_period_days=(second_period_days[0], second_period_days[1]),
        mean_amplitudes=mean_amplitudes,
        max_deviations=max_deviations,
        multiplier_arguments=(frames[0].center.alpha, frames[1].center.alpha),
        monodromy=monodromy,
        invariance_residual=invariance,
        conjugacy_residual=conjugacy,
        newton_iterations=outcome.iterations,
        residual_history=outcome.history,
    )


def _homotopy_scales(max_target: float) -> list[float]:
    """振幅阶梯的缩放系数序列，末项为 1。

    目标在起始量级以内时只有一级，不做热启动。更大目标从
    ``_HOMOTOPY_START_3D`` 起按倍数放大，末级正好等于目标振幅。
    """
    if max_target <= _HOMOTOPY_START_3D:
        return [1.0]
    start = _HOMOTOPY_START_3D / max_target
    scales = [start]
    value = start
    while value * _HOMOTOPY_FACTOR_3D < 1.0:
        value *= _HOMOTOPY_FACTOR_3D
        scales.append(value)
    scales.append(1.0)
    return scales


def _validate_grid(n_points: Sequence[int]) -> tuple[int, int]:
    """校验并展开二维网格点数。"""
    try:
        n1, n2 = operator.index(n_points[0]), operator.index(n_points[1])
    except (TypeError, IndexError) as error:
        raise TorusError(f"n_points 须为两个整数组成的序列，当前 {n_points!r}") from error
    for n in (n1, n2):
        if n % 2 == 0 or n < _MIN_POINTS_3D:
            raise TorusError(
                f"n_points 各方向须为不小于 {_MIN_POINTS_3D} 的奇数，当前 {n_points!r}"
            )
    return n1, n2


def _validate_amplitudes(amplitudes: Sequence[float]) -> tuple[float, float]:
    """校验两条目标平均振幅。"""
    try:
        first, second = float(amplitudes[0]), float(amplitudes[1])
    except (TypeError, IndexError, ValueError) as error:
        raise TorusError(f"amplitudes 须为两个数值组成的序列，当前 {amplitudes!r}") from error
    for value in (first, second):
        if not math.isfinite(value) or value <= 0.0:
            raise TorusError(f"两条振幅须为正有限值，当前 {amplitudes!r}")
    return first, second


def construct_invariant_torus_3d(
    orbit: Orbit,
    amplitudes: tuple[float, float],
    *,
    n_points: tuple[int, int] = (9, 9),
    dynamics: CR3BPDynamics | None = None,
    tolerance: float = 1e-9,
    max_iterations: int = 50,
    amplitude_metric: SurfaceAmplitudeMetric | None = None,
    max_metric: SurfaceMaxMetric | None = None,
) -> InvariantTorus3D:
    """在周期轨道邻域构造三维不变环面的频闪截面二维不变曲面。

    求解以种子周期为频闪周期的离散映射的不变曲面：未知量为两个相角
    网格上的曲面采样与两个旋转数，方程为两倍过采样相位上的不变性条件、
    两条平均振幅约束条件与三条规范条件。种子须恰有两个非平凡中心乘子
    对（面内与法向），少于或多于时以状态三元组 INVALID_INPUT 拒绝。
    目标振幅超过 1e-3 时从更小振幅起按阶梯热启动，逐级复用上一级解，
    避免线性种子一次落到牛顿收敛域外。

    Args:
        orbit: 带单圈周期真值的周期轨道，只读取首点状态与周期。
        amplitudes: 目标平均振幅对 (w_xy, w_z)（月球距离单位），两者为
            正有限值。
        n_points: 两个相角方向的网格点数，均须为不小于 9 的奇数。稠密最小
            二乘的矩阵规模按 (n1·n2)^2 增长，单次构造的耗时与内存随网格
            加密迅速上升，默认 9 乘 9 之外的大网格主要用于手工标定。
        dynamics: 地月 CR3BP 动力学，缺省用标准地月系统。
        tolerance: 收敛容差：全部残差行的无穷范数上限。
        max_iterations: 每一振幅阶梯级的牛顿迭代上限。
        amplitude_metric: 可选的平均振幅度量，接收展平的 ``(N1 * N2, 6)``
            曲面并返回两条平均振幅与梯度行。None 时沿用中心平面投影平均振幅。
        max_metric: 可选的最大偏离诊断回调，接收曲面并返回两条最大
            偏离。None 时沿用中心平面投影最大偏离。

    Returns:
        :class:`InvariantTorus3D`，不可行或未收敛以状态三元组如实报告。

    Raises:
        TorusError: 周期未设、振幅非正、网格点数不合等确定性输入错误。
            种子中心对数量不为二时以状态三元组拒绝，不抛错。
    """
    from e2m2e.algorithm.dynamics import CR3BPDynamics
    from e2m2e.algorithm.family.orbits.walk import earth_moon_system

    if orbit.period is None or float(orbit.period) <= 0.0:
        raise TorusError("orbit.period 未设置或非正，须先给出单圈周期真值")
    targets = _validate_amplitudes(amplitudes)
    n1, n2 = _validate_grid(n_points)
    if max_iterations < 1:
        raise TorusError(f"max_iterations 须为正，当前 {max_iterations}")
    if dynamics is None:
        dynamics = CR3BPDynamics(earth_moon_system())

    state0 = np.asarray(orbit.states[0], dtype=float).copy()
    strobe_period = float(orbit.period)
    from e2m2e.algorithm.family.resonant_branch import monodromy

    matrix = monodromy(dynamics, state0, strobe_period)
    flow = np.asarray(dynamics.equations_of_motion(0.0, state0), dtype=float)
    try:
        frames = _center_frames(matrix, flow)
        scales = _homotopy_scales(max(targets))
        seed = _linear_surface(
            state0,
            frames,
            (targets[0] * scales[0], targets[1] * scales[0]),
            n1,
            n2,
            amplitude_values=(
                (
                    lambda surface: amplitude_metric(
                        np.asarray(surface, dtype=float).reshape(-1, 6)
                    )[0]
                )
                if amplitude_metric is not None
                else None
            ),
        )
    except TorusError as error:
        return _failure_result(state0, strobe_period, matrix, n1, n2, str(error))

    m1 = _OVERSAMPLE * n1
    m2 = _OVERSAMPLE * n2
    os_phases1 = np.arange(m1) * (2.0 * np.pi / m1)
    os_phases2 = np.arange(m2) * (2.0 * np.pi / m2)
    interp1 = _interpolation_matrix(os_phases1, n1)
    interp2 = _interpolation_matrix(os_phases2, n2)
    q = np.concatenate(
        [
            seed.ravel(),
            [frames[0].center.alpha, frames[1].center.alpha],
        ]
    )
    total_iterations = 0
    total_history: list[float] = []
    outcome: _Outcome | None = None
    problem: _Problem3D | None = None
    for scale in scales:
        problem = _Problem3D(
            state0=state0,
            targets=np.array((targets[0] * scale, targets[1] * scale)),
            n1=n1,
            n2=n2,
            m1=m1,
            m2=m2,
            strobe_period=strobe_period,
            interp=np.kron(interp1, interp2),
            os_phases1=os_phases1,
            os_phases2=os_phases2,
            frames=frames,
            flow=flow,
            tolerance=tolerance,
            dynamics=dynamics,
            amplitude_metric=amplitude_metric,
            max_metric=max_metric,
        )
        outcome = _newton3d(problem, q, max_iterations)
        total_iterations += outcome.iterations
        total_history.extend(outcome.history)
        q = outcome.q
        if outcome.status is not ConvergenceState.CONVERGED:
            if scale < 1.0:
                level = (targets[0] * scale, targets[1] * scale)
                outcome = replace(
                    outcome,
                    message=(
                        f"振幅阶梯在 (w_xy, w_z)=({level[0]:.6g}, {level[1]:.6g}) "
                        f"处失败：{outcome.message}"
                    ),
                )
            break
    assert outcome is not None and problem is not None
    outcome = replace(outcome, iterations=total_iterations, history=total_history)
    return _finalize_result(problem, q, outcome, frames, matrix)


def _family_tangent3d(problem: _Problem3D, q: np.ndarray) -> np.ndarray:
    """当前点的族切向：删除伪弧长行后的最小右奇异向量。

    谱隙不足或 SVD 非有限时确定性报错，由延拓入口翻译为
    SINGULAR_JACOBIAN 部分族。频闪传播失败以异常形式原样抛出。
    """
    n = problem.n1 * problem.n2
    surface = q[: 6 * n].reshape(n, 6)
    _, stms = _strobe_images_3d(
        problem.dynamics,
        problem.interp @ surface,
        problem.strobe_period,
        with_stm=True,
    )
    assert stms is not None
    jacobian = _jacobian3d(problem, q, stms)
    reduced = np.delete(jacobian, 6 * problem.m1 * problem.m2 + 1, axis=0)
    _, singular, right_t = np.linalg.svd(reduced, full_matrices=False)
    if not np.all(np.isfinite(singular)) or not np.all(np.isfinite(right_t)):
        raise TorusError("族切向 SVD 出现非有限值")
    if singular[-2] < _TANGENT_GAP_FACTOR * singular[-1]:
        raise TorusError(
            f"族切向谱隙不足（sigma_(-2)={singular[-2]:.3e} < "
            f"{_TANGENT_GAP_FACTOR:g}×sigma_(-1)={singular[-1]:.3e}），族方向不唯一"
        )
    return right_t.T[:, -1]


def continue_invariant_torus_3d(
    seed: InvariantTorus3D,
    orbit: Orbit,
    *,
    direction: tuple[float, float],
    target_amplitudes: tuple[float, float] | None = None,
    amplitude_metric: SurfaceAmplitudeMetric | None = None,
    max_metric: SurfaceMaxMetric | None = None,
    dynamics: CR3BPDynamics | None = None,
    tolerance: float = 1e-9,
    max_iterations: int = 50,
    initial_step: float = 1e-3,
    min_step: float = 1e-5,
    max_step: float = 5e-3,
    max_members: int = 200,
) -> TorusContinuation3DResult:
    """沿振幅平面内的指定方向做伪弧长延拓，生成相邻收敛成员。

    首步沿方向约束归一化定向，此后各步切向与上一步同向，跨折叠不重新
    定向。频闪周期固定为种子周期，两条振幅约束行换成方向约束与伪弧长
    行。方向 (delta w_xy, delta w_z) 内部归一化，成员振幅增量比跟随该方向。

    Args:
        seed: 收敛的三维不变环面（status 须为 CONVERGED）。
        orbit: 种子周期轨道，周期须与 seed.strobe_period 一致。
        direction: 振幅增量方向 (delta w_xy, delta w_z)，不能同时为零。
        target_amplitudes: 可选的目标平均振幅对 (w_xy, w_z)。两条平均
            振幅都不低于目标时成功。None 时按 max_members 生成。
        amplitude_metric: 可选的平均振幅度量，接收展平的 ``(N1 * N2, 6)``
            曲面并返回两条平均振幅与梯度行。None 时沿用中心平面投影平均振幅。
        max_metric: 可选的最大偏离诊断回调。None 时沿用中心平面投影
            最大偏离。
        dynamics: 地月 CR3BP 动力学，缺省用标准地月系统。
        tolerance: 每步牛顿修正的残差容差。
        max_iterations: 每步牛顿迭代上限。
        initial_step: 初始伪弧长步长。
        min_step: 最小步长，修正失败时逐次减半，仍失败则返回部分族。
        max_step: 最大步长，顺利步逐步放大不超过此值。
        max_members: 成员数上限（含种子）。

    Returns:
        :class:`TorusContinuation3DResult`，members 总含种子。

    Raises:
        TorusError: 种子未收敛、周期不一致、方向为零、步长或成员数配置
            不合等确定性输入错误。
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
    try:
        direction_raw = np.array([float(direction[0]), float(direction[1])])
    except (TypeError, IndexError, ValueError) as error:
        raise TorusError(f"direction 须为两个数值组成的序列，当前 {direction!r}") from error
    direction_norm = float(np.linalg.norm(direction_raw))
    if not np.all(np.isfinite(direction_raw)) or direction_norm <= 0.0:
        raise TorusError(f"direction 须为两个有限值且不同时为零，当前 {direction!r}")
    unit_direction = direction_raw / direction_norm
    if not (0.0 < min_step <= initial_step <= max_step):
        raise TorusError(
            f"步长须满足 0 < min_step <= initial_step <= max_step，"
            f"当前 {min_step:g}/{initial_step:g}/{max_step:g}"
        )
    if max_members < 2:
        raise TorusError(f"max_members 须不小于 2，当前 {max_members}")
    if max_iterations < 1:
        raise TorusError(f"max_iterations 须为正，当前 {max_iterations}")
    target_pair: tuple[float, float] | None = None
    if target_amplitudes is not None:
        try:
            target_pair = (float(target_amplitudes[0]), float(target_amplitudes[1]))
        except (TypeError, IndexError, ValueError) as error:
            raise TorusError(
                f"target_amplitudes 须为两个数值组成的序列，当前 {target_amplitudes!r}"
            ) from error
        if any(not math.isfinite(value) or value < 0.0 for value in target_pair) or (
            target_pair[0] == 0.0 and target_pair[1] == 0.0
        ):
            raise TorusError(
                f"target_amplitudes 须为非负有限值且不同时为零，当前 {target_amplitudes!r}"
            )
    if dynamics is None:
        dynamics = CR3BPDynamics(earth_moon_system())

    seed_flat = np.asarray(seed.surface_states, dtype=float).reshape(-1, 6)
    seed_means = (
        amplitude_metric(seed_flat)[0] if amplitude_metric is not None else seed.mean_amplitudes
    )
    if target_pair is not None and all(
        seed_means[index] >= target_pair[index] - tolerance for index in range(2)
    ):
        reported_seed = (
            replace(seed, mean_amplitudes=(float(seed_means[0]), float(seed_means[1])))
            if amplitude_metric is not None
            else seed
        )
        return TorusContinuation3DResult(
            ConvergenceState.CONVERGED,
            FailureCause.NONE,
            f"种子平均振幅 ({float(seed_means[0]):.6f}, {float(seed_means[1]):.6f}) "
            f"已达目标 ({target_pair[0]:.6f}, {target_pair[1]:.6f})，无须延拓",
            (reported_seed,),
        )

    state0 = np.asarray(orbit.states[0], dtype=float).copy()
    n1, n2 = seed.surface_states.shape[0], seed.surface_states.shape[1]
    flow = np.asarray(dynamics.equations_of_motion(0.0, state0), dtype=float)
    frames = _center_frames(seed.monodromy, flow)
    m1 = _OVERSAMPLE * n1
    m2 = _OVERSAMPLE * n2
    os_phases1 = np.arange(m1) * (2.0 * np.pi / m1)
    os_phases2 = np.arange(m2) * (2.0 * np.pi / m2)
    interp1 = _interpolation_matrix(os_phases1, n1)
    interp2 = _interpolation_matrix(os_phases2, n2)
    q_ref = np.concatenate(
        [
            np.asarray(seed.surface_states, dtype=float).ravel(),
            list(seed.rotation_numbers),
        ]
    )
    problem = _Problem3D(
        state0=state0,
        targets=np.zeros(2),
        n1=n1,
        n2=n2,
        m1=m1,
        m2=m2,
        strobe_period=seed.strobe_period,
        interp=np.kron(interp1, interp2),
        os_phases1=os_phases1,
        os_phases2=os_phases2,
        frames=frames,
        flow=flow,
        tolerance=tolerance,
        dynamics=dynamics,
        amplitude_metric=amplitude_metric,
        max_metric=max_metric,
    )
    members: list[InvariantTorus3D] = [seed]
    tangent: np.ndarray | None = None
    step = initial_step

    def update_continuation(
        reference_q: np.ndarray, current_tangent: np.ndarray, current_step: float
    ) -> _Problem3D:
        return replace(
            problem,
            continuation=_Continuation3D(
                direction=unit_direction,
                reference=reference_q,
                tangent=current_tangent,
                step=current_step,
            ),
        )

    def accept(outcome: _Outcome, arc_problem: _Problem3D) -> TorusContinuation3DResult | None:
        """接受收敛成员：收尾入列、调步长并判目标平均振幅。"""
        nonlocal q_ref, step
        member = _finalize_result(arc_problem, outcome.q, outcome, frames, seed.monodromy)
        members.append(member)
        q_ref = outcome.q
        if outcome.iterations <= _STEP_GROW_AT:
            step = min(step * _STEP_GROW_FACTOR, max_step)
        elif outcome.iterations >= _STEP_SHRINK_AT:
            step = max(step * 0.5, min_step)
        if target_pair is not None and all(
            member.mean_amplitudes[index] >= target_pair[index] - tolerance for index in range(2)
        ):
            return TorusContinuation3DResult(
                ConvergenceState.CONVERGED,
                FailureCause.NONE,
                f"到达目标平均振幅 ({target_pair[0]:.6f}, {target_pair[1]:.6f})，"
                f"共 {len(members)} 个成员（含种子）",
                tuple(members),
            )
        return None

    while len(members) < max_members:
        try:
            probe = update_continuation(q_ref, np.zeros(q_ref.size), step)
            candidate = _family_tangent3d(probe, q_ref)
            _, amplitude_rows = _surface_amplitude_rows(
                problem, q_ref[: 6 * n1 * n2].reshape(n1 * n2, 6)
            )
            increments = np.array(
                [
                    float(amplitude_rows[0] @ candidate[: 6 * n1 * n2]),
                    float(amplitude_rows[1] @ candidate[: 6 * n1 * n2]),
                ]
            )
        except TorusError as error:
            return TorusContinuation3DResult(
                ConvergenceState.FAILED,
                FailureCause.SINGULAR_JACOBIAN,
                f"{error}。已接受 {len(members)} 个成员",
                tuple(members),
            )
        except E2M2EError as error:
            return TorusContinuation3DResult(
                ConvergenceState.FAILED,
                FailureCause.INTEGRATION_FAILED,
                f"族切向求解的频闪传播失败：{error}。已接受 {len(members)} 个成员",
                tuple(members),
            )
        if tangent is not None:
            if float(candidate @ tangent) < 0.0:
                candidate = -candidate
        elif float(increments @ unit_direction) < 0.0:
            candidate = -candidate
        tangent = candidate

        while True:
            arc_problem = update_continuation(q_ref, tangent, step)
            outcome = _newton3d(arc_problem, q_ref + step * tangent, max_iterations)
            if outcome.status is ConvergenceState.CONVERGED:
                break
            if step <= min_step:
                if outcome.cause is FailureCause.INTEGRATION_FAILED:
                    return TorusContinuation3DResult(
                        ConvergenceState.FAILED,
                        FailureCause.INTEGRATION_FAILED,
                        f"最小步长 {min_step:.3e} 修正仍失败（频闪传播）："
                        f"{outcome.message}。已接受 {len(members)} 个成员",
                        tuple(members),
                    )
                return TorusContinuation3DResult(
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

    if target_pair is not None:
        return TorusContinuation3DResult(
            ConvergenceState.MAX_ITERATIONS,
            FailureCause.MAX_ITERATIONS_REACHED,
            f"耗尽 {max_members} 个成员仍未到达目标平均振幅 "
            f"({target_pair[0]:.6f}, {target_pair[1]:.6f})",
            tuple(members),
        )
    return TorusContinuation3DResult(
        ConvergenceState.CONVERGED,
        FailureCause.NONE,
        f"已沿方向 ({unit_direction[0]:.6f}, {unit_direction[1]:.6f}) 生成 "
        f"{max_members} 个成员（含种子）",
        tuple(members),
    )


def invariance_residual_3d(
    surface_states: np.ndarray,
    rotation_numbers: tuple[float, float],
    strobe_period: float,
    dynamics: CR3BPDynamics,
) -> float:
    """不变性残差：频闪像与旋转后曲面的逐格点偏离（格点最大范数）。

    Args:
        surface_states: 二维曲面采样，形状 (N1, N2, 6)。
        rotation_numbers: 两个旋转数 (rho_xy, rho_z)（rad）。
        strobe_period: 频闪周期 tau（TU）。
        dynamics: CR3BP 动力学。

    Returns:
        max_{i,j} ||P_tau(S_ij) - S(phi_i+rho_xy, psi_j+rho_z)||_inf。
    """
    surface = np.asarray(surface_states, dtype=float)
    n1, n2 = surface.shape[0], surface.shape[1]
    phase1 = np.arange(n1) * (2.0 * np.pi / n1)
    phase2 = np.arange(n2) * (2.0 * np.pi / n2)
    points = surface.reshape(n1 * n2, 6)
    images, _ = _strobe_images_3d(dynamics, points, float(strobe_period), with_stm=False)
    shifted = _surface_values_2d(
        surface,
        phase1 + float(rotation_numbers[0]),
        phase2 + float(rotation_numbers[1]),
    )
    return float(np.max(np.abs(images.reshape(n1, n2, 6) - shifted)))


def conjugacy_residual_3d(
    surface_states: np.ndarray,
    rotation_numbers: tuple[float, float],
    strobe_period: float,
    dynamics: CR3BPDynamics,
) -> float:
    """共轭性残差：各格点频闪像的落点相位推进与两个旋转数的最大偏离。

    落点相位对取曲面上距频闪像最近的相位对（粗扫描加牛顿加细），残差
    为两个相角主值偏差的最大绝对值。

    Args:
        surface_states: 二维曲面采样，形状 (N1, N2, 6)。
        rotation_numbers: 两个旋转数 (rho_xy, rho_z)（rad）。
        strobe_period: 频闪周期 tau（TU）。
        dynamics: CR3BP 动力学。

    Returns:
        max |wrap(phi' - phi - rho)|，两个相角方向取最大。
    """
    surface = np.asarray(surface_states, dtype=float)
    n1, n2 = surface.shape[0], surface.shape[1]
    phase1 = np.arange(n1) * (2.0 * np.pi / n1)
    phase2 = np.arange(n2) * (2.0 * np.pi / n2)
    points = surface.reshape(n1 * n2, 6)
    images, _ = _strobe_images_3d(dynamics, points, float(strobe_period), with_stm=False)
    worst = 0.0
    for flat in range(n1 * n2):
        i, j = divmod(flat, n2)
        expected = (
            float(phase1[i] + rotation_numbers[0]),
            float(phase2[j] + rotation_numbers[1]),
        )
        landed = _closest_phases_2d(surface, images[flat])
        worst = max(
            worst,
            abs(_wrap_angle(landed[0] - expected[0])),
            abs(_wrap_angle(landed[1] - expected[1])),
        )
    return worst


def torus3d_long_time_distance(
    surface_states: np.ndarray,
    strobe_period: float,
    dynamics: CR3BPDynamics,
    *,
    n_periods: int = 40,
    sample_index: tuple[int, int] = (0, 0),
) -> float:
    """长时到曲面距离：从曲面出发多周期传播后各落点到曲面的最大距离。

    Args:
        surface_states: 二维曲面采样，形状 (N1, N2, 6)。
        strobe_period: 频闪周期 tau（TU）。
        dynamics: CR3BP 动力学。
        n_periods: 传播的频闪周期数。
        sample_index: 出发采样点的二维下标。

    Returns:
        max_k ||S(phi'_k, psi'_k) - x(ktau)||_2。
    """
    surface = np.asarray(surface_states, dtype=float)
    tau = float(strobe_period)
    start = surface[int(sample_index[0]), int(sample_index[1])]
    outputs = dynamics.propagate(
        np.asarray(start, dtype=float),
        (0.0, n_periods * tau),
        t_eval=[(k + 1) * tau for k in range(n_periods)],
    )
    states = np.asarray(outputs["states"], dtype=float)
    worst = 0.0
    for state in states:
        phase1, phase2 = _closest_phases_2d(surface, state)
        nearest = _surface_values_2d(surface, np.array([phase1]), np.array([phase2]))[0, 0]
        worst = max(worst, float(np.linalg.norm(nearest - state)))
    return worst
