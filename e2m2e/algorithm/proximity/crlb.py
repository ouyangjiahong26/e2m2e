"""编队相对状态的距离观测设计期 CRLB（主题 3）。

给定两条轨迹、一个标量星间距离噪声与初始联合协方差，本模块递推两星相对
位置与速度的克拉美-罗下界。它回答设计期问题：在给定的编队几何与动力学下，
把测距噪声换算成多小的相对状态不确定度。它不是定轨结果，不建测站模型，
不做观测方程与偏导的估计器更新，不输出形式协方差，也不改变站保
``NavigationErrorModel`` 的语义。

状态定义：联合状态按 ``[rA, vA, rB, vB]`` 拼接，形状 ``(12,)``。两条轨迹
必须处于同一参考系与同一长度单位。若用 CR3BP 无量纲状态，``sigma_range``
也取无量纲长度。距离观测与参考系选择无关，协方差递推则要求动力学给出的
状态转移矩阵与轨迹参考系一致。

观测模型：每个采样历元只有一次星间距离测量

    y_k = ||rB(t_k) - rA(t_k)|| + epsilon_k,  epsilon_k ~ N(0, sigma_range^2)

其线性化观测矩阵为 ``H_k = [-u^T, 0^T, u^T, 0^T]``，``u`` 为两星连线的单
位矢量。联合状态在相邻历元之间按分块对角的绝对状态转移矩阵传播，两个卫
星的动力学彼此独立。

递推形式：先验协方差按 ``P^- = Phi P Phi^T`` 预测，再按 Joseph 形式做测量更新

    K = P^- H^T (H P^- H^T + R)^-1
    P = (I - K H) P^- (I - K H)^T + K R K^T

Joseph 形式保持对称与半正定，避免信息形式在长弧段上条件数急剧增长后直
接求逆失败。信息形式在 60 天弧段上的条件数可达 1e19，直接求逆出现 SVD
不收敛，本模块因此以协方差形式实现，并把每个历元的联合协方差条件数作为
结果的一部分输出。对可逆的对称正定矩阵，协方差与其逆的信息矩阵具有相同
的 2 范数条件数。递推不含过程噪声，先验与测距噪声之外的不确定性由调用
方通过初始协方差注入。

线性化误差：状态转移矩阵由调用方给出的动力学沿两条轨迹逐段传播得到。轨
迹必须与动力学一致。受控轨迹需要调用方提供把控制包含在变分内的传播器。
测量矩阵在给定状态处精确求值，动力学按一阶变分近似，结果因此是线性化高
斯模型下的可达精度，不是非线性最小二乘的实际误差。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal, Protocol

import numpy as np
import numpy.typing as npt

from ...exceptions import E2M2EError
from .relative_dynamics import DynamicsLike

__all__ = [
    "CrlbError",
    "FormationCrlbResult",
    "formation_crlb",
]

#: 联合状态维数：两星各六维。
_JOINT_DIM = 12

#: 单星状态维数。
_SATELLITE_DIM = 6

#: 当前历元联合协方差的相对特征值容差，用于拒绝明显非半正定的先验。
_PSD_TOL = 1e-12


class CrlbError(E2M2EError, ValueError):
    """编队 CRLB 分析的确定性失败（输入或数值非预期）。"""


class _TrajectoryLike(Protocol):
    """轨迹协议：等长的时间序列与六维状态序列。"""

    times: npt.NDArray[np.floating]
    states: npt.NDArray[np.floating]


@dataclass(frozen=True)
class FormationCrlbResult:
    """编队距离观测的设计期可达精度。

    Attributes:
        times: 采样历元，形状 ``(n,)``。
        baseline: 各历元两星星间距离，形状 ``(n,)``，与轨迹同长度单位。
        position_crlb: 相对位置各分量的 1 sigma 下界，形状 ``(n, 3)``。
        velocity_crlb: 相对速度各分量的 1 sigma 下界，形状 ``(n, 3)``。
        joint_covariance: 各历元更新后的联合协方差，形状 ``(n, 12, 12)``。
        condition_number: 各历元联合协方差的 2 范数条件数，形状 ``(n,)``。
        kind: 结果类型标记，固定为 ``"design-time-crlb"``，提醒调用方这不是
            定轨结果。
    """

    times: npt.NDArray[np.floating]
    baseline: npt.NDArray[np.floating]
    position_crlb: npt.NDArray[np.floating]
    velocity_crlb: npt.NDArray[np.floating]
    joint_covariance: npt.NDArray[np.floating]
    condition_number: npt.NDArray[np.floating]
    kind: Literal["design-time-crlb"] = "design-time-crlb"

    @property
    def relative_covariance(self) -> npt.NDArray[np.floating]:
        """相对状态协方差 ``S P S^T`` 的投影，形状 ``(n, 6, 6)``。

        ``S = [-I, I]``，展开为 ``P_BB - P_BA - P_AB + P_AA``，即
        ``Cov(x_B - x_A)``。两个分块之差 ``P_B - P_A`` 不是这个量，也不保证
        半正定。联合协方差中的公共平移与公共速度方向不可由星间距离观测，
        投影后的六维块只保留两星差异。
        """
        selector = np.hstack([-np.eye(_SATELLITE_DIM), np.eye(_SATELLITE_DIM)])
        return selector @ self.joint_covariance @ selector.T

    @property
    def position_rms_crlb(self) -> npt.NDArray[np.floating]:
        """相对位置三轴合成的 1 sigma 下界 ``sqrt(trace(P_rr))``，形状 ``(n,)``。"""
        return np.sqrt(np.sum(self.position_crlb**2, axis=1))

    @property
    def velocity_rms_crlb(self) -> npt.NDArray[np.floating]:
        """相对速度三轴合成的 1 sigma 下界 ``sqrt(trace(P_vv))``，形状 ``(n,)``。"""
        return np.sqrt(np.sum(self.velocity_crlb**2, axis=1))


def formation_crlb(
    trajectory_a: _TrajectoryLike,
    trajectory_b: _TrajectoryLike,
    dynamics: DynamicsLike,
    *,
    sigma_range: float,
    initial_covariance: npt.ArrayLike,
) -> FormationCrlbResult:
    """递推编队相对位置与速度的设计期 CRLB。

    Args:
        trajectory_a: 参考星轨迹，``times`` 与 ``states`` 形状分别为 ``(n,)``
            与 ``(n, 6)``。
        trajectory_b: 伴随星轨迹，采样历元须与 ``trajectory_a`` 一致。
        dynamics: 动力学对象，提供 ``propagate(..., with_stm=True)``。逐段
            传播返回的六维状态转移矩阵沿各自的轨道线性化。
        sigma_range: 星间距离测量的标量 1 sigma 噪声，与轨迹同长度单位。
        initial_covariance: 首个历元的联合先验协方差，形状 ``(12, 12)``，
            状态顺序为 ``[rA, vA, rB, vB]``。允许半正定。

    Returns:
        ``FormationCrlbResult``，逐历元给出相对位置与速度的 1 sigma 下界、联合
        协方差与条件数。``kind`` 固定为 ``"design-time-crlb"``。

    Raises:
        CrlbError: 输入形状、时间网格、噪声或协方差非法，轨迹在测量历元
            重合，或传播未返回状态转移矩阵。
    """
    times_a, states_a = _validate_trajectory(trajectory_a, "trajectory_a")
    times_b, states_b = _validate_trajectory(trajectory_b, "trajectory_b")
    if times_a.shape != times_b.shape or not np.allclose(times_a, times_b, rtol=1e-12, atol=1e-9):
        raise CrlbError("两条轨迹的采样历元必须一致")
    if np.any(np.diff(times_a) <= 0.0):
        raise CrlbError("采样历元必须严格递增")

    sigma = float(sigma_range)
    if not np.isfinite(sigma) or sigma <= 0.0:
        raise CrlbError(f"sigma_range 必须为正的有限值，得到 {sigma_range!r}")

    covariance = _validate_covariance(initial_covariance)

    n_epochs = times_a.shape[0]
    stms_a = _segment_stms(dynamics, states_a, times_a)
    stms_b = _segment_stms(dynamics, states_b, times_b)

    joint_covariance = np.empty((n_epochs, _JOINT_DIM, _JOINT_DIM), dtype=float)
    position_crlb = np.empty((n_epochs, 3), dtype=float)
    velocity_crlb = np.empty((n_epochs, 3), dtype=float)
    baseline = np.empty(n_epochs, dtype=float)
    condition_number = np.empty(n_epochs, dtype=float)

    variance = sigma * sigma
    relative_selector = np.hstack([-np.eye(_SATELLITE_DIM), np.eye(_SATELLITE_DIM)])

    for k in range(n_epochs):
        if k > 0:
            transition = np.zeros((_JOINT_DIM, _JOINT_DIM), dtype=float)
            transition[:_SATELLITE_DIM, :_SATELLITE_DIM] = stms_a[k - 1]
            transition[_SATELLITE_DIM:, _SATELLITE_DIM:] = stms_b[k - 1]
            covariance = transition @ covariance @ transition.T

        observation, range_k = _range_observation(states_a[k], states_b[k])
        covariance = _joseph_update(covariance, observation, variance)

        relative = relative_selector @ covariance @ relative_selector.T
        joint_covariance[k] = covariance
        baseline[k] = range_k
        position_crlb[k] = np.sqrt(np.clip(np.diag(relative)[:3], 0.0, None))
        velocity_crlb[k] = np.sqrt(np.clip(np.diag(relative)[3:], 0.0, None))
        condition_number[k] = float(np.linalg.cond(covariance))

    return FormationCrlbResult(
        times=times_a.copy(),
        baseline=baseline,
        position_crlb=position_crlb,
        velocity_crlb=velocity_crlb,
        joint_covariance=joint_covariance,
        condition_number=condition_number,
    )


def _validate_trajectory(
    trajectory: _TrajectoryLike, label: str
) -> tuple[npt.NDArray[np.floating], npt.NDArray[np.floating]]:
    """校验轨迹容器并返回浮点时间与状态数组。"""
    times = np.asarray(trajectory.times, dtype=float)
    states = np.asarray(trajectory.states, dtype=float)
    if times.ndim != 1 or times.size == 0:
        raise CrlbError(f"{label}.times 必须是一维非空数组")
    if states.shape != (times.size, _SATELLITE_DIM):
        raise CrlbError(f"{label}.states 形状须为 (n, 6)，得到 {states.shape}")
    if not np.all(np.isfinite(times)) or not np.all(np.isfinite(states)):
        raise CrlbError(f"{label} 含有非有限数值")
    return times, states


def _validate_covariance(initial_covariance: npt.ArrayLike) -> npt.NDArray[np.floating]:
    """校验联合先验协方差，要求对称、有限且半正定。"""
    covariance = np.array(initial_covariance, dtype=float, copy=True)
    if covariance.shape != (_JOINT_DIM, _JOINT_DIM):
        raise CrlbError(f"initial_covariance 形状须为 (12, 12)，得到 {covariance.shape}")
    if not np.all(np.isfinite(covariance)):
        raise CrlbError("initial_covariance 含有非有限数值")
    if not np.allclose(covariance, covariance.T, rtol=1e-12, atol=0.0):
        raise CrlbError("initial_covariance 必须对称")
    scale = max(float(np.max(np.abs(covariance))), 1.0)
    smallest = float(np.min(np.linalg.eigvalsh(covariance)))
    if smallest < -_PSD_TOL * scale:
        raise CrlbError(f"initial_covariance 必须半正定，最小特征值 {smallest:.3e} 低于容差")
    return covariance


def _segment_stms(
    dynamics: DynamicsLike,
    states: npt.NDArray[np.floating],
    times: npt.NDArray[np.floating],
) -> npt.NDArray[np.floating]:
    """逐段传播得到相邻采样历元之间的六维状态转移矩阵。"""
    n_epochs = times.shape[0]
    stms = np.empty((n_epochs - 1, _SATELLITE_DIM, _SATELLITE_DIM), dtype=float)
    for k in range(n_epochs - 1):
        result = dynamics.propagate(
            states[k],
            (float(times[k]), float(times[k + 1])),
            t_eval=np.array([float(times[k + 1])]),
            with_stm=True,
        )
        stm = np.asarray(result.get("stm", ()), dtype=float)
        if stm.shape != (1, _SATELLITE_DIM, _SATELLITE_DIM):
            raise CrlbError(f"动力学传播未返回形如 (1, 6, 6) 的状态转移矩阵，得到 {stm.shape}")
        if not np.all(np.isfinite(stm)):
            raise CrlbError("状态转移矩阵含有非有限数值")
        stms[k] = stm[0]
    return stms


def _range_observation(
    state_a: npt.NDArray[np.floating], state_b: npt.NDArray[np.floating]
) -> tuple[npt.NDArray[np.floating], float]:
    """返回距离观测的线性化矩阵与星间距离。"""
    delta = state_b[:3] - state_a[:3]
    distance = float(np.linalg.norm(delta))
    if not np.isfinite(distance) or distance <= 0.0:
        raise CrlbError("两条轨迹在测量历元重合，距离观测不可定义")
    unit = delta / distance
    observation = np.zeros((1, _JOINT_DIM), dtype=float)
    observation[0, :3] = -unit
    observation[0, _SATELLITE_DIM : _SATELLITE_DIM + 3] = unit
    return observation, distance


def _joseph_update(
    covariance: npt.NDArray[np.floating],
    observation: npt.NDArray[np.floating],
    variance: float,
) -> npt.NDArray[np.floating]:
    """按 Joseph 形式做一次标量测量更新，返回对称化后的协方差。"""
    ph_t = covariance @ observation.T
    innovation = float((observation @ ph_t)[0, 0]) + variance
    if not np.isfinite(innovation) or innovation <= 0.0:
        raise CrlbError(f"测量新息方差非法，得到 {innovation!r}")
    gain = ph_t / innovation
    residual = np.eye(_JOINT_DIM) - gain @ observation
    updated = residual @ covariance @ residual.T + (gain * variance) @ gain.T
    return 0.5 * (updated + updated.T)
