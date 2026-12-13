"""椭圆限制性三体问题（ERTBP）动力学模块。

包含 `ERTBPDynamics` 类：在 `ERTBPSystem` 的椭圆会合旋转系中写运动方程，
偏心率驱动的强迫显式含时间，`propagate` 接口语义与 `CR3BPDynamics` 一致
（无量纲时间、无量纲状态、6 维状态与 42 维增广状态）。

无量纲约定与 CR3BP 相同：距离单位为半长轴，总质量为 1，时间单位使两主星的平均
运动为 1。记 rho 为瞬时地月距离除以半长轴，nu_dot 为会合系转动角速度，nu_ddot
为角加速度，运动方程（会合系，撇号表示对无量纲时间求导）为::

    x'' - 2 nu_dot y' - nu_ddot y - nu_dot^2 x
        = -(1-mu)(x + mu rho)/d1^3 - mu (x - (1-mu) rho)/d2^3
    y'' + 2 nu_dot x' + nu_ddot x - nu_dot^2 y
        = -(1-mu) y/d1^3 - mu y/d2^3
    z'' = -(1-mu) z/d1^3 - mu z/d2^3

其中 d1 = |(x + mu rho, y, z)|，d2 = |(x - (1-mu) rho, y, z)|。左侧后三项由会合系
非匀速转动引入：科氏项、欧拉项与离心项。e = 0 时 rho 为 1、nu_dot 为 1、nu_ddot
为 0，三式逐项退化为 CR3BP 的运动方程。

该档不提供 Jacobi 积分（系统显式含时间，能量不守恒），`with_jacobi=True`
抛 `NotImplementedError`。状态转移矩阵按时间依赖的雅可比 A(t) 构造，
变分方程与 `BCR4BPDynamics` 同结构，位置块由离心项、欧拉项与两主星引力的
Hessian 组成，引力中心随 rho 沿径向移动。
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any, NoReturn

import numpy as np
import numpy.typing as npt

from .dynamics import Dynamics
from .ertbp_system import ERTBPSystem


class ERTBPDynamics(Dynamics):
    """ERTBP 动力学方程（椭圆会合系，时间周期强迫）。

    支持 6 维状态向量与 42 维增广状态向量（状态 + 状态转移矩阵）的数值积分。
    STM 变分方程 dPhi/dt = A(t)·Phi 中的雅可比显式依赖时间：会合系转动角速度、
    角加速度与引力中心位置都随开普勒相位变化。

    ERTBP 无 Jacobi 积分，`with_jacobi=True` 会抛 `NotImplementedError`。

    Attributes:
        system: `ERTBPSystem` 对象，提供 mu、偏心率与相位量。
    """

    system: ERTBPSystem

    def __init__(self, system: ERTBPSystem) -> None:
        """初始化 ERTBP 动力学。

        Args:
            system: `ERTBPSystem` 对象。
        """
        super().__init__(system)

    def _get_eom_func(self, with_stm: bool) -> Callable:
        """返回 ERTBP 运动方程函数。"""
        if with_stm:
            return self.equations_with_stm
        return self.equations_of_motion

    def _gravity_hessian(
        self, distance: float, x: float, y: float, z: float
    ) -> npt.NDArray[np.float64]:
        """两主星引力加速度对位置的偏导矩阵（3x3）。

        引力中心取会合系中的 (-mu rho, 0, 0) 与 ((1-mu) rho, 0, 0)，因此不能直接
        使用以固定位置为中心的 CR3BP 伪势能 Hessian。

        Args:
            distance: 瞬时地月距离除以半长轴，即 rho。
            x: 会合系 x 坐标。
            y: 会合系 y 坐标。
            z: 会合系 z 坐标。

        Returns:
            3x3 偏导矩阵。
        """
        mu = self.system.mu
        primary_offset = np.array([x + mu * distance, y, z], dtype=float)
        secondary_offset = np.array([x - (1.0 - mu) * distance, y, z], dtype=float)
        r1 = max(float(np.linalg.norm(primary_offset)), self.MIN_DISTANCE)
        r2 = max(float(np.linalg.norm(secondary_offset)), self.MIN_DISTANCE)

        hessian = -(1.0 - mu) * (
            np.eye(3) / r1**3 - 3.0 * np.outer(primary_offset, primary_offset) / r1**5
        )
        hessian -= mu * (
            np.eye(3) / r2**3 - 3.0 * np.outer(secondary_offset, secondary_offset) / r2**5
        )
        return hessian

    def equations_of_motion(
        self, t: float, state: npt.NDArray[np.floating]
    ) -> npt.NDArray[np.floating]:
        """6 维状态向量的运动方程（显式含时间 t）。

        加速度由两主星引力加上会合系的转动项给出：科氏项乘速度分量，欧拉项乘
        另一位置分量，离心项乘同轴位置分量。

        Args:
            t: 无量纲时间（会合系转动角速度随开普勒相位变化，不能忽略）。
            state: 状态向量 [x, y, z, vx, vy, vz]。

        Returns:
            状态导数 [vx, vy, vz, ax, ay, az]。
        """
        mu = self.system.mu
        phase = self.system.phase_state(t)
        distance = phase.relative_distance
        rate = phase.angular_rate
        acceleration_rate = phase.angular_acceleration

        x, y, z, vx, vy, vz = state

        primary_offset = x + mu * distance
        secondary_offset = x - (1.0 - mu) * distance
        r1 = max(float(np.sqrt(primary_offset**2 + y**2 + z**2)), self.MIN_DISTANCE)
        r2 = max(float(np.sqrt(secondary_offset**2 + y**2 + z**2)), self.MIN_DISTANCE)

        ax = (
            2.0 * rate * vy
            + acceleration_rate * y
            + rate**2 * x
            - (1.0 - mu) * primary_offset / r1**3
            - mu * secondary_offset / r2**3
        )
        ay = (
            -2.0 * rate * vx
            - acceleration_rate * x
            + rate**2 * y
            - (1.0 - mu) * y / r1**3
            - mu * y / r2**3
        )
        az = -(1.0 - mu) * z / r1**3 - mu * z / r2**3

        return np.array([vx, vy, vz, ax, ay, az])

    def compute_jacobian_A(self, t: float, state: npt.NDArray[np.floating]) -> np.ndarray:
        """计算 ERTBP 状态方程的雅可比矩阵 A(t)。

        结构与 CR3BP 相同::

            | 0_3_x_3  I_3_x_3 |
            | U_ij     Omega   |

        位置块由离心项 nu_dot^2 I、欧拉项 nu_ddot 的反对称贡献与两主星引力的
        偏导矩阵组成，速度块为 2 nu_dot 的科氏项。

        Args:
            t: 无量纲时间。
            state: 状态向量 [x, y, z, vx, vy, vz]。

        Returns:
            6x6 雅可比矩阵 A。
        """
        phase = self.system.phase_state(t)
        rate = phase.angular_rate
        acceleration_rate = phase.angular_acceleration
        x, y, z = float(state[0]), float(state[1]), float(state[2])

        A = np.zeros((6, 6))
        A[:3, 3:] = np.eye(3)
        # 离心项只作用于轨道平面内的两个分量，z 方向没有离心加速度。
        A[3:, :3] = self._gravity_hessian(phase.relative_distance, x, y, z)
        A[3, 0] += rate**2
        A[4, 1] += rate**2
        A[3, 1] += acceleration_rate
        A[4, 0] -= acceleration_rate
        A[3, 4] = 2.0 * rate
        A[4, 3] = -2.0 * rate
        return A

    def equations_with_stm(
        self, t: float, augmented_state: npt.NDArray[np.floating]
    ) -> npt.NDArray[np.floating]:
        """42 维增广状态向量的运动方程（包含状态转移矩阵）。

        Args:
            t: 无量纲时间。
            augmented_state: 增广状态向量 [6 状态 + 36 个 STM 元素]。

        Returns:
            增广状态导数。
        """
        state = augmented_state[:6]
        stm = augmented_state[6:].reshape((6, 6))

        state_derivative = self.equations_of_motion(t, state)
        A = self.compute_jacobian_A(t, state)
        stm_dot = A @ stm

        return np.concatenate([state_derivative, stm_dot.flatten()])

    def _collision_specs(self) -> NoReturn:
        """拒绝碰撞终止：两主星沿径向移动，基类按固定中心构造的碰撞面不成立。

        Raises:
            ValueError: 一律抛出，与系统是否带 `primary_radius_km` 无关。
        """
        raise ValueError(
            "ERTBP 的两主星位置随瞬时地月距离沿径向移动，基类按 CR3BP 固定中心"
            "构造的碰撞面不适用，该档不提供碰撞终止"
        )

    def compute_jacobi_constant(self, state: npt.ArrayLike) -> float:
        """ERTBP 是时间周期系统，无 Jacobi 积分。"""
        raise NotImplementedError("ERTBP 是时间周期系统，无 Jacobi 积分")

    def _handle_jacobi(self, states: np.ndarray, out: dict[str, Any]) -> dict[str, Any]:
        """ERTBP 无 Jacobi 积分，`with_jacobi=True` 时报错。"""
        raise NotImplementedError("ERTBP 是时间周期系统，无 Jacobi 积分")

    def __str__(self):
        return f"ERTBPDynamics(system={self.system}, integrator='{self.integrator}')"

    def __repr__(self):
        return (
            f"ERTBPDynamics(system={self.system}, integrator='{self.integrator}', "
            f"rtol={self.rtol}, atol={self.atol}, max_step={self.max_step})"
        )
