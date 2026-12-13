"""拟双圆限制性四体问题（QBCP）动力学模块。

包含 ``QBCPDynamics`` 类：在 CR3BP 运动方程上叠加太阳直接项与间接项摄动。
太阳位置由 ``QBCPSystem.sun_position(t)`` 按开普勒椭圆给出，系统显式含时间 t
（在会合系里一般不是周期系统），``propagate`` 接口语义与 ``CR3BPDynamics``
一致（无量纲时间、无量纲状态）。

运动方程（地月会合旋转系，无量纲）：

    x_ddot - 2 y_dot = partial Omega/partial x + a_sun,x
    y_ddot + 2 x_dot = partial Omega/partial y + a_sun,y
    z_ddot       = partial Omega/partial z + a_sun,z

其中太阳摄动加速度（与 ``BCR4BPDynamics``、``ThirdBodyGravity`` 同一公式）：

    a_sun = -m_s [ (r - r_s)/|r - r_s|^3 + r_s/|r_s|^3 ]

第一项为直接项（太阳对航天器的引力），第二项为间接项（扣除太阳对地月质心的
引力）。与 BCR4BP 的差别只在 r_s(t)：这里取绕地月质心的开普勒椭圆，间接项分母
|r_s|^3 随时间变化。e_s 取 0 时三式逐项退化为 ``BCR4BPDynamics`` 的实现。
方程与雅可比同 ``BCR4BPDynamics`` 同形，两处各保留一份：BCR4BP 带 Rust 快速路径
与事件内核，QBCP 只有 scipy 路径，共用一份实现会把这些路径耦合在一起。

传播走 ``Dynamics`` 基类的 scipy 路径，不接 Rust 后端。
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import numpy.typing as npt

from .dynamics import Dynamics
from .potential import pseudo_potential_hessian
from .qbcp_system import QBCPSystem


class QBCPDynamics(Dynamics):
    """QBCP 动力学方程（CR3BP 加太阳质点摄动，太阳取开普勒椭圆）

    支持 6 维状态向量与 42 维增广状态向量（状态加状态转移矩阵）的数值积分。
    STM 变分方程 dPhi/dt = A(t)·Phi 中的雅可比 A(t) 显式依赖时间：太阳项对
    位置的偏导随 r_s(t) 变化。

    QBCP 无 Jacobi 积分（太阳项显式含时），``with_jacobi=True`` 会抛出
    ``NotImplementedError``。

    Attributes:
        system: QBCPSystem 对象，提供 mu 与太阳参数。
    """

    system: QBCPSystem

    def __init__(self, system: QBCPSystem) -> None:
        """初始化 QBCP 动力学

        Args:
            system: QBCPSystem 对象
        """
        super().__init__(system)

    def _get_eom_func(self, with_stm: bool) -> Callable:
        """返回 QBCP 运动方程函数"""
        if with_stm:
            return self.equations_with_stm
        return self.equations_of_motion

    def sun_acceleration(self, t: float, position: npt.ArrayLike) -> npt.NDArray[np.floating]:
        """太阳摄动加速度（直接项加间接项，无量纲）

            a_sun = -m_s [ (r - r_s)/|r - r_s|^3 + r_s/|r_s|^3 ]

        间接项以地月质心为参考点，分母取当前时刻的太阳距离。

        Args:
            t: 无量纲时间
            position: 航天器位置（无量纲），形状 (3,)

        Returns:
            加速度向量，形状 (3,)
        """
        r = np.asarray(position, dtype=float)
        r_s = self.system.sun_position(t)
        d = r - r_s
        d_norm = max(float(np.linalg.norm(d)), self.MIN_DISTANCE)
        r_s_norm = float(np.linalg.norm(r_s))
        return -self.system.sun_mass * (d / d_norm**3 + r_s / r_s_norm**3)

    def equations_of_motion(
        self, t: float, state: npt.NDArray[np.floating]
    ) -> npt.NDArray[np.floating]:
        """6 维状态向量的运动方程（显式含时间 t）

        CR3BP 方程加太阳摄动项。太阳位置 r_s(t) 使方程显式依赖时间。

        Args:
            t: 无量纲时间（会合系，不能忽略）
            state: 状态向量 [x, y, z, vx, vy, vz]

        Returns:
            状态导数 [vx, vy, vz, ax, ay, az]
        """
        mu = self.system.mu

        x, y, z, vx, vy, vz = state

        r1 = max(np.sqrt((x + mu) ** 2 + y**2 + z**2), self.MIN_DISTANCE)
        r2 = max(np.sqrt((x - 1 + mu) ** 2 + y**2 + z**2), self.MIN_DISTANCE)

        ax = 2 * vy + x - (1 - mu) * (x + mu) / r1**3 - mu * (x - 1 + mu) / r2**3
        ay = -2 * vx + y - (1 - mu) * y / r1**3 - mu * y / r2**3
        az = -(1 - mu) * z / r1**3 - mu * z / r2**3

        a_sun = self.sun_acceleration(t, state[:3])

        return np.array([vx, vy, vz, ax + a_sun[0], ay + a_sun[1], az + a_sun[2]])

    def compute_jacobian_A(self, t: float, state: npt.NDArray[np.floating]) -> np.ndarray:
        """计算 QBCP 状态方程的雅可比矩阵 A(t)

        结构与 CR3BP 相同::

            | 0_3x3  I_3x3 |
            | U_ij   Omega  |

        左下块在 CR3BP 伪势能 Hessian 上叠加太阳项对位置的偏导（第三体雅可比）：

            J_sun = -m_s ( I/|d|^3 - 3 d d^T/|d|^5 ),   d = r - r_s(t)

        间接项 -m_s r_s/|r_s|^3 不依赖航天器位置，偏导为零。

        Args:
            t: 无量纲时间（太阳位置随时间变化，A 显式含时）
            state: 状态向量 [x, y, z, vx, vy, vz]

        Returns:
            6x6 雅可比矩阵 A
        """
        mu = self.system.mu
        x, y, z = state[0], state[1], state[2]

        H = pseudo_potential_hessian(mu, x, y, z)

        r_s = self.system.sun_position(t)
        d = np.array([x, y, z], dtype=float) - r_s
        d_norm = max(float(np.linalg.norm(d)), self.MIN_DISTANCE)
        J_sun = -self.system.sun_mass / d_norm**3 * (np.eye(3) - 3.0 * np.outer(d, d) / d_norm**2)

        A = np.zeros((6, 6))
        A[:3, 3:] = np.eye(3)
        A[3:, :3] = H + J_sun
        A[3, 4] = 2.0
        A[4, 3] = -2.0
        return A

    def equations_with_stm(
        self, t: float, augmented_state: npt.NDArray[np.floating]
    ) -> npt.NDArray[np.floating]:
        """42 维增广状态向量的运动方程（包含状态转移矩阵）

        与 CR3BP 的增广方程相同结构，但 A(t) 显式含时（太阳项）。

        Args:
            t: 无量纲时间
            augmented_state: 增广状态向量 [6 状态加 36 个 STM 元素]

        Returns:
            增广状态导数
        """
        state = augmented_state[:6]
        stm = augmented_state[6:].reshape((6, 6))

        state_derivative = self.equations_of_motion(t, state)
        A = self.compute_jacobian_A(t, state)
        stm_dot = A @ stm

        return np.concatenate([state_derivative, stm_dot.flatten()])

    def compute_state_transition_matrix(
        self, initial_state: npt.ArrayLike, t: float, t0: float = 0.0
    ) -> npt.NDArray[np.floating]:
        """计算状态转移矩阵 Phi(t, t0)

        QBCP 显式含时，STM 依赖起止时刻（而非仅时间跨度），故比 CR3BP 版本多一个
        ``t0`` 参数。

        Args:
            initial_state: 初始状态向量
            t: 积分终止时间
            t0: 积分起始时间（决定太阳初始相位），默认 0

        Returns:
            状态转移矩阵 (6x6)
        """
        result = self.propagate(initial_state, (float(t0), float(t)), with_stm=True)
        return result["stm"][-1]

    def compute_jacobi_constant(self, state: npt.ArrayLike) -> float:
        """QBCP 无 Jacobi 积分，调用抛出 NotImplementedError"""
        raise NotImplementedError("QBCP 是显式含时系统，无 Jacobi 积分")

    def _handle_jacobi(self, states: np.ndarray, out: dict[str, Any]) -> dict[str, Any]:
        """QBCP 无 Jacobi 积分，with_jacobi=True 时报错"""
        raise NotImplementedError("QBCP 是显式含时系统，无 Jacobi 积分")

    def __str__(self):
        return f"QBCPDynamics(system={self.system}, integrator='{self.integrator}')"

    def __repr__(self):
        return (
            f"QBCPDynamics(system={self.system}, integrator='{self.integrator}', "
            f"rtol={self.rtol}, atol={self.atol}, max_step={self.max_step})"
        )
