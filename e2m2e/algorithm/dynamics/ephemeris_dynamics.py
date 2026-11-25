r"""星历动力学模型 —— 在多体 N 体引力场中传播航天器轨道。

本模块实现 ``EphemerisDynamics``，它继承自 ``Dynamics``，利用
SPICE 星历数据提供的高精度天体位置与引力参数，计算多体引力加速度、
状态转移矩阵 (STM) 并完成数值积分传播。

核心物理模型
------------
采用 **受限 N 体问题** (Restricted N-Body Problem) 建模：

1. 以 ``system.origin`` 为坐标原点（通常是主天体，如地球）。
2. 原点天体对航天器施加中心引力加速度。
3. 其余天体（如月球、太阳等）对航天器施加第三体摄动加速度，
   同时扣除其对原点天体的引力加速度（即间接项），以保持坐标原点
   位于原点天体而非质心。

加速度公式（以原点天体 P\ :sub:`0` 为中心）：

.. math::

    a = - \mu_0 \frac{r}{|r|^3}
        - \sum_i \mu_i \left[
            \frac{r - r_i}{|r - r_i|^3} + \frac{r_i}{|r_i|^3}
          \right]

原点加速度口径
--------------
间接项 ``mu_i r_i / |r_i|^3`` 是所列摄动天体 i 对原点天体的点质量引力，与该天体对
航天器的直接项成对，口径同 ``GLOSSARY.md`` 的传播原点条目与力模型路径的
``ThirdBodyGravity``、``IndirectTerm``。未列入的天体对航天器与原点天体的引力同量
相消，只剩潮汐项。在星历位置视为给定的前提下，这就是本模型相对完整点质量模型的
全部误差。天体列表取地球、月球与太阳时，行星潮汐项在月球距离上为 0.9e-13 到
1.5e-12 km/s^2，金星下合前后最大，月球距离量级的地心初值传播一个会合周期的位置
影响相应为 0.15 km 到 2.9 km（2024-05-31 与 2020-05-30 两个历元的实测，取地月日
列表与加行星列表两次传播之差），按弧长平方增长。需要更小误差时把天体加进
``system.bodies``。

与参照比较时，两侧的天体列表要一致。在太阳系质心系只按同一列表积分、末态再减去
星历原点天体的状态，得到的不是同一模型。星历原点天体的加速度含全部天体，相当于在
原点天体系里叠加一个均匀加速度，大小等于未列入天体对该天体的直接引力，1 AU 附近
2e-10 km/s^2 量级，月球距离量级的地心初值一个会合周期的位置差实测在 1.5e2 km 到
6.3e2 km 之间（JD 2458999.5 到 2459001.5 与 JD 2460461.0 到 2460462.0 各隔半天的
八个历元），随历元变化。这类差值是两种口径之差，不是本模型的误差，不作误差或
验收指标。两侧列表一致时两种口径给出同一个点质量模型，残余差值与太阳对原点天体的
相对论修正同量级同方向，该项在 1 AU 处约 1.7e-13 km/s^2，实测一个会合周期 0.3 km
到 0.4 km。数值复算见 ``scripts/verify_ephemeris_origin_term.py``。

References
----------
- Battin, R. H. *An Introduction to the Methods of Astrodynamics*.
- Gurfil, P., & Seidelmann, P. K. *Celestial Mechanics and Astrodynamics*.
"""

from __future__ import annotations

import warnings
from collections.abc import Callable
from typing import Any, Literal

import numpy as np
import numpy.typing as npt

from e2m2e.exceptions import PropagationFailure
from e2m2e.integrators import propagate_with_state_py, propagate_with_stm_py, require_rust_extension

from .dynamics import Dynamics, finalize_rust_propagation
from .ephemeris_system import EphemerisSystem


class EphemerisDynamics(Dynamics):
    """星历 N 体动力学类，提供运动方程、STM 变分方程与轨道传播功能。

    Args:
        system: 星历系统配置，包含天体列表、SPICE 内核接口、参考系与原点天体等信息。

    Attributes:
        system: 星历系统对象（``EphemerisSystem`` ），提供 ``bodies`` /
            ``origin`` / ``get_gm`` / ``get_body_position`` 等星历接口。
        integrator: SciPy 积分器名称，默认 ``"DOP853"`` （8 阶 Runge-Kutta）。
        rtol: 相对积分容差。
        atol: 绝对积分容差。
        max_step: 积分器最大步长（秒）。
    """

    system: EphemerisSystem
    MIN_DISTANCE = 1e-6  # km (1 米)，防止除零的最小距离钳位

    def __init__(self, system: EphemerisSystem) -> None:
        # 调用基类 __init__（REQ-005），基类设置通用属性
        super().__init__(system)
        # 覆写星历动力学特有的配置
        self.integrator = "DOP853"
        self.max_step = 60.0  # 秒（物理单位），非无量纲

    def _get_eom_func(self, with_stm: bool) -> Callable:
        """返回星历 N 体运动方程函数"""
        if with_stm:
            return self.equations_with_stm
        return self.equations_of_motion

    def _get_max_step(self, t_span: tuple[float, float]) -> float:
        """自适应步长：根据传播时长调整最大步长，防止短弧段步长过大"""
        span_duration = abs(t_span[1] - t_span[0])
        if span_duration > 0:
            return min(self.max_step, span_duration / 10.0)
        return self.max_step

    def _propagate_with_stm(
        self,
        initial_state: np.ndarray,
        t_span: tuple[float, float],
        t_eval: npt.ArrayLike | None,
        max_step: float,
        with_jacobi: bool,
        events: list[Callable[[float, np.ndarray], float]] | None = None,
        backend: Literal["scipy", "rust"] | None = None,
    ) -> dict[str, Any]:
        """增广状态积分（含 STM），优先走 Rust 快速路径。

        Rust STM 路径不支持事件检测。全仓无调用者给 ``EphemerisDynamics`` 传
        ``events``，故 ``events`` 非 None 时直接 ``NotImplementedError``
        （显式报错优于静默回退 scipy）。``backend`` 仅透传签名（ADR 0020
        决策 4 参数形状一致），events 场景在本类直接报错。
        """
        if events is not None:
            raise NotImplementedError(
                "EphemerisDynamics 的 STM 传播不支持事件检测（events 非 None）；"
                "如需事件检测请改用 solve_ivp_events"
            )
        require_rust_extension("propagate_with_stm_py")
        return self._propagate_with_stm_rust(
            initial_state,
            t_span,
            t_eval,
            max_step,
        )

    def _propagate_with_stm_rust(
        self,
        initial_state: np.ndarray,
        t_span: tuple[float, float],
        t_eval: npt.ArrayLike | None,
        max_step: float,
    ) -> dict[str, Any]:
        """Rust 快速路径：调用 propagate_with_stm_py 完成 STM 传播。"""
        system: EphemerisSystem = self.system
        bodies = list(system.bodies)
        origin = system.origin
        gm_values = [float(gm) for gm in system.get_gm_values()]

        if t_eval is not None:
            t_eval_list = [float(t) for t in np.asarray(t_eval, dtype=float).ravel()]
        else:
            t_eval_list = [float(t_span[0]), float(t_span[1])]

        result = propagate_with_stm_py(
            bodies=bodies,
            origin=origin,
            gm_values=gm_values,
            t_span=(float(t_span[0]), float(t_span[1])),
            t_eval=t_eval_list,
            initial_state=[float(x) for x in initial_state[:6]],
            rtol=self.rtol,
            atol=self.atol,
            max_step=float(max_step),
        )

        return finalize_rust_propagation(
            self,
            result,
            t_eval_list,
            with_stm=True,
            error=PropagationFailure,
            label="Rust STM propagation",
        )

    def _propagate_state_only(
        self,
        initial_state: np.ndarray,
        t_span: tuple[float, float],
        t_eval: npt.ArrayLike | None,
        max_step: float,
        with_jacobi: bool,
        events: list[Callable[[float, np.ndarray], float]] | None = None,
        backend: Literal["scipy", "rust"] | None = None,
    ) -> dict[str, Any]:
        """纯状态积分（不含 STM），优先走 Rust 快速路径。

        Rust 纯状态路径与 STM 路径同用 ``solve_ivp_capped``，states 前 6 维
        与 STM 路径逐位一致（parity），且省去 42 维 STM 变分方程的开销。
        不支持事件检测；``events`` 非 None 时直接 ``NotImplementedError``。
        """
        if events is not None:
            raise NotImplementedError(
                "EphemerisDynamics 的纯状态传播不支持事件检测（events 非 None）；"
                "如需事件检测请改用 solve_ivp_events"
            )
        require_rust_extension("propagate_with_state_py")
        return self._propagate_state_rust(
            initial_state,
            t_span,
            t_eval,
            max_step,
        )

    def _propagate_state_rust(
        self,
        initial_state: np.ndarray,
        t_span: tuple[float, float],
        t_eval: npt.ArrayLike | None,
        max_step: float,
    ) -> dict[str, Any]:
        """Rust 快速路径：调用 propagate_with_state_py 完成纯状态传播。"""
        system: EphemerisSystem = self.system
        bodies = list(system.bodies)
        origin = system.origin
        gm_values = [float(gm) for gm in system.get_gm_values()]

        if t_eval is not None:
            t_eval_list = [float(t) for t in np.asarray(t_eval, dtype=float).ravel()]
        else:
            t_eval_list = [float(t_span[0]), float(t_span[1])]

        result = propagate_with_state_py(
            bodies=bodies,
            origin=origin,
            gm_values=gm_values,
            t_span=(float(t_span[0]), float(t_span[1])),
            t_eval=t_eval_list,
            initial_state=[float(x) for x in initial_state[:6]],
            rtol=self.rtol,
            atol=self.atol,
            max_step=float(max_step),
        )

        return finalize_rust_propagation(
            self,
            result,
            t_eval_list,
            with_stm=False,
            error=PropagationFailure,
            label="Rust propagation",
        )

    def _compute_acc_and_jacobian(
        self,
        t: float,
        r_sc: npt.NDArray[np.floating],
        need_jacobian: bool = False,
    ) -> tuple[npt.NDArray[np.floating], npt.NDArray[np.floating] | None]:
        """单次遍历所有天体，同时计算加速度和（可选）雅可比矩阵。

        将加速度计算和雅可比计算合并到一次循环中，避免对 SPICE 的重复查询。

        Args:
            t: 历元时刻（ephemeris seconds past J2000）。
            r_sc: 航天器位置向量，形状 ``(3,)``。
            need_jacobian: 是否同时计算 partial a/partial r。

        Returns:
            (acc, dacc_dr) 元组。acc 形状 (3,)，dacc_dr 形状 (3,3) 或 None。
        """
        acc = np.zeros(3)
        dacc_dr = np.zeros((3, 3)) if need_jacobian else None

        for body in self.system.bodies:
            gm = self.system.get_gm(body)
            if body == self.system.origin:
                r_norm: float = float(np.linalg.norm(r_sc))
                if r_norm < self.MIN_DISTANCE:
                    warnings.warn(
                        f"Spacecraft at origin body center (|r|={r_norm:.2e} km), "
                        f"clamping to MIN_DISTANCE={self.MIN_DISTANCE} km",
                        stacklevel=3,
                    )
                    r_norm = float(self.MIN_DISTANCE)
                acc -= gm * r_sc / r_norm**3
                if dacc_dr is not None:
                    dacc_dr -= gm * (np.eye(3) / r_norm**3 - 3.0 * np.outer(r_sc, r_sc) / r_norm**5)
            else:
                r_ob = self.system.get_body_position(body, t)
                r_bsc = r_sc - r_ob
                r_bsc_norm: float = float(np.linalg.norm(r_bsc))
                r_ob_norm: float = float(np.linalg.norm(r_ob))
                if r_bsc_norm < self.MIN_DISTANCE:
                    warnings.warn(
                        f"Spacecraft at perturbing body {body} center "
                        f"(|r_bsc|={r_bsc_norm:.2e} km), "
                        f"clamping to MIN_DISTANCE={self.MIN_DISTANCE} km",
                        stacklevel=3,
                    )
                    r_bsc_norm = float(self.MIN_DISTANCE)
                if r_ob_norm < self.MIN_DISTANCE:
                    r_ob_norm = float(self.MIN_DISTANCE)
                acc -= gm * (r_bsc / r_bsc_norm**3 + r_ob / r_ob_norm**3)
                # 间接项 r_ob/r_ob_norm^3 不依赖于航天器位置，故 partial/partial r_sc = 0，
                # 仅对主项 r_bsc/r_bsc_norm^3 求偏导
                if dacc_dr is not None:
                    dacc_dr -= gm * (
                        np.eye(3) / r_bsc_norm**3 - 3.0 * np.outer(r_bsc, r_bsc) / r_bsc_norm**5
                    )

        return acc, dacc_dr

    def equations_of_motion(
        self, t: float, state: npt.NDArray[np.floating]
    ) -> npt.NDArray[np.floating]:
        """计算受限 N 体问题的运动方程右端项（加速度）。

        对每个天体分别处理：

        - **原点天体**：中心引力 ``-mu_0 r/|r|^3``。
        - **摄动天体**：第三体摄动 ``-mu_i [(r-r_i)/|r-r_i|^3 + r_i/|r_i|^3]``；
          第二项为间接项（扣除摄动天体对原点的引力）。

        Args:
            t: 历元时刻（ephemeris seconds past J2000），用于查询天体星历位置。
            state: 航天器状态向量，形状 ``(6,)``，前 3 个元素为位置 [km]，
                后 3 个元素为速度 [km/s]。

        Returns:
            状态导数向量，形状 ``(6,)``，即 ``[v, a]``。
        """
        r_sc = state[:3]
        v_sc = state[3:]

        acc, _ = self._compute_acc_and_jacobian(t, r_sc, need_jacobian=False)
        return np.concatenate([v_sc, acc])

    def compute_jacobian_A(
        self, t: float, state: npt.NDArray[np.floating]
    ) -> npt.NDArray[np.floating]:
        """计算星历 N 体状态方程的雅可比矩阵 A(t)。

        A = | 0_3_x_3  I_3_x_3 |
            | U_3_x_3  0_3_x_3 |

        其中 U = partial a/partial r 是加速度对位置的偏导数 (3x3)。
        N 体问题中无速度相关力，因此 partial a/partial v = 0。

        Args:
            t: 历元时刻（ephemeris seconds past J2000）。
            state: 航天器状态向量，形状 ``(6,)``。

        Returns:
            雅可比矩阵，形状 ``(6, 6)``。
        """
        r_sc = state[:3]

        _, dacc_dr = self._compute_acc_and_jacobian(t, r_sc, need_jacobian=True)

        A = np.zeros((6, 6))
        A[:3, 3:] = np.eye(3)
        A[3:, :3] = dacc_dr
        return A

    def equations_with_stm(
        self, t: float, augmented_state: npt.NDArray[np.floating]
    ) -> npt.NDArray[np.floating]:
        """计算含状态转移矩阵 (STM) 的增广运动方程右端项。

        增广状态向量布局：``[r(3), v(3), Phi(36)]``，共 42 维。
        其中 Phi 为 6×6 状态转移矩阵按行展平。

        Args:
            t: 历元时刻（ephemeris seconds past J2000）。
            augmented_state: 增广状态向量，形状 ``(42,)``。

        Returns:
            增广状态导数向量，形状 ``(42,)``，即 ``[v, a, dPhi/dt_flat]``。
        """
        state = augmented_state[:6]
        r_sc = state[:3]
        stm = augmented_state[6:].reshape((6, 6))

        # 单次遍历同时获取加速度和雅可比，避免重复 SPICE 查询
        acc, dacc_dr = self._compute_acc_and_jacobian(t, r_sc, need_jacobian=True)

        A = np.zeros((6, 6))
        A[:3, 3:] = np.eye(3)
        A[3:, :3] = dacc_dr
        stm_dot = A @ stm

        state_deriv = np.concatenate([state[3:], acc])
        return np.concatenate([state_deriv, stm_dot.flatten()])

    def __str__(self):
        return f"EphemerisDynamics(system={self.system}, integrator='{self.integrator}')"

    def __repr__(self):
        return (
            f"EphemerisDynamics(system={self.system}, integrator='{self.integrator}', "
            f"rtol={self.rtol}, atol={self.atol}, max_step={self.max_step})"
        )
