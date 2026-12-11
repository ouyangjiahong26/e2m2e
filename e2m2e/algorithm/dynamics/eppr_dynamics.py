"""Earth-Moon EPPR 系内的时空动力学（``EPPRDynamics``）。

状态与 CR3BP 同为无量纲：位置以瞬时地月距离 d(t) 为单位（地球在 (-mu,0,0)、月球
在 (1-mu,0,0)），时间以 t_c 为单位。运动方程把两主星引力与旋转-脉动系全部惯性项
一并写出（帧量由 ``EPPRFrameModel`` 从真实星历供给）：

.. math::

    \\ddot{\\xi} = \\rho^{-3} g
        + W \\times (-2\\xi' + v_s \\xi + \\xi \\times W)
        + \\xi \\times \\dot{W}
        + a_{bc} + r_s \\xi + v_s \\xi'

其中 :math:`\\rho = d/l^*`、:math:`v_s = -2 t_c \\dot d / d`、
:math:`r_s = -t_c^2 \\ddot d / d`、:math:`W = t_c \\omega`、
:math:`\\dot W = t_c^2 \\dot\\omega`、:math:`a_{bc} = -(t_c^2/d) R^\\top a_{bc}^{\\rm J2000}`，
:math:`g` 为两主星与各第三体在 xi 单位下的牛顿引力：

.. math::

    g = -\\frac{\\mu_E}{|\\xi - \\xi_E|^3}(\\xi - \\xi_E)
        - \\frac{\\mu_M}{|\\xi - \\xi_M|^3}(\\xi - \\xi_M)
        - \\sum_k \\frac{\\mu_k}{|\\xi - x_k|^3}(\\xi - x_k)

其中 :math:`\\mu_E = GM_E t_c^2/l^{*3}`、:math:`\\mu_M = GM_M t_c^2/l^{*3}` 与
:math:`\\mu_k = GM_k t_c^2/l^{*3}`，GM 一律取已加载星历内核的取值（ADR 0048 决策
1），由 ``EPPRFrameModel`` 经 ``SPICEManager.get_gm`` 随帧量给出。帧量模型不带 SPICE
时没有星历 GM，取 CR3BP 约定 :math:`GM_E t_c^2/l^{*3} = 1 - \\mu`、
:math:`GM_M t_c^2/l^{*3} = \\mu`。``mu`` 只决定两主星的无量纲位置与质心偏移，不定
GM。默认内核 de440s 的 GM 取自 DE440，与 CR3BP 的 DE421 基准并存时两主星无量纲 GM
之和不再是 1，相对差 -1.6e-8。:math:`x_k` 为第三体相对地月质心的帧坐标除以瞬时
地月距离。第三体默认取太阳，可由 ``EPPRSystem`` 配置。配置为空时方程退回
两主星模型，它与完整三体模型在一个会合周期相差约
:math:`\\frac{1}{2} a_{sun} \\tau^2`（1e7 km 量级），真实星历的长弧不要用空配置。

平面退化（W=(0,0,omega)）时逐项化为
``crates/e2m2e-hjb-dynamics`` 的 ``EphemerisPlanar`` 平面漂移项。两主星 GM 取 CR3BP
约定，且圆形星历（d equiv lstar、omega equiv 1/t_c、脉冲项为零）时精确退化为
CR3BP。

:math:`a_{bc}^{\\rm J2000}` 取星历地月质心的绝对加速度，由 ``EPPRFrameModel`` 对星历
速度做中心差分得到，等于地球相对太阳系质心的加速度加 :math:`\\mu` 乘月球相对地球的
加速度。它是帧量的运动学换算量，用来把方程锚到随星历平动的质心原点，含星历里的全部
天体，不是所配置第三体对地月质心的点质量引力之和。

直接引力只取两主星与所配置的第三体。列入的天体在 :math:`a_{bc}` 里的份额与它的直接项
成对。未列入的天体只出现在 :math:`a_{bc}` 里，等于在地月质心系叠加一个均匀加速度，
大小等于该天体对地月质心的直接引力，随弧长平方增长。默认只配太阳时，这一项是行星对
地月质心的直接引力，约 2e-10 km/s^2，JD 2458999.5 到 2459001.5 与 JD 2460461.0 到
2460462.0 各隔半天的八个历元上在 1.7e-10 km/s^2 到 2.2e-10 km/s^2 之间。地月距离量级
的地心初值，历元 JD 2459000.0 处传播 1 天约 0.8 km，5 天约 19 km，一个会合周期
490 km，八个历元上一个会合周期为 1.5e2 km 到 6.3e2 km。位置影响都取默认配置与加七颗
行星配置两次传播之差，各数值由 ``scripts/verify_eppr_synodic_period.py`` 复算。需要更小
误差时把天体加进 ``third_bodies``。

与参照比较时，两侧的天体列表要一致。同一列表的太阳系质心系直接积分是本模型的同模型
参照，见 ``scripts/verify_eppr_synodic_period.py``。``EphemerisDynamics`` 的受限 N 体
模型把原点加速度取为所列天体对地球的点质量引力之和，与本模型的 :math:`a_{bc}` 定义
不同，两种定义的差由两部分组成，一是未列入天体对地球的直接引力，二是星历所含的相对论
修正。两侧都取地月日加七颗行星时，这个差只剩太阳对地球相对论修正的量级，两种定义给出
同一个点质量模型，实测一个会合周期 0.3 km 到 0.4 km。EPPR 默认只配太阳而
``EphemerisDynamics`` 取地月日时，前者的 :math:`a_{bc}` 含行星对地球的引力，后者的原点
加速度不含，两者不是同一模型，差值属两种定义之差，不作误差或验收指标。

时变系统无 Jacobi 积分、无可解析变分矩阵：``compute_jacobi_constant`` 与
``with_stm=True`` 均抛 ``NotImplementedError``（``BCR4BPDynamics`` 先例）。
传播走 ``Dynamics`` 基类 scipy 路径，不接 Rust 后端。
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import numpy.typing as npt

from .dynamics import Dynamics
from .eppr_system import EPPRSystem


class EPPRDynamics(Dynamics):
    """EPPR 系内的时空运动方程（无量纲时间 tau）。

    Attributes:
        system: ``EPPRSystem``，提供 mu、特征尺度与帧量模型。
    """

    system: EPPRSystem

    def __init__(self, system: EPPRSystem) -> None:
        """初始化 EPPR 动力学。

        Args:
            system: ``EPPRSystem`` 对象。
        """
        super().__init__(system)

    def _get_eom_func(self, with_stm: bool) -> Callable:
        """返回 EPPR 运动方程函数。EPPR 不提供 STM 版本。"""
        if with_stm:
            raise NotImplementedError("EPPR 为时变系统，不提供状态转移矩阵（无可解析变分矩阵）")
        return self.equations_of_motion

    def equations_of_motion(
        self, t: float, state: npt.NDArray[np.floating]
    ) -> npt.NDArray[np.floating]:
        """六维状态向量的运动方程（显式含时间 tau）。

        两主星与各配置第三体的直接引力同尺度进入方程（先按 rho^-3 缩放），帧量由
        系统帧量模型在 tau 对应时刻给出。GM 一律取帧量快照携带的已加载星历内核的取值，
        快照不带两主星 GM 时（合成帧量模型）退回 1 - mu 与 mu。

        Args:
            t: 无量纲时间 tau（帧量随 tau 变化，不能忽略）。
            state: 状态向量 ``[x, y, z, vx, vy, vz]``（无量纲，EPPR 系）。

        Returns:
            状态导数 ``[vx, vy, vz, ax, ay, az]``。
        """
        system = self.system
        t_c = system.characteristic_time
        lstar = system.characteristic_length
        frame_state = system.frame_model.frame_state(system.et0 + t * t_c)

        rho = frame_state.distance / lstar
        g_scale = rho**-3.0
        v_scale = -2.0 * (t_c * frame_state.distance_rate) / frame_state.distance
        r_scale = -(t_c * t_c * frame_state.distance_accel) / frame_state.distance
        omega = t_c * frame_state.angular_velocity
        omega_dot = t_c * t_c * frame_state.angular_acceleration
        barycenter_accel = -(frame_state.rotation.T @ frame_state.barycenter_accel) * (
            t_c * t_c / frame_state.distance
        )

        position = np.asarray(state[:3], dtype=float)
        velocity = np.asarray(state[3:], dtype=float)
        mu = float(system.mu)
        scale = t_c * t_c / lstar**3

        r1 = position - np.array([-mu, 0.0, 0.0])
        r2 = position - np.array([1.0 - mu, 0.0, 0.0])
        r1_norm = max(float(np.linalg.norm(r1)), self.MIN_DISTANCE)
        r2_norm = max(float(np.linalg.norm(r2)), self.MIN_DISTANCE)
        # 两主星的 GM 跟随已加载星历内核的取值（ADR 0048 决策 1），与第三体同式换算。
        # 帧量快照不带星历 GM 时退回 CR3BP 约定。mu 只定两主星的位置，不定 GM。
        primaries_gm = frame_state.ephemeris_primaries_gm()
        if primaries_gm is None:
            gm_primary, gm_secondary = 1.0 - mu, mu
        else:
            gm_primary, gm_secondary = primaries_gm[0] * scale, primaries_gm[1] * scale
        gravity = -gm_primary * r1 / r1_norm**3 - gm_secondary * r2 / r2_norm**3
        for third_body in frame_state.third_bodies:
            offset = position - third_body.position / frame_state.distance
            offset_norm = max(float(np.linalg.norm(offset)), self.MIN_DISTANCE)
            gravity -= third_body.gm * scale * offset / offset_norm**3

        acceleration = (
            g_scale * gravity
            + np.cross(omega, -2.0 * velocity + v_scale * position + np.cross(position, omega))
            + np.cross(position, omega_dot)
            + barycenter_accel
            + r_scale * position
            + v_scale * velocity
        )
        return np.concatenate([velocity, acceleration])

    def compute_jacobi_constant(self, state: npt.ArrayLike) -> float:
        """EPPR 是时变系统，无 Jacobi 积分。"""
        raise NotImplementedError("EPPR 是时变系统，无 Jacobi 积分")

    def _handle_jacobi(self, states: np.ndarray, out: dict[str, Any]) -> dict[str, Any]:
        """EPPR 无 Jacobi 积分，``with_jacobi=True`` 时报错。"""
        raise NotImplementedError("EPPR 是时变系统，无 Jacobi 积分")

    def __str__(self):
        return f"EPPRDynamics(system={self.system}, integrator='{self.integrator}')"

    def __repr__(self):
        return (
            f"EPPRDynamics(system={self.system}, integrator='{self.integrator}', "
            f"rtol={self.rtol}, atol={self.atol}, max_step={self.max_step})"
        )
