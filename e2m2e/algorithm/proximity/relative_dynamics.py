"""CR3BP 相对运动动力学（主题 3）。

在目标轨道邻域内线性化 CR3BP 动力学，得到时变相对运动方程（RLM）。
相对状态 rho = [delta r, delta v] 在目标帧下定义，默认会合系（Synodic），随目标轨道
演化。

核心组件：
- :class:`TargetOrbit`：目标轨道包装，提供任意时刻状态查询
- :class:`RelativeDynamics`：RLM 线性化 + 相对状态/STM 传播

坐标系约定：相对状态的数据帧由 :attr:`TargetOrbit.frame` 声明。默认
``synodic_barycentric_nd`` 为 CR3BP 会合系无量纲状态，``gcrs_km`` 为
地心惯性公里与公里每秒，时间坐标为 J2000 起算的 ET 秒。LVLH 转换由
:meth:`RelativeDynamics.to_lvlh` 与
:meth:`RelativeDynamics.from_lvlh` 提供，基构造与
:class:`~e2m2e.algorithm.coordinate.LVLHAxes` 共用
:func:`~e2m2e.algorithm.coordinate.lvlh_basis`。参考体默认双质心，可选
地球与月球，只改变轴向，不改变相对状态的参考原点。会合系的参考体位置
取 CR3BP 常数，``gcrs_km`` 的参考体位置取星历系统中的天体位置。会合系
目标法向取会合速度，``gcrs_km`` 目标法向取目标状态自身的惯性速度，不减去
参考体速度。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Literal, Protocol, cast, overload

import numpy as np
import numpy.typing as npt

from e2m2e.integrators import RkMethod, solve_ivp_events

from ...data.templates.enums import LVLHReference
from ..coordinate.standard_dynamic_axes import lvlh_basis, reference_body_position

if TYPE_CHECKING:
    from ...data.types.orbit import Orbit


#: 目标状态的数据帧。``synodic_barycentric_nd`` 是 CR3BP 会合系无量纲
#: 状态，``gcrs_km`` 是地心惯性公里与公里每秒（ADR 0040 修订词汇）。
TargetFrame = Literal["synodic_barycentric_nd", "gcrs_km"]

_FRAME_SYNODIC_BARYCENTRIC_ND: TargetFrame = "synodic_barycentric_nd"
_FRAME_GCRS_KM: TargetFrame = "gcrs_km"
_TARGET_FRAMES = frozenset((_FRAME_SYNODIC_BARYCENTRIC_ND, _FRAME_GCRS_KM))


@dataclass
class RelativeState:
    """相对状态。

    单位随目标帧变化：会合系为 CR3BP 无量纲单位，``gcrs_km`` 帧为 km 与
    km/s。

    Attributes:
        rho: 相对位置，形状 ``(3,)``。会合系为无量纲（CR3BP DU），
            ``gcrs_km`` 帧为 km
        rho_dot: 相对速度，形状 ``(3,)``。会合系为无量纲（CR3BP DU/TU），
            ``gcrs_km`` 帧为 km/s
        frame: 坐标系标签，``"Synodic"`` 或 ``"LVLH"``。``"LVLH"`` 不记录
            参考体，参考体由产生该状态的转换调用决定
        epoch: 参考历元（目标轨道时间坐标）
    """

    rho: np.ndarray
    rho_dot: np.ndarray
    frame: str
    epoch: float


class TargetOrbit:
    """目标轨道包装：任意时刻状态查询。

    线性插值（C^0 连续）。对长期高精度需求，后续可升级为三次样条。

    Args:
        orbit: 目标轨道，``states`` 与 ``times`` 的数据帧由 ``frame`` 声明。
        frame: 目标状态的数据帧，取 ``synodic_barycentric_nd``（CR3BP 会合系
            无量纲）或 ``gcrs_km``（地心惯性公里与公里每秒），默认前者。
            ``gcrs_km`` 的 ``times`` 与查询历元取 J2000 起算的 ET 秒，状态
            相对原点地球。帧决定 :class:`RelativeDynamics` 的 LVLH 参考体
            位置来源。

    Raises:
        ValueError: 帧取值不在允许集合内，或轨道数据点少于 2 个。
    """

    def __init__(
        self,
        orbit: Orbit,
        frame: TargetFrame = _FRAME_SYNODIC_BARYCENTRIC_ND,
    ) -> None:
        if frame not in _TARGET_FRAMES:
            raise ValueError(f"不支持的目标帧 {frame!r}，允许取值为 {sorted(_TARGET_FRAMES)}")
        self._frame: TargetFrame = frame
        self._orbit = orbit
        self._times = np.asarray(orbit.times, dtype=float)
        self._states = np.asarray(orbit.states, dtype=float)
        if self._times.shape[0] < 2:
            raise ValueError("目标轨道至少需要 2 个数据点")

    @property
    def frame(self) -> TargetFrame:
        """目标状态的数据帧。"""
        return self._frame

    @property
    def t_span(self) -> tuple[float, float]:
        """轨道覆盖的时间范围。"""
        return float(self._times[0]), float(self._times[-1])

    def state_at(self, t: float) -> np.ndarray:
        """线性插值取 t 时刻目标状态，形状 ``(6,)``。

        Args:
            t: 时间（与轨道 times 同坐标），``gcrs_km`` 下为 ET 秒

        Returns:
            目标状态 ``[x, y, z, vx, vy, vz]``

        Raises:
            ValueError: t 超出轨道时间范围
        """
        t = float(t)
        t0, t1 = self.t_span
        if t < t0 or t > t1:
            raise ValueError(f"查询时间 {t} 超出轨道范围 [{t0}, {t1}]")
        idx = int(np.searchsorted(self._times, t, side="right")) - 1
        idx = min(idx, self._times.shape[0] - 2)
        dt = self._times[idx + 1] - self._times[idx]
        w = (t - self._times[idx]) / dt if dt > 0 else 0.0
        return (1 - w) * self._states[idx] + w * self._states[idx + 1]


class _SystemLike(Protocol):
    """动力学系统协议的最小接口（仅声明 `mu`）。"""

    mu: float


class _EphemerisSystemLike(Protocol):
    """``gcrs_km`` 帧所需的星历系统最小接口。"""

    origin: str
    bodies: list[str]

    def get_body_position(self, body: str, et: float) -> npt.NDArray[np.floating]: ...

    def get_gm(self, body: str) -> float: ...


class DynamicsLike(Protocol):
    """鸭子类型协议：描述 ``CR3BPDynamics`` / ``EphemerisDynamics`` 的公共接口。

    相对运动动力学模块通过此协议访问底层绝对动力学对象，不依赖具体类。
    """

    system: _SystemLike

    @overload
    def compute_jacobian_A(self, state: npt.NDArray[np.floating]) -> np.ndarray: ...

    @overload
    def compute_jacobian_A(self, t: float, state: npt.NDArray[np.floating]) -> np.ndarray: ...

    def propagate(
        self,
        initial_state: npt.ArrayLike,
        t_span: tuple[float, float],
        t_eval: npt.ArrayLike | None = None,
        with_stm: bool = False,
        with_jacobi: bool = False,
        events: None = None,
    ) -> dict[str, Any]: ...

    def equations_of_motion(
        self, t: float, state: npt.NDArray[np.floating]
    ) -> npt.NDArray[np.floating]: ...


class RelativeDynamics:
    """相对运动动力学（RLM 时变线性化）。

    在目标轨道邻域内把动力学线性化，得到时变相对运动方程：

        delta x_dot = A(t) delta x

    其中 A(t) 由 ``dynamics.compute_jacobian_A(t, state)`` 在目标状态处求值。
    支持 CR3BP（`CR3BPDynamics`）和星历（`EphemerisDynamics`）两套动力学，
    鸭子类型适配：只要对象有 ``compute_jacobian_A(t, state)`` 和
    ``propagate(..., with_stm=True)`` 即可。
    """

    def __init__(self, target: TargetOrbit, dynamics: DynamicsLike) -> None:
        self.target = target
        self.dynamics = dynamics

    def linear_model(self, t: float) -> np.ndarray:
        """返回 t 时刻 RLM 的 A(t) 矩阵，形状 ``(6, 6)``。

        CR3BP：A = [[0, I], [U, Omega]]，U 为伪势能 Hessian，Omega 为科里奥利项。
        星历：A = [[0, I], [partial a/partial r, 0]]，partial a/partial r 为 N 体引力雅可比。
        """
        state = self.target.state_at(t)
        # 鸭子类型适配：CR3BP 是 compute_jacobian_A(state)，
        # 星历是 compute_jacobian_A(t, state)
        try:
            return self.dynamics.compute_jacobian_A(t, state)
        except TypeError:
            return self.dynamics.compute_jacobian_A(state)

    def propagate(
        self,
        rho0: npt.ArrayLike,
        t_span: tuple[float, float],
        *,
        rtol: float = 1e-10,
        atol: float = 1e-12,
        max_step: float | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        """传播相对状态（6 维）。

        在目标轨道上逐点线性化，用变步长 PD78（DOP853）积分
        delta x_dot = A(t)delta x。PD78 的时间节点都不超过 1，不会在目标
        轨道的时间范围之外求目标状态。

        Args:
            rho0: 初始相对状态 ``[delta r, delta v]``，形状 ``(6,)``
            t_span: 传播区间 ``(t0, tf)``
            rtol, atol: 积分容差
            max_step: 最大步长，None 时自动

        Returns:
            ``(times, rhos)``：times 形状 ``(n,)``，rhos 形状 ``(n, 6)``
        """
        rho0 = np.asarray(rho0, dtype=float)
        if rho0.shape != (6,):
            raise ValueError(f"rho0 形状须为 (6,)，得到 {rho0.shape}")

        def eom(t: float, rho: np.ndarray) -> np.ndarray:
            A = self.linear_model(t)
            return A @ rho

        # 均匀采样输出
        n = max(int((t_span[1] - t_span[0]) / (max_step or 0.01)) + 1, 2)
        t_eval = np.linspace(t_span[0], t_span[1], n)

        result = solve_ivp_events(
            t_span,
            rho0,
            t_eval,
            rtol,
            atol,
            eom,
            events=[],
            method=RkMethod.PD78,
            max_step=max_step,
        )
        times = np.asarray(result["time"], dtype=float)
        rhos = np.asarray(result["states"], dtype=float)
        # 防御性校验：Rust 侧提前退出（如 max_steps 耗尽）须暴露，不允许把
        # 截断结果当完整轨迹返回（照抄 dynamics.py）。
        if len(times) != n:
            raise RuntimeError(f"相对传播返回 {len(times)} / {n} 个时间点，轨迹被截断")
        return times, rhos

    def propagate_with_stm(
        self,
        rho0: npt.ArrayLike,
        t_span: tuple[float, float],
        *,
        rtol: float = 1e-10,
        atol: float = 1e-12,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """传播相对状态 + 相对 STM（42 维增广）。

        相对 STM Phi_rel(t, t_0) 满足 delta x(t) = Phi_rel(t, t_0) delta x(t_0)。
        由于线性化在同一会合系下，Phi_rel = Phi_abs（绝对 STM）。
        本方法复用 :meth:`CR3BPDynamics.propagate` 的 with_stm=True，
        在目标轨道上传播绝对 STM，即得相对 STM。

        Args:
            rho0: 初始相对状态 ``[delta r, delta v]``，形状 ``(6,)``
            t_span: 传播区间

        Returns:
            ``(times, rhos, stms)``：stms 形状 ``(n, 6, 6)``
        """
        rho0 = np.asarray(rho0, dtype=float)
        # 用目标轨道初始状态传播绝对 STM
        state0 = self.target.state_at(t_span[0])
        result = self.dynamics.propagate(
            state0, t_span, with_stm=True, t_eval=np.linspace(*t_span, 100)
        )
        stms = result["stm"]  # (n, 6, 6)
        times = result["time"]

        # 相对状态用 STM 直接计算（比线性化积分更一致）
        # delta x(t) = Phi(t, t_0) delta x(t_0)
        rhos = np.empty((times.shape[0], 6))
        for i in range(times.shape[0]):
            rhos[i] = stms[i] @ rho0

        return times, rhos, stms

    # ------------------------------------------------------------------
    # 非线性相对运动方程（牛顿式）与 Encke 改写
    # ------------------------------------------------------------------

    def _absolute_eom(self, state: np.ndarray) -> np.ndarray:
        """CR3BP 绝对动力学右端（会合系）。"""
        return self.dynamics.equations_of_motion(0.0, state)

    def nonlinear_eom(self, t: float, rho: np.ndarray) -> np.ndarray:
        """非线性相对运动方程右端（牛顿式，两式相减）。

        delta x_ddot = f(x_target + delta x) - f(x_target)

        近距离时两式相减产生截断误差（Cuevas del Valle 2022）。
        供对比验证用。实际传播建议用 :meth:`encke_eom`。

        Args:
            t: 时间
            rho: 相对状态 ``[delta r, delta v]``，形状 ``(6,)``

        Returns:
            相对状态导数 ``[delta v, delta a]``
        """
        target_state = self.target.state_at(t)
        chaser_state = target_state + rho
        f_target = self._absolute_eom(target_state)
        f_chaser = self._absolute_eom(chaser_state)
        return f_chaser - f_target

    def encke_eom(self, t: float, rho: np.ndarray) -> np.ndarray:
        """Encke 改写的非线性相对运动方程右端。

        把引力加速度差分项改写为 Encke 形式，避免近距离 ``1/r^3``
        两式相减的截断误差。精度比牛顿式提升一个量级（Cuevas del Valle 2022）。

        对每个引力中心，Encke 公式（Battin 标准形式）：

            ``a_grav(r + delta r) - a_grav(r) = -mu/|r|^3 [f(q)·q·r + g(q)·delta r]``

        其中 ``q = (2r·delta r + |delta r|^2)/|r|^2``，
        ``f(q) = ((1+q)^(-3/2) - 1)/q`` （q 趋于 0 时 f 趋于 -3/2，用级数展开），
        ``g(q) = (1+q)^(-3/2)``。

        Args:
            t: 时间
            rho: 相对状态 ``[delta r, delta v]``，形状 ``(6,)``

        Returns:
            相对状态导数 ``[delta v, delta a]``
        """
        mu = self.dynamics.system.mu
        target_state = self.target.state_at(t)
        dr = rho[:3]
        dv = rho[3:]

        # 伪势能梯度差（离心力 + 科里奥利力，线性项直接相减）
        x, y, z = target_state[0], target_state[1], target_state[2]
        dx, dy, _ = dr[0], dr[1], dr[2]

        # 离心力差（伪势能二次项）：partial Omega/partial x 中的 x 项
        da_centrifugal = np.array([dx, dy, 0.0])

        # 科里奥利力差：2 omega×delta v（CR3BP 旋转系角速度 omega = 1，z 轴）
        da_coriolis = np.array([2.0 * dv[1], -2.0 * dv[0], 0.0])

        # 引力差（Encke 改写）：两个引力中心
        # 主天体 1（质量 1-mu，位于 (-mu, 0, 0)）
        r1 = np.array([x + mu, y, z])
        r1_norm = np.linalg.norm(r1)
        q1 = (2.0 * np.dot(r1, dr) + np.dot(dr, dr)) / (r1_norm * r1_norm)
        f1 = _encke_f(q1)
        g1 = (1.0 + q1) ** (-1.5)
        da_grav1 = -(1.0 - mu) / (r1_norm**3) * (f1 * q1 * r1 + g1 * dr)

        # 主天体 2（质量 mu，位于 (1-mu, 0, 0)）
        r2 = np.array([x - 1.0 + mu, y, z])
        r2_norm = np.linalg.norm(r2)
        q2 = (2.0 * np.dot(r2, dr) + np.dot(dr, dr)) / (r2_norm * r2_norm)
        f2 = _encke_f(q2)
        g2 = (1.0 + q2) ** (-1.5)
        da_grav2 = -mu / (r2_norm**3) * (f2 * q2 * r2 + g2 * dr)

        da = da_centrifugal + da_coriolis + da_grav1 + da_grav2
        return np.concatenate([dv, da])

    def propagate_nonlinear(
        self,
        rho0: npt.ArrayLike,
        t_span: tuple[float, float],
        *,
        method: str = "encke",
        rtol: float = 1e-10,
        atol: float = 1e-12,
        max_step: float | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        """传播相对状态（非线性方程）。

        积分用变步长 PD78（DOP853），时间节点都不超过 1，不会在目标轨道的
        时间范围之外求目标状态。

        Args:
            rho0: 初始相对状态 ``[delta r, delta v]``，形状 ``(6,)``
            t_span: 传播区间
            method: ``"encke"`` （推荐）或 ``"newton"`` （两式相减，精度低）
            rtol, atol: 积分容差
            max_step: 最大步长

        Returns:
            ``(times, rhos)``
        """
        rho0 = np.asarray(rho0, dtype=float)
        if rho0.shape != (6,):
            raise ValueError(f"rho0 形状须为 (6,)，得到 {rho0.shape}")

        eom = self.encke_eom if method == "encke" else self.nonlinear_eom
        n = max(int((t_span[1] - t_span[0]) / (max_step or 0.01)) + 1, 2)
        t_eval = np.linspace(t_span[0], t_span[1], n)

        result = solve_ivp_events(
            t_span,
            rho0,
            t_eval,
            rtol,
            atol,
            eom,
            events=[],
            method=RkMethod.PD78,
            max_step=max_step,
        )
        times = np.asarray(result["time"], dtype=float)
        rhos = np.asarray(result["states"], dtype=float)
        if len(times) != n:
            raise RuntimeError(f"非线性相对传播返回 {len(times)} / {n} 个时间点，轨迹被截断")
        return times, rhos

    # ------------------------------------------------------------------
    # 星历相对运动（EphemerisDynamics）
    # ------------------------------------------------------------------

    def ephemeris_linear_model(self, t: float) -> np.ndarray:
        """星历 RLM 的 A(t) 矩阵（同 :meth:`linear_model`，显式命名）。"""
        return self.linear_model(t)

    def ephemeris_encke_eom(self, t: float, rho: np.ndarray) -> np.ndarray:
        """星历 Encke 改写的非线性相对运动方程右端（预留）。

        星历惯性系无科里奥利/离心项，Encke 公式需按 N 体逐项改写
        （每个天体的直接项差 Encke 化，间接项与位置无关直接相消）。
        当前版本暂用牛顿式两式相减，后续实现。

        Args:
            t: 时间
            rho: 相对状态 ``[delta r, delta v]``，形状 ``(6,)``

        Returns:
            相对状态导数 ``[delta v, delta a]``
        """
        # 当前用牛顿式。Encke 星历版留后续（需访问 ForceModel 各力分量）
        return self.nonlinear_eom(t, rho)

    # ------------------------------------------------------------------
    # LVLH 系相对状态转换
    # ------------------------------------------------------------------

    def lvlh_rotation(
        self,
        t: float,
        reference: LVLHReference = LVLHReference.BARYCENTER,
    ) -> np.ndarray:
        """返回 t 时刻的 LVLH 旋转矩阵 R，列为径向、切向与法向基矢。

        R 的列同 :func:`lvlh_basis` 的约定（``[r_hat, V_hat, h_hat]``），参考体只
        决定三根轴的方向。位置由 LVLH 转到目标帧用 ``R @ rho_lvlh``，
        反向用 ``R^T @ rho``。速度变换还须叠加 R_dot 项。

        参考体位置按 :attr:`TargetOrbit.frame` 分派。``synodic_barycentric_nd``
        取 CR3BP 会合系常数，``gcrs_km`` 取星历系统在 t 时刻的天体位置。
        天体位置查询使用星历系统自己的参考系，调用方负责让目标状态与该
        参考系一致，本方法校验星历系统原点为地球。

        法向的构造随目标帧变化。``synodic_barycentric_nd`` 用目标状态的
        会合速度，参考体在会合系中静止。``gcrs_km`` 用目标状态自身的惯性
        速度，不减去参考体速度。两种帧下参考体位置都参与径向与法向的
        相对位置，参考体速度不参与。

        Args:
            t: 参考历元，``gcrs_km`` 下为 J2000 起算的 ET 秒
            reference: LVLH 参考体，默认双质心

        Returns:
            旋转矩阵，形状 ``(3, 3)``

        Raises:
            ValueError: 参考体取值无效、参考体位置无法确定，或目标状态相对参考体退化
        """
        target_state = self.target.state_at(t)
        body_position = self._reference_body_position(reference, t)
        return lvlh_basis(target_state[:3] - body_position, target_state[3:])

    def _reference_body_position(
        self,
        reference: LVLHReference,
        t: float,
    ) -> np.ndarray:
        """返回参考体在目标帧中的位置。

        ``synodic_barycentric_nd`` 用 CR3BP 会合系常数，``gcrs_km`` 用
        星历系统在 t 时刻的天体位置。
        """
        if self.target.frame == _FRAME_SYNODIC_BARYCENTRIC_ND:
            # 星历系统没有 mu，默认双质心路径不访问它。
            mu = (
                None
                if reference is LVLHReference.BARYCENTER
                else getattr(self.dynamics.system, "mu", None)
            )
            return reference_body_position(reference, mu)
        return self._ephemeris_reference_body_position(reference, t)

    def _ephemeris_reference_body_position(
        self,
        reference: LVLHReference,
        t: float,
    ) -> np.ndarray:
        """返回 ``gcrs_km`` 帧下参考体在 t 时刻的位置。"""
        frame = self.target.frame
        if not isinstance(reference, LVLHReference):
            raise ValueError(
                f"帧 {frame!r} 的参考体 {reference!r} 无效，"
                f"取值为 {[member.name for member in LVLHReference]}"
            )
        prefix = f"帧 {frame!r} 的参考体 {reference.name}"
        system = getattr(self.dynamics, "system", None)
        if system is None:
            raise ValueError(f"{prefix} 无法解析：动力学对象没有星历系统 system")
        required = ["origin", "get_body_position"]
        if reference is LVLHReference.BARYCENTER:
            required.append("get_gm")
        missing = [name for name in required if not hasattr(system, name)]
        if missing:
            raise ValueError(f"{prefix} 无法解析：动力学对象的星历系统缺少 {', '.join(missing)}")
        ephemeris = cast(_EphemerisSystemLike, system)
        origin = str(ephemeris.origin)
        if origin.upper() != "EARTH":
            raise ValueError(f"{prefix} 要求星历系统原点为地球，实际为 {origin!r}")
        if reference is LVLHReference.PRIMARY:
            return np.zeros(3)
        bodies = {str(body).upper() for body in getattr(ephemeris, "bodies", ())}
        if "MOON" not in bodies:
            raise ValueError(f"{prefix} 需要月球状态，星历系统 bodies {sorted(bodies)} 不含 MOON")
        try:
            moon_position = np.asarray(ephemeris.get_body_position("MOON", t), dtype=float)
        except Exception as exc:
            raise ValueError(f"{prefix} 查询月球状态失败：{exc}") from exc
        if moon_position.shape != (3,) or not np.all(np.isfinite(moon_position)):
            raise ValueError(
                f"{prefix} 的月球位置非法，形状 {moon_position.shape}，数值 {moon_position!r}"
            )
        if reference is LVLHReference.SECONDARY:
            return moon_position
        try:
            earth_gm = float(ephemeris.get_gm("EARTH"))
            moon_gm = float(ephemeris.get_gm("MOON"))
        except Exception as exc:
            raise ValueError(f"{prefix} 需要地球与月球的 GM，查询失败：{exc}") from exc
        if (
            not np.isfinite(earth_gm)
            or not np.isfinite(moon_gm)
            or earth_gm <= 0.0
            or moon_gm <= 0.0
        ):
            raise ValueError(f"{prefix} 的 GM 非法，地球 {earth_gm!r}，月球 {moon_gm!r}")
        total_gm = earth_gm + moon_gm
        return (moon_gm / total_gm) * moon_position

    def _lvlh_rotation_rate(self, t: float, reference: LVLHReference) -> np.ndarray:
        """用中心差分近似 R_dot（步长 1e-5，与 Axes.rotation_and_rate 一致）。

        参考体位置在差分两端各自的历元求值。会合系的参考体位置为常数，
        该写法与固定位置逐位一致。
        """
        dt = 1e-5
        state_plus = self.target.state_at(t + dt)
        state_minus = self.target.state_at(t - dt)
        position_plus = self._reference_body_position(reference, t + dt)
        position_minus = self._reference_body_position(reference, t - dt)
        R_plus = lvlh_basis(state_plus[:3] - position_plus, state_plus[3:])
        R_minus = lvlh_basis(state_minus[:3] - position_minus, state_minus[3:])
        return (R_plus - R_minus) / (2.0 * dt)

    def to_lvlh(
        self,
        rho_syn: npt.ArrayLike,
        t: float,
        reference: LVLHReference = LVLHReference.BARYCENTER,
    ) -> tuple[np.ndarray, np.ndarray]:
        """把目标帧相对状态转换到 LVLH 系。

        LVLH 系定义（`lvlh_basis`）：R = 径向，H = 角动量，V = H × R。
        参考体默认双质心，可选主天体（地月系为地球）或次天体（地月系为
        月球）。参考体只决定三根轴的方向，不改变输入相对状态 ``rho_syn``
        的参考原点。转换公式：

            rho_lvlh = R^T delta r_syn
            rho_dot_lvlh = R^T delta v_syn + R_dot^T delta r_syn

        其中 R 为目标轨道在参考体下的 LVLH 旋转矩阵，R_dot 用中心差分近似
        （步长 1e-5，与 `Axes.rotation_and_rate` 一致）。

        会合系目标法向用会合速度，不用惯性相对速度，与论文 L 系的 z 轴
        定义一致。``gcrs_km`` 目标法向用目标状态自身的惯性速度，不减去
        参考体速度。参考体位置参与径向与法向的相对位置，参考体速度不参与。
        会合系下，参考体为月球时会合角动量符号在 2:1 DRO 上全程恒定，
        月心惯性角动量（速度取相对月球的惯性值）同样不变号，参考体为双质心
        时同一轨道的会合角动量在 t/T 约 0.21 与 0.79 过零并翻转基矢。公里级
        编队几何应选月球参考体。

        参考体位置按 :attr:`TargetOrbit.frame` 分派。会合系目标用 CR3BP
        常数，``gcrs_km`` 目标用星历系统在对应历元的天体位置，中心差分
        两端各用各自历元的参考体位置。``gcrs_km`` 下 PRIMARY 取星历原点
        地球的零矢量，SECONDARY 取月球位置，BARYCENTER 取按 GM 加权的
        地月质心位置。天体位置查询使用星历系统自己的参考系，调用方负责
        让目标状态与该参考系一致，本方法校验星历系统原点为地球。

        Args:
            rho_syn: 目标帧相对状态 ``[delta r, delta v]``，默认会合系，形状 ``(6,)``
            t: 参考历元，``gcrs_km`` 下为 J2000 起算的 ET 秒
            reference: LVLH 参考体，默认双质心

        Returns:
            ``(rho_lvlh, rho_dot_lvlh)``：LVLH 系相对位置与速度，
            各形状 ``(3,)``

        Raises:
            ValueError: 参考体取值无效、参考体位置无法确定，或目标状态相对参考体退化
        """
        rho_syn = np.asarray(rho_syn, dtype=float)
        dr_syn = rho_syn[:3]
        dv_syn = rho_syn[3:]

        R = self.lvlh_rotation(t, reference)
        R_dot = self._lvlh_rotation_rate(t, reference)

        rho_lvlh = R.T @ dr_syn
        rho_dot_lvlh = R.T @ dv_syn + R_dot.T @ dr_syn

        return rho_lvlh, rho_dot_lvlh

    def from_lvlh(
        self,
        rho_lvlh: npt.ArrayLike,
        rho_dot_lvlh: npt.ArrayLike,
        t: float,
        reference: LVLHReference = LVLHReference.BARYCENTER,
    ) -> np.ndarray:
        """把 LVLH 系相对状态转换回目标帧。

        参考体语义与 :meth:`to_lvlh` 相同，参考体位置按
        :attr:`TargetOrbit.frame` 分派，只改轴向，不改相对状态的参考原点。
        逆转换：

            delta r_syn = R rho_lvlh
            delta v_syn = R rho_dot_lvlh + R_dot rho_lvlh

        Args:
            rho_lvlh: LVLH 系相对位置，形状 ``(3,)``
            rho_dot_lvlh: LVLH 系相对速度，形状 ``(3,)``
            t: 参考历元，``gcrs_km`` 下为 J2000 起算的 ET 秒
            reference: LVLH 参考体，默认双质心

        Returns:
            目标帧相对状态 ``[delta r, delta v]``，默认会合系，形状 ``(6,)``

        Raises:
            ValueError: 参考体取值无效、参考体位置无法确定，或目标状态相对参考体退化
        """
        rho_lvlh = np.asarray(rho_lvlh, dtype=float)
        rho_dot_lvlh = np.asarray(rho_dot_lvlh, dtype=float)

        R = self.lvlh_rotation(t, reference)
        R_dot = self._lvlh_rotation_rate(t, reference)

        dr_syn = R @ rho_lvlh
        dv_syn = R @ rho_dot_lvlh + R_dot @ rho_lvlh

        return np.concatenate([dr_syn, dv_syn])


def _encke_f(q: float) -> float:
    """Encke 函数 f(q) = ((1+q)^(-3/2) - 1) / q。

    q 趋于 0 时极限为 -3/2。用泰勒展开避免 0/0：
    f(q) approx -3/2 + 15/8 q - 35/16 q^2 + ...
    """
    if abs(q) < 1e-6:
        # 泰勒展开（q 很小时）
        return -1.5 + 1.875 * q - 2.1875 * q * q
    return ((1.0 + q) ** (-1.5) - 1.0) / q
