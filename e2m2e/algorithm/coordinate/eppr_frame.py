"""星历脉动旋转坐标系（Earth-Moon EPPR）的帧量推导。

EPPR（Ephemeris Pulsing Rotating frame）：x_hat 沿地球指向月球的瞬时连线、z_hat 沿瞬时
地月轨道角动量、y_hat 右手补全。长度尺度取瞬时地月距离 d(t)（脉动）。无量纲时间
与 CR3BP 约定一致（t_c = ``Datum.DE421.char_time_s``，lstar =
``Datum.DE421.char_length_km``）。地球固定在 EPPR 无量纲 (-mu, 0, 0)，月球固定在
(1-mu, 0, 0)。

``EPPRFrameState`` 汇集某时刻的全部帧量，``EPPRFrameModel`` 负责从星历查询面解析
推导并缓存。查询面为 ``SPICEManager.get_body_state`` 与 ``get_body_position``
（cache-aware），两主星与第三体的 GM 取 ``get_gm``。轴向约定与 ``SynodicAxes`` 同定义：
``r_icrf = R @ r_eppr_axes``。

公式沿用并三维推广 ``crates/e2m2e-hjb-dynamics/src/ephemeris.rs`` 的
``EphemerisPlanar::frame``（d、d_dot、d_ddot 与角速度解析式）。角速度的解析形式（而非
``SynodicAxes.rotation_and_rate`` 的中心差分）是必需的，因为 W_dot 需要在 omega 上
再差分一次。数值 R_dot 的舍入基底（~1e-16/s）经 t_c^2 approx 1.4e11 放大到 ~1e-5
无量纲，会污染 Euler 项。解析 omega 的舍入基底差分后仅 ~1e-7 无量纲。

各第三体（默认太阳）的直接引力所需数据也在快照里给出：position 取该天体相对地月
质心的 J2000 位置左乘旋转矩阵，即 EPPR 帧分量，单位 km，除以瞬时地月距离即得运动
方程使用的无量纲坐标。gm 与帧量取自同一套星历。

两主星的 GM 与第三体走同一条路径：带 SPICE 的帧量模型经 ``SPICEManager.get_gm`` 取
所用星历内核的地球与月球 GM，随快照一并给出（``primary_gm`` 与
``secondary_gm``），运动方程按 ``GM t_c^2/lstar^3`` 换算成无量纲系数（ADR 0048 决策
1）。不带 SPICE 的合成帧量模型没有星历 GM，两项为 ``None``，运动方程改用 CR3BP 约定
的 ``(1 - mu, mu)``。``mu`` 只决定两主星的无量纲位置与质心偏移，不随内核改变。默认
内核 de440s 所用的星历是 DE440，与 DE421 的 CR3BP 尺度并存时两主星无量纲 GM 之和不再是
1，相对差 -1.6e-8。

``barycenter_accel`` 是地月质心相对太阳系质心的平动加速度：地球相对太阳系质心的速度
与月球相对地球的速度各取中心差分得到两个加速度，后者乘 ``mu`` 加到前者上。它是帧量的
运动学换算量，含星历里的全部天体，不是所配置第三体对地月质心的点质量引力之和。定义与
代价见 ``e2m2e.algorithm.dynamics.eppr_dynamics`` 的模块文档。
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

from .synodic_axes import SynodicAxes


@dataclass(frozen=True)
class EPPRThirdBody:
    """第三体直接引力的帧量快照（长度 km、时间 s、GM km^3/s^2）。

    Attributes:
        name: SPICE 天体名称，如 "SUN"。
        gm: 引力参数，km^3/s^2，与帧量取自同一套星历。
        position: 相对地月质心的 EPPR 帧分量位置 (3,)，km，除以瞬时地月距离即得
            运动方程使用的无量纲坐标。
    """

    name: str
    gm: float
    position: npt.NDArray[np.floating]


@dataclass(frozen=True)
class EPPRFrameState:
    """某时刻的 EPPR 帧量快照（长度 km、时间 s）。

    Attributes:
        et: 快照对应的 SPICE 历书时（秒）。
        distance: 瞬时地月距离 d(t)，km。
        distance_rate: d_dot，km/s。
        distance_accel: d_ddot，km/s^2（速度中心差分求取）。
        rotation: R (3, 3)，``r_icrf = R @ r_eppr_axes``。
        rotation_rate: R_dot (3, 3)，1/s（解析，非数值微分）。
        angular_velocity: W (3,)，帧分量角速度，1/s（``skew(W) = R^TR_dot``）。
        angular_acceleration: W_dot (3,)，帧分量角加速度，1/s^2。
        barycenter_accel: a_bc (3,)，地月质心平动加速度，J2000 惯性分量 km/s^2，即星历
            地月质心的绝对加速度，含星历里的全部天体。
        third_bodies: 各第三体相对地月质心的帧分量位置与 GM。空元组表示方程不纳入
            第三体直接引力。
        primary_gm: 地球的引力参数，km^3/s^2，取自已加载的星历内核。帧量模型不带星历
            GM（合成星历）时为 ``None``。任一项为 ``None`` 时两主星都按 CR3BP 约定
            ``1 - mu`` 与 ``mu`` 处理，判据见 ``ephemeris_primaries_gm``。
        secondary_gm: 月球的引力参数，km^3/s^2，来源同 ``primary_gm``。
    """

    et: float
    distance: float
    distance_rate: float
    distance_accel: float
    rotation: npt.NDArray[np.floating]
    rotation_rate: npt.NDArray[np.floating]
    angular_velocity: npt.NDArray[np.floating]
    angular_acceleration: npt.NDArray[np.floating]
    barycenter_accel: npt.NDArray[np.floating]
    third_bodies: tuple[EPPRThirdBody, ...] = ()
    primary_gm: float | None = None
    secondary_gm: float | None = None

    def ephemeris_primaries_gm(self) -> tuple[float, float] | None:
        """取自星历的两主星引力参数 ``(地球, 月球)``，km^3/s^2。

        任一项为 ``None`` 时返回 ``None``，调用方改用 CR3BP 约定的 ``1 - mu`` 与
        ``mu``。运动方程用这一条判据。``EPPRSystem.gravitational_parameter`` 不推导
        帧量，取 ``EPPRFrameModel.primaries_gm`` 的当前查询值，快照的两项由它填入。

        Returns:
            ``(gm_earth, gm_moon)``，或 ``None``。
        """
        if self.primary_gm is None or self.secondary_gm is None:
            return None
        return self.primary_gm, self.secondary_gm


class EPPRFrameModel:
    """由 SPICE 星历推导 EPPR 帧量并缓存。

    ``frame_state(et)`` 的推导依赖 ``_moon_rel_state``、``_earth_abs_state`` 与
    ``_body_geocentric_position`` 三个星历查询接口，两主星与配置的第三体的 GM 都经
    ``get_gm`` 查询。测试可用合成星历子类化这些方法，或传 ``third_bodies=()`` 关闭
    第三体（无需 SPICE）。
    """

    #: 速度中心差分求加速度的步长（秒）。与 ``SynodicAxes._DEFAULT_RATE_STEP``
    #: 两处取值判据相同：1.0s 处于舍入-截断平衡平台。
    _ACCEL_STEP = 1.0
    #: omega 中心差分求 W_dot 的步长（秒）。100s 使 omega 的二阶差商误差低于 W_dot 的目标
    #: 量级（~1e-7 无量纲）。
    _OMEGA_RATE_STEP = 100.0
    #: ``frame_state`` 缓存容量（FIFO 淘汰）。
    _CACHE_CAPACITY = 256

    def __init__(self, spice, mu: float, *, third_bodies: Sequence[str] = ("SUN",)) -> None:
        """初始化帧量模型。

        Args:
            spice: ``SPICEManager``。两主星的 GM 经它查询，配置了第三体时必填。
            mu: 地月质量比，用于把地球相对位置换算到地月质心。
            third_bodies: 纳入直接引力的第三体名称，默认太阳。空序列回到两主星模型。

        Raises:
            TypeError: ``third_bodies`` 是单个字符串，或非空但没有 ``spice``。
            ValueError: ``third_bodies`` 含两主星或重复项。
        """
        if isinstance(third_bodies, str):
            raise TypeError("third_bodies 请传名称序列，例如 ('SUN',)")
        if third_bodies and spice is None:
            raise TypeError(
                "EPPRFrameModel 查询第三体星历与 GM 需要 spice。合成帧量模型请传 third_bodies=()"
            )
        names = tuple(str(name).upper() for name in third_bodies)
        duplicated = [name for name in dict.fromkeys(names) if names.count(name) > 1]
        if duplicated:
            raise ValueError(f"third_bodies 不能重复：{', '.join(duplicated)}")
        primaries = sorted(set(names) & {"EARTH", "MOON"})
        if primaries:
            raise ValueError(
                f"third_bodies 不能包含两主星：{', '.join(primaries)}，它们已由两主星引力项表示"
            )
        self._spice = spice
        self._mu = float(mu)
        self._third_bodies = names
        self._cache: dict[float, EPPRFrameState] = {}

    @property
    def third_bodies(self) -> tuple[str, ...]:
        """纳入直接引力的第三体名称。"""
        return self._third_bodies

    def primaries_gm(self) -> tuple[float, float] | None:
        """两主星的引力参数 ``(地球, 月球)``，km^3/s^2，即 ``get_gm`` 当前的查询值。

        不推导帧量，只查 GM 表。``_derive`` 用它填快照的 ``primary_gm`` 与
        ``secondary_gm``，覆写 ``frame_state`` 的子类自行保证快照与这里一致。

        Returns:
            ``(gm_earth, gm_moon)``。不带 ``spice`` 时为 ``None``，表示帧量模型不携带
            星历 GM。
        """
        if self._spice is None:
            return None
        return float(self._spice.get_gm("EARTH")), float(self._spice.get_gm("MOON"))

    # ---- 星历查询接口（合成星历测试子类化用） ----

    def _moon_rel_state(self, et: float) -> npt.NDArray[np.floating]:
        """月球相对地球的 J2000 状态 (6,)：[km, km/s]。"""
        return np.asarray(self._spice.get_body_state("MOON", et, "J2000", "EARTH"), dtype=float)

    def _earth_abs_state(self, et: float) -> npt.NDArray[np.floating]:
        """地球相对太阳系质心的 J2000 状态 (6,)：[km, km/s]。"""
        return np.asarray(
            self._spice.get_body_state("EARTH", et, "J2000", "SOLAR SYSTEM BARYCENTER"),
            dtype=float,
        )

    def _body_geocentric_position(self, name: str, et: float) -> npt.NDArray[np.floating]:
        """第三体相对地球的 J2000 位置 (3,)：[km]。"""
        return np.asarray(self._spice.get_body_position(name, et, "J2000", "EARTH"), dtype=float)

    # ---- 帧量推导 ----

    def _frame_basis(
        self, et: float
    ) -> tuple[
        npt.NDArray[np.floating],
        npt.NDArray[np.floating],
        float,
        float,
        float,
        npt.NDArray[np.floating],
    ]:
        """返回 ``(R, R_dot, d, d_dot, d_ddot, 月球相对地球加速度 a)``。"""
        moon_state = self._moon_rel_state(et)
        r = moon_state[:3]
        v = moon_state[3:]
        step = self._ACCEL_STEP
        a = (self._moon_rel_state(et + step)[3:] - self._moon_rel_state(et - step)[3:]) / (
            2.0 * step
        )

        d = float(np.linalg.norm(r))
        h = np.cross(r, v)
        h_norm = float(np.linalg.norm(h))
        if d <= 0.0 or h_norm == 0.0:
            raise ValueError("退化星历：地月距离为零或月球轨道角动量为零，无法定义 EPPR 帧")

        d_dot = float(np.dot(r, v)) / d
        d_ddot = (float(np.dot(v, v)) + float(np.dot(r, a))) / d - d_dot * d_dot / d

        e3 = h / h_norm
        e1 = r / d
        e1_rate = v / d - r * (float(np.dot(r, v)) / d**3)
        h_rate = np.cross(r, a)
        e3_rate = h_rate / h_norm - h * (float(np.dot(h, h_rate)) / h_norm**3)
        e2_rate = np.cross(e3_rate, e1) + np.cross(e3, e1_rate)

        # 基与 SynodicAxes 同定义（同一静态构造），只额外给出解析速率。
        rotation = SynodicAxes._build_rotation_matrix(r, v)
        rotation_rate = np.column_stack([e1_rate, e2_rate, e3_rate])
        return rotation, rotation_rate, d, d_dot, d_ddot, a

    @staticmethod
    def _omega_from_rate(
        rotation: npt.NDArray[np.floating], rotation_rate: npt.NDArray[np.floating]
    ) -> npt.NDArray[np.floating]:
        """由 ``(R, R_dot)`` 取帧分量角速度向量（``skew(W) = R^TR_dot``）。"""
        skew = rotation.T @ rotation_rate
        return np.array([skew[2, 1], skew[0, 2], skew[1, 0]])

    def _omega(self, et: float) -> npt.NDArray[np.floating]:
        rotation, rotation_rate, *_ = self._frame_basis(et)
        return self._omega_from_rate(rotation, rotation_rate)

    def _derive(self, et: float) -> EPPRFrameState:
        rotation, rotation_rate, d, d_dot, d_ddot, a_rel = self._frame_basis(et)
        omega = self._omega_from_rate(rotation, rotation_rate)
        omega_step = self._OMEGA_RATE_STEP
        omega_dot = (self._omega(et + omega_step) - self._omega(et - omega_step)) / (
            2.0 * omega_step
        )

        step = self._ACCEL_STEP
        a_earth = (self._earth_abs_state(et + step)[3:] - self._earth_abs_state(et - step)[3:]) / (
            2.0 * step
        )
        # a_bc = (1-mu)X_ddot_E + mu(X_ddot_E + r_ddot_rel) = X_ddot_E + mu·r_ddot_rel
        barycenter_accel = a_earth + self._mu * a_rel
        # 月球相对地球位置取帧基第一列乘脉动尺度（e1 = r/d），用于质心偏移换算。
        moon_relative = rotation[:, 0] * d
        third_bodies = tuple(
            EPPRThirdBody(
                name=name,
                gm=float(self._spice.get_gm(name)),
                position=rotation.T
                @ (self._body_geocentric_position(name, et) - self._mu * moon_relative),
            )
            for name in self._third_bodies
        )

        primaries_gm = self.primaries_gm()

        return EPPRFrameState(
            et=et,
            distance=d,
            distance_rate=d_dot,
            distance_accel=d_ddot,
            rotation=rotation,
            rotation_rate=rotation_rate,
            angular_velocity=omega,
            angular_acceleration=omega_dot,
            barycenter_accel=barycenter_accel,
            third_bodies=third_bodies,
            primary_gm=None if primaries_gm is None else primaries_gm[0],
            secondary_gm=None if primaries_gm is None else primaries_gm[1],
        )

    def _evict_oldest(self) -> None:
        if len(self._cache) >= self._CACHE_CAPACITY:
            self._cache.pop(next(iter(self._cache)))

    def frame_state(self, et: float) -> EPPRFrameState:
        """返回 ``et`` 时刻的 EPPR 帧量（命中缓存则复用）。"""
        cached = self._cache.get(et)
        if cached is not None:
            return cached
        state = self._derive(et)
        self._evict_oldest()
        self._cache[et] = state
        return state
