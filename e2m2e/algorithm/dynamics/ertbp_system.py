"""椭圆限制性三体问题（ERTBP）系统模块。

包含 `ERTBPSystem` 类与相位量 `EllipticPhase`：在 `CR3BPSystem` 的地月
会合旋转系之上，把月球轨道由圆改为椭圆，偏心率与初始平近点角作为系统参数。

无量纲约定与 CR3BP 一致：距离单位 DU 取地月半长轴（`CR3BPSystem` 的特征
长度），总质量为 1，时间单位 TU 使两主星的平均运动为 1。于是月球的瞬时地月
距离除以 DU 为

.. math::

    rho(t) = 1 - e cos E(t)

其中偏近点角 E 由开普勒方程 E - e sin E = M 给出，平近点角 M = M0 + t。地球与
月球在会合系中沿径向移动，位置分别为 (-mu rho, 0, 0) 与 ((1-mu) rho, 0, 0)，
因此状态量与 CR3BP 同为 6 维无量纲量，e = 0 时 rho = 1，退回 CR3BP 的固定
主星位置。

相位量由 `eccentric_anomaly`、`relative_distance`、`relative_distance_rate`、
`true_anomaly`、`angular_rate` 与 `angular_acceleration` 分别给出，
`phase_state` 一次返回全部，供 `ERTBPDynamics` 的运动方程与外部对照共用。
会合系的转动角速度为真近点角速度 nu_dot = sqrt(1 - e^2)/rho^2，不再恒为 1，
运动方程因此显式含时间，强迫周期为 2 pi。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import ClassVar

import numpy as np
import numpy.typing as npt

from ...data.constants import PRIMER_MOON_ECC, Datum
from ...data.templates.enums import ReferenceFrame, UnitSystem
from .cr3bp_system import CR3BPSystem


@dataclass(frozen=True)
class EllipticPhase:
    """单一无量纲时刻上的椭圆相位量。

    Attributes:
        eccentric_anomaly: 偏近点角 E（弧度）。
        relative_distance: 瞬时地月距离除以半长轴，即 rho。
        relative_distance_rate: rho 对无量纲时间的导数。
        true_anomaly: 真近点角 nu（弧度），以近日点为起点。
        angular_rate: 会合系转动角速度，即真近点角速度。
        angular_acceleration: 会合系转动角加速度。
    """

    eccentric_anomaly: float
    relative_distance: float
    relative_distance_rate: float
    true_anomaly: float
    angular_rate: float
    angular_acceleration: float


class ERTBPSystem(CR3BPSystem):
    """Elliptic Restricted Three-Body Problem system. / 椭圆限制性三体问题系统。

    在 `CR3BPSystem` 的会合旋转系（x 轴由主天体指向次天体）上把次天体轨道
    取为椭圆，偏心率与初始平近点角是系统参数。单位、质量参数与特征尺度沿用
    `CR3BPSystem`，次天体轨道取半长轴等于特征长度、平均运动为 1 的椭圆。

    Attributes:
        eccentricity: 次天体轨道偏心率 e，取值在 0 到 1 之间。
        mean_anomaly0: 无量纲时间 t = 0 时的平近点角，0 表示近日点在 t = 0。

    其余属性（mu、天体名、特征尺度、平动点等）继承自 `CR3BPSystem`。
    `compute_libration_points` 给出的是对应 CR3BP 的平动点，椭圆档的平动点
    随时间脉动，这里只作 e = 0 的参考位置使用。构造时不接受 `primary_radius_km`
    与 `secondary_radius_km`：两主星沿径向移动，基类按固定中心构造的碰撞面在
    该档不成立，`ERTBPDynamics` 对 `collision_detection=True` 一律报错，给这两个
    继承来的属性赋值也不会启用碰撞终止。
    """

    _KEPLER_TOLERANCE: ClassVar[float] = 1e-14
    _KEPLER_MAX_ITERATIONS: ClassVar[int] = 60

    def __init__(
        self,
        mu: float,
        primary: str,
        secondary: str,
        eccentricity: float,
        mean_anomaly0: float = 0.0,
    ) -> None:
        """初始化 ERTBP 系统。

        Args:
            mu: 质量参数 mu = m2/(m1+m2)。
            primary: 主天体名称。
            secondary: 次天体名称。
            eccentricity: 次天体轨道偏心率，须满足 0 小于等于 e 且 e 小于 1。
            mean_anomaly0: t = 0 时的平近点角（弧度）。

        Raises:
            ValueError: eccentricity 为负或不小于 1，或 mu 不在 (0, 0.5) 内。
        """
        super().__init__(mu=mu, primary=primary, secondary=secondary)

        if not (0.0 <= eccentricity < 1.0):
            raise ValueError(f"eccentricity 须在 [0, 1) 内，得到 {eccentricity}")

        self.eccentricity: float = float(eccentricity)
        self.mean_anomaly0: float = float(mean_anomaly0)

    @classmethod
    def earth_moon(
        cls,
        eccentricity: float = PRIMER_MOON_ECC,
        mu: float = Datum.DE421.mu,
        mean_anomaly0: float = 0.0,
    ) -> ERTBPSystem:
        """构造标准地月 ERTBP 系统（含默认特征尺度）。

        特征尺度与 `CR3BPSystem._with_default_scales` 的地月分支一致
        （DU 取 DE421 特征长度，周期取 2 pi 倍特征时间），地月 mu 默认使用
        DE421 基准，偏心率默认取 `data.constants` 的月球平均轨道偏心率。

        Args:
            eccentricity: 月球轨道偏心率，默认 `PRIMER_MOON_ECC`。
            mu: 地月质量参数，默认 `Datum.DE421.mu`。
            mean_anomaly0: t = 0 时的平近点角（弧度）。

        Returns:
            已初始化的 `ERTBPSystem`。
        """
        system = cls(
            mu=mu,
            primary="Earth",
            secondary="Moon",
            eccentricity=eccentricity,
            mean_anomaly0=mean_anomaly0,
        )
        system.set_characteristic_scales(
            distance=Datum.DE421.char_length_km,
            period=2.0 * np.pi * Datum.DE421.char_time_s,
        )
        return system

    # ---- System 抽象接口实现 ----

    @property
    def frame(self) -> ReferenceFrame:
        """椭圆会合旋转系。"""
        return ReferenceFrame.ERTBP

    @property
    def unit_system(self) -> UnitSystem:
        """与 CR3BP 一致的无量纲单位。"""
        return UnitSystem.DIMENSIONLESS

    # ---- 相位量 ----

    def mean_anomaly(self, t: float) -> float:
        """时刻 t 的平近点角 `mean_anomaly0 + t`（弧度）。

        平均运动为 1，平近点角与无量纲时间同增量，不按周期归一化，以便跨越
        多个会合周期间保持连续。

        Args:
            t: 无量纲时间。

        Returns:
            平近点角（弧度）。
        """
        return self.mean_anomaly0 + float(t)

    def _solve_kepler(self, mean_anomaly: float) -> tuple[float, float]:
        """解开普勒方程 `E - e sin E = M`，返回折到 [-pi, pi) 的平近点角与对应的偏近点角。

        先把 M 折到一圈以内再迭代，残差的双精度分辨下限随之与平近点角的大小
        无关。起步值在 e 小于 0.8 时取折后的 M，否则取带符号的 pi，后者避开大
        偏心率、小平近点角处导数 `1 - e cos E` 接近零的区域。

        Args:
            mean_anomaly: 平近点角（弧度），任意范围。

        Returns:
            (折后的平近点角, 偏近点角)，两者都落在 [-pi, pi) 内。

        Raises:
            RuntimeError: 牛顿迭代在迭代上限内未收敛。
        """
        eccentricity = self.eccentricity
        folded = float(np.mod(mean_anomaly + np.pi, 2.0 * np.pi) - np.pi)
        anomaly = folded if eccentricity < 0.8 else float(np.copysign(np.pi, folded))

        residual = anomaly - eccentricity * np.sin(anomaly) - folded
        for _ in range(self._KEPLER_MAX_ITERATIONS):
            anomaly -= residual / (1.0 - eccentricity * np.cos(anomaly))
            residual = anomaly - eccentricity * np.sin(anomaly) - folded
            if abs(residual) <= self._KEPLER_TOLERANCE:
                return folded, float(anomaly)

        raise RuntimeError(
            f"开普勒方程未收敛：e={eccentricity}，M={mean_anomaly}，残余 {residual:.3e}"
        )

    def eccentric_anomaly(self, t: float) -> float:
        """解开普勒方程得偏近点角 E。

        在折到一圈以内的平近点角上求解后补回整圈数，返回值与 `mean_anomaly`
        同量级并跨周期连续。

        Args:
            t: 无量纲时间。

        Returns:
            偏近点角（弧度）。

        Raises:
            RuntimeError: 牛顿迭代在迭代上限内未收敛。
        """
        mean_anomaly = self.mean_anomaly(t)
        folded, anomaly = self._solve_kepler(mean_anomaly)
        return anomaly + (mean_anomaly - folded)

    def phase_state(self, t: float) -> EllipticPhase:
        """时刻 t 的全部椭圆相位量，一次求解开普勒方程。

        Args:
            t: 无量纲时间。

        Returns:
            `EllipticPhase`。
        """
        eccentricity = self.eccentricity
        mean_anomaly = self.mean_anomaly(t)
        folded_mean, anomaly = self._solve_kepler(mean_anomaly)
        cos_anomaly = float(np.cos(anomaly))
        sin_anomaly = float(np.sin(anomaly))

        distance = 1.0 - eccentricity * cos_anomaly
        distance_rate = eccentricity * sin_anomaly / distance
        root = float(np.sqrt(1.0 - eccentricity * eccentricity))
        angular_rate = root / distance**2
        angular_acceleration = -2.0 * root * eccentricity * sin_anomaly / distance**4
        true_anomaly = float(np.arctan2(root * sin_anomaly, cos_anomaly - eccentricity))

        return EllipticPhase(
            eccentric_anomaly=anomaly + (mean_anomaly - folded_mean),
            relative_distance=distance,
            relative_distance_rate=distance_rate,
            true_anomaly=true_anomaly,
            angular_rate=angular_rate,
            angular_acceleration=angular_acceleration,
        )

    def relative_distance(self, t: float) -> float:
        """瞬时地月距离除以半长轴，即 `1 - e cos E`。"""
        return self.phase_state(t).relative_distance

    def relative_distance_rate(self, t: float) -> float:
        """`relative_distance` 对无量纲时间的导数。"""
        return self.phase_state(t).relative_distance_rate

    def true_anomaly(self, t: float) -> float:
        """真近点角 nu（弧度），以近日点为起点。"""
        return self.phase_state(t).true_anomaly

    def angular_rate(self, t: float) -> float:
        """会合系转动角速度，即真近点角速度 `sqrt(1 - e^2)/rho^2`。"""
        return self.phase_state(t).angular_rate

    def angular_acceleration(self, t: float) -> float:
        """会合系转动角加速度。"""
        return self.phase_state(t).angular_acceleration

    # ---- 天体位置（会合系，单位 DU） ----

    def primary_position(self, t: float) -> npt.NDArray[np.floating]:
        """主天体在会合系中的位置 `(-mu rho, 0, 0)`。"""
        return np.array([-self.mu * self.relative_distance(t), 0.0, 0.0])

    def secondary_position(self, t: float) -> npt.NDArray[np.floating]:
        """次天体在会合系中的位置 `((1 - mu) rho, 0, 0)`。"""
        return np.array([(1.0 - self.mu) * self.relative_distance(t), 0.0, 0.0])

    def __str__(self):
        return (
            f"ERTBPSystem(mu={self.mu}, "
            f"primary='{self.primary_body}', secondary='{self.secondary_body}', "
            f"eccentricity={self.eccentricity:.6f})"
        )

    def __repr__(self):
        return (
            f"ERTBPSystem(mu={self.mu}, "
            f"primary='{self.primary_body}', secondary='{self.secondary_body}', "
            f"eccentricity={self.eccentricity:.9f}, mean_anomaly0={self.mean_anomaly0}, "
            f"initialized={self.is_initialized})"
        )
