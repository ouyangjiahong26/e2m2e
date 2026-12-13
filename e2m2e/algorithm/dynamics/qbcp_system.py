"""拟双圆限制性四体问题（QBCP）系统模块。

包含 ``QBCPSystem`` 类：在 ``CR3BPSystem``（地月会合旋转系）之上叠加太阳质点
摄动，太阳绕地月质心作平面开普勒椭圆运动。与 ``BCR4BPSystem`` 的圆太阳相比，
本档把太阳偏心率列为显式系统参数，是 ADR 0027 模型阶梯里 BCR4BP 与 EPPR、星历
档之间的一级。

无量纲约定与 CR3BP 一致：距离单位 DU 取地月距离，时间单位 TU 使地月会合系角
速度为 1，总质量（地加月）为 1。太阳参数（质量、半长轴、平运动）均在此约定下
无量纲化。

太阳轨道由六个参数描述：无量纲质量 m_s、半长轴 a_s、偏心率 e_s、惯性系平运动
n_s、近日点方向在 t = 0 时刻的会合系相角 varpi0、t = 0 时刻的平近点角 M0。
平近点角随时间线性增长，偏近点角 E 由开普勒方程解出：

    M(t) = M0 + n_s t
    E - e_s sin E = M
    rho_s(t) = a_s (1 - e_s cos E)

近日点方向在惯性系里固定。太阳位置先在轨道平面直角坐标系里写成
(a_s (cos E - e_s), a_s sqrt(1 - e_s^2) sin E, 0)，该坐标系的 x 轴指向近日点，
再绕 z 轴依次转 varpi0 与 -t，后者是会合系相对惯性系的转角，得到会合系太阳位置
r_s(t)。rho_s 在 a_s (1 - e_s) 与 a_s (1 + e_s) 之间。

e_s 取 0 时太阳位置退化为 a_s (cos theta, sin theta, 0)，
theta = (varpi0 + M0) + (n_s - 1) t，与 ``BCR4BPSystem`` 在
sun_phase0 = varpi0 + M0、sun_angular_rate = n_s - 1 时的圆解逐项一致。n_s 与 a_s
是相互独立的参数，默认取值与 BCR4BP 相同，不强制开普勒第三定律，这样默认配置的
零偏心率极限与 ``BCR4BPSystem.earth_moon()`` 逐项一致。
"""

from __future__ import annotations

import math

import numpy as np
import numpy.typing as npt

from ...data.constants import AU_KM as _AU_KM
from ...data.constants import PRIMER_SUN_ECC as _SUN_ECC
from ...data.constants import Datum
from ...data.constants.bodies import EMB, SUN
from .cr3bp_system import CR3BPSystem

# 开普勒方程牛顿迭代的收敛判据（偏近点角步长，弧度）与迭代上限。
_KEPLER_STEP_TOLERANCE = 1e-14
_KEPLER_MAX_ITERATIONS = 100


def _solve_kepler_equation(mean_anomaly: float, eccentricity: float) -> float:
    """解开普勒方程 E - e sin E = M，返回偏近点角 E。

    初值取 M + 0.85 e sgn(sin M)（Danby 初值），对 0 <= e < 1 与任意实数 M 都
    落在收敛域内。牛顿步长使残差增大时把步长减半，保证高偏心率近日点附近的收敛。

    Args:
        mean_anomaly: 平近点角 M（弧度，任意实数）
        eccentricity: 偏心率 e，取 0 到 1 之间，不含 1

    Returns:
        偏近点角 E（弧度）

    Raises:
        RuntimeError: 迭代到上限仍未收敛
    """
    e = eccentricity
    if e == 0.0:
        return mean_anomaly
    eccentric_anomaly = mean_anomaly + 0.85 * e * math.copysign(1.0, math.sin(mean_anomaly))
    residual = eccentric_anomaly - e * math.sin(eccentric_anomaly) - mean_anomaly
    for _ in range(_KEPLER_MAX_ITERATIONS):
        step = residual / (1.0 - e * math.cos(eccentric_anomaly))
        if abs(step) <= _KEPLER_STEP_TOLERANCE:
            return eccentric_anomaly - step
        candidate = eccentric_anomaly - step
        candidate_residual = candidate - e * math.sin(candidate) - mean_anomaly
        halvings = 0
        while abs(candidate_residual) > abs(residual) and halvings < 60:
            step *= 0.5
            candidate = eccentric_anomaly - step
            candidate_residual = candidate - e * math.sin(candidate) - mean_anomaly
            halvings += 1
        if candidate == eccentric_anomaly:
            return candidate
        eccentric_anomaly = candidate
        residual = candidate_residual
    raise RuntimeError(f"开普勒方程牛顿迭代未收敛：e={e!r}，M={mean_anomaly!r}，残差 {residual!r}")


class QBCPSystem(CR3BPSystem):
    """拟双圆限制性四体问题（Quasi-Bicircular Restricted Four-Body Problem）系统。

    地月会合旋转系加太阳质点摄动。地球与月球的位置与 CR3BP 相同，太阳绕地月
    质心作平面开普勒椭圆运动，轨道参数化见模块 docstring。系统显式含时间，
    在会合系里一般不是周期系统：太阳的惯性运动周期为 2 pi/n_s，会合系位置满足
    r_s(t + 2 pi/n_s) = R_z(-2 pi/n_s) r_s(t)。

    Attributes:
        sun_mass: 太阳无量纲质量 m_s = GM_sun / (GM_earth + GM_moon)
        sun_semi_major_axis: 太阳椭圆轨道半长轴 a_s（无量纲）
        sun_eccentricity: 太阳轨道偏心率 e_s，取 0 到 1 之间，不含 1
        sun_mean_motion: 太阳在惯性系中的平运动 n_s（无量纲，正值表示顺行）
        sun_perihelion_angle0: 近日点方向在 t = 0 时刻的会合系相角 varpi0（弧度），
            该方向在惯性系里固定
        sun_mean_anomaly0: t = 0 时刻的平近点角 M0（弧度）

    其余属性（mu、特征尺度、平动点等）继承自 ``CR3BPSystem``。
    注意：QBCP 无 Jacobi 积分，``compute_libration_points`` 给出的是对应 CR3BP
    的平动点，仅作参考位置使用。
    """

    # 太阳参数取值来源（DE440 与 Simon et al. 1994，与 data.constants 一致）
    SUN_GM_KM3_S2 = SUN.gm_by_datum["DE440"]  # 太阳 GM (km^3/s^2), DE440
    EARTH_MOON_GM_KM3_S2 = EMB.gm_by_datum["DE440"]  # 地月质心 GM (km^3/s^2), DE440
    SUN_EARTH_DISTANCE_KM = _AU_KM  # 日地平均距离 (km)
    SUN_ECCENTRICITY = _SUN_ECC  # 太阳视地心轨道偏心率，Simon et al. 1994

    def __init__(
        self,
        mu: float,
        primary: str,
        secondary: str,
        sun_mass: float | None = None,
        sun_semi_major_axis: float | None = None,
        sun_eccentricity: float = SUN_ECCENTRICITY,
        sun_mean_motion: float | None = None,
        sun_perihelion_angle0: float = 0.0,
        sun_mean_anomaly0: float = 0.0,
        primary_radius_km: float | None = None,
        secondary_radius_km: float | None = None,
    ) -> None:
        """初始化 QBCP 系统

        Args:
            mu: 质量参数 mu = m2/(m1+m2)。地月系默认使用 DE421 基准
                ``Datum.DE421.mu``。
            primary: 主天体名称
            secondary: 次天体名称
            sun_mass: 太阳无量纲质量，None 时按地月系默认值
                （GM_sun / GM_EMB，DE440）
            sun_semi_major_axis: 太阳椭圆轨道半长轴（无量纲），None 时取
                日地平均距离除以地月距离
            sun_eccentricity: 太阳轨道偏心率，默认 ``PRIMER_SUN_ECC``
            sun_mean_motion: 太阳惯性系平运动 n_s。None 时按地月系默认值
                （需在 ``set_characteristic_scales`` 之后由 ``earth_moon``
                类方法设置，直接构造时请显式给出）
            sun_perihelion_angle0: 近日点方向在 t = 0 时刻的会合系相角（弧度）
            sun_mean_anomaly0: t = 0 时刻的平近点角（弧度）
            primary_radius_km: 主天体半径（km），供碰撞终止（ADR 0020 决策 5）
                使用。None 表示不启用碰撞检测。
            secondary_radius_km: 次天体半径（km），同上。

        Raises:
            ValueError: ``sun_eccentricity`` 不在 [0, 1) 内，``sun_semi_major_axis``
                不为正，或 ``sun_mass`` 为负
        """
        super().__init__(
            mu=mu,
            primary=primary,
            secondary=secondary,
            primary_radius_km=primary_radius_km,
            secondary_radius_km=secondary_radius_km,
        )

        if sun_mass is None:
            sun_mass = self.SUN_GM_KM3_S2 / self.EARTH_MOON_GM_KM3_S2
        if sun_semi_major_axis is None:
            sun_semi_major_axis = self.SUN_EARTH_DISTANCE_KM / self.EARTH_MOON_DISTANCE_KM

        if sun_mass < 0:
            raise ValueError(f"sun_mass must be non-negative, got {sun_mass}")
        if sun_semi_major_axis <= 0:
            raise ValueError(f"sun_semi_major_axis must be positive, got {sun_semi_major_axis}")
        if not 0.0 <= sun_eccentricity < 1.0:
            raise ValueError(f"sun_eccentricity must be in [0, 1), got {sun_eccentricity}")

        self.sun_mass: float = float(sun_mass)
        self.sun_semi_major_axis: float = float(sun_semi_major_axis)
        self.sun_eccentricity: float = float(sun_eccentricity)
        # sun_mean_motion 为 None 时暂存 None，由 set_characteristic_scales
        # 按特征时间推导（见该方法注释）。
        self._sun_mean_motion: float | None = (
            float(sun_mean_motion) if sun_mean_motion is not None else None
        )
        self.sun_perihelion_angle0: float = float(sun_perihelion_angle0)
        self.sun_mean_anomaly0: float = float(sun_mean_anomaly0)

    @classmethod
    def earth_moon(
        cls,
        mu: float = Datum.DE421.mu,
        sun_eccentricity: float = SUN_ECCENTRICITY,
        sun_perihelion_angle0: float = 0.0,
        sun_mean_anomaly0: float = 0.0,
    ) -> QBCPSystem:
        """构造标准地月 QBCP 系统（含默认特征尺度）

        特征尺度与 ``BCR4BPSystem.earth_moon`` 一致（DU 取 ``EARTH_MOON_DISTANCE_KM``，
        即 384405 km，周期取 27.32 天），太阳质量与半长轴取 DE440 与日地平均距离
        推导的无量纲值，偏心率默认取 ``PRIMER_SUN_ECC``。地月 mu 默认使用 DE421
        基准。

        Args:
            mu: 地月质量参数，默认 ``Datum.DE421.mu``
            sun_eccentricity: 太阳轨道偏心率
            sun_perihelion_angle0: 近日点方向在 t = 0 时刻的会合系相角（弧度）
            sun_mean_anomaly0: t = 0 时刻的平近点角（弧度）

        Returns:
            已初始化的 QBCPSystem
        """
        system = cls(
            mu=mu,
            primary="Earth",
            secondary="Moon",
            sun_eccentricity=sun_eccentricity,
            sun_perihelion_angle0=sun_perihelion_angle0,
            sun_mean_anomaly0=sun_mean_anomaly0,
        )
        system.set_characteristic_scales(
            distance=cls.EARTH_MOON_DISTANCE_KM,
            period=27.32 * cls.DAY,
        )
        return system

    @property
    def sun_mean_motion(self) -> float:
        """太阳在惯性系中的平运动 n_s（无量纲）"""
        if self._sun_mean_motion is None:
            raise ValueError(
                "sun_mean_motion 未设置：请在构造时显式传入，"
                "或使用 QBCPSystem.earth_moon() / set_characteristic_scales()"
            )
        return self._sun_mean_motion

    @sun_mean_motion.setter
    def sun_mean_motion(self, value: float) -> None:
        self._sun_mean_motion = float(value)

    def set_characteristic_scales(self, distance: float, period: float) -> None:
        """设置特征尺度，并按特征时间推导默认太阳平运动

        若构造时未显式给出 ``sun_mean_motion``，则按太阳公转周期（儒略年，
        ``CR3BPSystem.YEAR``）推导：

            n_s = 2 pi·t* / P_year = P_em / P_year

        其中 t* = period/(2 pi) 为特征时间，P_em 为地月轨道周期。显式传入的
        ``sun_mean_motion`` 不受本方法影响。
        """
        super().set_characteristic_scales(distance=distance, period=period)
        if self._sun_mean_motion is None:
            self._sun_mean_motion = period / self.YEAR

    def sun_position(self, t: float) -> npt.NDArray[np.floating]:
        """太阳在会合系中的位置（无量纲）

        平近点角 M = M0 + n_s t，偏近点角 E 由开普勒方程解出，太阳在轨道平面
        直角坐标系的坐标为 (a_s (cos E - e_s), a_s sqrt(1 - e_s^2) sin E, 0)，
        再绕 z 轴依次转 varpi0 与 -t。

        Args:
            t: 无量纲时间（以地月会合系特征时间计，可为负）

        Returns:
            太阳位置向量，形状 (3,)

        Raises:
            ValueError: 太阳平运动尚未设置
            RuntimeError: 开普勒方程未收敛
        """
        eccentricity = self.sun_eccentricity
        eccentric_anomaly = _solve_kepler_equation(
            self.sun_mean_anomaly0 + self.sun_mean_motion * t, eccentricity
        )
        semi_major_axis = self.sun_semi_major_axis
        orbital_x = semi_major_axis * (math.cos(eccentric_anomaly) - eccentricity)
        orbital_y = (
            semi_major_axis
            * math.sqrt(1.0 - eccentricity * eccentricity)
            * math.sin(eccentric_anomaly)
        )
        angle = self.sun_perihelion_angle0 - t
        cos_angle, sin_angle = math.cos(angle), math.sin(angle)
        return np.array(
            [
                cos_angle * orbital_x - sin_angle * orbital_y,
                sin_angle * orbital_x + cos_angle * orbital_y,
                0.0,
            ]
        )

    def gravitational_parameter(self, body: str) -> float:
        """获取天体的无量纲引力参数

        在 CR3BP 约定（"primary"/"secondary"）之上额外接受 "sun"，
        返回太阳无量纲质量 m_s。
        """
        if body.lower() == "sun":
            return self.sun_mass
        return super().gravitational_parameter(body)

    def __str__(self):
        """字符串表示"""
        return (
            f"QBCPSystem(mu={self.mu}, "
            f"primary='{self.primary_body}', secondary='{self.secondary_body}', "
            f"sun_mass={self.sun_mass:.4f}, sun_semi_major_axis={self.sun_semi_major_axis:.4f}, "
            f"sun_eccentricity={self.sun_eccentricity:.4f})"
        )

    def __repr__(self):
        """详细表示"""
        return (
            f"QBCPSystem(mu={self.mu}, "
            f"primary='{self.primary_body}', secondary='{self.secondary_body}', "
            f"sun_mass={self.sun_mass:.6f}, sun_semi_major_axis={self.sun_semi_major_axis:.6f}, "
            f"sun_eccentricity={self.sun_eccentricity:.6f}, "
            f"sun_mean_motion={self._sun_mean_motion}, "
            f"sun_perihelion_angle0={self.sun_perihelion_angle0}, "
            f"sun_mean_anomaly0={self.sun_mean_anomaly0}, initialized={self.is_initialized})"
        )
