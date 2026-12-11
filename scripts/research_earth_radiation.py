#!/usr/bin/env python
"""地球反照、红外与热再辐射的量级研究模型说明（issue #978）。

背景
====

地月任务的光压模型目前只有 cannonball 太阳光压与 ECOM 的 9 分量 DYB。
地球反照、地球红外与航天器热再辐射都没有进入 ``ForceModel``。本脚本用
Lambert 球、全球平均 Bond albedo 与全球平均出射长波辐射给出这三项的量级，
并与直接光压、月球 J2、太阳潮汐比较，为是否纳入包内力模型提供可复算依据。

脚本只依赖 Python、numpy 与 scipy，不读 SPICE，不调用 Rust 扩展，不修改
随 wheel 发行的包。数值表由 ``--table`` 打印，机器可读结果由 ``--json`` 输出。

公式
====

Lambert 相位函数::

    f(alpha) = [sin(alpha) + (pi - alpha) cos(alpha)] / pi

反照辐照度，地球半径 R_E，地心距 d，日地航天器相位角 alpha::

    E_alb(alpha) = (2 / 3) A_B S (R_E / d)^2 f(alpha)

地球红外辐照度，均匀 Lambert 发射球::

    E_IR(d) = OLR (R_E / d)^2

等效 cannonball 加速度::

    a = (E / c) C_r (A / m)

地月距离处太阳距离仍约 1 AU，同一 C_r 下::

    a_ER / a_srp = (E_alb + E_IR) / S

热再辐射比值，alpha_s 为太阳吸收率，eta 为含表面投影与姿态不对称的抵消因子::

    a_th / a_srp = (8 / 3) (alpha_s / C_r) (DeltaT / T0) eta

球体辐射平衡为 eps sigma T0^4 = alpha_s S / 4，薄板双面辐射为
eps sigma T0^4 = alpha_s S / 2。纯 cos(theta) 温度分布的球面在半球积分后
只有 1/3 的表面投影保留，对应 eta = 1/3。双面薄板前后表面各为 T0 + DeltaT
与 T0 - DeltaT 时 eta = 1。真实航天器由多个面元、帆板与散热面组成，eta
与 DeltaT 都是任务特异，量级评估取 0.3 至 1。

常数来源
========

S、c、R_E、月球与太阳 GM、月球半径、月球 J2、AU 均取
``e2m2e.data.constants``。研究常数在脚本内定义并注明来源：

- Bond albedo A_B = 0.294，NASA Earth Fact Sheet 当前值。旧 NSSDC 值 0.306，
  CERES 调整值 0.293。
- 全球平均出射长波辐射 OLR = 239.6 W/m^2，CERES EBAF，Loeb et al. 2009，
  对应有效黑体温度 255 K。
- Stefan-Boltzmann sigma = 5.670374419e-8 W/(m^2 K^4)，CODATA 2018。

假设
====

- 地球是球体，表面为 Lambert 漫反射体，Bond albedo 全球均匀。
- 地球红外是均匀 Lambert 发射球，OLR 全球均匀。
- 太阳光是平行束，反照与红外都以 cannonball 标量 C_r 处理。
- 航天器没有姿态、面元、光学系数与热参数，热再辐射只用集总量级式。
- 不含地球有限圆盘、CERES 局部地图、临边昏暗、海洋镜面反射、地球扁率、
  大气、自阴影与热传导。

数值表
======

全相位 alpha = 0，C_r = 1.5::

    场景              地心距 km    E_alb W/m^2   E_IR W/m^2   合计 W/m^2   合计/S
    LEO 400 km        6778.137     237.2         212.2        449.4        3.287e-1
    LEO 800 km        7178.137     211.5         189.2        400.7        2.931e-1
    GEO               42164.137    6.131         5.483        11.61        8.496e-3
    DRO 地心 300000   300000       0.1211        0.1083       0.2294       1.680e-4
    DRO 地心 400000   400000       0.0681        0.0609       0.1290       9.440e-5

地月距离处合计通量约为太阳常数的 1e-4，比直接光压低约 4 个量级。LEO
轨道平均约为太阳常数的 20% 至 23%。这些数值由 ``--table`` 复算。

未建模项
========

- 地球有限圆盘与反照方向。Lambert 球只给通量量级，不给严格方向。
- CERES 局部反照率与 OLR 地图。局部反照率约 0.1 至 0.8，局部 OLR 约
  150 至 350 W/m^2。
- 临边昏暗、云的各向异性、海洋镜面反射、地球扁率与大气。
- 可见光与红外分开的 C_r。当前仓库只有一个标量 C_r。
- 航天器姿态时间线、面元法向、太阳吸收率、红外发射率、热惯性、层厚、
  散热面面积与温度分布。
- 月球自身的红外与反照。近月低轨时它比地球辐射更重要。

文献数值只作结果性对照，不进入测试断言。LAGEOS 的 Yarkovsky-Schach
拟合幅度约 241 pm/s^2，为直接光压的 6.7%，Yarkovsky-Rubincam 约
7e-12 m/s^2，为 0.2%。Galileo 太阳板热再辐射约 1.0 nm/s^2，7 天轨道误差
超过 10 m。这些依赖具体历元、热模型、自旋轴与材料参数。

复跑命令
========

::

    .venv/bin/python scripts/research_earth_radiation.py
    .venv/bin/python scripts/research_earth_radiation.py --table
    .venv/bin/python scripts/research_earth_radiation.py --json

可用 ``--albedo``、``--olr``、``--cr``、``--area-to-mass`` 与 ``--distance``
覆盖研究常数或追加自定义地心距，单位依次为无量纲、W/m^2、无量纲、
m^2/kg 与 km。
"""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.integrate import quad

from e2m2e.data.constants import (
    AU_KM,
    KM_TO_M,
    PRIMER_EARTH_J2,
    PRIMER_MOON_J2,
    SOLAR_FLUX_W_M2,
    SOLAR_PRESSURE_1AU,
    SPEED_OF_LIGHT_KMS,
    Datum,
)
from e2m2e.data.constants.bodies import EARTH, MOON

# ---------------------------------------------------------------------------
# 研究常数。前 6 个来自仓库常数层，后 3 个是脚本内定义的文献值。
# ---------------------------------------------------------------------------

SOLAR_FLUX: float = SOLAR_FLUX_W_M2
SPEED_OF_LIGHT_M_S: float = SPEED_OF_LIGHT_KMS * KM_TO_M
EARTH_RADIUS_KM: float = EARTH.require_mean_radius_km()
MOON_RADIUS_KM: float = MOON.require_mean_radius_km()
MOON_MU_KM3_S2: float = Datum.DE421.moon_gm
SUN_MU_KM3_S2: float = Datum.DE421.sun_gm
EARTH_J2: float = PRIMER_EARTH_J2
MOON_J2: float = PRIMER_MOON_J2

# NASA Earth Fact Sheet，Bond albedo 当前值。
BOND_ALBEDO_EARTH: float = 0.294
# CERES EBAF，Loeb et al. 2009，全球平均出射长波辐射。
OLR_EARTH_W_M2: float = 239.6
# CODATA 2018，Stefan-Boltzmann 常数。
STEFAN_BOLTZMANN_W_M2_K4: float = 5.670374419e-8

DEFAULT_CR: float = 1.5
DEFAULT_AREA_TO_MASS: tuple[float, ...] = (0.01, 0.1)

# 场景地心距。GEO 取地球赤道半径加 35786 km。
GEO_RADIUS_KM: float = EARTH_RADIUS_KM + 35786.0
DRO_MOON_RADIUS_KM: float = 70000.0
DRO_GEO_CENTRIC_NEAR_KM: float = 300000.0
DRO_GEO_CENTRIC_FAR_KM: float = 400000.0


@dataclass(frozen=True)
class Scenario:
    """一个地心距场景。"""

    name: str
    distance_km: float


DEFAULT_SCENARIOS: tuple[Scenario, ...] = (
    Scenario("LEO 400 km", EARTH_RADIUS_KM + 400.0),
    Scenario("LEO 800 km", EARTH_RADIUS_KM + 800.0),
    Scenario("GEO", GEO_RADIUS_KM),
    Scenario("DRO 地心 300000 km", DRO_GEO_CENTRIC_NEAR_KM),
    Scenario("DRO 地心 400000 km", DRO_GEO_CENTRIC_FAR_KM),
)

# 热再辐射算例参数：太阳吸收率、DeltaT/T0、eta。C_r 取命令行参数。
THERMAL_CASES: tuple[tuple[float, float, float], ...] = (
    (0.3, 0.1, 0.5),
    (0.3, 0.2, 0.5),
    (0.5, 0.2, 0.5),
    (0.45, 0.25, 0.5),
)


# ---------------------------------------------------------------------------
# 几何与通量
# ---------------------------------------------------------------------------


def lambert_phase(alpha: float | np.ndarray) -> float | np.ndarray:
    """Lambert 球相位函数 f(alpha)，alpha 单位 rad，定义域 [0, pi]。

    特例为 f(0) = 1，f(pi/2) = 1/pi，f(pi) = 0。归一化满足
    integral_0^pi f(alpha) sin(alpha) dalpha = 3/4。
    """
    angles = np.asarray(alpha, dtype=float)
    values = (np.sin(angles) + (np.pi - angles) * np.cos(angles)) / np.pi
    if angles.ndim == 0:
        return float(values)
    return values


def albedo_irradiance(
    solar_flux_w_m2: float,
    bond_albedo: float,
    earth_radius_km: float,
    distance_km: float,
    phase_angle_rad: float = 0.0,
) -> float:
    """地球反照在距离 d 处产生的辐照度，单位 W/m^2。

    相位角 alpha 是日地连线与地星连线之间的夹角。alpha = 0 对应观测者位于
    受照半球正上方。
    """
    if distance_km <= 0.0:
        raise ValueError("distance_km 必须为正")
    ratio = earth_radius_km / distance_km
    return (
        (2.0 / 3.0)
        * bond_albedo
        * solar_flux_w_m2
        * ratio**2
        * float(lambert_phase(phase_angle_rad))
    )


def ir_irradiance(olr_w_m2: float, earth_radius_km: float, distance_km: float) -> float:
    """均匀 Lambert 发射球的红外辐照度，单位 W/m^2。

    该式对均匀 Lambert 球精确，包括近地大张角情形。d = R_E 时等于 OLR。
    """
    if distance_km <= 0.0:
        raise ValueError("distance_km 必须为正")
    return olr_w_m2 * (earth_radius_km / distance_km) ** 2


def orbit_average_phase_factor(beta_deg: float) -> float:
    """圆轨道平均相位因子 <f>。

    beta 是太阳相对轨道面的仰角，0 度表示太阳在轨道面内，90 度表示太阳
    沿轨道法向。对轨道相位 theta 有 cos(alpha) = cos(beta) cos(theta)。
    极限为 beta = 0 时 4/pi^2，beta = 90 度时 1/pi。
    """
    beta = math.radians(beta_deg)
    cos_beta = math.cos(beta)

    def integrand(theta: float) -> float:
        cos_alpha = cos_beta * math.cos(theta)
        alpha = math.acos(max(-1.0, min(1.0, cos_alpha)))
        return float(lambert_phase(alpha))

    value, _ = quad(integrand, 0.0, 2.0 * math.pi, epsabs=1e-13, epsrel=1e-13, limit=200)
    return value / (2.0 * math.pi)


# ---------------------------------------------------------------------------
# 加速度
# ---------------------------------------------------------------------------


def radiation_acceleration(
    flux_w_m2: float,
    reflectivity: float,
    area_to_mass_m2_per_kg: float,
) -> float:
    """由辐照度与 cannonball 参数求加速度，单位 m/s^2。"""
    return flux_w_m2 / SPEED_OF_LIGHT_M_S * reflectivity * area_to_mass_m2_per_kg


def direct_srp_acceleration(
    solar_flux_w_m2: float,
    cr: float,
    area_to_mass_m2_per_kg: float,
    sun_distance_au: float = 1.0,
) -> float:
    """直接太阳光压加速度，单位 m/s^2，按 1/(sun_distance_au^2) 缩放。"""
    if sun_distance_au <= 0.0:
        raise ValueError("sun_distance_au 必须为正")
    flux = solar_flux_w_m2 / sun_distance_au**2
    return radiation_acceleration(flux, cr, area_to_mass_m2_per_kg)


def lunar_j2_acceleration(
    mu_moon_km3_s2: float,
    moon_radius_km: float,
    j2: float,
    radius_km: float,
) -> float:
    """月球 J2 摄动加速度量级，单位 m/s^2。

    取赤道点，摄动幅度为 (3/2) J2 mu R_M^2 / r^4。
    """
    if radius_km <= 0.0:
        raise ValueError("radius_km 必须为正")
    value_km_s2 = 1.5 * j2 * mu_moon_km3_s2 * moon_radius_km**2 / radius_km**4
    return value_km_s2 * KM_TO_M


def solar_tide_acceleration(
    mu_sun_km3_s2: float,
    sun_distance_km: float,
    radius_km: float,
    direction_factor: float = 1.0,
) -> float:
    """太阳潮汐加速度的一阶量级，单位 m/s^2。

    一阶潮汐项为 GM_S r / d_S^3，方向因子在 1 至 2 之间。r 是相对地心的
    航天器距离，d_S 是太阳距离。
    """
    if sun_distance_km <= 0.0:
        raise ValueError("sun_distance_km 必须为正")
    value_km_s2 = mu_sun_km3_s2 * radius_km / sun_distance_km**3
    return value_km_s2 * KM_TO_M * direction_factor


# ---------------------------------------------------------------------------
# 热再辐射
# ---------------------------------------------------------------------------


def thermal_recoil_ratio(
    absorptivity: float,
    cr: float,
    delta_t_over_t: float,
    eta: float,
) -> float:
    """热再辐射与直接光压的比值。

    形式为 (8/3)(alpha_s / C_r)(DeltaT / T0) eta。eta 是含表面投影与姿态
    不对称的抵消因子，纯 cos(theta) 球面为 1/3，双面薄板为 1。
    """
    if cr <= 0.0:
        raise ValueError("cr 必须为正")
    return (8.0 / 3.0) * (absorptivity / cr) * delta_t_over_t * eta


def thermal_recoil_acceleration(
    absorptivity: float,
    cr: float,
    delta_t_over_t: float,
    eta: float,
    area_to_mass_m2_per_kg: float,
    solar_flux_w_m2: float = SOLAR_FLUX,
) -> float:
    """热再辐射加速度量级，单位 m/s^2。

    由比值乘 1 AU 直接光压得到。比值与地心距和面质比无关。
    """
    ratio = thermal_recoil_ratio(absorptivity, cr, delta_t_over_t, eta)
    return ratio * direct_srp_acceleration(solar_flux_w_m2, cr, area_to_mass_m2_per_kg)


def thermal_lag_angle(omega_rad_s: float, tau_s: float) -> float:
    """周期加热下热响应的相位滞后，单位 rad，phi = arctan(omega tau)。"""
    if tau_s < 0.0:
        raise ValueError("tau_s 不能为负")
    return math.atan(omega_rad_s * tau_s)


def thermal_time_constant(
    density_kg_m3: float,
    specific_heat_j_kg_k: float,
    thickness_m: float,
    emissivity: float,
    temperature_k: float,
) -> float:
    """集总热模型的温度时间常数，单位 s。

    tau = C_A / (4 eps sigma T0^3)，面热容 C_A = rho c_p d。
    """
    if emissivity <= 0.0 or temperature_k <= 0.0:
        raise ValueError("emissivity 与 temperature_k 必须为正")
    areal_heat_capacity = density_kg_m3 * specific_heat_j_kg_k * thickness_m
    return areal_heat_capacity / (4.0 * emissivity * STEFAN_BOLTZMANN_W_M2_K4 * temperature_k**3)


# ---------------------------------------------------------------------------
# 表格与 JSON
# ---------------------------------------------------------------------------


def _scenario_row(
    scenario: Scenario,
    bond_albedo: float,
    olr_w_m2: float,
    cr: float,
    area_to_mass_values: tuple[float, ...],
) -> dict[str, Any]:
    """计算单个场景的全相位与轨道平均通量和加速度。"""
    e_albedo = albedo_irradiance(
        SOLAR_FLUX, bond_albedo, EARTH_RADIUS_KM, scenario.distance_km, 0.0
    )
    e_ir = ir_irradiance(olr_w_m2, EARTH_RADIUS_KM, scenario.distance_km)
    total = e_albedo + e_ir
    phase_factor = orbit_average_phase_factor(0.0)
    total_orbit_mean = e_albedo * phase_factor + e_ir
    return {
        "name": scenario.name,
        "distance_km": scenario.distance_km,
        "albedo_full_phase_w_m2": e_albedo,
        "ir_w_m2": e_ir,
        "total_full_phase_w_m2": total,
        "total_over_solar_flux": total / SOLAR_FLUX,
        "albedo_orbit_mean_w_m2": e_albedo * phase_factor,
        "total_orbit_mean_w_m2": total_orbit_mean,
        "orbit_mean_over_solar_flux": total_orbit_mean / SOLAR_FLUX,
        "orbit_phase_factor": phase_factor,
        "acceleration_full_phase_m_s2": [
            radiation_acceleration(total, cr, value) for value in area_to_mass_values
        ],
        "acceleration_orbit_mean_m_s2": [
            radiation_acceleration(total_orbit_mean, cr, value) for value in area_to_mass_values
        ],
    }


def _thermal_rows(
    cr: float,
    area_to_mass_values: tuple[float, ...],
) -> list[dict[str, Any]]:
    """计算热再辐射算例的比值与绝对量级。"""
    rows: list[dict[str, Any]] = []
    for absorptivity, delta_t_over_t, eta in THERMAL_CASES:
        ratio = thermal_recoil_ratio(absorptivity, cr, delta_t_over_t, eta)
        rows.append(
            {
                "absorptivity": absorptivity,
                "cr": cr,
                "delta_t_over_t": delta_t_over_t,
                "eta": eta,
                "ratio_to_srp": ratio,
                "acceleration_m_s2": [
                    thermal_recoil_acceleration(
                        absorptivity,
                        cr,
                        delta_t_over_t,
                        eta,
                        value,
                    )
                    for value in area_to_mass_values
                ],
            }
        )
    return rows


def _comparison_rows(
    bond_albedo: float,
    olr_w_m2: float,
    cr: float,
    area_to_mass_values: tuple[float, ...],
) -> list[dict[str, Any]]:
    """LEO 与 DRO 的横向比较，单位 m/s^2。"""
    leo = next(item for item in DEFAULT_SCENARIOS if item.name == "LEO 400 km")
    leo_row = _scenario_row(leo, bond_albedo, olr_w_m2, cr, area_to_mass_values)
    near = next(item for item in DEFAULT_SCENARIOS if item.name == "DRO 地心 300000 km")
    far = next(item for item in DEFAULT_SCENARIOS if item.name == "DRO 地心 400000 km")
    near_row = _scenario_row(near, bond_albedo, olr_w_m2, cr, area_to_mass_values)
    far_row = _scenario_row(far, bond_albedo, olr_w_m2, cr, area_to_mass_values)
    thermal_rows = _thermal_rows(cr, area_to_mass_values)
    thermal_short = thermal_rows[0]
    thermal_long = thermal_rows[-1]

    return [
        {
            "item": "LEO 400 km 地球 J2",
            "acceleration_m_s2": [
                1.5
                * EARTH_J2
                * Datum.WGS84.earth_gm
                * EARTH_RADIUS_KM**2
                / leo.distance_km**4
                * KM_TO_M
            ],
        },
        {
            "item": "LEO 400 km 太阳潮汐",
            "acceleration_m_s2": [
                solar_tide_acceleration(SUN_MU_KM3_S2, AU_KM, leo.distance_km, factor)
                for factor in (1.0, 2.0)
            ],
        },
        {
            "item": "LEO 400 km 直接光压",
            "acceleration_m_s2": [
                direct_srp_acceleration(SOLAR_FLUX, cr, value) for value in area_to_mass_values
            ],
        },
        {
            "item": "LEO 400 km 地球辐射，轨道平均",
            "acceleration_m_s2": leo_row["acceleration_orbit_mean_m_s2"],
        },
        {
            "item": "LEO 400 km 地球辐射，全相位",
            "acceleration_m_s2": leo_row["acceleration_full_phase_m_s2"],
        },
        {
            "item": "LEO 400 km 热再辐射，低端与高端算例",
            "acceleration_m_s2": [
                thermal_short["acceleration_m_s2"][0],
                thermal_long["acceleration_m_s2"][-1],
            ],
        },
        {
            "item": "DRO 月心 70000 km 月球 J2",
            "acceleration_m_s2": [
                lunar_j2_acceleration(MOON_MU_KM3_S2, MOON_RADIUS_KM, MOON_J2, DRO_MOON_RADIUS_KM)
            ],
        },
        {
            "item": "DRO 月心 70000 km 太阳潮汐",
            "acceleration_m_s2": [
                solar_tide_acceleration(SUN_MU_KM3_S2, AU_KM, DRO_MOON_RADIUS_KM, factor)
                for factor in (1.0, 2.0)
            ],
        },
        {
            "item": "DRO 月心 70000 km 直接光压",
            "acceleration_m_s2": [
                direct_srp_acceleration(SOLAR_FLUX, cr, value) for value in area_to_mass_values
            ],
        },
        {
            "item": "DRO 地心 300000 km 地球辐射",
            "acceleration_m_s2": near_row["acceleration_full_phase_m_s2"],
        },
        {
            "item": "DRO 地心 400000 km 地球辐射",
            "acceleration_m_s2": far_row["acceleration_full_phase_m_s2"],
        },
        {
            "item": "DRO 热再辐射，低端与高端算例",
            "acceleration_m_s2": [
                thermal_short["acceleration_m_s2"][0],
                thermal_long["acceleration_m_s2"][-1],
            ],
        },
    ]


def build_payload(
    bond_albedo: float = BOND_ALBEDO_EARTH,
    olr_w_m2: float = OLR_EARTH_W_M2,
    cr: float = DEFAULT_CR,
    area_to_mass_values: tuple[float, ...] = DEFAULT_AREA_TO_MASS,
    scenarios: tuple[Scenario, ...] = DEFAULT_SCENARIOS,
) -> dict[str, Any]:
    """组装完整结果，供 Markdown 与 JSON 输出共用。"""
    return {
        "issue": 978,
        "constants": {
            "solar_flux_w_m2": SOLAR_FLUX,
            "solar_pressure_1au_n_m2": SOLAR_PRESSURE_1AU,
            "speed_of_light_m_s": SPEED_OF_LIGHT_M_S,
            "earth_radius_km": EARTH_RADIUS_KM,
            "bond_albedo": bond_albedo,
            "olr_w_m2": olr_w_m2,
            "cr": cr,
            "area_to_mass_m2_per_kg": list(area_to_mass_values),
            "moon_mu_km3_s2": MOON_MU_KM3_S2,
            "moon_radius_km": MOON_RADIUS_KM,
            "moon_j2": MOON_J2,
            "sun_mu_km3_s2": SUN_MU_KM3_S2,
            "au_km": AU_KM,
            "stefan_boltzmann_w_m2_k4": STEFAN_BOLTZMANN_W_M2_K4,
        },
        "scenarios": [
            _scenario_row(item, bond_albedo, olr_w_m2, cr, area_to_mass_values)
            for item in scenarios
        ],
        "phase_factor_limits": {
            "beta_0_deg": orbit_average_phase_factor(0.0),
            "beta_90_deg": orbit_average_phase_factor(90.0),
        },
        "thermal_cases": _thermal_rows(cr, area_to_mass_values),
        "comparison": _comparison_rows(bond_albedo, olr_w_m2, cr, area_to_mass_values),
    }


def _fmt(value: float, spec: str) -> str:
    return format(value, spec)


def render_markdown(payload: dict[str, Any]) -> str:
    """把结果渲染为 Markdown 表。"""
    constants = payload["constants"]
    area_to_mass = constants["area_to_mass_m2_per_kg"]
    lines: list[str] = []
    lines.append("# 地球反照、红外与热再辐射研究（#978）")
    lines.append("")
    lines.append(
        f"常数：S = {_fmt(constants['solar_flux_w_m2'], '.0f')} W/m^2，"
        f"c = {_fmt(constants['speed_of_light_m_s'], '.0f')} m/s，"
        f"R_E = {_fmt(constants['earth_radius_km'], '.3f')} km，"
        f"A_B = {_fmt(constants['bond_albedo'], '.3f')}，"
        f"OLR = {_fmt(constants['olr_w_m2'], '.1f')} W/m^2，"
        f"C_r = {_fmt(constants['cr'], '.2f')}。"
    )
    lines.append("")

    lines.append("## 表 1 全相位反照与红外")
    lines.append("")
    header = (
        "| 场景 | 地心距 km | E_alb(0) W/m^2 | E_IR W/m^2 | 合计 W/m^2 | 合计/S |"
        f" a_ER (A/m={area_to_mass[0]:g}) m/s^2 | a_ER (A/m={area_to_mass[-1]:g}) m/s^2 |"
    )
    lines.append(header)
    lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for row in payload["scenarios"]:
        lines.append(
            f"| {row['name']} | {_fmt(row['distance_km'], '.3f')} | "
            f"{_fmt(row['albedo_full_phase_w_m2'], '.4f')} | "
            f"{_fmt(row['ir_w_m2'], '.4f')} | "
            f"{_fmt(row['total_full_phase_w_m2'], '.4f')} | "
            f"{_fmt(row['total_over_solar_flux'], '.4g')} | "
            f"{_fmt(row['acceleration_full_phase_m_s2'][0], '.4e')} | "
            f"{_fmt(row['acceleration_full_phase_m_s2'][-1], '.4e')} |"
        )
    lines.append("")

    lines.append("## 表 2 轨道平均，beta = 0 度")
    lines.append("")
    lines.append(
        "| 场景 | 相位因子 <f> | E_alb 平均 W/m^2 | E_IR W/m^2 | 合计 W/m^2 | 合计/S |"
        f" a_ER (A/m={area_to_mass[0]:g}) m/s^2 | a_ER (A/m={area_to_mass[-1]:g}) m/s^2 |"
    )
    lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for row in payload["scenarios"]:
        lines.append(
            f"| {row['name']} | {_fmt(row['orbit_phase_factor'], '.4f')} | "
            f"{_fmt(row['albedo_orbit_mean_w_m2'], '.4f')} | "
            f"{_fmt(row['ir_w_m2'], '.4f')} | "
            f"{_fmt(row['total_orbit_mean_w_m2'], '.4f')} | "
            f"{_fmt(row['orbit_mean_over_solar_flux'], '.4g')} | "
            f"{_fmt(row['acceleration_orbit_mean_m_s2'][0], '.4e')} | "
            f"{_fmt(row['acceleration_orbit_mean_m_s2'][-1], '.4e')} |"
        )
    limits = payload["phase_factor_limits"]
    lines.append("")
    lines.append(
        f"相位因子极限：beta = 0 度时 {_fmt(limits['beta_0_deg'], '.4f')}，"
        f"beta = 90 度时 {_fmt(limits['beta_90_deg'], '.4f')}。"
    )
    lines.append("")

    lines.append("## 表 3 热再辐射比值与绝对量级")
    lines.append("")
    lines.append(
        "| alpha_s | C_r | DeltaT/T0 | eta | a_th/a_srp |"
        f" a_th (A/m={area_to_mass[0]:g}) m/s^2 | a_th (A/m={area_to_mass[-1]:g}) m/s^2 |"
    )
    lines.append("| ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for row in payload["thermal_cases"]:
        lines.append(
            f"| {_fmt(row['absorptivity'], '.2f')} | {_fmt(row['cr'], '.2f')} | "
            f"{_fmt(row['delta_t_over_t'], '.2f')} | {_fmt(row['eta'], '.2f')} | "
            f"{_fmt(row['ratio_to_srp'] * 100.0, '.3g')}% | "
            f"{_fmt(row['acceleration_m_s2'][0], '.4e')} | "
            f"{_fmt(row['acceleration_m_s2'][-1], '.4e')} |"
        )
    lines.append("")

    lines.append("## 表 4 量级比较")
    lines.append("")
    lines.append("| 场景与项目 | 加速度 m/s^2 |")
    lines.append("| --- | --- |")
    for row in payload["comparison"]:
        values = " 至 ".join(_fmt(value, ".4e") for value in row["acceleration_m_s2"])
        lines.append(f"| {row['item']} | {values} |")
    lines.append("")
    return "\n".join(lines)


def build_parser() -> argparse.ArgumentParser:
    """命令行解析器。"""
    parser = argparse.ArgumentParser(description="地球反照、红外与热再辐射量级研究")
    parser.add_argument(
        "--table",
        action="store_true",
        help="打印 Markdown 表，默认行为",
    )
    parser.add_argument("--json", action="store_true", help="输出 JSON")
    parser.add_argument("--albedo", type=float, default=BOND_ALBEDO_EARTH, help="地球 Bond albedo")
    parser.add_argument("--olr", type=float, default=OLR_EARTH_W_M2, help="全球平均 OLR W/m^2")
    parser.add_argument("--cr", type=float, default=DEFAULT_CR, help="辐射反射系数 C_r")
    parser.add_argument(
        "--area-to-mass",
        type=float,
        action="append",
        help="面质比 m^2/kg，可重复，缺省取 0.01 与 0.1",
    )
    parser.add_argument(
        "--distance",
        type=float,
        action="append",
        help="追加自定义地心距 km，可重复",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    """入口。返回进程退出码。"""
    args = build_parser().parse_args(argv)
    area_to_mass = tuple(args.area_to_mass) if args.area_to_mass else DEFAULT_AREA_TO_MASS
    scenarios = DEFAULT_SCENARIOS
    if args.distance:
        scenarios = scenarios + tuple(
            Scenario(f"自定义 {index}", value) for index, value in enumerate(args.distance, 1)
        )
    payload = build_payload(
        bond_albedo=args.albedo,
        olr_w_m2=args.olr,
        cr=args.cr,
        area_to_mass_values=area_to_mass,
        scenarios=scenarios,
    )
    if args.json:
        print(json.dumps(payload, ensure_ascii=False, indent=2))
    else:
        print(render_markdown(payload))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
