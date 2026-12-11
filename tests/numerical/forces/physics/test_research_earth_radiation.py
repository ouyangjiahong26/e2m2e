"""地球反照、红外与热再辐射研究脚本的定义级验证（issue #978）。

被测研究脚本为 ``scripts/research_earth_radiation.py``。本文件只用定义级
恒等式、解析解、守恒量与独立数值积分作 oracle，文献数值不进入断言。

每个用例的主功能标记为 ``force``。``test_direct_srp_matches_research_formula``
额外标 ``spice``，因为数值比对走 ``SolarRadiationPressure.compute_acceleration``
的真实 SPICE 路径。
"""

from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import dblquad, quad

from e2m2e.algorithm.forces.srp import SolarRadiationPressure
from e2m2e.data.constants import AU_KM, SOLAR_FLUX_W_M2

pytestmark = pytest.mark.force

_SCRIPT_PATH = Path(__file__).resolve().parents[4] / "scripts" / "research_earth_radiation.py"


def _load_research_module():
    """按文件路径加载研究脚本，避免把 ``scripts`` 加进包搜索路径。"""
    spec = importlib.util.spec_from_file_location("research_earth_radiation", _SCRIPT_PATH)
    if spec is None or spec.loader is None:
        raise ImportError(f"无法加载研究脚本 {_SCRIPT_PATH}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    try:
        spec.loader.exec_module(module)
    except Exception:
        sys.modules.pop(spec.name, None)
        raise
    return module


er = _load_research_module()


def test_lambert_phase_values() -> None:
    """Lambert 相位函数在三个特值处取解析值。"""
    assert er.lambert_phase(0.0) == pytest.approx(1.0, rel=1e-15)
    assert er.lambert_phase(np.pi / 2.0) == pytest.approx(1.0 / np.pi, rel=1e-15)
    assert er.lambert_phase(np.pi) == pytest.approx(0.0, abs=1e-15)


def test_lambert_phase_normalization() -> None:
    """归一化 integral_0^pi f(alpha) sin(alpha) dalpha = 3/4。"""
    value, _ = quad(
        lambda alpha: er.lambert_phase(alpha) * math.sin(alpha),
        0.0,
        math.pi,
        epsabs=1e-15,
        epsrel=1e-13,
    )
    assert value == pytest.approx(0.75, rel=1e-12)


def _sphere_albedo_quadrature(
    alpha: float,
    solar_flux: float,
    bond_albedo: float,
    radius_km: float,
    distance_km: float,
) -> float:
    """独立球面积分：Lambert 面元在受照且可见区域的辐照度。

    以观测者方向为极轴，面元法向 n 由球坐标给出。太阳单位矢量与观测者方向
    成相位角 alpha。被积函数为 ``(A_B S / (pi d^2)) cos(theta_s) cos(theta_o)``
    乘球面面积元，不调用被测的 f(alpha)。
    """
    sin_alpha = math.sin(alpha)
    cos_alpha = math.cos(alpha)

    def phi_limit(theta: float) -> float:
        denominator = math.sin(theta) * sin_alpha
        if abs(denominator) < 1e-15:
            return math.pi if math.cos(theta) * cos_alpha > 0.0 else 0.0
        threshold = -math.cos(theta) * cos_alpha / denominator
        if threshold <= -1.0:
            return math.pi
        if threshold >= 1.0:
            return 0.0
        return math.acos(threshold)

    def integrand(phi: float, theta: float) -> float:
        cos_sun = math.sin(theta) * sin_alpha * math.cos(phi) + math.cos(theta) * cos_alpha
        cos_observer = math.cos(theta)
        if cos_sun <= 0.0 or cos_observer <= 0.0:
            return 0.0
        return cos_sun * cos_observer * math.sin(theta)

    integral, _ = dblquad(
        integrand,
        0.0,
        math.pi / 2.0,
        lambda theta: -phi_limit(theta),
        lambda theta: phi_limit(theta),
        epsabs=1e-13,
        epsrel=1e-13,
    )
    return bond_albedo * solar_flux / (math.pi * distance_km**2) * radius_km**2 * integral


def test_albedo_matches_disk_quadrature() -> None:
    """闭式反照辐照度与独立球面积分在多个相位角一致。"""
    solar_flux = er.SOLAR_FLUX
    bond_albedo = er.BOND_ALBEDO_EARTH
    radius_km = er.EARTH_RADIUS_KM
    distance_km = 300000.0

    for alpha in (0.0, math.pi / 4.0, math.pi / 2.0, 3.0 * math.pi / 4.0, math.pi):
        expected = er.albedo_irradiance(solar_flux, bond_albedo, radius_km, distance_km, alpha)
        quadrature = _sphere_albedo_quadrature(
            alpha, solar_flux, bond_albedo, radius_km, distance_km
        )
        if alpha == math.pi:
            assert quadrature == pytest.approx(0.0, abs=1e-15)
        else:
            assert quadrature == pytest.approx(expected, rel=1e-10)


def test_albedo_energy_conservation() -> None:
    """全相位积分回到被地球反射的总功率 A_B S pi R_E^2。"""
    solar_flux = er.SOLAR_FLUX
    bond_albedo = er.BOND_ALBEDO_EARTH
    radius_km = er.EARTH_RADIUS_KM
    distance_km = 300000.0

    integral, _ = quad(
        lambda alpha: (
            er.albedo_irradiance(solar_flux, bond_albedo, radius_km, distance_km, alpha)
            * math.sin(alpha)
        ),
        0.0,
        math.pi,
        epsabs=1e-16,
        epsrel=1e-13,
    )
    reflected_power = 2.0 * math.pi * distance_km**2 * integral
    expected_power = bond_albedo * solar_flux * math.pi * radius_km**2
    assert reflected_power == pytest.approx(expected_power, rel=1e-12)


def test_ir_inverse_square_and_surface_limit() -> None:
    """地球红外按逆平方衰减，d = R_E 时等于 OLR。"""
    olr = er.OLR_EARTH_W_M2
    radius_km = er.EARTH_RADIUS_KM
    near = er.ir_irradiance(olr, radius_km, 7000.0)
    far = er.ir_irradiance(olr, radius_km, 40000.0)
    assert near / far == pytest.approx((40000.0 / 7000.0) ** 2, rel=1e-15)
    assert er.ir_irradiance(olr, radius_km, radius_km) == pytest.approx(olr, rel=1e-15)


def test_orbit_average_phase_limits() -> None:
    """圆轨道平均相位因子在 beta = 0 与 90 度取解析极限并单调过渡。"""
    assert er.orbit_average_phase_factor(0.0) == pytest.approx(4.0 / math.pi**2, rel=1e-12)
    assert er.orbit_average_phase_factor(90.0) == pytest.approx(1.0 / math.pi, rel=1e-12)

    values = [
        er.orbit_average_phase_factor(beta) for beta in (0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.0)
    ]
    assert all(left > right for left, right in zip(values, values[1:], strict=False))


def test_ratio_independent_of_area_to_mass() -> None:
    """同一 C_r 下地球辐射与直接光压的比只由辐照度比决定。"""
    solar_flux = er.SOLAR_FLUX
    bond_albedo = er.BOND_ALBEDO_EARTH
    olr = er.OLR_EARTH_W_M2
    distance_km = 300000.0
    cr = 1.5

    albedo = er.albedo_irradiance(solar_flux, bond_albedo, er.EARTH_RADIUS_KM, distance_km, 0.0)
    infrared = er.ir_irradiance(olr, er.EARTH_RADIUS_KM, distance_km)
    total = albedo + infrared

    ratios = []
    for area_to_mass in (0.01, 0.1):
        earth_radiation = er.radiation_acceleration(total, cr, area_to_mass)
        direct = er.direct_srp_acceleration(solar_flux, cr, area_to_mass)
        ratios.append(earth_radiation / direct)

    expected = total / solar_flux
    assert ratios[0] == pytest.approx(expected, rel=1e-15)
    assert ratios[1] == pytest.approx(expected, rel=1e-15)
    assert ratios[0] == pytest.approx(ratios[1], rel=1e-15)


def test_lunar_j2_matches_potential_gradient() -> None:
    """月球 J2 加速度与 J2 势的数值梯度一致。"""
    mu = er.MOON_MU_KM3_S2
    radius = er.MOON_RADIUS_KM
    j2 = er.MOON_J2
    orbit_radius = 70000.0

    def j2_potential(position: np.ndarray) -> float:
        r = math.sqrt(float(position[0]) ** 2 + float(position[1]) ** 2 + float(position[2]) ** 2)
        z = float(position[2])
        legendre = 0.5 * (3.0 * (z / r) ** 2 - 1.0)
        return mu / r * j2 * (radius / r) ** 2 * legendre

    position = np.array([orbit_radius, 0.0, 0.0])
    step = 1.0
    gradient = np.zeros(3)
    for index in range(3):
        offset = np.zeros(3)
        offset[index] = step
        gradient[index] = (j2_potential(position + offset) - j2_potential(position - offset)) / (
            2.0 * step
        )

    acceleration = -gradient
    expected = er.lunar_j2_acceleration(mu, radius, j2, orbit_radius) / er.KM_TO_M
    assert np.linalg.norm(acceleration) == pytest.approx(expected, rel=1e-8)


def test_solar_tide_matches_point_mass_difference() -> None:
    """太阳点质量加速度在航天器与地心之差与 GM r / d^3 的一阶式一致。"""
    mu_sun = er.SUN_MU_KM3_S2
    sun_position = np.array([0.0, 0.0, AU_KM])
    orbit_radius = 70000.0

    def sun_acceleration(position: np.ndarray) -> np.ndarray:
        difference = sun_position - position
        return mu_sun * difference / np.linalg.norm(difference) ** 3

    tidal = sun_acceleration(np.array([orbit_radius, 0.0, 0.0])) - sun_acceleration(np.zeros(3))
    expected = mu_sun * orbit_radius / AU_KM**3
    assert np.linalg.norm(tidal) == pytest.approx(expected, rel=1e-2)

    first_order = er.solar_tide_acceleration(mu_sun, AU_KM, orbit_radius, 1.0)
    assert np.linalg.norm(tidal) * er.KM_TO_M == pytest.approx(first_order, rel=1e-2)
    assert er.solar_tide_acceleration(mu_sun, AU_KM, orbit_radius, 2.0) == pytest.approx(
        2.0 * first_order, rel=1e-15
    )


def test_thermal_recoil_sphere_surface_integral() -> None:
    """球面热发射积分回到 (2/3)(eps sigma/c)(4 T0^3 dT)(A_surf/3)。"""
    emissivity = 0.9
    sigma = er.STEFAN_BOLTZMANN_W_M2_K4
    speed_of_light = er.SPEED_OF_LIGHT_M_S
    temperature = 255.0
    amplitude = 0.01
    radius = 1.0

    perturbation_integral, _ = quad(
        lambda theta: (
            ((temperature + amplitude * math.cos(theta)) ** 4 - temperature**4)
            * math.cos(theta)
            * math.sin(theta)
        ),
        0.0,
        math.pi,
        epsabs=0.0,
        epsrel=1e-11,
    )
    force = (
        (2.0 / 3.0)
        * emissivity
        * sigma
        / speed_of_light
        * (2.0 * math.pi * radius**2)
        * perturbation_integral
    )
    surface_area = 4.0 * math.pi * radius**2
    expected = (
        (2.0 / 3.0)
        * emissivity
        * sigma
        / speed_of_light
        * (4.0 * temperature**3 * amplitude)
        * (surface_area / 3.0)
    )
    assert force == pytest.approx(expected, rel=1e-9)


def test_thermal_ratio_in_radiative_equilibrium() -> None:
    """球面与薄板在各自辐射平衡下都等于同一比值式，几何因子进入 eta。"""
    absorptivity = 0.3
    cr = 1.5
    delta_t_over_t = 1e-4
    emissivity = 0.9
    solar_flux = er.SOLAR_FLUX
    sigma = er.STEFAN_BOLTZMANN_W_M2_K4
    speed_of_light = er.SPEED_OF_LIGHT_M_S

    # 球面：eps sigma T0^4 = alpha S / 4，纯 cos(theta) 温度分布，eta = 1/3。
    sphere_temperature = (absorptivity * solar_flux / (4.0 * emissivity * sigma)) ** 0.25
    sphere_amplitude = delta_t_over_t * sphere_temperature
    sphere_integral, _ = quad(
        lambda theta: (
            ((sphere_temperature + sphere_amplitude * math.cos(theta)) ** 4 - sphere_temperature**4)
            * math.cos(theta)
            * math.sin(theta)
        ),
        0.0,
        math.pi,
        epsabs=0.0,
        epsrel=1e-11,
    )
    sphere_force = (
        (2.0 / 3.0) * emissivity * sigma / speed_of_light * 2.0 * math.pi * sphere_integral
    )
    sphere_srp = solar_flux / speed_of_light * cr * math.pi
    sphere_ratio = sphere_force / sphere_srp

    # 薄板：eps sigma T0^4 = alpha S / 2，前后表面各为 T0 + DeltaT 与
    # T0 - DeltaT，两面法向相反，eta = 1。
    plate_temperature = (absorptivity * solar_flux / (2.0 * emissivity * sigma)) ** 0.25
    plate_amplitude = delta_t_over_t * plate_temperature
    plate_force = (
        (2.0 / 3.0)
        * emissivity
        * sigma
        / speed_of_light
        * ((plate_temperature + plate_amplitude) ** 4 - (plate_temperature - plate_amplitude) ** 4)
    )
    plate_srp = solar_flux / speed_of_light * cr
    plate_ratio = plate_force / plate_srp

    # 薄板 eta = 1，球面纯 cos(theta) 温度分布 eta = 1/3。
    base_ratio = er.thermal_recoil_ratio(absorptivity, cr, delta_t_over_t, 1.0)
    assert plate_ratio == pytest.approx(base_ratio, rel=1e-9)
    assert sphere_ratio == pytest.approx(base_ratio / 3.0, rel=1e-9)


def test_thermal_lag_limits() -> None:
    """集总热模型的相位滞后满足 arctan 极限。"""
    assert er.thermal_lag_angle(0.0, 1000.0) == pytest.approx(0.0, abs=1e-15)
    assert er.thermal_lag_angle(1.0, 1.0) == pytest.approx(math.pi / 4.0, rel=1e-15)
    assert er.thermal_lag_angle(1.0e18, 1.0e-6) == pytest.approx(math.pi / 2.0, rel=1e-11)


@pytest.mark.spice
def test_direct_srp_matches_research_formula(earth_icrf_system) -> None:
    """研究脚本中作为基准的直接光压公式与包内炮弹光压模型的单点查询一致。"""
    system = earth_icrf_system
    et = system.spice.utc_to_et("2025-06-21T11:00:06")
    state = np.array([6778.0, 0.0, 0.0, 0.0, 7.7, 0.0])
    area = 10.0
    mass = 1000.0
    cr = 1.5

    acceleration = SolarRadiationPressure(area=area, mass=mass, cr=cr).compute_acceleration(
        et, state, "EARTH"
    )
    sun_position = np.asarray(system.spice.get_body_state("SUN", et, "J2000", "EARTH")[:3])
    sun_distance_au = float(np.linalg.norm(sun_position) / AU_KM)
    expected = er.direct_srp_acceleration(SOLAR_FLUX_W_M2, cr, area / mass, sun_distance_au)

    assert np.linalg.norm(acceleration) * er.KM_TO_M == pytest.approx(expected, rel=1e-12)
