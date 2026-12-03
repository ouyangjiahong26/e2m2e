"""ECOM 光压模型的 Rust 编译传播物理验证。

ECOM 的 D-Y-B 几何、阴影和加速度计算均在 Rust 内执行，Python 侧只保存
配置并序列化为力元组。本文件以同一 SPICE 场景下的短弧传播结果验证
Rust 端到端物理：零 DYB 退化点质量、DYB[0] 退化 cannonball、周期项改变轨迹。
"""

from __future__ import annotations

import numpy as np
import pytest
from numpy.testing import assert_allclose

from e2m2e.algorithm.forces import ForceModel
from e2m2e.algorithm.forces.ecom_srp import EcomSolarRadiationPressure
from e2m2e.algorithm.forces.point_mass_gravity import PointMassGravity
from e2m2e.algorithm.forces.srp import SolarRadiationPressure
from e2m2e.data.constants import AU_KM, SOLAR_PRESSURE_1AU
from tests.numerical.forces.conftest import EARTH_MU

pytestmark = [pytest.mark.force, pytest.mark.spice]


@pytest.fixture
def ecom_system(spice_eph_system):
    """给 compiled forces 提供 SPICE 已加载的地心传播系统。"""
    spice_eph_system.coordinate_system = object()
    return spice_eph_system


def _propagate(system, force, t_eval):
    model = ForceModel(system, [PointMassGravity("EARTH", mu=EARTH_MU), force])
    state = np.array([42164.0, 0.0, 0.0, 0.0, 3.074666284127684, 0.0])
    return model.propagate(state, (float(t_eval[0]), float(t_eval[-1])), t_eval=t_eval)


class TestEcomCompiledPropagation:
    """验证实际传入 Rust 的 ECOM 物理行为。"""

    def test_zero_dyb_matches_point_mass_trajectory(self, ecom_system):
        """零 DYB 时 Rust ECOM 不应向轨迹加入任何加速度。"""
        t_eval = np.array([0.0, 300.0, 900.0])
        ecom = EcomSolarRadiationPressure(dyb=[0.0] * 9)
        result = _propagate(ecom_system, ecom, t_eval)
        baseline = ForceModel(ecom_system, [PointMassGravity("EARTH", mu=EARTH_MU)]).propagate(
            np.array([42164.0, 0.0, 0.0, 0.0, 3.074666284127684, 0.0]),
            (0.0, 900.0),
            t_eval=t_eval,
        )

        assert_allclose(result["time"], t_eval, atol=0.0)
        assert_allclose(result["states"], baseline["states"], atol=1e-10)

    def test_cannonball_degradation_matches_rust_srp(self, ecom_system):
        """仅 dyb[0] 非零时，Rust ECOM 应退化为 Rust cannonball SRP。"""
        t_eval = np.array([0.0, 300.0, 900.0])
        area, mass, cr = 10.0, 1000.0, 1.5
        ecom = EcomSolarRadiationPressure(dyb=[cr * area / mass] + [0.0] * 8)
        srp = SolarRadiationPressure(area=area, mass=mass, cr=cr)

        ecom_result = _propagate(ecom_system, ecom, t_eval)
        srp_result = _propagate(ecom_system, srp, t_eval)

        assert_allclose(ecom_result["time"], srp_result["time"], atol=0.0)
        assert_allclose(ecom_result["states"], srp_result["states"], atol=1e-10)

    def test_periodic_dyb_coefficient_changes_rust_trajectory(self, ecom_system):
        """D 方向周期项写入 Rust 后，短弧轨迹必须与 cannonball 配置不同。"""
        t_eval = np.array([0.0, 900.0, 1800.0])
        baseline = _propagate(
            ecom_system,
            EcomSolarRadiationPressure(dyb=[0.01] + [0.0] * 8),
            t_eval,
        )
        periodic = _propagate(
            ecom_system,
            EcomSolarRadiationPressure(dyb=[0.01, 0.5] + [0.0] * 7),
            t_eval,
        )

        assert np.linalg.norm(periodic["states"][-1] - baseline["states"][-1]) > 1e-7


def _circular_equatorial_state(
    angle: float,
    radius: float = 42164.0,
    speed: float = 3.074666284127684,
) -> np.ndarray:
    """返回赤道圆轨道在给定角度处的六维状态。"""
    return np.array(
        [
            radius * np.cos(angle),
            radius * np.sin(angle),
            0.0,
            -speed * np.sin(angle),
            speed * np.cos(angle),
            0.0,
        ]
    )


class TestEcomPeriodicTerms:
    """周期项随轨道相位变化的物理验证。"""

    def test_dyb2_changes_acceleration_with_phase(self, ecom_system):
        """dyb[2] 乘 sin(u)，应在 sin(u) 非零的相位产生加速度差。"""
        et = ecom_system.spice.utc_to_et("2025-06-21T11:00:06")
        state = _circular_equatorial_state(0.0)

        baseline = EcomSolarRadiationPressure(dyb=[0.01] + [0.0] * 8)
        sin_term = EcomSolarRadiationPressure(dyb=[0.01, 0.0, 0.5] + [0.0] * 6)

        difference = sin_term.compute_acceleration(
            et, state, "EARTH"
        ) - baseline.compute_acceleration(et, state, "EARTH")
        assert np.linalg.norm(difference) > 1e-15

    def test_dyb1_flips_over_half_orbit(self, ecom_system):
        """dyb[1] 乘 cos(u)，相隔半轨的周期项偏移方向相反。"""
        et = ecom_system.spice.utc_to_et("2025-06-21T11:00:06")
        state_a = _circular_equatorial_state(np.pi / 2.0)
        state_b = _circular_equatorial_state(-np.pi / 2.0)

        baseline = EcomSolarRadiationPressure(dyb=[0.01] + [0.0] * 8)
        cos_term = EcomSolarRadiationPressure(dyb=[0.01, 0.5] + [0.0] * 7)

        offset_a = cos_term.compute_acceleration(
            et, state_a, "EARTH"
        ) - baseline.compute_acceleration(et, state_a, "EARTH")
        offset_b = cos_term.compute_acceleration(
            et, state_b, "EARTH"
        ) - baseline.compute_acceleration(et, state_b, "EARTH")

        cosine = np.dot(offset_a, offset_b) / (np.linalg.norm(offset_a) * np.linalg.norm(offset_b))
        assert cosine < -0.9

    def test_dyb2_changes_rust_trajectory_over_one_orbit(self, ecom_system):
        """dyb[2] 非零时，一整轨的轨迹与 dyb[2]=0 分离。"""
        t_eval = np.linspace(0.0, 86164.0, 5)
        baseline = _propagate(
            ecom_system,
            EcomSolarRadiationPressure(dyb=[0.01] + [0.0] * 8),
            t_eval,
        )
        periodic = _propagate(
            ecom_system,
            EcomSolarRadiationPressure(dyb=[0.01, 0.0, 0.5] + [0.0] * 6),
            t_eval,
        )

        assert np.linalg.norm(periodic["states"][-1] - baseline["states"][-1]) > 1e-7

    def test_sun_near_orbit_normal_keeps_acceleration_finite(self, ecom_system):
        """太阳方向与轨道面法向重合时 B 退化，u 取 0，加速度保持有限。"""
        et = ecom_system.spice.utc_to_et("2025-06-21T11:00:06")
        sun_pos = np.asarray(ecom_system.spice.get_body_state("SUN", et, "J2000", "EARTH")[:3])
        radius = 42164.0
        speed = 3.074666284127684
        sun_distance = np.linalg.norm(sun_pos)
        sun_hat = sun_pos / sun_distance
        e1 = np.cross(sun_hat, [0.0, 0.0, 1.0])
        e1 /= np.linalg.norm(e1)
        ratio = radius / sun_distance
        r_hat = ratio * sun_hat + np.sqrt(1.0 - ratio**2) * e1
        position = radius * r_hat
        d_hat = position - sun_pos
        d_hat /= np.linalg.norm(d_hat)
        velocity = speed * np.cross(d_hat, r_hat)
        state = np.concatenate([position, velocity])

        dyb0 = 0.01
        dyb = [dyb0, 0.5, 0.0, 0.0, 0.0, 0.2, 0.0, 0.0, 0.0]
        acceleration = EcomSolarRadiationPressure(dyb=dyb).compute_acceleration(et, state, "EARTH")

        assert np.all(np.isfinite(acceleration))
        r_sun = np.linalg.norm(position - sun_pos)
        a0 = SOLAR_PRESSURE_1AU * (AU_KM / r_sun) ** 2 * dyb0 / 1000.0
        np.testing.assert_allclose(
            acceleration,
            a0 * (1.0 + 0.5 + 0.2) * d_hat,
            rtol=1e-9,
            atol=1e-18,
        )

    def test_u_crosses_sun_line_continuously(self, ecom_system):
        """穿越太阳与原点连线时 u 取 0 或 pi，两侧三角函数连续。"""
        et = ecom_system.spice.utc_to_et("2025-06-21T11:00:06")
        sun_pos = np.asarray(ecom_system.spice.get_body_state("SUN", et, "J2000", "EARTH")[:3])
        baseline = EcomSolarRadiationPressure(dyb=[0.01] + [0.0] * 8)
        cos_term = EcomSolarRadiationPressure(dyb=[0.01, 0.5] + [0.0] * 7)
        sin_term = EcomSolarRadiationPressure(dyb=[0.01, 0.0, 0.5] + [0.0] * 6)

        def measured_components(state):
            d_hat = state[:3] - sun_pos
            d_hat /= np.linalg.norm(d_hat)
            base = baseline.compute_acceleration(et, state, "EARTH")
            a0 = np.dot(base, d_hat)
            cos_u = np.dot(cos_term.compute_acceleration(et, state, "EARTH") - base, d_hat) / (
                a0 * 0.5
            )
            sin_u = np.dot(sin_term.compute_acceleration(et, state, "EARTH") - base, d_hat) / (
                a0 * 0.5
            )
            return cos_u, sin_u

        def geometric_components(state):
            d_hat = state[:3] - sun_pos
            d_hat /= np.linalg.norm(d_hat)
            y_hat = np.cross(state[:3], state[3:])
            y_hat /= np.linalg.norm(y_hat)
            b_vec = np.cross(d_hat, y_hat)
            u = np.arctan2(np.dot(state[:3], b_vec), np.dot(state[:3], d_hat))
            return np.cos(u), np.sin(u)

        for angle, expected_u in ((np.pi / 2.0, np.pi), (-np.pi / 2.0, 0.0)):
            state = _circular_equatorial_state(angle)
            cos_u, sin_u = measured_components(state)
            cos_ref, sin_ref = geometric_components(state)
            assert np.arctan2(sin_u, cos_u) == pytest.approx(expected_u, abs=1e-2)
            assert cos_u == pytest.approx(cos_ref, abs=1e-9)
            assert sin_u == pytest.approx(sin_ref, abs=1e-9)

        eps = 1e-3
        states = [
            _circular_equatorial_state(np.pi / 2.0 - eps),
            _circular_equatorial_state(np.pi / 2.0 + eps),
        ]
        components = [measured_components(state) for state in states]
        references = [geometric_components(state) for state in states]
        for (cos_u, sin_u), (cos_ref, sin_ref) in zip(components, references, strict=True):
            assert cos_u == pytest.approx(cos_ref, abs=1e-9)
            assert sin_u == pytest.approx(sin_ref, abs=1e-9)
        assert components[0][1] < 0.0 < components[1][1]
        assert components[0][0] == pytest.approx(components[1][0], abs=1e-6)

    def test_radial_state_falls_back_to_fixed_axis(self, ecom_system):
        """r 与 v 平行或 v 为零时轨道法向回退，加速度有限且与回退定义一致。"""
        et = ecom_system.spice.utc_to_et("2025-06-21T11:00:06")
        position = np.array([42164.0, 0.0, 0.0])
        sun_pos = np.asarray(ecom_system.spice.get_body_state("SUN", et, "J2000", "EARTH")[:3])
        d_hat = position - sun_pos
        d_hat /= np.linalg.norm(d_hat)
        y_hat = np.cross([0.0, 0.0, 1.0], d_hat)
        y_hat /= np.linalg.norm(y_hat)
        b_vec = np.cross(d_hat, y_hat)
        u = np.arctan2(np.dot(position, b_vec), np.dot(position, d_hat))

        dyb0 = 0.01
        dyb = [dyb0, 0.5, 0.3, 0.0, 0.0, 0.4, 0.2, 0.3, 0.1]
        r_sun = np.linalg.norm(position - sun_pos)
        a0 = SOLAR_PRESSURE_1AU * (AU_KM / r_sun) ** 2 * dyb0 / 1000.0
        d_comp = (
            1.0
            + dyb[1] * np.cos(u)
            + dyb[2] * np.sin(u)
            + dyb[3] * np.cos(2.0 * u)
            + dyb[4] * np.sin(2.0 * u)
        )
        y_comp = dyb[5] * np.cos(u) + dyb[6] * np.sin(u)
        b_comp = dyb[7] + dyb[8] * np.cos(u)
        expected = a0 * (d_comp * d_hat + y_comp * y_hat + b_comp * b_vec)

        for velocity in (np.array([3.0, 0.0, 0.0]), np.zeros(3)):
            state = np.concatenate([position, velocity])
            acceleration = EcomSolarRadiationPressure(dyb=dyb).compute_acceleration(
                et, state, "EARTH"
            )
            assert np.all(np.isfinite(acceleration))
            np.testing.assert_allclose(acceleration, expected, rtol=1e-9, atol=1e-18)

    def test_external_ecom_coefficients_convert_to_dyb(self, ecom_system):
        """外部标准 ECOM 系数按模块文档的公式换算后与单点加速度一致。"""
        et = ecom_system.spice.utc_to_et("2025-06-21T11:00:06")
        state = _circular_equatorial_state(0.0)
        sun_pos = np.asarray(ecom_system.spice.get_body_state("SUN", et, "J2000", "EARTH")[:3])
        position = state[:3]
        d_hat = position - sun_pos
        d_hat /= np.linalg.norm(d_hat)
        y_hat = np.cross(position, state[3:])
        y_hat /= np.linalg.norm(y_hat)
        b_repo = np.cross(d_hat, y_hat)
        k = np.linalg.norm(b_repo)
        u = np.arctan2(np.dot(position, b_repo), np.dot(position, d_hat))

        # 标准 ECOM 系数，单位 m/s^2。
        d0, d1, d2 = -1.0e-7, 2.0e-8, -1.0e-8
        y1 = 1.0e-8
        b0 = 1.0e-8

        r_sun = np.linalg.norm(position - sun_pos)
        pressure = SOLAR_PRESSURE_1AU * (AU_KM / r_sun) ** 2
        dyb0 = -d0 / pressure
        a0 = pressure * dyb0
        dyb = [
            dyb0,
            -d1 / a0,
            -d2 / a0,
            0.0,
            0.0,
            y1 / a0,
            0.0,
            -b0 / (a0 * k),
            0.0,
        ]

        a_d = d0 + d1 * np.cos(u) + d2 * np.sin(u)
        expected = (a_d * -d_hat + y1 * np.cos(u) * y_hat + b0 * (-b_repo / k)) / 1000.0

        actual = EcomSolarRadiationPressure(dyb=dyb).compute_acceleration(et, state, "EARTH")
        np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-18)
