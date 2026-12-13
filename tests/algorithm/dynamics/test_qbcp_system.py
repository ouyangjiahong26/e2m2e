"""QBCP 太阳开普勒轨道、无量纲参数与零偏心率退化的理论测试。"""

from __future__ import annotations

import numpy as np
import pytest
from numpy.testing import assert_allclose

from e2m2e import algorithm
from e2m2e.algorithm.dynamics import BCR4BPSystem, QBCPSystem
from e2m2e.data.constants import AU_KM, PRIMER_SUN_ECC, Datum
from e2m2e.data.constants.bodies import EMB, SUN
from e2m2e.data.templates.enums import ReferenceFrame, UnitSystem

pytestmark = pytest.mark.theory


@pytest.fixture
def system():
    return QBCPSystem.earth_moon()


def _rotate_about_z(angle: float) -> np.ndarray:
    cos_angle, sin_angle = np.cos(angle), np.sin(angle)
    return np.array([[cos_angle, -sin_angle, 0.0], [sin_angle, cos_angle, 0.0], [0.0, 0.0, 1.0]])


def _bicircular_counterpart(system: QBCPSystem) -> BCR4BPSystem:
    """与 QBCP 零偏心率极限逐项对应的 BCR4BP 系统。

    圆太阳的相角取 varpi0 + M0，会合系角速度取 n_s - 1，质量、半长轴与特征尺度
    与 QBCP 系统相同。
    """
    counterpart = BCR4BPSystem(
        mu=system.mu,
        primary=system.primary_body,
        secondary=system.secondary_body,
        sun_mass=system.sun_mass,
        sun_distance=system.sun_semi_major_axis,
        sun_angular_rate=system.sun_mean_motion - 1.0,
        sun_phase0=system.sun_perihelion_angle0 + system.sun_mean_anomaly0,
    )
    counterpart.set_characteristic_scales(
        distance=system.characteristic_length, period=system.orbital_period
    )
    return counterpart


def test_solar_defaults_are_sourced_from_the_selected_constants(system):
    assert system.sun_mass == pytest.approx(SUN.gm_by_datum["DE440"] / EMB.gm_by_datum["DE440"])
    assert system.sun_semi_major_axis == pytest.approx(AU_KM / QBCPSystem.EARTH_MOON_DISTANCE_KM)
    assert system.sun_eccentricity == PRIMER_SUN_ECC
    assert system.sun_mean_motion == pytest.approx(system.orbital_period / system.YEAR)
    assert system.sun_perihelion_angle0 == 0.0
    assert system.sun_mean_anomaly0 == 0.0
    assert system.gravitational_parameter("sun") == pytest.approx(system.sun_mass)
    assert system.gravitational_parameter("primary") == pytest.approx(1.0 - system.mu)
    assert system.gravitational_parameter("secondary") == pytest.approx(system.mu)
    assert system.frame is ReferenceFrame.SYNODIC
    assert system.unit_system is UnitSystem.DIMENSIONLESS

    counterpart = BCR4BPSystem.earth_moon()
    assert system.sun_mass == counterpart.sun_mass
    assert system.sun_semi_major_axis == counterpart.sun_distance
    assert system.sun_mean_motion - 1.0 == pytest.approx(counterpart.sun_angular_rate)


def test_unknown_body_is_rejected_by_gravitational_parameter(system):
    with pytest.raises(ValueError):
        system.gravitational_parameter("jupiter")


@pytest.mark.parametrize("perihelion_angle0, mean_anomaly0", [(0.0, 0.0), (0.7, -0.3), (2.0, 4.0)])
def test_zero_eccentricity_sun_position_matches_the_bicircular_circle(
    perihelion_angle0, mean_anomaly0
):
    system = QBCPSystem.earth_moon(
        sun_eccentricity=0.0,
        sun_perihelion_angle0=perihelion_angle0,
        sun_mean_anomaly0=mean_anomaly0,
    )
    circle = _bicircular_counterpart(system)

    for time in (0.0, 0.7, 3.3, -1.9, 12.5):
        assert_allclose(
            system.sun_position(time),
            circle.sun_position(time),
            rtol=0.0,
            atol=1e-12,
        )


def test_default_configuration_reduces_to_the_bicircular_defaults():
    system = QBCPSystem.earth_moon(sun_eccentricity=0.0)
    circle = BCR4BPSystem.earth_moon()
    synodic_period = 2.0 * np.pi / abs(system.sun_mean_motion - 1.0)

    for time in np.linspace(-synodic_period, synodic_period, 15):
        assert_allclose(system.sun_position(time), circle.sun_position(time), rtol=0.0, atol=1e-12)


@pytest.mark.parametrize("eccentricity", [0.0, PRIMER_SUN_ECC, 0.6, 0.95])
def test_sun_distance_and_phase_satisfy_the_kepler_equation(eccentricity):
    perihelion_angle0, mean_anomaly0 = 0.7, -0.3
    system = QBCPSystem.earth_moon(
        sun_eccentricity=eccentricity,
        sun_perihelion_angle0=perihelion_angle0,
        sun_mean_anomaly0=mean_anomaly0,
    )
    semi_major_axis = system.sun_semi_major_axis

    for time in np.linspace(-20.0, 20.0, 41):
        position = system.sun_position(time)
        assert position.shape == (3,)
        assert position[2] == 0.0
        distance = np.linalg.norm(position)
        assert semi_major_axis * (1.0 - eccentricity) - 1e-9 <= distance
        assert distance <= semi_major_axis * (1.0 + eccentricity) + 1e-9

        # 把位置转回近日点方向为 x 轴的轨道平面直角坐标，反解偏近点角并核对开普勒方程。
        orbital = _rotate_about_z(time - perihelion_angle0) @ position
        eccentric_anomaly = np.arctan2(
            orbital[1] / (semi_major_axis * np.sqrt(1.0 - eccentricity**2)),
            orbital[0] / semi_major_axis + eccentricity,
        )
        residual = (
            eccentric_anomaly
            - eccentricity * np.sin(eccentric_anomaly)
            - (mean_anomaly0 + system.sun_mean_motion * time)
        )
        residual -= np.round(residual / (2.0 * np.pi)) * 2.0 * np.pi
        assert abs(residual) < 1e-10


@pytest.mark.parametrize("eccentricity", [PRIMER_SUN_ECC, 0.6])
def test_sun_position_is_periodic_up_to_the_frame_rotation(eccentricity):
    system = QBCPSystem.earth_moon(
        sun_eccentricity=eccentricity, sun_perihelion_angle0=0.7, sun_mean_anomaly0=-0.3
    )
    sidereal_period = 2.0 * np.pi / system.sun_mean_motion

    for time in (0.3, 2.0, 9.1):
        assert_allclose(
            system.sun_position(time + sidereal_period),
            _rotate_about_z(-sidereal_period) @ system.sun_position(time),
            rtol=1e-12,
            atol=0.0,
        )


def test_initial_phases_place_the_sun_at_perihelion_or_aphelion():
    perihelion_angle0 = 0.9
    perihelion = QBCPSystem.earth_moon(
        sun_perihelion_angle0=perihelion_angle0, sun_mean_anomaly0=0.0
    )
    position = perihelion.sun_position(0.0)
    assert_allclose(
        position[:2] / np.linalg.norm(position),
        [np.cos(perihelion_angle0), np.sin(perihelion_angle0)],
        rtol=1e-12,
    )
    assert np.linalg.norm(position) == pytest.approx(
        perihelion.sun_semi_major_axis * (1.0 - perihelion.sun_eccentricity), rel=1e-12
    )

    aphelion = QBCPSystem.earth_moon(
        sun_perihelion_angle0=perihelion_angle0, sun_mean_anomaly0=np.pi
    )
    position = aphelion.sun_position(0.0)
    assert_allclose(
        position[:2] / np.linalg.norm(position),
        [-np.cos(perihelion_angle0), -np.sin(perihelion_angle0)],
        rtol=1e-12,
    )
    assert np.linalg.norm(position) == pytest.approx(
        aphelion.sun_semi_major_axis * (1.0 + aphelion.sun_eccentricity), rel=1e-12
    )


@pytest.mark.parametrize(
    "override",
    [
        {"sun_eccentricity": -0.1},
        {"sun_eccentricity": 1.0},
        {"sun_eccentricity": 1.5},
        {"sun_semi_major_axis": 0.0},
        {"sun_semi_major_axis": -3.0},
        {"sun_mass": -1.0},
    ],
)
def test_constructor_rejects_invalid_solar_parameters(override):
    arguments = {
        "mu": Datum.DE421.mu,
        "primary": "Earth",
        "secondary": "Moon",
        "sun_mean_motion": 0.08,
    }
    with pytest.raises(ValueError):
        QBCPSystem(**{**arguments, **override})


def test_explicit_solar_mass_and_semi_major_axis_override_the_defaults():
    system = QBCPSystem(
        mu=Datum.DE421.mu,
        primary="Earth",
        secondary="Moon",
        sun_mass=2.5,
        sun_semi_major_axis=100.0,
        sun_mean_motion=0.08,
    )
    assert system.sun_mass == 2.5
    assert system.sun_semi_major_axis == 100.0
    assert system.gravitational_parameter("sun") == 2.5

    # 初始平近点角取 0 时 t = 0 的太阳在近日点，距离为 a_s (1 - e_s)，随半长轴变化。
    doubled = QBCPSystem(
        mu=Datum.DE421.mu,
        primary="Earth",
        secondary="Moon",
        sun_semi_major_axis=200.0,
        sun_mean_motion=0.08,
        sun_mean_anomaly0=0.0,
    )
    assert np.linalg.norm(doubled.sun_position(0.0)) == pytest.approx(
        200.0 * (1.0 - doubled.sun_eccentricity), rel=1e-12
    )
    assert np.linalg.norm(doubled.sun_position(0.0)) == pytest.approx(
        2.0 * np.linalg.norm(system.sun_position(0.0)), rel=1e-12
    )


def test_constructor_rejects_an_out_of_range_mass_parameter():
    with pytest.raises(ValueError):
        QBCPSystem(
            mu=0.6,
            primary="Earth",
            secondary="Moon",
            sun_mean_motion=0.08,
        )


def test_mean_motion_defaults_to_the_characteristic_period_ratio():
    system = QBCPSystem(mu=Datum.DE421.mu, primary="Earth", secondary="Moon")
    with pytest.raises(ValueError):
        _ = system.sun_mean_motion
    with pytest.raises(ValueError):
        system.sun_position(0.0)

    period = 27.32 * QBCPSystem.DAY
    system.set_characteristic_scales(distance=QBCPSystem.EARTH_MOON_DISTANCE_KM, period=period)
    assert system.sun_mean_motion == period / QBCPSystem.YEAR

    explicit = QBCPSystem(
        mu=Datum.DE421.mu, primary="Earth", secondary="Moon", sun_mean_motion=0.08
    )
    explicit.set_characteristic_scales(distance=QBCPSystem.EARTH_MOON_DISTANCE_KM, period=period)
    assert explicit.sun_mean_motion == 0.08


def test_qbcp_classes_are_exported_from_the_dynamics_package():
    assert "QBCPSystem" in algorithm.dynamics.__all__
    assert "QBCPDynamics" in algorithm.dynamics.__all__
    assert algorithm.dynamics.QBCPSystem is QBCPSystem
