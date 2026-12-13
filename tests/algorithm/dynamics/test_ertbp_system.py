"""ERTBP 系统参数、开普勒相位与 e 取 0 时退回圆轨道的理论测试。"""

from __future__ import annotations

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.integrate import quad

from e2m2e.algorithm.dynamics import CR3BPSystem, ERTBPSystem
from e2m2e.data.constants import PRIMER_MOON_ECC, Datum
from e2m2e.data.templates.enums import ReferenceFrame, UnitSystem

pytestmark = pytest.mark.theory

MU = Datum.DE421.mu


@pytest.fixture
def system() -> ERTBPSystem:
    return ERTBPSystem.earth_moon(eccentricity=0.2)


def test_relative_distance_stays_between_pericenter_and_apocenter(system: ERTBPSystem):
    eccentricity = system.eccentricity
    distances = [system.relative_distance(t) for t in np.linspace(0.0, 2.0 * np.pi, 41)]

    assert min(distances) == pytest.approx(1.0 - eccentricity, rel=1e-3)
    assert max(distances) == pytest.approx(1.0 + eccentricity, rel=1e-3)
    assert all(1.0 - eccentricity - 1e-12 <= d <= 1.0 + eccentricity + 1e-12 for d in distances)


def test_phase_satisfies_keplers_equation(system: ERTBPSystem):
    for time in (0.0, 0.3, 1.7, 4.2, 6.0):
        anomaly = system.eccentric_anomaly(time)
        mean_anomaly = system.mean_anomaly0 + time
        assert anomaly - system.eccentricity * np.sin(anomaly) == pytest.approx(mean_anomaly)

        distance = system.relative_distance(time)
        assert distance == pytest.approx(1.0 - system.eccentricity * np.cos(anomaly), rel=1e-14)


@pytest.mark.parametrize("eccentricity", [0.5, 0.9, 0.99])
def test_kepler_solver_converges_for_mean_anomalies_beyond_one_revolution(eccentricity: float):
    """平近点角超过一圈后开普勒方程仍可解，解满足原方程而不是折到一圈内的方程。"""
    system = ERTBPSystem.earth_moon(eccentricity=eccentricity)
    times = (13.003870614359172, 31.98, 2.0 * np.pi * 7 + 0.4375, -9.5, 2.0 * np.pi * 50)

    for time in times:
        anomaly = system.eccentric_anomaly(time)
        mean_anomaly = system.mean_anomaly0 + time
        assert anomaly - eccentricity * np.sin(anomaly) == pytest.approx(mean_anomaly, abs=1e-12)


def test_phase_quantities_repeat_every_revolution(system: ERTBPSystem):
    base = system.phase_state(0.9)

    for revolutions in (1, 3, 7):
        later = system.phase_state(0.9 + 2.0 * np.pi * revolutions)
        assert later.relative_distance == pytest.approx(base.relative_distance, rel=1e-12)
        assert later.relative_distance_rate == pytest.approx(base.relative_distance_rate, rel=1e-12)
        assert later.angular_rate == pytest.approx(base.angular_rate, rel=1e-12)
        assert later.angular_acceleration == pytest.approx(base.angular_acceleration, rel=1e-12)
        assert later.true_anomaly == pytest.approx(base.true_anomaly, rel=1e-12)
        assert later.eccentric_anomaly - base.eccentric_anomaly == pytest.approx(
            2.0 * np.pi * revolutions, abs=1e-12
        )


def test_relative_distance_rate_matches_the_numerical_derivative(system: ERTBPSystem):
    step = 1e-6
    for time in (0.4, 2.2, 5.1):
        forward = system.relative_distance(time + step)
        backward = system.relative_distance(time - step)
        numerical = (forward - backward) / (2.0 * step)
        assert system.relative_distance_rate(time) == pytest.approx(numerical, rel=1e-9)


def test_angular_rate_integrates_to_one_revolution_over_a_period(system: ERTBPSystem):
    total, _ = quad(system.angular_rate, 0.0, 2.0 * np.pi)
    assert total == pytest.approx(2.0 * np.pi, rel=1e-12)


def test_angular_acceleration_matches_the_numerical_derivative(system: ERTBPSystem):
    step = 1e-6
    for time in (0.4, 2.2, 5.1):
        numerical = (system.angular_rate(time + step) - system.angular_rate(time - step)) / (
            2.0 * step
        )
        assert system.angular_acceleration(time) == pytest.approx(numerical, rel=1e-6)


def test_true_anomaly_satisfies_the_conic_equation(system: ERTBPSystem):
    eccentricity = system.eccentricity
    for time in (0.0, 0.9, 3.3, 5.8):
        anomaly = system.true_anomaly(time)
        distance = system.relative_distance(time)
        assert distance * (1.0 + eccentricity * np.cos(anomaly)) == pytest.approx(
            1.0 - eccentricity**2
        )


def test_body_positions_move_along_the_radius_in_the_rotating_frame(system: ERTBPSystem):
    for time in (0.0, 0.9, 3.3, 5.8):
        distance = system.relative_distance(time)
        assert_allclose(
            system.secondary_position(time),
            [(1.0 - MU) * distance, 0.0, 0.0],
            atol=1e-15,
        )
        assert_allclose(system.primary_position(time), [-MU * distance, 0.0, 0.0], atol=1e-15)


def test_zero_eccentricity_collapses_to_the_circular_relative_orbit():
    system = ERTBPSystem.earth_moon(eccentricity=0.0)

    for time in (0.0, 0.7, 3.3):
        assert system.relative_distance(time) == 1.0
        assert system.relative_distance_rate(time) == pytest.approx(0.0, abs=1e-15)
        assert system.angular_rate(time) == pytest.approx(1.0, rel=1e-15)
        assert system.angular_acceleration(time) == pytest.approx(0.0, abs=1e-15)
        assert np.angle(np.exp(1j * system.true_anomaly(time))) == pytest.approx(
            np.angle(np.exp(1j * time))
        )
        assert_allclose(system.secondary_position(time), [1.0 - MU, 0.0, 0.0], atol=1e-15)


def test_initial_mean_anomaly_places_the_pericenter():
    system = ERTBPSystem.earth_moon(eccentricity=0.1, mean_anomaly0=np.pi)

    assert system.relative_distance(0.0) == pytest.approx(1.0 + 0.1)
    assert system.relative_distance(np.pi) == pytest.approx(1.0 - 0.1)


@pytest.mark.parametrize("eccentricity", [-0.1, 1.0, 1.5])
def test_construction_rejects_eccentricities_outside_the_elliptic_range(eccentricity: float):
    with pytest.raises(ValueError):
        ERTBPSystem(mu=MU, primary="Earth", secondary="Moon", eccentricity=eccentricity)


def test_construction_rejects_mass_parameters_outside_the_cr3bp_range():
    with pytest.raises(ValueError):
        ERTBPSystem(mu=0.6, primary="Earth", secondary="Moon", eccentricity=0.1)


def test_frame_and_units_follow_the_elliptic_convention(system: ERTBPSystem):
    assert system.frame is ReferenceFrame.ERTBP
    assert system.unit_system is UnitSystem.DIMENSIONLESS
    assert system.gravitational_parameter("primary") == pytest.approx(1.0 - MU)
    assert system.gravitational_parameter("secondary") == pytest.approx(MU)


def test_earth_moon_factory_uses_the_lunar_eccentricity_and_cr3bp_scales():
    system = ERTBPSystem.earth_moon()
    cr3bp = CR3BPSystem(mu=Datum.DE421.mu, primary="Earth", secondary="Moon")._with_default_scales()

    assert system.eccentricity == pytest.approx(PRIMER_MOON_ECC)
    assert system.characteristic_length == pytest.approx(cr3bp.characteristic_length)
    assert system.characteristic_time == pytest.approx(cr3bp.characteristic_time)
