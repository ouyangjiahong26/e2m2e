"""旋转脉动系多体动力学（RPF）验收测试。"""

from __future__ import annotations

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import (
    BCR4BPDynamics,
    BCR4BPSystem,
    CR3BPDynamics,
)
from e2m2e.algorithm.dynamics.rotating_pulsating import (
    RotatingPulsatingDynamics,
)

pytestmark = pytest.mark.theory


def test_crtbp_coefficients_match_paper_values():
    model = RotatingPulsatingDynamics.crtbp(mu=0.0121505856)
    coeffs = model.coefficients(0.0, epsilon=1.0)
    assert coeffs.m1 == pytest.approx(0.0, abs=1e-14)
    assert coeffs.m2 == pytest.approx(0.0, abs=1e-14)
    assert coeffs.m3 == pytest.approx(0.0, abs=1e-14)
    assert coeffs.m4 == pytest.approx(0.0, abs=1e-14)
    assert coeffs.m5 == pytest.approx(2.0)
    assert coeffs.m6 == pytest.approx(0.0, abs=1e-14)
    assert coeffs.m7 == pytest.approx(1.0)
    assert coeffs.m8 == pytest.approx(0.0, abs=1e-14)
    assert coeffs.m9 == pytest.approx(0.0, abs=1e-14)
    assert coeffs.m10 == pytest.approx(1.0)
    assert coeffs.m11 == pytest.approx(0.0, abs=1e-14)
    assert coeffs.m12 == pytest.approx(0.0, abs=1e-14)
    assert coeffs.m13 == pytest.approx(1.0)


def test_crtbp_rhs_matches_existing_cr3bp_dynamics():
    mu = 0.0121505856
    system = BCR4BPSystem.earth_moon(mu=mu)
    reference = CR3BPDynamics(system)
    model = RotatingPulsatingDynamics.crtbp(mu=mu)
    state = np.array([0.75, -0.2, 0.08, 0.15, 0.35, -0.04])
    tau = 1.3
    expected = reference.equations_of_motion(tau, state)
    actual = model.rhs(tau, state, epsilon=1.0)
    assert np.allclose(actual, expected, rtol=1e-11, atol=1e-12)


def test_bcrfbp_rhs_matches_existing_bcr4bp_at_full_fidelity():
    system = BCR4BPSystem.earth_moon(sun_phase0=0.4)
    reference = BCR4BPDynamics(system)
    model = RotatingPulsatingDynamics.bcrfbp(
        mu=system.mu,
        sun_mass=system.sun_mass,
        sun_distance=system.sun_distance,
        sun_angular_rate=system.sun_angular_rate,
        sun_phase0=system.sun_phase0,
    )
    state = np.array([0.85, 0.12, -0.05, -0.08, 0.27, 0.03])
    tau = 2.1
    expected = reference.equations_of_motion(tau, state)
    actual = model.rhs(tau, state, epsilon=1.0)
    assert np.allclose(actual[:3], expected[:3], rtol=1e-12, atol=1e-12)
    assert np.allclose(actual[3:], expected[3:], rtol=1e-11, atol=1e-12)


def test_homotopy_coefficients_interpolate_linearly_toward_crtbp():
    model = RotatingPulsatingDynamics.bcrfbp(
        mu=0.0121505856,
        sun_mass=2.0,
        sun_distance=30.0,
        sun_angular_rate=-0.92,
        sun_phase0=0.3,
    )
    low = model.coefficients(4.0, epsilon=0.0)
    high = model.coefficients(4.0, epsilon=1.0)
    mid = model.coefficients(4.0, epsilon=0.5)
    assert low.m5 == pytest.approx(2.0)
    assert low.m7 == pytest.approx(1.0)
    assert low.m10 == pytest.approx(1.0)
    assert low.m13 == pytest.approx(1.0)
    assert low.m1 == pytest.approx(0.0, abs=1e-14)
    assert high.m1 == pytest.approx(
        -model.sun_mass / model.sun_distance**2 * np.cos(0.3 - 0.92 * 4.0), rel=1e-10
    )
    assert mid.m1 == pytest.approx(0.5 * high.m1, rel=1e-12)
    assert mid.m5 == pytest.approx(2.0)


def test_potential_gradient_adds_perturber_with_homotopy_weight():
    model = RotatingPulsatingDynamics.bcrfbp(
        mu=0.0121505856,
        sun_mass=2.0,
        sun_distance=30.0,
        sun_angular_rate=-0.92,
        sun_phase0=0.0,
    )
    rho = np.array([0.6, 0.2, 0.1])
    tau = 0.7
    g0 = model.potential_gradient(rho, tau, epsilon=0.0)
    g1 = model.potential_gradient(rho, tau, epsilon=1.0)
    gm = model.potential_gradient(rho, tau, epsilon=0.5)
    assert np.allclose(gm, 0.5 * (g0 + g1), rtol=1e-12, atol=1e-13)


def test_crtbp_acceleration_and_velocity_units_are_consistent():
    model = RotatingPulsatingDynamics.crtbp(
        mu=0.0121505856,
        gravitational_parameter_km3_s2=403503.2355022598,
        length_unit_km=384405.0,
    )
    gm = 403503.2355022598
    length = 384405.0
    assert model.acceleration_unit_km_s2(0.0) == pytest.approx(gm / length**2, rel=1e-14)
    assert model.velocity_unit_km_s(0.0) == pytest.approx(np.sqrt(gm / length), rel=1e-14)


@pytest.mark.spice
def test_ephemeris_rpnbp_coefficients_and_time_mapping(spice_manager, reference_epoch):
    duration_s = 5.0 * 86400.0
    model = RotatingPulsatingDynamics.from_ephemeris(
        spice=spice_manager,
        epoch_et=spice_manager.utc_to_et(reference_epoch),
        duration_s=duration_s,
        primary="EARTH",
        secondary="MOON",
        perturbers=["SUN"],
    )
    tau_total = model.nondimensional_duration()
    assert tau_total > 0.0
    assert model.physical_time(0.0) == pytest.approx(0.0)
    assert model.physical_time(tau_total) == pytest.approx(duration_s, rel=1e-6)
    high = model.coefficients(0.5 * tau_total, epsilon=1.0)
    assert high.m13 == pytest.approx(1.0, rel=1e-10)
    assert np.isfinite(high.m5) and abs(high.m5) > 0.0
    assert not np.allclose([high.m5, high.m7, high.m10], [2.0, 1.0, 1.0], atol=1e-8)
    low = model.coefficients(0.5 * tau_total, epsilon=0.0)
    assert low.m1 == pytest.approx(0.0, abs=1e-12)
    assert low.m2 == pytest.approx(0.0, abs=1e-12)
    assert low.m3 == pytest.approx(0.0, abs=1e-12)
    assert low.m5 == pytest.approx(2.0)
    assert low.m7 == pytest.approx(1.0)
    assert low.m10 == pytest.approx(1.0)
    assert low.m13 == pytest.approx(1.0)
    assert abs(high.m1) + abs(high.m2) + abs(high.m3) > 1e-8
    rho = np.array([0.9, 0.1, 0.05])
    mid = 0.5 * tau_total
    g0 = model.potential_gradient(rho, mid, epsilon=0.0)
    g1 = model.potential_gradient(rho, mid, epsilon=1.0)
    gm = model.potential_gradient(rho, mid, epsilon=0.5)
    assert np.allclose(gm, 0.5 * (g0 + g1), rtol=1e-12, atol=1e-13)
    assert not np.allclose(g0, g1, rtol=1e-6, atol=1e-8)
