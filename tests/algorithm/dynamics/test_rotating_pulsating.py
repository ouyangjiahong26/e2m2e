"""旋转脉动系多体动力学（RPF）验收测试。"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from e2m2e.algorithm.dynamics import (
    BCR4BPDynamics,
    BCR4BPSystem,
    CR3BPDynamics,
)
from e2m2e.algorithm.dynamics.rotating_pulsating import (
    RotatingPulsatingDynamics,
)

pytestmark = pytest.mark.theory

_DAY_S = 86400.0
_GM_PRIMARY = 398600.435507
_GM_SECONDARY = 4902.800118
_GM_SUN = 1.32712440018e11
_GM_TOTAL = _GM_PRIMARY + _GM_SECONDARY
_LENGTH_KM = 384405.0
_MU = _GM_SECONDARY / _GM_TOTAL
_ORBIT_RATE = 2.0 * np.pi / (27.321661 * _DAY_S)
_SUN_RATE = _ORBIT_RATE / 13.368
_SUN_DISTANCE_KM = 1.495978707e8


def _relative_orbit(t: float) -> tuple[np.ndarray, np.ndarray]:
    s = _ORBIT_RATE * t
    w = _ORBIT_RATE
    a = 1.0 + 0.06 * np.cos(2.0 * s)
    a_dot = -0.12 * w * np.sin(2.0 * s)
    b = 1.0 + 0.05 * np.sin(s)
    b_dot = 0.05 * w * np.cos(s)
    c = 0.12 * np.sin(2.0 * s + 0.3)
    c_dot = 0.24 * w * np.cos(2.0 * s + 0.3)
    position = _LENGTH_KM * np.array([a * np.cos(s), b * np.sin(s), c])
    velocity = _LENGTH_KM * np.array(
        [
            a_dot * np.cos(s) - a * w * np.sin(s),
            b_dot * np.sin(s) + b * w * np.cos(s),
            c_dot,
        ]
    )
    return position, velocity


def _barycenter(t: float) -> tuple[np.ndarray, np.ndarray]:
    s = _ORBIT_RATE * t
    w = _ORBIT_RATE
    position = _LENGTH_KM * np.array(
        [
            0.07 * np.sin(0.6 * s + 0.1),
            0.05 * np.cos(0.45 * s),
            0.03 * np.sin(0.8 * s + 0.2),
        ]
    )
    velocity = (
        _LENGTH_KM
        * w
        * np.array(
            [
                0.042 * np.cos(0.6 * s + 0.1),
                -0.0225 * np.sin(0.45 * s),
                0.024 * np.cos(0.8 * s + 0.2),
            ]
        )
    )
    return position, velocity


def _sun_orbit(t: float) -> tuple[np.ndarray, np.ndarray]:
    phi = _SUN_RATE * t + 0.4
    position = _SUN_DISTANCE_KM * np.array([np.cos(phi), np.sin(phi), 0.04 * np.sin(phi)])
    velocity = (
        _SUN_DISTANCE_KM * _SUN_RATE * np.array([-np.sin(phi), np.cos(phi), 0.04 * np.cos(phi)])
    )
    return position, velocity


class _AnalyticEphemeris:
    _gms = {
        "PRIMARY": _GM_PRIMARY,
        "SECONDARY": _GM_SECONDARY,
        "PERTURBER": _GM_SUN,
    }

    def __init__(self, epoch_et: float) -> None:
        self.epoch_et = float(epoch_et)

    def get_gm(self, body: str) -> float:
        return self._gms[body]

    def get_body_state(self, body: str, et: float, frame: str, origin: str) -> np.ndarray:
        assert frame == "J2000"
        assert origin == "SSB"
        t = float(et) - self.epoch_et
        barycenter, barycenter_dot = _barycenter(t)
        if body == "PERTURBER":
            position, velocity = _sun_orbit(t)
        else:
            relative, relative_dot = _relative_orbit(t)
            if body == "PRIMARY":
                position = barycenter - _MU * relative
                velocity = barycenter_dot - _MU * relative_dot
            elif body == "SECONDARY":
                position = barycenter + (1.0 - _MU) * relative
                velocity = barycenter_dot + (1.0 - _MU) * relative_dot
            else:
                raise KeyError(f"unknown body: {body}")
        return np.concatenate([position, velocity])


def _rotating_pulsating_basis(t: float) -> np.ndarray:
    relative, relative_dot = _relative_orbit(t)
    ix = relative / np.linalg.norm(relative)
    cross = np.cross(relative, relative_dot)
    iz = cross / np.linalg.norm(cross)
    iy = np.cross(iz, ix)
    return np.column_stack([ix, iy, iz])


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


def test_rpnbp_rhs_matches_inertial_reference_trajectory():
    epoch_et = 1.0e8
    duration_s = 20.0 * _DAY_S
    ephemeris = _AnalyticEphemeris(epoch_et)
    model = RotatingPulsatingDynamics.from_ephemeris(
        spice=ephemeris,
        epoch_et=epoch_et,
        duration_s=duration_s,
        primary="PRIMARY",
        secondary="SECONDARY",
        perturbers=["PERTURBER"],
        n_grid=2001,
        length_unit_km=_LENGTH_KM,
    )
    barycenter0, barycenter_dot0 = _barycenter(0.0)
    relative0, _ = _relative_orbit(0.0)
    ell0 = float(np.linalg.norm(relative0))
    basis0 = _rotating_pulsating_basis(0.0)
    rho0 = np.array([0.72, 0.18, -0.12])
    x0 = barycenter0 + ell0 * (basis0 @ rho0)
    v0 = barycenter_dot0 + basis0 @ np.array([0.05, 0.42, -0.03])

    def rhs_inertial(t: float, state: np.ndarray) -> np.ndarray:
        position = state[:3]
        barycenter, _ = _barycenter(t)
        relative, _ = _relative_orbit(t)
        bodies = (
            (_GM_PRIMARY, barycenter - _MU * relative),
            (_GM_SECONDARY, barycenter + (1.0 - _MU) * relative),
            (_GM_SUN, _sun_orbit(t)[0]),
        )
        accel = np.zeros(3)
        for gm, body_position in bodies:
            diff = position - body_position
            accel -= gm * diff / float(np.linalg.norm(diff)) ** 3
        ell = float(np.linalg.norm(relative))
        tau_dot = np.sqrt(_GM_TOTAL / ell**3)
        return np.concatenate([state[3:6], accel, [tau_dot]])

    sample_times = np.linspace(0.0, duration_s, 10001)
    solution = solve_ivp(
        rhs_inertial,
        (0.0, duration_s),
        np.concatenate([x0, v0, [0.0]]),
        method="DOP853",
        rtol=1e-12,
        atol=1e-12,
        t_eval=sample_times,
    )
    assert solution.success

    tau_grid = solution.y[6]
    rho_grid = np.empty((sample_times.size, 3))
    for index, t in enumerate(sample_times):
        relative, _ = _relative_orbit(t)
        ell = float(np.linalg.norm(relative))
        barycenter, _ = _barycenter(t)
        rho_grid[index] = _rotating_pulsating_basis(t).T @ (solution.y[:3, index] - barycenter)
        rho_grid[index] /= ell
    rho_spline = CubicSpline(tau_grid, rho_grid, axis=0)

    tau_total = float(tau_grid[-1])
    for fraction in (0.1, 0.25, 0.4, 0.55, 0.7, 0.85, 0.95):
        tau = fraction * tau_total
        rho = rho_spline(tau)
        rho_dot = rho_spline(tau, 1)
        rho_ddot = rho_spline(tau, 2)
        expected = np.concatenate([rho_dot, rho_ddot])
        actual = model.rhs(tau, np.concatenate([rho, rho_dot]), epsilon=1.0)
        deviation = float(np.linalg.norm(actual - expected) / np.linalg.norm(expected))
        assert deviation < 1e-5, (
            f"relative deviation {deviation:.3e} exceeds threshold at tau fraction {fraction}"
        )
