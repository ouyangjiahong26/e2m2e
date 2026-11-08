"""Vertical 族（垂直 Lyapunov）设计契约与分类 round trip。"""

from __future__ import annotations

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BP_Dynamics
from e2m2e.algorithm.family import Cr3bpOrbitError, design_vertical, design_vertical_family
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.family.vertical_initial_guess import compute_vertical_initial_guess
from e2m2e.algorithm.orbit_taxonomy import classify_orbit
from e2m2e.integrators import collinear_center_modes_py, orbit_family_metric_py
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.orchestration


def _z_amplitude_km(orbit) -> float:
    system = orbit.system
    du = system.characteristic_length
    assert du is not None
    _, maximum = orbit_family_metric_py(
        float(system.mu), "z-amplitude", 0, orbit.states[0], float(orbit.period), sample_count=1000
    )
    return float(maximum) * du


def test_linear_seed_sits_on_collinear_axis() -> None:
    dynamics = CR3BP_Dynamics(earth_moon_system())
    x_L, _, omega_z, _ = collinear_center_modes_py(float(dynamics.system.mu), 1)

    state0, period = compute_vertical_initial_guess(dynamics, 1, 0.004)

    assert state0 == pytest.approx([x_L, 0.0, 0.0, 0.0, 0.0, 0.004])
    assert period == pytest.approx(2.0 * np.pi / omega_z)


@pytest.mark.parametrize("point", (1, 2))
def test_design_vertical_hits_amplitude_and_classifies(point: int) -> None:
    target_km = 8000.0
    orbit = design_vertical(point, target_km)

    assert orbit.family_type == "vertical"
    assert orbit.period is not None
    assert orbit.states[0, 1] == 0.0  # y0 = 0（x 轴上）
    assert orbit.states[0, 2] == 0.0  # z0 = 0（xy 平面出发）
    assert abs(_z_amplitude_km(orbit) - target_km) <= 20.0

    result = classify_orbit(orbit.states, orbit.times, period=orbit.period)
    assert result.primary is not None, result.diagnostics
    assert result.primary.canonical == f"vertical_l{point}"


def test_vertical_sign_mirrors_family() -> None:
    upper = design_vertical(2, 6000.0)
    lower = design_vertical(2, -6000.0)

    assert upper.states[0, 5] == pytest.approx(-lower.states[0, 5])
    assert upper.period == pytest.approx(lower.period, rel=1e-9)


def test_vertical_family_members_ascend_and_classify() -> None:
    result = design_vertical_family(2, 12000.0, n_orbits=4)

    assert result.status is ConvergenceState.CONVERGED
    assert result.cause is FailureCause.NONE
    assert result.generated_members == len(result.family.orbits)
    assert 1 <= result.generated_members <= 4
    assert result.family.family_type == "vertical"

    amplitudes = [member.parameters["amplitude_z_km"] for member in result.family.orbits]
    assert amplitudes == sorted(amplitudes)
    assert max(amplitudes) <= 12000.0

    labels = {
        classify_orbit(member.states, member.times, period=member.period).primary.canonical
        for member in result.family.orbits
    }
    assert labels == {"vertical_l2"}


@pytest.mark.parametrize("limit_km", (100.0,))
def test_vertical_family_below_seed_amplitude_is_soft_failure(limit_km: float) -> None:
    result = design_vertical_family(1, limit_km, n_orbits=3)

    assert result.status is ConvergenceState.INFEASIBLE
    assert result.cause is FailureCause.CONSTRAINT_VIOLATION
    assert result.generated_members == 0
    assert len(result.family.orbits) == 0


def test_design_vertical_below_seed_amplitude_reports_clear_error() -> None:
    with pytest.raises(Cr3bpOrbitError, match="起链振幅"):
        design_vertical(1, 100.0)


def test_vertical_family_rejects_bad_arguments() -> None:
    with pytest.raises(ValueError, match="libration_point"):
        design_vertical_family(3, 10000.0)
    with pytest.raises(ValueError, match="n_orbits"):
        design_vertical_family(1, 10000.0, n_orbits=0)
    with pytest.raises(ValueError, match="max_amplitude_km"):
        design_vertical_family(1, 0.0)
    with pytest.raises(ValueError, match="continuation_direction"):
        design_vertical_family(1, 10000.0, continuation_direction="decrease-amplitude")
