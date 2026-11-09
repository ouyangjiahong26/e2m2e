"""低月轨族（#874）：顺行复用 DPO、逆行复用 DRO 的低端延拓。

低月轨不是独立延拓出来的族，而是月心周期族在最大月心距不超过 0.031 DU
内的低端成员。顺行方向的成员来自 DPO 主族单圈分支，逆行方向的成员来自
DRO 分支；两者都按与分类器同源的月心距阈值过滤，族名统一记为
``low_lunar_orbit``（ADR 0068 决策 5）。
"""

from __future__ import annotations

import pytest

from e2m2e.algorithm.dynamics import CR3BP_Dynamics
from e2m2e.algorithm.family import design_low_lunar_family
from e2m2e.algorithm.family.orbits.walk import _moon_distance_minmax, earth_moon_system
from e2m2e.algorithm.orbit_taxonomy import LOW_MOON_RHO_MAX_DU, classify_orbit
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.orchestration


@pytest.fixture(scope="module")
def dynamics() -> CR3BP_Dynamics:
    return CR3BP_Dynamics(earth_moon_system())


def _amplitude_km(dynamics: CR3BP_Dynamics, orbit) -> float:
    lu = dynamics.system.characteristic_length
    assert lu is not None
    d_min, d_max = _moon_distance_minmax(dynamics, orbit)
    return 0.5 * (d_min + d_max) * lu


def _rho_max(dynamics: CR3BP_Dynamics, orbit) -> float:
    _, rho_max = _moon_distance_minmax(dynamics, orbit)
    return rho_max


def _primary_label(orbit) -> str | None:
    mu = getattr(getattr(orbit, "system", None), "mu", None)
    result = classify_orbit(orbit.states, orbit.times, period=getattr(orbit, "period", None), mu=mu)
    return None if result.primary is None else result.primary.canonical


def test_prograde_members_stay_within_low_moon_distance(dynamics):
    result = design_low_lunar_family(
        4000.0, 11000.0, direction="prograde", n_orbits=4, dynamics=dynamics
    )

    assert result.status is ConvergenceState.CONVERGED
    assert result.generated_members == result.requested_members == 4
    assert result.family.family_type == "low_lunar_orbit"
    assert result.family.metadata["direction"] == "prograde"
    assert result.family.metadata["sampling"] == "natural-x0"
    assert result.family.metadata["amplitude_range_km"] == [4000.0, 11000.0]
    assert "continuation_direction" not in result.family.metadata

    amplitudes = [_amplitude_km(dynamics, orbit) for orbit in result.family.orbits]
    assert amplitudes == sorted(amplitudes)
    assert all(4000.0 <= amplitude <= 11000.0 for amplitude in amplitudes)
    for orbit in result.family.orbits:
        assert orbit.family_type == "low_lunar_orbit"
        assert _rho_max(dynamics, orbit) <= LOW_MOON_RHO_MAX_DU


def test_prograde_members_cover_eastern_and_western(dynamics):
    result = design_low_lunar_family(
        4000.0, 11000.0, direction="prograde", n_orbits=4, dynamics=dynamics
    )
    labels = {_primary_label(orbit) for orbit in result.family.orbits}
    assert labels == {"low_prograde_eastern", "low_prograde_western"}


def test_retrograde_members_are_low_retrograde(dynamics):
    result = design_low_lunar_family(
        4000.0, 11000.0, direction="retrograde", n_orbits=4, dynamics=dynamics
    )

    assert result.status is ConvergenceState.CONVERGED
    assert result.generated_members == result.requested_members == 4
    assert result.family.family_type == "low_lunar_orbit"
    assert result.family.metadata["direction"] == "retrograde"
    for orbit in result.family.orbits:
        assert orbit.family_type == "low_lunar_orbit"
        assert _rho_max(dynamics, orbit) <= LOW_MOON_RHO_MAX_DU
    labels = [_primary_label(orbit) for orbit in result.family.orbits]
    assert set(labels) == {"low_retrograde"}
    assert all(label == "low_retrograde" for label in labels)


def test_rejects_unknown_direction(dynamics):
    with pytest.raises(ValueError, match="direction"):
        design_low_lunar_family(4000.0, 11000.0, direction="sideways", dynamics=dynamics)


def test_window_without_low_members_is_infeasible(dynamics):
    # 12000-13000 km 的 DPO 成员最大月心距已超过 0.031 DU，全部被过滤。
    result = design_low_lunar_family(
        12000.0, 13000.0, direction="prograde", n_orbits=4, dynamics=dynamics
    )
    assert result.status is ConvergenceState.INFEASIBLE
    assert result.cause is FailureCause.CONSTRAINT_VIOLATION
    assert result.generated_members == 0
    assert len(result.family) == 0
