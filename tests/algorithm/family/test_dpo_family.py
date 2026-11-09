"""DPO 族生成（#861）：成员顺行、单圈主族、窗口内有序，与单轨设计一致。"""

from __future__ import annotations

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BP_Dynamics
from e2m2e.algorithm.family import design_direct_prograde_orbit, design_direct_prograde_orbit_family
from e2m2e.algorithm.family.orbits.walk import _moon_distance_minmax, earth_moon_system
from e2m2e.status import ConvergenceState

pytestmark = pytest.mark.orchestration


def _amplitude_km(dynamics: CR3BP_Dynamics, orbit) -> float:
    lu = dynamics.system.characteristic_length
    assert lu is not None
    d_min, d_max = _moon_distance_minmax(dynamics, orbit)
    return 0.5 * (d_min + d_max) * lu


def test_dpo_family_members_are_prograde_in_window() -> None:
    dynamics = CR3BP_Dynamics(earth_moon_system())
    result = design_direct_prograde_orbit_family(9000.0, 11000.0, n_orbits=3, dynamics=dynamics)

    assert result.status is ConvergenceState.CONVERGED
    assert result.generated_members == result.requested_members == 3
    amplitudes = [_amplitude_km(dynamics, orbit) for orbit in result.family.orbits]
    assert amplitudes == sorted(amplitudes)
    assert all(9000.0 <= amplitude <= 11000.0 for amplitude in amplitudes)

    jacobis = result.family.get_jacobi_constants()
    assert jacobis.shape == (len(result.family.orbits),)
    assert np.all(np.abs(np.diff(jacobis)) < 0.1), "相邻成员 Jacobi 常数不连续"

    x_moon = 1.0 - dynamics.system.mu
    for orbit in result.family.orbits:
        state = orbit.states[0]
        assert (state[0] - x_moon) * state[4] > 0.0, "DPO 成员必须顺行"
        assert orbit.family_type == "direct_prograde_orbit"
        assert "libration_point" not in orbit.parameters
        assert orbit.periodicity_error is not None
        assert orbit.periodicity_error <= 1e-8
        assert orbit.period is not None
        # 主族单圈成员在 10,000 km 附近周期约 0.25 TU；多圈伪解会成倍
        assert 0.2 <= orbit.period <= 0.3


def test_dpo_family_members_match_design_direct_prograde_orbit() -> None:
    dynamics = CR3BP_Dynamics(earth_moon_system())
    result = design_direct_prograde_orbit_family(9500.0, 10500.0, n_orbits=2, dynamics=dynamics)
    assert result.status is ConvergenceState.CONVERGED

    for member in result.family.orbits:
        amplitude_km = _amplitude_km(dynamics, member)
        single = design_direct_prograde_orbit(amplitude_km, dynamics=dynamics)
        assert _amplitude_km(dynamics, single) == pytest.approx(amplitude_km, abs=20.0)
        assert member.states[0, 0] == pytest.approx(single.states[0, 0], abs=5e-3)
        assert member.states[0, 4] == pytest.approx(single.states[0, 4], abs=5e-3)
        assert member.period == pytest.approx(single.period, rel=5e-3)
