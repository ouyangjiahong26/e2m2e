"""显式起点的轨道族延拓：起点必须参与生成并保留为首项。"""

from __future__ import annotations

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.lissajous import design_lissajous
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.family.seed_continuation import continue_family_from_seed
from e2m2e.data.types.orbit import Orbit
from e2m2e.status import ConvergenceState
from tests.algorithm.dro_seed import DRO_PERIOD, DRO_VY0, DRO_X0

pytestmark = pytest.mark.orchestration


def _dro_seed(dynamics: CR3BPDynamics, x0: float) -> Orbit:
    seed = Orbit(
        states=np.array([[DRO_X0, 0.0, 0.0, 0.0, DRO_VY0, 0.0]]),
        times=np.array([0.0]),
        system=dynamics.system,
    )
    seed.period = DRO_PERIOD
    if x0 == DRO_X0:
        return seed
    return _correct_dro(dynamics, x0, seed)


def test_dro_family_continues_from_supplied_seed() -> None:
    dynamics = CR3BPDynamics(earth_moon_system())
    seed = _dro_seed(dynamics, DRO_X0 - 0.005)

    result = continue_family_from_seed(
        "dro",
        seed,
        libration_point=None,
        n_orbits=2,
        dynamics=dynamics,
        min_amplitude_km=1737.0,
        max_amplitude_km=200000.0,
    )

    assert result.status is ConvergenceState.CONVERGED
    assert result.generated_members == 2
    first, second = result.family.orbits
    assert np.allclose(first.states, seed.states)
    assert first.states[0, 0] == pytest.approx(seed.states[0, 0])
    assert not np.allclose(second.states, seed.states)
    assert 0.0 < abs(second.states[0, 0] - seed.states[0, 0]) < 0.01
    assert abs(second.parameters["amplitude_km"] - first.parameters["amplitude_km"]) > 1.0
    assert 1737.0 <= second.parameters["amplitude_km"] <= 200000.0


def test_lissajous_family_samples_from_supplied_seed() -> None:
    seed = design_lissajous(1, 1000.0, 2500.0, 0.1, 0.2)
    assert seed.parameters["phase_in"] == pytest.approx(0.1)
    assert seed.parameters["phase_out"] == pytest.approx(0.2)

    result = continue_family_from_seed(
        "lissajous",
        seed,
        libration_point=1,
        n_orbits=3,
        amplitude_in_km=3000.0,
        amplitude_out_km=7500.0,
        phase_in=0.01,
        phase_out=0.55,
    )

    assert result.status is ConvergenceState.CONVERGED
    assert result.generated_members == 3
    first, middle, last = result.family.orbits
    assert np.allclose(first.states, seed.states)
    assert middle.parameters["amplitude_in_km"] == pytest.approx(2000.0)
    assert middle.parameters["amplitude_out_km"] == pytest.approx(5000.0)
    assert last.parameters["amplitude_in_km"] == pytest.approx(3000.0)
    assert last.parameters["amplitude_out_km"] == pytest.approx(7500.0)
    assert middle.parameters["phase_in"] == pytest.approx(0.1)
    assert middle.parameters["phase_out"] == pytest.approx(0.2)


def test_triangular_lissajous_continuation_preserves_seed_phases() -> None:
    from e2m2e.algorithm.family.orbits.triangular import design_triangular

    seed = design_triangular(4, 1000.0, 2500.0, 0.1, 0.2)
    assert seed.parameters["phase_in"] == pytest.approx(0.1)
    assert seed.parameters["phase_out"] == pytest.approx(0.2)

    result = continue_family_from_seed(
        "lissajous",
        seed,
        libration_point=4,
        n_orbits=2,
        amplitude_in_km=2000.0,
        amplitude_out_km=2500.0,
        phase_in=0.3,
        phase_out=0.4,
    )

    assert result.status is ConvergenceState.CONVERGED
    assert result.generated_members == 2
    assert result.family.orbits[0].parameters["phase_in"] == pytest.approx(0.1)
    assert result.family.orbits[1].parameters["phase_in"] == pytest.approx(0.1)
    assert result.family.orbits[1].parameters["phase_out"] == pytest.approx(0.2)
    assert len(result.family.orbits[1].states) > 1
    assert result.family.orbits[1].times[-1] > 0.0


def test_nrho_seed_plan_checks_branch_and_surface_margin() -> None:
    from e2m2e.algorithm.family.seed_continuation import _build_plan

    dynamics = CR3BPDynamics(earth_moon_system())
    seed = Orbit(
        states=np.array([[1.1, 0.0, 0.05, 0.0, -0.1, 0.0]]),
        times=np.array([0.0]),
        system=dynamics.system,
    )
    seed.period = 2.0
    params = {"perilune_height_max_km": 10000.0}

    plan = _build_plan("nrho", seed, 1, {**params, "north_south": 1}, dynamics)

    assert plan.low == 500.0
    assert plan.high == 10000.0
    with pytest.raises(ValueError, match="南北"):
        _build_plan("nrho", seed, 1, {**params, "north_south": 2}, dynamics)
