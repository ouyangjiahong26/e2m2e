"""显式起点的轨道族延拓：起点必须参与生成并保留为首项。"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.lissajous import design_lissajous
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.family.seed_continuation import continue_family_from_seed
from e2m2e.data.catalog import geometric_amplitude_km
from e2m2e.data.types.orbit import Orbit
from e2m2e.status import ConvergenceState, FailureCause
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
    assert second.states.shape[0] > 1
    assert not np.allclose(second.states[0], seed.states[0])
    assert 0.0 < abs(second.states[0, 0] - seed.states[0, 0]) < 0.01
    assert abs(second.parameters["amplitude_km"] - first.parameters["amplitude_km"]) > 1.0
    assert 1737.0 <= second.parameters["amplitude_km"] <= 200000.0
    for orbit in result.family.orbits:
        assert orbit.states.shape[0] > 1
        assert orbit.times[-1] == pytest.approx(orbit.period)
        amplitude = geometric_amplitude_km(
            orbit.states,
            dynamics.system.characteristic_length,
        )
        assert amplitude is not None and amplitude > 0.0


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


@pytest.mark.parametrize("family_type", ["axial", "vertical"])
def test_z_branch_seed_requires_matching_target_sign(
    family_type: str,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from e2m2e.algorithm.family import seed_continuation

    dynamics = CR3BPDynamics(earth_moon_system())
    seed = Orbit(
        states=np.array([[1.0, 0.0, 0.0, 0.0, 0.0, 0.1]]),
        times=np.array([0.0]),
        system=dynamics.system,
    )
    seed.period = 2.0
    monkeypatch.setattr(seed_continuation, "_z_amp_km", lambda *args: 1000.0)

    with pytest.raises(ValueError, match="上下族"):
        seed_continuation._build_plan(
            family_type,
            seed,
            2,
            {"max_amplitude_km": -10000.0},
            dynamics,
        )
    plan = seed_continuation._build_plan(
        family_type,
        seed,
        2,
        {"max_amplitude_km": 10000.0},
        dynamics,
    )
    assert plan.high == 10000.0


def test_seed_walk_heads_to_window_and_uses_independent_step_budget(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from e2m2e.algorithm.family import seed_continuation

    dynamics = CR3BPDynamics(earth_moon_system())
    seed = Orbit(
        states=np.array([[0.0, 0.0, 0.0, 0.0, 0.0, 0.0]]),
        times=np.array([0.0]),
        system=dynamics.system,
    )
    seed.period = 1.0
    seed.parameters = {"libration_point": 2}
    plan = seed_continuation._SeedPlan(
        planar=True,
        step_size=0.1,
        measure=lambda _dynamics, orbit: float(orbit.states[0, 0]),
        direction="decrease-x0",
        desired_sign=0,
        low=10.0,
        high=20.0,
    )
    calls: list[tuple[int, str]] = []

    def fake_call_pal(_dynamics, current, _plan, n_additional, direction):
        calls.append((n_additional, direction))
        step = 0.5 if direction == "increase-x0" else -0.5
        start = float(current.states[0, 0])
        states = [current.states[0].copy()]
        for index in range(1, n_additional + 1):
            state = np.zeros(6)
            state[0] = start + index * step
            states.append(state)
        return SimpleNamespace(
            states=states,
            periods=[1.0] * (n_additional + 1),
            closure_errors=[0.0] * (n_additional + 1),
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="ok",
        )

    monkeypatch.setattr(seed_continuation, "_build_plan", lambda *args, **kwargs: plan)
    monkeypatch.setattr(seed_continuation, "_call_pal", fake_call_pal)
    monkeypatch.setattr(
        seed_continuation,
        "_expand_periodic_member",
        lambda _dynamics, orbit: orbit,
    )

    result = continue_family_from_seed(
        "lyapunov",
        seed,
        libration_point=2,
        n_orbits=2,
        dynamics=dynamics,
    )

    assert result.status is ConvergenceState.CONVERGED
    assert result.generated_members == 2
    assert np.allclose(result.family.orbits[0].states, seed.states)
    assert result.family.orbits[1].states[0, 0] == pytest.approx(10.0)
    assert calls[-1][1] == "increase-x0"
    assert calls[-1][0] > 1


def test_seed_walk_keeps_scanning_after_leaving_window(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from e2m2e.algorithm.family import seed_continuation

    dynamics = CR3BPDynamics(earth_moon_system())
    seed = Orbit(
        states=np.array([[10.0, 0.0, 0.0, 0.0, 0.0, 0.0]]),
        times=np.array([0.0]),
        system=dynamics.system,
    )
    seed.period = 1.0
    seed.parameters = {"libration_point": 4}
    plan = seed_continuation._SeedPlan(
        planar=True,
        step_size=0.1,
        measure=lambda _dynamics, orbit: float(orbit.states[0, 0]),
        direction="increase-x0",
        desired_sign=0,
        low=10.0,
        high=20.0,
    )
    sequence = [11.0, 25.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0]
    offset = 0

    def fake_call_pal(_dynamics, current, _plan, n_additional, _direction):
        nonlocal offset
        chunk = sequence[offset : offset + n_additional]
        offset += len(chunk)
        states = [current.states[0].copy()]
        for value in chunk:
            state = np.zeros(6)
            state[0] = value
            states.append(state)
        return SimpleNamespace(
            states=states,
            periods=[1.0] * len(states),
            closure_errors=[0.0] * len(states),
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="ok",
        )

    monkeypatch.setattr(seed_continuation, "_build_plan", lambda *args, **kwargs: plan)
    monkeypatch.setattr(seed_continuation, "_call_pal", fake_call_pal)
    monkeypatch.setattr(
        seed_continuation,
        "_expand_periodic_member",
        lambda _dynamics, orbit: orbit,
    )

    result = continue_family_from_seed(
        "short_period_orbit",
        seed,
        libration_point=4,
        n_orbits=4,
        dynamics=dynamics,
    )

    assert result.status is ConvergenceState.CONVERGED
    assert result.generated_members == 4
    assert [float(orbit.states[0, 0]) for orbit in result.family.orbits] == [
        10.0,
        11.0,
        12.0,
        13.0,
    ]


@pytest.mark.parametrize("key", ["libration_point", "collinear_point", "point"])
def test_seed_continuation_rejects_mismatched_libration_point(key: str) -> None:
    dynamics = CR3BPDynamics(earth_moon_system())
    seed = Orbit(
        states=np.array([[1.1, 0.0, 0.05, 0.0, -0.1, 0.0]]),
        times=np.array([0.0]),
        system=dynamics.system,
    )
    seed.period = 2.0
    seed.parameters = {key: 1}

    with pytest.raises(ValueError, match=r"L1.*L2"):
        continue_family_from_seed(
            "nrho",
            seed,
            libration_point=2,
            n_orbits=2,
            dynamics=dynamics,
            north_south=1,
            perilune_height_max_km=10000.0,
        )


def test_seed_continuation_rejects_mismatched_family_label_point() -> None:
    dynamics = CR3BPDynamics(earth_moon_system())
    seed = Orbit(
        states=np.array([[0.9, 0.0, 0.0, 0.0, 0.1, 0.0]]),
        times=np.array([0.0]),
        system=dynamics.system,
    )
    seed.period = 2.0
    seed.family_type = "l4"

    with pytest.raises(ValueError, match=r"L4.*L5"):
        continue_family_from_seed(
            "lissajous",
            seed,
            libration_point=5,
            n_orbits=2,
            dynamics=dynamics,
        )


def test_lissajous_seed_requires_parameters() -> None:
    dynamics = CR3BPDynamics(earth_moon_system())
    seed = Orbit(
        states=np.array([[0.9, 0.0, 0.0, 0.0, 0.1, 0.0]]),
        times=np.array([0.0]),
        system=dynamics.system,
    )
    seed.period = 2.0

    with pytest.raises(ValueError, match="Lissajous 显式起点缺少参数"):
        continue_family_from_seed(
            "lissajous",
            seed,
            libration_point=2,
            n_orbits=2,
            dynamics=dynamics,
            amplitude_in_km=1000.0,
            amplitude_out_km=2000.0,
        )
