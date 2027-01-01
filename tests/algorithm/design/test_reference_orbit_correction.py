"""参考轨道星历修正的相位与 Lissajous 参数契约。"""

from __future__ import annotations

import importlib
from types import SimpleNamespace

import numpy as np
import pytest

from e2m2e.algorithm.design.design_orbit import (
    _initial_phase_time,
    _resolve_reference_start_state,
    design_cr3bp_orbit_from_reference,
)
from e2m2e.data.types.orbit import Orbit
from tests.algorithm.dro_seed import DRO_VY0, DRO_X0

design_orbit_module = importlib.import_module("e2m2e.algorithm.design.design_orbit")

pytestmark = pytest.mark.orchestration


@pytest.mark.parametrize("solver_type", ["dro", "direct_prograde_orbit"])
def test_reference_phase_starts_from_member_first_state(solver_type: str) -> None:
    assert (
        _initial_phase_time(
            solver_type,
            solver_type,
            0.0,
            2.0,
            apply_phase_offset=False,
        )
        == 0.0
    )
    assert (
        _initial_phase_time(
            solver_type,
            solver_type,
            0.0,
            2.0,
            apply_phase_offset=True,
        )
        == 1.0
    )


def test_reference_correction_disables_phase_offset_and_keeps_lissajous_amplitudes(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    orbit = Orbit(
        states=np.array([[DRO_X0, 0.0, 0.0, 0.0, DRO_VY0, 0.0]]),
        times=np.array([0.0]),
    )
    orbit.period = 1.0
    orbit.parameters = {
        "collinear_point": 2,
        "amplitude_in_km": 1200.0,
        "amplitude_out_km": 4500.0,
        "phase_in": 0.1,
        "phase_out": 0.2,
    }
    request = SimpleNamespace(
        orbit_type="lissajous",
        amplitude=None,
        phase=None,
        collinear_point=2,
        north_south=None,
        perilune_height=None,
        amplitude_in=7000.0,
        amplitude_out=7500.0,
        phase_in=0.01,
        phase_out=0.55,
        resonance_p=None,
        resonance_q=None,
        resonance_direction=None,
        direction=None,
        epoch=(2024, 1, 1, 0, 0, 0.0),
        duration=3600.0,
        output_step=3600.0,
        perturbation=None,
        dyb=None,
        earth_degree=10,
        moon_degree=10,
        correction_method="two_level",
        correction_revolutions=1,
    )
    captured: dict[str, object] = {}

    def fake_design(request, cr3bp_orbit, **kwargs):
        captured.update(kwargs)
        return SimpleNamespace()

    monkeypatch.setattr(design_orbit_module, "_design_cr3bp_orbit", fake_design)
    result = design_cr3bp_orbit_from_reference(request, orbit, spice=object())

    assert result is not None
    assert captured["apply_phase_offset"] is False
    params = captured["params"]
    assert isinstance(params, dict)
    assert params["phase"] == 0.0
    assert params["amplitude_in"] == 1200.0
    assert params["amplitude_out"] == 4500.0
    assert params["phase_in"] == 0.1
    assert params["phase_out"] == 0.2


def test_family_member_request_uses_member_lissajous_amplitudes() -> None:
    from e2m2e.orbit.design_orbit import _family_member_design_request
    from e2m2e.orbit.models.family import ResolvedOrbitFamilySpec

    orbit = Orbit(
        states=np.array([[DRO_X0, 0.0, 0.0, 0.0, DRO_VY0, 0.0]]),
        times=np.array([0.0]),
    )
    orbit.period = 1.0
    orbit.parameters = {
        "amplitude_in_km": 1200.0,
        "amplitude_out_km": 4500.0,
        "phase_in": 0.1,
        "phase_out": 0.2,
    }
    spec = ResolvedOrbitFamilySpec(
        orbit_type="lissajous",
        libration_point=2,
        amplitude_in_km=7000.0,
        amplitude_out_km=7500.0,
        phase_in=0.01,
        phase_out=0.55,
    )
    window = SimpleNamespace(epoch=(2024, 1, 1, 0, 0, 0.0), duration=None, output_step=3600.0)
    advanced = SimpleNamespace(
        perturbation=None,
        dyb=None,
        earth_degree=10,
        moon_degree=10,
        correction_method="two_level",
        correction_revolutions=1,
    )

    _design_type, member_request = _family_member_design_request(spec, window, advanced, orbit)

    assert member_request.amplitude_in == 1200.0
    assert member_request.amplitude_out == 4500.0
    assert member_request.phase_in == 0.1
    assert member_request.phase_out == 0.2


def test_design_kernel_cache_loads_once(monkeypatch: pytest.MonkeyPatch) -> None:
    from e2m2e.algorithm.design.design_orbit import DesignKernelCache

    created: list[object] = []
    loaded: list[tuple[object, str | None]] = []

    class FakeSpice:
        pass

    def fake_manager():
        manager = FakeSpice()
        created.append(manager)
        return manager

    def fake_load(manager, kernel_dir):
        loaded.append((manager, kernel_dir))

    monkeypatch.setattr(design_orbit_module, "SPICEManager", fake_manager)
    monkeypatch.setattr(design_orbit_module, "load_design_kernels", fake_load)

    cache = DesignKernelCache("/tmp/kernels")
    first = cache.get()
    second = cache.get()

    assert first is second
    assert created == [first]
    assert loaded == [(first, "/tmp/kernels")]


def test_reference_start_state_skips_phase_propagation_when_offset_disabled() -> None:
    orbit = Orbit(
        states=np.array([[DRO_X0, 0.0, 0.0, 0.0, DRO_VY0, 0.0]]),
        times=np.array([0.0]),
    )
    orbit.period = 2.0

    class FakeDynamics:
        def __init__(self) -> None:
            self.calls: list[float] = []

        def propagate_orbit_state_at_time(self, cr3bp_orbit: Orbit, t: float) -> np.ndarray:
            self.calls.append(t)
            return np.full(6, 9.0)

    dynamics = FakeDynamics()
    t0, state = _resolve_reference_start_state(
        dynamics,
        orbit,
        sel="dro",
        solver_type="dro",
        phase=0.0,
        period=2.0,
        apply_phase_offset=False,
    )
    assert t0 == 0.0
    assert dynamics.calls == []
    assert np.allclose(state, orbit.states[0])

    t0, state = _resolve_reference_start_state(
        dynamics,
        orbit,
        sel="dro",
        solver_type="dro",
        phase=0.0,
        period=2.0,
        apply_phase_offset=True,
    )
    assert t0 == 1.0
    assert dynamics.calls == [1.0]
    assert np.allclose(state, np.full(6, 9.0))


@pytest.mark.parametrize(
    ("selection", "extra", "point_key", "point"),
    [
        (
            "lissajous",
            {
                "collinear_point": 3,
                "amplitude_in": 1000.0,
                "amplitude_out": 2000.0,
                "phase_in": 0.1,
                "phase_out": 0.2,
            },
            "collinear_point",
            3,
        ),
        (
            "l4",
            {
                "amplitude_in": 1000.0,
                "amplitude_out": 2000.0,
                "phase_in": 0.1,
                "phase_out": 0.2,
            },
            "point",
            4,
        ),
    ],
)
def test_design_orbit_stamps_point_metadata(
    monkeypatch: pytest.MonkeyPatch,
    selection: str,
    extra: dict[str, object],
    point_key: str,
    point: int,
) -> None:
    from e2m2e.algorithm.family.orbits.walk import earth_moon_system

    orbit = Orbit(
        states=np.array([[0.9, 0.0, 0.0, 0.0, 0.1, 0.0]]),
        times=np.array([0.0]),
        system=earth_moon_system(),
    )
    orbit.period = 2.0
    monkeypatch.setattr(design_orbit_module, "_cr3bp_orbit_for", lambda *args, **kwargs: orbit)
    monkeypatch.setattr(
        design_orbit_module,
        "_design_cr3bp_orbit",
        lambda *args, **kwargs: "sentinel",
    )

    result = design_orbit_module.design_orbit(
        SimpleNamespace(orbit_type=selection, **extra),
        spice=object(),
        kernel_dir="/tmp",
    )

    assert result == "sentinel"
    assert orbit.parameters["libration_point"] == point
    assert orbit.parameters[point_key] == point
