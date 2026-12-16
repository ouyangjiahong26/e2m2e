"""#874：统一 design_orbit 任务面、族成员星历修正与相对运动任务。"""

from __future__ import annotations

import json
from functools import partial
from types import SimpleNamespace

import numpy as np
import pytest

import e2m2e.algorithm.catalog_sweep as catalog_sweep
import e2m2e.algorithm.design as design
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.results import EphemerisCorrectionResult, FamilyGenerationResult
from e2m2e.api import Catalog, default_tool_providers, design_orbit, tool_inventory
from e2m2e.api.catalog_ingest import build_design_record
from e2m2e.api.config import Config
from e2m2e.api.execution import requires_worker
from e2m2e.api.models import (
    DesignOrbitRequest,
    FamilyStopReason,
    HaloOrbitShape,
    OrbitDesignTaskRequest,
    TransferDesignRequest,
)
from e2m2e.data.types.orbit import Orbit, OrbitFamily
from e2m2e.data.types.trajectory import EphemerisTable
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.interface


def _ephemeris(n: int = 2) -> EphemerisTable:
    return EphemerisTable(
        year=np.full(n, 2024, dtype=int),
        month=np.full(n, 1, dtype=int),
        day=np.full(n, 1, dtype=int),
        hour=np.arange(n, dtype=int),
        minute=np.zeros(n, dtype=int),
        second=np.zeros(n, dtype=float),
        position_km=np.zeros((n, 3), dtype=float),
        velocity_mps=np.zeros((n, 3), dtype=float),
        synodic_position=np.zeros((n, 3), dtype=float),
    )


def _member(state_x: float, amplitude_km: float) -> Orbit:
    system = earth_moon_system()
    state = np.array([state_x, 0.0, 0.0, 0.0, 0.2, 0.0])
    orbit = Orbit(
        states=np.vstack([state, state]),
        times=np.array([0.0, 1.0]),
        system=system,
    )
    orbit.period = 1.0
    orbit.family_type = "dro"
    orbit.parameters = {"amplitude_km": amplitude_km}
    orbit.closure_error = 0.0
    return orbit


def _family_result(
    orbits: list[Orbit],
    *,
    requested: int,
    status: ConvergenceState = ConvergenceState.CONVERGED,
    cause: FailureCause = FailureCause.NONE,
    message: str = "ok",
) -> FamilyGenerationResult:
    family = OrbitFamily(orbits, "dro", earth_moon_system())
    family.metadata["periodicity"] = "periodic"
    return FamilyGenerationResult(
        status=status,
        cause=cause,
        message=message,
        family=family,
        requested_members=requested,
        generated_members=len(orbits),
    )


def _fake_sweep(monkeypatch, result: FamilyGenerationResult) -> None:
    def fake_run(points):
        point = next(iter(points))
        return [
            catalog_sweep.SweepPointResult(
                point=point,
                status=result.status,
                cause=result.cause,
                message=result.message,
                result=result,
            )
        ]

    monkeypatch.setattr(catalog_sweep, "run_family_sweep", fake_run)


def _fake_design_result(member: Orbit) -> SimpleNamespace:
    correction = EphemerisCorrectionResult(
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message="ok",
        iterations=1,
        max_residual=1e-3,
        residual_history=[],
        t_patch=np.array([0.0]),
        state_patch=np.zeros((1, 6)),
    )
    return SimpleNamespace(
        orbit_type=member.family_type or "dro",
        epoch_utc="2024-01-01T00:00:00.000",
        duration_day=1.0,
        output_step_sec=3600.0,
        initial_state=np.zeros(6),
        ephemeris=_ephemeris(),
        cr3bp_orbit=member,
        cr3bp_jacobi=3.0,
        correction=correction,
        correction_method="two_level",
        force_config={},
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message="ok",
        orbit_class=None,
        drift_e=None,
        drift_aop_deg=None,
        drift_rp_km=None,
        secular_aop_rate_deg_per_year=None,
    )


def test_design_orbit_request_accepts_all_task_kinds() -> None:
    payloads = [
        {"kind": "orbit_design", "orbit_type": "dro"},
        {"kind": "orbit_family", "orbit_type": "dro"},
        {"kind": "transfer_design", "transfer_type": "hohmann", "tli_epoch": 0.0},
        {
            "kind": "relative_motion_design",
            "nominal_orbit": {
                "source": "design_result",
                "orbit_type": "dro",
                "states": [[1.0, 0.0, 0.0, 0.0, 0.2, 0.0]],
                "times": [0.0],
            },
            "times": [0.0, 1.0],
            "nodes": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
        },
    ]

    built = {type(DesignOrbitRequest.model_validate(payload).root).__name__ for payload in payloads}
    assert built == {
        "OrbitDesignTaskRequest",
        "OrbitFamilyTaskRequest",
        "TransferDesignRequest",
        "RelativeMotionDesignRequest",
    }


def test_shape_models_reject_fields_of_another_family() -> None:
    with pytest.raises(ValueError, match="perilune_height"):
        OrbitDesignTaskRequest(
            orbit_type="halo",
            amplitude=30000.0,
            perilune_height=5000.0,
        )
    assert set(HaloOrbitShape.model_fields) == {
        "orbit_type",
        "amplitude",
        "phase",
        "collinear_point",
    }
    with pytest.raises(ValueError, match="engine_config"):
        TransferDesignRequest(
            transfer_type="hohmann",
            tli_epoch=0.0,
            engine_config={"t_max": 1.0, "isp": 3000.0},
        )


def test_transfer_design_is_only_reachable_through_design_orbit() -> None:
    tools = {item.name for item in tool_inventory(default_tool_providers())}
    assert "transfer_design" not in tools
    assert "design_orbit" in tools
    assert callable(design_orbit)
    assert requires_worker("design_orbit", {"kind": "transfer_design"}) is True
    assert requires_worker("design_orbit", {"kind": "relative_motion_design"}) is False


def test_relative_motion_design_returns_shared_member_and_maneuvers() -> None:
    state = np.array([1.0, 0.0, 0.0, 0.0, 0.5, 0.0])
    times = np.linspace(0.0, 0.2, 21)
    states = np.vstack([state + 0.01 * t * np.array([0.0, 1.0, 0.0, 0.0, 0.0, 0.0]) for t in times])
    request = DesignOrbitRequest.model_validate(
        {
            "kind": "relative_motion_design",
            "nominal_orbit": {
                "source": "design_result",
                "orbit_type": "dro",
                "states": states.tolist(),
                "times": times.tolist(),
                "period": 0.2,
            },
            "times": [0.0, 0.1, 0.2],
            "nodes": [[0.0, 0.0, 0.0], [1e-3, 0.0, 0.0], [0.0, 0.0, 0.0]],
            "samples_per_segment": 4,
        }
    )

    response = design_orbit(request)
    assert response.kind == "relative_motion_design"
    assert response.status is ConvergenceState.CONVERGED
    assert len(response.members) == 1
    assert response.members[0].orbit is not None
    assert len(response.maneuvers) == 3
    assert response.total_dv > 0.0


def test_family_members_carry_ephemeris_and_records_save_both_segments(
    monkeypatch, tmp_path
) -> None:
    orbits = [_member(0.8, 10000.0), _member(0.7, 12000.0)]
    _fake_sweep(monkeypatch, _family_result(orbits, requested=2))
    calls = {"n": 0}
    seen_spice: list[object] = []

    def fake_correct(member_request, member, **kwargs):
        calls["n"] += 1
        seen_spice.append(kwargs.get("spice"))
        return _fake_design_result(member)

    monkeypatch.setattr(design, "design_cr3bp_orbit_from_reference", fake_correct)
    config = Config(catalog_dir=str(tmp_path / "catalog"), catalog_enabled=True)
    catalog = Catalog(config)
    run_design = partial(design_orbit, config=config, catalog=catalog)
    response = run_design(
        DesignOrbitRequest.model_validate(
            {
                "kind": "orbit_family",
                "orbit_type": "dro",
                "min_amplitude_km": 10000.0,
                "max_amplitude_km": 12000.0,
                "n_orbits": 2,
                "window": {"duration": 3600.0},
            }
        )
    )

    assert calls["n"] == 2
    assert len(seen_spice) == 2
    assert seen_spice[0] is seen_spice[1]
    from e2m2e.algorithm.design import DesignKernelCache

    assert isinstance(seen_spice[0], DesignKernelCache)
    assert response.generated_members == 2
    assert response.succeeded_members == 2
    assert response.failed_members == 0
    assert response.stop_reason is FamilyStopReason.MEMBER_LIMIT
    assert all(member.orbit is not None for member in response.members)
    assert all(member.record_id is not None for member in response.members)
    assert all(member.orbit.states for member in response.members)
    assert all(member.orbit.ephemeris is not None for member in response.members)
    records = catalog.catalog_query(family_id=response.family_id).records
    assert len(records) == 2
    assert all(record.has_cr3bp and record.has_ephemeris for record in records)
    stored = catalog.catalog_get(record_id=records[0].record_id)
    assert "cr3bp/states" in stored.arrays
    assert "cr3bp/times" in stored.arrays
    assert "eph/position_km" in stored.arrays
    assert stored.to_ephemeris_table() is not None


def test_family_correction_failure_keeps_other_members_and_reports_status(
    monkeypatch, tmp_path
) -> None:
    orbits = [_member(0.8, 10000.0), _member(0.7, 12000.0)]
    _fake_sweep(monkeypatch, _family_result(orbits, requested=2))
    calls = {"n": 0}

    def fake_correct(member_request, member, **kwargs):
        calls["n"] += 1
        if calls["n"] == 2:
            raise RuntimeError("成员修正失败")
        return _fake_design_result(member)

    monkeypatch.setattr(design, "design_cr3bp_orbit_from_reference", fake_correct)
    config = Config(catalog_dir=str(tmp_path / "catalog"), catalog_enabled=True)
    catalog = Catalog(config)
    run_design = partial(design_orbit, config=config, catalog=catalog)
    response = run_design(
        DesignOrbitRequest.model_validate(
            {
                "kind": "orbit_family",
                "orbit_type": "dro",
                "n_orbits": 2,
            }
        )
    )

    assert response.generated_members == 2
    assert response.succeeded_members == 1
    assert response.failed_members == 1
    assert response.stop_reason is FamilyStopReason.EPHEMERIS_CORRECTION_FAILED
    failed = response.members[1]
    assert failed.status is ConvergenceState.FAILED
    assert failed.cause is FailureCause.LEVEL1_CORRECTION_FAILED
    assert failed.record_id is None
    assert failed.orbit is not None
    assert response.members[0].record_id is not None


@pytest.mark.parametrize(
    ("status", "cause", "generated", "expected"),
    [
        (ConvergenceState.CONVERGED, FailureCause.NONE, 2, FamilyStopReason.MEMBER_LIMIT),
        (
            ConvergenceState.INFEASIBLE,
            FailureCause.CONSTRAINT_VIOLATION,
            1,
            FamilyStopReason.FAMILY_FOLD,
        ),
        (
            ConvergenceState.FAILED,
            FailureCause.INTEGRATION_FAILED,
            0,
            FamilyStopReason.CONTINUATION_FAILED,
        ),
    ],
)
def test_family_stop_reasons_distinguish_generation_outcomes(
    monkeypatch, tmp_path, status, cause, generated, expected
) -> None:
    orbits = [_member(0.8 + 0.1 * index, 10000.0 + index * 1000.0) for index in range(generated)]
    _fake_sweep(
        monkeypatch,
        _family_result(
            orbits,
            requested=2,
            status=status,
            cause=cause,
            message="generation stopped",
        ),
    )
    monkeypatch.setattr(
        design,
        "design_cr3bp_orbit_from_reference",
        lambda member_request, member, **kwargs: _fake_design_result(member),
    )
    config = Config(catalog_dir=str(tmp_path / "catalog"), catalog_enabled=True)
    catalog = Catalog(config)
    run_design = partial(design_orbit, config=config, catalog=catalog)
    response = run_design(
        DesignOrbitRequest.model_validate(
            {"kind": "orbit_family", "orbit_type": "dro", "n_orbits": 2}
        )
    )
    assert response.stop_reason is expected


def test_family_can_start_from_design_result_or_catalog_record(monkeypatch, tmp_path) -> None:
    generated = _member(0.7, 12000.0)
    seed = _member(0.85, 8000.0)
    from e2m2e.algorithm.family import seed_continuation

    calls: list[tuple[str, Orbit, int, dict[str, object]]] = []

    def fake_continue(family_type, seed_orbit, *, libration_point, n_orbits, **kwargs):
        calls.append((family_type, seed_orbit.copy(), n_orbits, kwargs))
        family = OrbitFamily(
            [seed_orbit.copy(), generated.copy()],
            family_type,
            seed_orbit.system,
        )
        return FamilyGenerationResult(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="ok",
            family=family,
            requested_members=n_orbits,
            generated_members=len(family),
        )

    monkeypatch.setattr(seed_continuation, "continue_family_from_seed", fake_continue)
    monkeypatch.setattr(
        design,
        "design_cr3bp_orbit_from_reference",
        lambda member_request, member, **kwargs: _fake_design_result(member),
    )

    config = Config(catalog_dir=str(tmp_path / "catalog"), catalog_enabled=True)
    catalog = Catalog(config)
    run_design = partial(design_orbit, config=config, catalog=catalog)
    from_result = run_design(
        DesignOrbitRequest.model_validate(
            {
                "kind": "orbit_family",
                "orbit_type": "dro",
                "n_orbits": 2,
                "start": {
                    "source": "design_result",
                    "orbit_type": "dro",
                    "states": seed.states.tolist(),
                    "times": seed.times.tolist(),
                    "period": seed.period,
                },
            }
        )
    )
    assert len(calls) == 1
    assert calls[0][0] == "dro"
    assert np.allclose(calls[0][1].states, seed.states)
    assert calls[0][2] == 2
    assert from_result.generated_members == 2
    assert from_result.members[0].orbit is not None
    assert np.allclose(from_result.members[0].orbit.states, seed.states)

    seed_result = _fake_design_result(seed)
    record_id = catalog.auto_ingest(
        lambda: build_design_record(
            OrbitDesignTaskRequest(orbit_type="dro", amplitude=8000.0).resolved,
            seed_result,
        )
    )
    from_catalog = run_design(
        DesignOrbitRequest.model_validate(
            {
                "kind": "orbit_family",
                "orbit_type": "dro",
                "n_orbits": 2,
                "start": {"source": "catalog_record", "record_id": record_id},
            }
        )
    )
    assert len(calls) == 2
    assert np.allclose(calls[1][1].states, seed.states)
    assert from_catalog.members[0].orbit is not None
    assert np.allclose(from_catalog.members[0].orbit.states, seed.states)


def test_family_start_rejects_mismatched_libration_point(tmp_path) -> None:
    from e2m2e.api.catalog_ingest import build_family_records
    from e2m2e.api.models import (
        OrbitDesignMember,
        OrbitDesignTrajectory,
        OrbitError,
    )
    from e2m2e.api.models.family import OrbitFamilySpec

    config = Config(catalog_dir=str(tmp_path / "catalog"), catalog_enabled=True)
    catalog = Catalog(config)
    run_design = partial(design_orbit, config=config, catalog=catalog)
    system = earth_moon_system()
    member = Orbit(
        states=np.array([[1.1, 0.0, 0.05, 0.0, -0.1, 0.0]]),
        times=np.array([0.0]),
        system=system,
    )
    member.period = 2.0
    member.family_type = "nrho"
    member.parameters = {"libration_point": 1}
    family = OrbitFamily([member], "nrho", system)
    family.metadata["periodicity"] = "periodic"
    family_request = OrbitFamilySpec.model_validate(
        {
            "orbit_type": "nrho",
            "libration_point": 1,
            "north_south": 1,
            "perilune_height_max_km": 10000.0,
            "n_orbits": 1,
        }
    )
    rows = [
        {
            "index": 0,
            "period": 2.0,
            "closure_error": 0.0,
            "jacobi": 3.0,
            "amplitude_km": 1000.0,
            "amplitudes": {},
            "parameters": {"libration_point": 1},
            "taxonomy_label": None,
        }
    ]
    _, record_ids = catalog.auto_ingest_family_records(
        lambda: build_family_records(
            family_request,
            family=family,
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="ok",
            requested_members=1,
            generated_members=1,
            rows=rows,
        )
    )
    assert record_ids

    catalog_request = {
        "kind": "orbit_family",
        "orbit_type": "nrho",
        "libration_point": 2,
        "north_south": 1,
        "perilune_height_max_km": 10000.0,
        "n_orbits": 2,
        "start": {"source": "catalog_record", "record_id": record_ids[0]},
    }
    with pytest.raises(OrbitError, match=r"L1.*L2") as catalog_error:
        run_design(DesignOrbitRequest.model_validate(catalog_request))
    assert catalog_error.value.code == "INVALID_PARAMS"

    design_request = {
        "kind": "orbit_family",
        "orbit_type": "nrho",
        "libration_point": 2,
        "north_south": 1,
        "perilune_height_max_km": 10000.0,
        "n_orbits": 2,
        "start": {
            "source": "design_result",
            "orbit_type": "nrho",
            "states": member.states.tolist(),
            "times": member.times.tolist(),
            "period": 2.0,
            "parameters": {"libration_point": 1},
        },
    }
    with pytest.raises(OrbitError, match=r"L1.*L2") as design_error:
        run_design(DesignOrbitRequest.model_validate(design_request))
    assert design_error.value.code == "INVALID_PARAMS"

    trajectory = OrbitDesignTrajectory(
        states=member.states.tolist(),
        times=member.times.tolist(),
        period=2.0,
        family_type="l4",
    )
    start_member = OrbitDesignMember(
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message="ok",
        orbit_type="l4",
        orbit=trajectory,
    )
    lissajous_request = {
        "kind": "orbit_family",
        "orbit_type": "lissajous",
        "libration_point": 5,
        "amplitude_in_km": 1000.0,
        "amplitude_out_km": 2000.0,
        "n_orbits": 2,
        "start": start_member,
    }
    with pytest.raises(OrbitError, match=r"L4.*L5") as member_error:
        run_design(DesignOrbitRequest.model_validate(lissajous_request))
    assert member_error.value.code == "INVALID_PARAMS"

    lissajous_seed = {
        "source": "design_result",
        "orbit_type": "lissajous",
        "states": member.states.tolist(),
        "times": member.times.tolist(),
        "period": 2.0,
        "parameters": {
            "collinear_point": 1,
            "amplitude_in_km": 1000.0,
            "amplitude_out_km": 2000.0,
            "phase_in": 0.1,
            "phase_out": 0.2,
        },
    }
    collinear_request = {
        "kind": "orbit_family",
        "orbit_type": "lissajous",
        "libration_point": 2,
        "amplitude_in_km": 1000.0,
        "amplitude_out_km": 2000.0,
        "n_orbits": 2,
        "start": lissajous_seed,
    }
    with pytest.raises(OrbitError, match=r"L1.*L2") as collinear_error:
        run_design(DesignOrbitRequest.model_validate(collinear_request))
    assert collinear_error.value.code == "INVALID_PARAMS"


def test_single_lissajous_design_preserves_seed_parameters() -> None:
    from e2m2e.algorithm.family.orbits.lissajous import design_lissajous
    from e2m2e.api.design_orbit import _design_result_to_details, _single_design_response

    orbit = design_lissajous(1, 1000.0, 2000.0, 0.1, 0.2)
    result = SimpleNamespace(
        orbit_type="lissajous",
        epoch_utc="2024-01-01T00:00:00.000",
        duration_day=1.0,
        output_step_sec=3600.0,
        initial_state=np.zeros(6),
        ephemeris=None,
        cr3bp_orbit=orbit,
        cr3bp_jacobi=3.0,
        correction=None,
        force_config={},
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message="ok",
        correction_method="two_level",
        orbit_class=None,
        drift_e=None,
        drift_aop_deg=None,
        drift_rp_km=None,
        secular_aop_rate_deg_per_year=None,
    )
    details = _design_result_to_details(result)
    assert details.parameters["amplitude_in_km"] == pytest.approx(1000.0)
    assert details.parameters["collinear_point"] == 1

    response = _single_design_response(details)
    member = response.members[0]
    assert member.parameters["amplitude_in_km"] == pytest.approx(1000.0)
    assert member.parameters["collinear_point"] == 1

    family_request = DesignOrbitRequest.model_validate(
        {
            "kind": "orbit_family",
            "orbit_type": "lissajous",
            "libration_point": 1,
            "amplitude_in_km": 3000.0,
            "amplitude_out_km": 4000.0,
            "n_orbits": 2,
            "start": response,
        }
    )
    start = family_request.root.start
    assert start.parameters["amplitude_in_km"] == pytest.approx(1000.0)
    assert start.parameters["collinear_point"] == 1

    request = OrbitDesignTaskRequest(
        orbit_type="lissajous",
        collinear_point=1,
        amplitude_in=1000.0,
        amplitude_out=2000.0,
        phase_in=0.1,
        phase_out=0.2,
    ).resolved
    record = build_design_record(request, result)
    assert record is not None
    meta, arrays = record
    assert meta["scalars"]["parameters"]["amplitude_in_km"] == pytest.approx(1000.0)
    assert meta["classification"]["libration_point"] == 1
    assert arrays["cr3bp/states"].shape[0] > 1


def test_family_start_accepts_member_with_reference_trajectory() -> None:
    from e2m2e.api.models import (
        InlineOrbitSource,
        OrbitDesignMember,
        OrbitDesignTrajectory,
        OrbitFamilyTaskRequest,
        RelativeMotionDesignRequest,
    )

    trajectory = OrbitDesignTrajectory(
        states=[
            [0.85, 0.0, 0.0, 0.0, 0.2, 0.0],
            [0.84, 0.0, 0.0, 0.0, 0.2, 0.0],
        ],
        times=[0.0, 1.0],
        period=1.0,
        family_type="dro",
    )
    member = OrbitDesignMember(
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message="ok",
        orbit_type="dro",
        parameters={"amplitude_km": 8000.0},
        orbit=trajectory,
    )

    request = DesignOrbitRequest.model_validate(
        {
            "kind": "orbit_family",
            "orbit_type": "dro",
            "n_orbits": 2,
            "start": member,
        }
    )
    assert isinstance(request.root, OrbitFamilyTaskRequest)
    start = request.root.start
    assert isinstance(start, InlineOrbitSource)
    assert start.source == "design_result"
    assert start.orbit_type == "dro"
    assert start.period == 1.0
    assert start.parameters == {"amplitude_km": 8000.0}

    relative = RelativeMotionDesignRequest.model_validate(
        {
            "nominal_orbit": trajectory,
            "times": [0.0, 0.5, 1.0],
            "nodes": [[0.0, 0.0, 0.0], [0.001, 0.0, 0.0], [0.0, 0.0, 0.0]],
        }
    )
    nominal = relative.nominal_orbit
    assert isinstance(nominal, InlineOrbitSource)
    assert nominal.source == "design_result"
    assert nominal.orbit_type == "dro"
    assert nominal.period == 1.0


def test_relative_motion_failure_serializes_without_infinity(monkeypatch) -> None:
    import e2m2e.algorithm.proximity as proximity
    from e2m2e.algorithm.proximity.multi_impulse import MultiImpulseSolution

    def fail(*args, **kwargs):
        return MultiImpulseSolution(
            maneuvers=[],
            total_dv=float("inf"),
            status=ConvergenceState.FAILED,
            cause=FailureCause.SINGULAR_JACOBIAN,
            message="奇异",
        )

    monkeypatch.setattr(proximity, "multi_impulse_relative", fail)
    seed = _member(0.85, 8000.0)
    response = design_orbit(
        DesignOrbitRequest.model_validate(
            {
                "kind": "relative_motion_design",
                "nominal_orbit": {
                    "source": "design_result",
                    "orbit_type": "dro",
                    "states": seed.states.tolist(),
                    "times": seed.times.tolist(),
                    "period": seed.period,
                },
                "times": [0.0, 0.5, 1.0],
                "nodes": [[0.0, 0.0, 0.0], [0.001, 0.0, 0.0], [0.0, 0.0, 0.0]],
            }
        )
    )

    assert response.status is ConvergenceState.FAILED
    assert response.total_dv is None
    assert "total_dv_du_tu" not in response.members[0].parameters
    json.dumps(response.model_dump(mode="json"), allow_nan=False)


def test_non_cr3bp_trajectory_is_rejected_as_orbit_source() -> None:
    from pydantic import ValidationError

    from e2m2e.api.models import OrbitDesignTrajectory, RelativeMotionDesignRequest

    trajectory = OrbitDesignTrajectory(
        states=[[0.0, 0.0, 0.0, 0.0, 0.0, 0.0]],
        times=[0.0],
        period=1.0,
        family_type="dro",
        frame="synodic_barycentric_km",
        units="km and km/s",
    )
    with pytest.raises(ValidationError, match="CR3BP"):
        DesignOrbitRequest.model_validate(
            {
                "kind": "orbit_family",
                "orbit_type": "dro",
                "n_orbits": 2,
                "start": trajectory,
            }
        )
    with pytest.raises(ValidationError, match="CR3BP"):
        RelativeMotionDesignRequest.model_validate(
            {
                "nominal_orbit": trajectory,
                "times": [0.0, 1.0],
                "nodes": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
            }
        )
