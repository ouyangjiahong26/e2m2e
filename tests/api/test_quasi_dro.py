"""CR3BP 拟 DRO 单条设计与单分支延拓的公开接口测试（#897）。"""

from __future__ import annotations

import importlib

import numpy as np
import pytest
from pydantic import ValidationError

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.api import DesignOrbitRequest, DesignOrbitResponse, design_orbit, valid_ranges
from e2m2e.api.execution import _design_orbit_binary_payload, requires_binary_frames
from e2m2e.api.frames import decode_frame
from e2m2e.api.models import (
    OrbitDesignMember,
    QuasiDroBranch,
    QuasiDroDesignResponse,
    QuasiDroStopReason,
    QuasiDroTorus,
)
from e2m2e.data.types.orbit import Orbit
from e2m2e.status import ConvergenceState, FailureCause
from tests.algorithm.dro_seed import DRO_X0

pytestmark = pytest.mark.interface


@pytest.fixture(scope="module")
def dro21_seed_payload() -> dict:
    """2:1 DRO 种子状态与周期，作为已设计轨道来源。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    standard = _correct_dro(dynamics, DRO_X0, None)
    orbit = _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, standard)
    return {
        "source": "design_result",
        "orbit_type": "dro",
        "states": [orbit.states[0].tolist()],
        "times": [0.0],
        "period": float(orbit.period),
    }


def _design_request(
    seed: dict,
    *,
    w_xy: float,
    w_z: float,
    n_xy: int,
    n_z: int,
    **extra,
) -> DesignOrbitRequest:
    return DesignOrbitRequest.model_validate(
        {
            "kind": "quasi_dro_design",
            "seed": seed,
            "w_xy": w_xy,
            "w_z": w_z,
            "n_xy": n_xy,
            "n_z": n_z,
            **extra,
        }
    )


class TestDesignRequest:
    def test_request_kinds_and_conditional_grid(self, dro21_seed_payload) -> None:
        normal = _design_request(dro21_seed_payload, w_xy=0.0, w_z=1e-3, n_xy=1, n_z=17)
        assert normal.root.kind == "quasi_dro_design"
        assert normal.root.branch is QuasiDroBranch.NORMAL
        assert normal.root.resolved_n_xy == 1
        assert normal.root.resolved_n_z == 17

        planar = _design_request(dro21_seed_payload, w_xy=1e-3, w_z=0.0, n_xy=17, n_z=1)
        assert planar.root.branch is QuasiDroBranch.PLANAR

        continuation = DesignOrbitRequest.model_validate(
            {
                "kind": "quasi_dro_continuation",
                "seed": dro21_seed_payload,
                "direction": [1.0, 0.0],
                "start_amplitudes": [2e-4, 0.0],
                "target_amplitudes": [1e-3, 0.0],
                "max_members": 4,
                "n_xy": 17,
                "n_z": 1,
            }
        )
        assert continuation.root.kind == "quasi_dro_continuation"
        assert continuation.root.branch is QuasiDroBranch.PLANAR

    def test_request_rejects_zero_amplitudes_and_bad_active_grid(self, dro21_seed_payload) -> None:
        with pytest.raises(ValidationError, match="不能同时为零"):
            _design_request(dro21_seed_payload, w_xy=0.0, w_z=0.0, n_xy=1, n_z=1)
        with pytest.raises(ValidationError, match="奇数"):
            _design_request(dro21_seed_payload, w_xy=0.0, w_z=1e-3, n_xy=1, n_z=16)
        with pytest.raises(ValidationError, match="n_z"):
            _design_request(dro21_seed_payload, w_xy=1e-3, w_z=0.0, n_xy=17, n_z=2)


class TestDesignOrbit:
    def test_normal_branch_returns_serializable_torus_and_trajectory(
        self, dro21_seed_payload
    ) -> None:
        request = _design_request(
            dro21_seed_payload,
            w_xy=0.0,
            w_z=1e-3,
            n_xy=1,
            n_z=17,
            sample_periods=1,
            samples_per_period=10,
        )
        response = design_orbit(request)
        assert response.kind == "quasi_dro_design"
        assert response.status is ConvergenceState.CONVERGED
        assert response.cause is FailureCause.NONE
        assert response.branch is QuasiDroBranch.NORMAL
        assert len(response.members) == 1
        member = response.members[0]
        assert member.orbit_type == "quasi_dro"
        assert isinstance(member.orbit, QuasiDroTorus)
        torus = member.orbit
        assert torus.branch is QuasiDroBranch.NORMAL
        assert len(torus.surface_states) == 1
        assert len(torus.surface_states[0]) == 17
        assert len(torus.surface_states[0][0]) == 6
        assert torus.mean_amplitudes[1] == pytest.approx(1e-3, rel=1e-2)
        assert torus.invariance_residual <= 1e-9
        assert torus.conjugacy_residual <= 1e-6
        assert len(torus.trajectory_states) == 11
        assert len(torus.trajectory_times) == 11
        assert len(torus.trajectory_phases_xy) == 11
        assert len(torus.trajectory_phases_z) == 11

        payload = response.model_dump(mode="json")
        restored = DesignOrbitResponse.model_validate(payload)
        assert restored.root.kind == "quasi_dro_design"
        restored_member = restored.root.members[0]
        assert isinstance(restored_member.orbit, QuasiDroTorus)
        assert restored_member.orbit.mean_amplitudes[1] == pytest.approx(1e-3, rel=1e-2)

    def test_80000_km_builtin_2_to_1_seed_normal_branch(self) -> None:
        """80,000 km 平面 DRO 位于论文 2:1 DRO 尺度范围内，作为内置公开种子。"""
        request = _design_request(
            {"source": "builtin_dro", "amplitude_km": 80000.0},
            w_xy=0.0,
            w_z=1e-3,
            n_xy=1,
            n_z=17,
        )
        response = design_orbit(request)
        assert response.status is ConvergenceState.CONVERGED
        assert response.branch is QuasiDroBranch.NORMAL
        torus = response.members[0].orbit
        assert isinstance(torus, QuasiDroTorus)
        assert torus.mean_amplitudes[1] == pytest.approx(1e-3, rel=1e-2)
        assert 2.9 < torus.strobe_period < 3.4

    def test_46000_km_builtin_seed_planar_branch(self) -> None:
        request = _design_request(
            {"source": "builtin_dro", "amplitude_km": 46000.0},
            w_xy=1e-3,
            w_z=0.0,
            n_xy=17,
            n_z=1,
        )
        response = design_orbit(request)
        assert response.status is ConvergenceState.CONVERGED
        assert response.branch is QuasiDroBranch.PLANAR
        torus = response.members[0].orbit
        assert isinstance(torus, QuasiDroTorus)
        assert torus.mean_amplitudes[0] == pytest.approx(1e-3, rel=1e-2)
        assert torus.invariance_residual <= 1e-9

    def test_mixed_branch_returns_3d_torus(self, dro21_seed_payload) -> None:
        request = _design_request(
            dro21_seed_payload,
            w_xy=1e-4,
            w_z=1e-4,
            n_xy=9,
            n_z=9,
        )
        response = design_orbit(request)
        assert response.status is ConvergenceState.CONVERGED
        assert response.branch is QuasiDroBranch.MIXED
        torus = response.members[0].orbit
        assert isinstance(torus, QuasiDroTorus)
        assert len(torus.surface_states) == 9
        assert len(torus.surface_states[0]) == 9
        assert torus.mean_amplitudes[0] == pytest.approx(1e-4, rel=5e-2)
        assert torus.mean_amplitudes[1] == pytest.approx(1e-4, rel=5e-2)

    def test_catalog_seed_source_is_forwarded_to_family_start(
        self, monkeypatch, dro21_seed_payload
    ) -> None:
        seed = Orbit(
            states=np.array([dro21_seed_payload["states"][0]]),
            times=np.array([0.0]),
            system=earth_moon_system(),
        )
        seed.period = float(dro21_seed_payload["period"])
        seen: list[tuple[str, str]] = []

        def fake_resolve(catalog, start, selection, libration_point=None):
            seen.append((start.source, selection))
            return seed

        design_orbit_module = importlib.import_module("e2m2e.api.design_orbit")
        monkeypatch.setattr(design_orbit_module, "_resolve_family_start", fake_resolve)
        request = _design_request(
            {"source": "catalog_record", "record_id": "record-1"},
            w_xy=0.0,
            w_z=1e-3,
            n_xy=1,
            n_z=17,
        )
        response = design_orbit(request)
        assert response.status is ConvergenceState.CONVERGED
        assert seen == [("catalog_record", "dro")]

    def test_strobe_period_mismatch_is_invalid_params(self, dro21_seed_payload) -> None:
        from e2m2e.api.models import OrbitError

        request = _design_request(
            dro21_seed_payload,
            w_xy=0.0,
            w_z=1e-3,
            n_xy=1,
            n_z=17,
            strobe_period=float(dro21_seed_payload["period"]) * 1.1,
        )
        with pytest.raises(OrbitError) as caught:
            design_orbit(request)
        assert caught.value.code == "INVALID_PARAMS"

    def test_non_planar_seed_is_rejected(self) -> None:
        from e2m2e.api.models import OrbitError

        request = _design_request(
            {
                "source": "design_result",
                "orbit_type": "dro",
                "states": [[0.8, 0.0, 0.01, 0.0, 0.5, 0.0]],
                "times": [0.0],
                "period": 3.0,
            },
            w_xy=0.0,
            w_z=1e-3,
            n_xy=1,
            n_z=17,
        )
        with pytest.raises(OrbitError) as caught:
            design_orbit(request)
        assert caught.value.code == "INVALID_PARAMS"


class TestContinuation:
    def test_normal_branch_reaches_target(self, dro21_seed_payload) -> None:
        request = DesignOrbitRequest.model_validate(
            {
                "kind": "quasi_dro_continuation",
                "seed": dro21_seed_payload,
                "direction": [0.0, 1.0],
                "start_amplitudes": [0.0, 2e-4],
                "target_amplitudes": [0.0, 1e-3],
                "max_members": 6,
                "n_xy": 1,
                "n_z": 17,
            }
        )
        response = design_orbit(request)
        assert response.kind == "quasi_dro_continuation"
        assert response.status is ConvergenceState.CONVERGED
        assert response.stop_reason is QuasiDroStopReason.TARGET_REACHED
        assert response.requested_members == 6
        assert response.generated_members == len(response.members) >= 2
        last = response.members[-1].orbit
        assert isinstance(last, QuasiDroTorus)
        assert last.mean_amplitudes[1] >= 1e-3 - 1e-12

    def test_mismatched_target_preserves_start_member(self, dro21_seed_payload) -> None:
        request = DesignOrbitRequest.model_validate(
            {
                "kind": "quasi_dro_continuation",
                "seed": dro21_seed_payload,
                "direction": [1.0, 0.0],
                "start_amplitudes": [2e-4, 0.0],
                "target_amplitudes": [1e-3, 1e-3],
                "max_members": 4,
                "n_xy": 17,
                "n_z": 1,
            }
        )
        response = design_orbit(request)
        assert response.kind == "quasi_dro_continuation"
        assert response.stop_reason is QuasiDroStopReason.TARGET_UNREACHABLE
        assert response.generated_members == 1
        torus = response.members[0].orbit
        assert isinstance(torus, QuasiDroTorus)
        assert torus.mean_amplitudes[0] == pytest.approx(2e-4, rel=1e-2)


class TestValidRanges:
    def test_valid_ranges_exposes_quasi_dro_tasks(self) -> None:
        response = valid_ranges()
        design_keys = {f"quasi_dro_design:{branch}" for branch in ("planar", "normal", "mixed")}
        continuation_keys = {
            f"quasi_dro_continuation:{branch}" for branch in ("planar", "normal", "mixed")
        }
        assert set(response.quasi_dro_ranges) == {
            *design_keys,
            *continuation_keys,
            "builtin_dro_seed",
        }
        planar = response.quasi_dro_ranges["quasi_dro_design:planar"]
        normal = response.quasi_dro_ranges["quasi_dro_design:normal"]
        mixed = response.quasi_dro_ranges["quasi_dro_design:mixed"]
        assert planar["n_xy"].minimum == 9.0
        assert planar["n_z"].minimum == 1.0
        assert planar["n_z"].maximum == 1.0
        assert normal["n_xy"].maximum == 1.0
        assert mixed["w_xy"].minimum_inclusive is False
        assert mixed["w_z"].minimum_inclusive is False
        assert mixed["strobe_period"].unit == "TU"
        assert response.quasi_dro_ranges["builtin_dro_seed"]["amplitude_km"].maximum == 400000.0
        assert response.quasi_dro_ranges["builtin_dro_seed"]["amplitude_km"].unit == "km"
        assert response.quasi_dro_options["quasi_dro_design:mixed"]["source"] == [
            "builtin_dro",
            "design_result",
            "catalog_record",
        ]
        assert response.quasi_dro_options["quasi_dro_design:mixed"]["grid_parity"] == ["odd"]
        assert response.quasi_dro_options["quasi_dro_continuation:mixed"]["source"] == [
            "builtin_dro",
            "design_result",
            "catalog_record",
        ]
        assert len(response.quasi_dro_options["quasi_dro_continuation:mixed"]["pair_rules"]) == 3


class TestBinaryFrames:
    def test_quasi_dro_arrays_use_e2m2_frames(self) -> None:
        torus = QuasiDroTorus(
            branch=QuasiDroBranch.NORMAL,
            surface_states=[[[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]]],
            phases_xy=[0.0],
            phases_z=[0.0],
            rotation_numbers=[1.0, 2.0],
            second_periods=[3.0, 4.0],
            second_period_days=[1.0, 2.0],
            mean_amplitudes=[0.0, 1e-3],
            max_deviations=[0.0, 2e-3],
            strobe_period=3.0,
            invariance_residual=1e-12,
            conjugacy_residual=1e-12,
            lunar_distance_min=1.0,
            lunar_distance_max=2.0,
            lunar_distance_min_km=1.0,
            lunar_distance_max_km=2.0,
            newton_iterations=1,
            trajectory_states=[
                [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
                [7.0, 8.0, 9.0, 10.0, 11.0, 12.0],
            ],
            trajectory_times=[0.0, 1.0],
            trajectory_phases_xy=[0.0, 0.0],
            trajectory_phases_z=[0.0, 1.0],
        )
        member = OrbitDesignMember(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="ok",
            orbit_type="quasi_dro",
            orbit=torus,
        )
        response = QuasiDroDesignResponse(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="ok",
            branch=QuasiDroBranch.NORMAL,
            w_xy=0.0,
            w_z=1e-3,
            members=[member],
        )

        data, frames = _design_orbit_binary_payload(response, "f32")
        assert len(frames) == 2
        orbit = data["members"][0]["orbit"]
        assert orbit["surface_states"] is None
        assert orbit["trajectory_states"] is None
        surface, dtype, _ = decode_frame(frames[0])
        trajectory, dtype2, _ = decode_frame(frames[1])
        assert dtype == "f32"
        assert dtype2 == "f32"
        np.testing.assert_allclose(surface, np.array([[[1, 2, 3, 4, 5, 6]]], dtype=np.float32))
        np.testing.assert_allclose(
            trajectory,
            np.array([[1, 2, 3, 4, 5, 6], [7, 8, 9, 10, 11, 12]], dtype=np.float32),
        )

    def test_quasi_dro_tasks_require_binary_dtype_in_sidecar(self) -> None:
        assert requires_binary_frames("design_orbit", {"kind": "quasi_dro_design"}) is True
        assert requires_binary_frames("design_orbit", {"kind": "quasi_dro_continuation"}) is True
