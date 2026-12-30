"""公开任务入口、错误翻译与工具元数据测试。"""

from __future__ import annotations

from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest
from kernel_helpers import requires_spice
from pydantic import ValidationError

from api.conftest import control_orbit_business_parameters
from api.request_helpers import control_orbit_call, orbit_propagation_call
from api.request_helpers import orbit_family_request as _orbit_family_request
from api.request_helpers import single_orbit_request as _orbit_design_request
from api.request_helpers import transfer_design as _transfer
from e2m2e.algorithm.results import FamilyGenerationResult
from e2m2e.api import (
    Catalog,
    TimeFrameSystem,
    default_tool_providers,
    design_orbit,
    mcp_tools,
    tool_inventory,
)
from e2m2e.api.config import Config
from e2m2e.api.models import (
    OrbitError,
    TransferDesignResponse,
)
from e2m2e.data.templates.seed import CHAR_LENGTH_KM
from e2m2e.data.types.orbit import OrbitFamily
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.interface


def _fake_control_result():
    return SimpleNamespace(
        num_failed=0,
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message="任务完成",
        sk_statistic=SimpleNamespace(rows=np.zeros((2, 3)), num_failed=0),
        maneuvers=SimpleNamespace(mjd_tdb=np.array([60000.0]), delta_v_mps=np.array([1.0])),
        controlled_ephemeris=None,
    )


class TestTaskValidation:
    @pytest.mark.parametrize(
        "call",
        [
            lambda: control_orbit_call(control_mode=9),
            lambda: _transfer(transfer_type="hohmann"),
            lambda: orbit_propagation_call(),
        ],
    )
    def test_invalid_input_is_translated_to_orbit_error(self, call):
        with pytest.raises(OrbitError, match="INVALID_PARAMS"):
            call()

    def test_design_requests_are_validated_by_their_task_model(self):
        with pytest.raises(ValidationError, match="greater than 0"):
            _orbit_design_request(orbit_type="dro", duration=0.0)
        with pytest.raises(ValidationError, match="at least 9"):
            _orbit_design_request(orbit_type="dro", dyb=[0.0] * 8)
        with pytest.raises(ValidationError, match="orbit_type"):
            _orbit_family_request()

    def test_legacy_uppercase_values_are_rejected(self):
        """旧大写值不再解析。

        orbit_type 按参数错误，transfer_type 经算法层拒绝报转移失败（#892）。
        """
        with pytest.raises(ValidationError, match="DRO"):
            _orbit_design_request(orbit_type="DRO")
        with pytest.raises(ValidationError, match="HALO"):
            _orbit_family_request(orbit_type="HALO")
        with pytest.raises(OrbitError, match=r"(?s)TRANSFER_FAILED.*不支持的 transfer_type"):
            _transfer(transfer_type="HMN", tli_epoch="2024-01-01T00:00:00")

    def test_design_domain_upper_bounds_report_new_limits(self):
        """#643：NRHO 近月高 40000 / HALO 振幅 ±77000 是设计侧新上限。"""
        with pytest.raises(ValidationError, match="77000"):
            _orbit_design_request(orbit_type="halo", collinear_point=2, amplitude=77500.0)
        with pytest.raises(ValidationError, match="26908"):
            _orbit_design_request(orbit_type="halo", collinear_point=1, amplitude=30000.0)
        with pytest.raises(ValidationError, match="40000"):
            _orbit_design_request(
                orbit_type="nrho",
                collinear_point=2,
                north_south=1,
                perilune_height=40000.1,
            )

    def test_earth_orbit_combination_mismatch_is_invalid_params(self):
        with pytest.raises(ValidationError, match="根数组合对应"):
            _orbit_design_request(
                orbit_type="low_earth_orbit",
                semi_major_axis=8378.137,
                eccentricity=0.01,
            )

    @pytest.mark.spice
    @requires_spice
    def test_dpo_duration_over_rev_budget_reports_design_failed(self):
        """#841：DPO 超过两圈的时长在族行走后被拒绝。#892 后按算法阶段失败报码。"""
        with pytest.raises(OrbitError, match=r"(?s)DESIGN_FAILED.*最多覆盖 2 圈") as exc_info:
            design_orbit(
                _orbit_design_request(
                    orbit_type="direct_prograde_orbit", amplitude=20000.0, duration=31557600.0
                )
            )
        assert exc_info.value.details["exception"] == "ValueError"


class TestTaskDelegation:
    def test_control_upper_bounds_are_translated_to_orbit_error(self):
        with pytest.raises(OrbitError, match="INVALID_PARAMS"):
            control_orbit_call(input_ephemeris="x", num_controls=10001)
        with pytest.raises(OrbitError, match="INVALID_PARAMS"):
            control_orbit_call(input_ephemeris="x", num_monte_carlo=1001)

    def test_design_preserves_algorithm_status(self, monkeypatch):
        from e2m2e.algorithm.design import DesignNotConvergedError

        def fail_design(*args, **kwargs):
            raise DesignNotConvergedError(
                "修正未收敛",
                status=ConvergenceState.MAX_ITERATIONS,
                cause=FailureCause.MAX_ITERATIONS_REACHED,
            )

        monkeypatch.setattr("e2m2e.algorithm.design.design_orbit", fail_design)
        with pytest.raises(OrbitError) as exc_info:
            design_orbit(_orbit_design_request(orbit_type="dro"))
        assert exc_info.value.status is ConvergenceState.MAX_ITERATIONS
        assert exc_info.value.cause is FailureCause.MAX_ITERATIONS_REACHED

    def test_design_resonant_orbit_dispatch_and_taxonomy_labels(self, monkeypatch):
        """RO：校验层放行并把共振比传给算法层。响应对参考轨道实测打标（#627）。"""
        import e2m2e.algorithm.design as design_module
        from e2m2e.algorithm.design.design_orbit import OrbitDesignResult
        from e2m2e.algorithm.family import design_resonant_orbit
        from e2m2e.data.types.trajectory import EphemerisTable

        ro_orbit = design_resonant_orbit(3, 1)
        captured: dict[str, Any] = {}

        def fake_design(request, **kwargs):
            captured["request"] = request
            n = 1
            return OrbitDesignResult(
                orbit_type="resonant_orbit",
                epoch_utc="2024-01-01T00:00:00",
                duration_day=1.0,
                output_step_sec=3600.0,
                initial_state=np.zeros(6),
                ephemeris=EphemerisTable(
                    year=np.zeros(n, dtype=int),
                    month=np.zeros(n, dtype=int),
                    day=np.zeros(n, dtype=int),
                    hour=np.zeros(n, dtype=int),
                    minute=np.zeros(n, dtype=int),
                    second=np.zeros(n),
                    position_km=np.zeros((n, 3)),
                    velocity_mps=np.zeros((n, 3)),
                    synodic_position=np.zeros((n, 3)),
                ),
                cr3bp_orbit=ro_orbit,
                cr3bp_jacobi=float("nan"),
                correction=None,
                correction_method="two_level",
                force_config={},
            )

        monkeypatch.setattr(design_module, "design_orbit", fake_design)
        response = design_orbit(_orbit_design_request(orbit_type="resonant_orbit"))

        request = captured["request"]
        assert (request.resonance_p, request.resonance_q) == (3, 1)
        assert request.resonance_direction == "prograde"
        assert request.amplitude is None
        assert response.status is ConvergenceState.CONVERGED
        # 3:1 RO（T = T_moon/3）实测分类命中共振标签
        assert "resonant_3_1" in response.members[0].taxonomy_labels

    def test_low_thrust_passes_engine_and_solver_params_to_algorithm(self, monkeypatch):
        import e2m2e.algorithm.transfer as transfer

        captured: dict[str, Any] = {}

        def fake_transfer(*args, **kwargs):
            captured.update(kwargs)
            return SimpleNamespace(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="任务完成",
                transfer_type="low_thrust",
                delta_v=1.0,
                trajectory=None,
                trajectory_times=None,
                state_frame="force_model_state",
                maneuver_events=(),
                details={},
            )

        monkeypatch.setattr(transfer, "transfer_orbit", fake_transfer)
        _transfer(
            transfer_type="low_thrust",
            tli_epoch="2025-06-21T11:00:00",
            engine_config={"t_max": 0.5, "isp": 3000.0},
            initial_mass=1000.0,
            n_segments=20,
            solver_method="collocation",
            duration_days=45.0,
            target_oe=[7000.0, 0.1, 0.2],
            departure_state=[7000.0, 0.0, 0.0, 0.0, 7.5, 0.0],
            target_state=[8000.0, 0.0, 0.0, 0.0, 7.0, 0.0],
        )

        engine = captured["engine_config"]
        assert isinstance(engine, transfer.EngineConfig)
        assert engine.t_max == 0.5
        assert engine.isp == 3000.0
        assert captured["initial_mass"] == 1000.0
        assert captured["n_segments"] == 20
        assert captured["solver_method"] == "collocation"
        assert captured["duration_days"] == 45.0
        assert captured["target_oe"] == (7000.0, 0.1, 0.2)
        assert np.allclose(captured["departure_state"], [7000.0, 0.0, 0.0, 0.0, 7.5, 0.0])
        assert np.allclose(captured["target_state"], [8000.0, 0.0, 0.0, 0.0, 7.0, 0.0])

    def test_low_thrust_missing_engine_config_is_transfer_failed(self):
        """engine_config 语义要求在算法层拒绝，按算法阶段失败报码（#892）。"""
        with pytest.raises(OrbitError, match="TRANSFER_FAILED"):
            _transfer(
                transfer_type="low_thrust",
                tli_epoch="2025-06-21T11:00:00",
                initial_mass=1000.0,
            )

    def test_control_passes_model_values_and_config_to_algorithm(self, monkeypatch):
        import e2m2e.algorithm.station_keeping as station_keeping

        captured: dict[str, Any] = {}
        business = set(control_orbit_business_parameters())

        def fake_control(input_ephemeris, **kwargs):
            captured.update(kwargs)
            return _fake_control_result()

        monkeypatch.setattr(station_keeping, "control_orbit", fake_control)
        config = Config(kernel_dir="configured-kernels")
        control_orbit_call(
            config=config,
            input_ephemeris="x",
            control_interval=45.0,
            feedback_arc=20.0,
            position_accuracy=123.0,
            thrust_mean=8.0,
            tight_tolerance_km=0.5,
        )

        assert set(captured) == business | {"kernel_dir"}
        assert captured["kernel_dir"] == "configured-kernels"
        assert captured["control_interval"] == 45.0
        assert captured["feedback_arc"] == 20.0
        assert captured["position_accuracy"] == 123.0
        assert captured["thrust_mean"] == 8.0
        assert captured["tight_tolerance_km"] == 0.5
        assert captured["num_controls"] == 120


class TestTaskCallChains:
    def test_unknown_design_type_is_translated_to_orbit_error(self):
        with pytest.raises(ValidationError, match="NOPE"):
            _orbit_design_request(orbit_type="NOPE")

    def test_hmn_returns_converged_response(self):
        response = _transfer(
            transfer_type="hohmann",
            tli_epoch="2025-06-21T11:00:00",
            target_orbit_radius_km=42164.0,
        )
        assert response.status is ConvergenceState.CONVERGED
        assert response.cause is FailureCause.NONE
        assert response.message == "霍曼转移完成"
        # 收敛轨迹与会合系时刻随响应下发
        assert response.trajectory is not None
        assert len(response.trajectory[0]) == 6
        assert response.trajectory_times is not None
        assert len(response.trajectory_times) == len(response.trajectory)
        # 数据系标签随响应下发
        assert response.state_frame == "synodic_barycentric_km"
        # #584：惯性几何段随响应下发，与会合几何同行对齐
        assert response.trajectory_gcrs_km is not None
        assert len(response.trajectory_gcrs_km) == len(response.trajectory)
        assert len(response.trajectory_gcrs_km[0]) == 6

    def test_unknown_transfer_type_is_transfer_failed(self):
        with pytest.raises(OrbitError, match="TRANSFER_FAILED"):
            _transfer(
                transfer_type="UNKNOWN_TYPE",
                tli_epoch="2025-06-21T11:00:00",
                target_orbit_radius_km=42164.0,
            )

    @pytest.mark.spice
    @requires_spice
    def test_halo_family_delegates_to_algorithm(self):
        family = design_orbit(
            _orbit_family_request(
                orbit_type="halo", libration_point=1, max_amplitude_km=3000.0, n_orbits=2
            )
        )
        assert family.family_type == "halo"
        assert family.status is ConvergenceState.CONVERGED
        assert family.cause is FailureCause.NONE
        assert family.generated_members >= 1
        assert all(member.parameters.get("libration_point") == 1 for member in family.members)

    @pytest.mark.spice
    @requires_spice
    def test_lyapunov_family_delegates_to_algorithm(self):
        response = design_orbit(
            _orbit_family_request(
                orbit_type="lyapunov",
                libration_point=1,
                min_amplitude_km=12000.0,
                max_amplitude_km=20000.0,
                n_orbits=2,
            )
        )
        assert response.family_type == "lyapunov"
        assert response.status is ConvergenceState.CONVERGED
        assert 1 <= response.generated_members <= 2
        assert all(member.parameters.get("libration_point") == 1 for member in response.members)
        assert "lyapunov_l1" in response.taxonomy_labels

    @pytest.mark.spice
    @requires_spice
    @pytest.mark.parametrize("point", [4, 5])
    def test_triangular_lissajous_family_delegates_to_algorithm(self, point):
        """#914：L4/L5 李萨如族经 orbit_family_generation 全流程可用。"""
        response = design_orbit(
            _orbit_family_request(
                orbit_type="lissajous",
                libration_point=point,
                amplitude_in_km=2500.0,
                amplitude_out_km=7500.0,
                phase_in=0.01,
                phase_out=0.55,
                n_orbits=3,
            )
        )
        assert response.family_type == "lissajous"
        assert response.status is ConvergenceState.CONVERGED
        assert response.generated_members == 3
        assert response.metadata["periodicity"] == "quasi-periodic"
        frequencies = response.metadata["mode_frequencies_rad_per_tu"]
        assert 0.0 < frequencies["long_period"] < frequencies["short_period"]
        assert frequencies["vertical"] == 1.0
        # 面外振幅固定，面内振幅按成员扫描
        assert [
            member.parameters["amplitude_out_km"] for member in response.members
        ] == pytest.approx([7500.0, 7500.0, 7500.0])
        amplitudes = [member.parameters["amplitude_in_km"] for member in response.members]
        assert amplitudes == pytest.approx([2500.0 / 3.0, 5000.0 / 3.0, 2500.0])
        assert all(member.parameters["libration_point"] == point for member in response.members)

    @pytest.mark.spice
    @requires_spice
    @pytest.mark.parametrize(
        ("orbit_type", "north_south", "min_x0_km", "max_x0_km", "allowed_labels"),
        [
            (
                "figure_eight",
                1,
                388900.0,
                393000.0,
                {"halo_l2_northern", "halo_l2_southern"},
            ),
            ("ring", 2, 426400.0, 430000.0, {"halo_l2_southern", "axial_l2"}),
        ],
    )
    def test_period_doubled_family_returns_converged_response(
        self, orbit_type, north_south, min_x0_km, max_x0_km, allowed_labels
    ):
        """#821：周期倍化两族经 orbit_family_generation 全流程可用。"""
        response = design_orbit(
            _orbit_family_request(
                orbit_type=orbit_type,
                north_south=north_south,
                min_x0_km=min_x0_km,
                max_x0_km=max_x0_km,
                n_orbits=2,
            )
        )
        assert response.family_type == orbit_type
        assert response.status is ConvergenceState.CONVERGED
        assert response.requested_members == 2
        assert 1 <= response.generated_members <= response.requested_members
        assert all(member.orbit.closure_error < 1e-9 for member in response.members)
        assert all(
            min_x0_km <= float(member.orbit.states[0][0]) * CHAR_LENGTH_KM <= max_x0_km
            for member in response.members
        )
        assert set(response.taxonomy_labels) <= allowed_labels

    @pytest.mark.parametrize(
        ("orbit_type", "entry_name", "params", "expected_args"),
        [
            (
                "nrho",
                "design_nrho_family",
                {"libration_point": 1, "north_south": 1, "perilune_height_max_km": 30000.0},
                (1, 1, 30000.0),
            ),
            (
                "axial",
                "design_axial_family",
                {"libration_point": 1, "max_amplitude_km": -5000.0},
                (1, -5000.0),
            ),
            (
                "lyapunov",
                "design_lyapunov_family",
                {
                    "libration_point": 1,
                    "min_amplitude_km": 5000.0,
                    "max_amplitude_km": 20000.0,
                },
                (1, 5000.0, 20000.0),
            ),
            (
                "vertical",
                "design_vertical_family",
                {"libration_point": 2, "max_amplitude_km": 8000.0},
                (2, 8000.0),
            ),
            (
                "lissajous",
                "design_lissajous_family",
                {
                    "libration_point": 3,
                    "amplitude_in_km": 8000.0,
                    "amplitude_out_km": 9000.0,
                    "phase_in": 0.1,
                    "phase_out": 0.6,
                },
                (3, 8000.0, 9000.0, 0.1, 0.6),
            ),
            (
                "short_period_orbit",
                "design_short_period_orbit_family",
                {"libration_point": 4, "min_amplitude_km": 5000.0, "max_amplitude_km": 20000.0},
                (4, 5000.0, 20000.0),
            ),
            (
                "long_period_orbit",
                "design_long_period_orbit_family",
                {"libration_point": 5, "min_amplitude_km": 5000.0, "max_amplitude_km": 30000.0},
                (5, 5000.0, 30000.0),
            ),
            (
                "horseshoe",
                "design_horseshoe_family",
                {"libration_point": 4, "min_amplitude_km": 50000.0, "max_amplitude_km": 100000.0},
                (4, 50000.0, 100000.0),
            ),
            (
                "dro",
                "design_dro_family",
                {"min_amplitude_km": 5000.0, "max_amplitude_km": 20000.0},
                (5000.0, 20000.0),
            ),
            (
                "direct_prograde_orbit",
                "design_direct_prograde_orbit_family",
                {"min_amplitude_km": 15000.0, "max_amplitude_km": 22000.0},
                (15000.0, 22000.0),
            ),
            (
                "resonant_orbit",
                "design_resonant_orbit_family",
                {
                    "resonance_p": 2,
                    "resonance_q": 1,
                    "resonance_direction": "retrograde",
                    "min_amplitude_km": 235000.0,
                    "max_amplitude_km": 250000.0,
                },
                (2, 1, 235000.0, 250000.0),
            ),
            (
                "figure_eight",
                "design_figure_eight_family",
                {"north_south": 1, "min_x0_km": 389000.0, "max_x0_km": 392000.0},
                (2, 1, 389000.0, 392000.0),
            ),
            (
                "ring",
                "design_ring_family",
                {"north_south": 2, "min_x0_km": 427000.0, "max_x0_km": 430000.0},
                (2, 2, 427000.0, 430000.0),
            ),
        ],
    )
    def test_non_halo_family_dispatches_to_algorithm(
        self, monkeypatch, orbit_type, entry_name, params, expected_args
    ):
        import e2m2e.algorithm.catalog_sweep as family_sweep

        sentinel = OrbitFamily(family_type=orbit_type.lower())
        calls = []
        assert family_sweep._ENTRIES[orbit_type].__name__ == entry_name

        def fake_entry(*args, **kwargs):
            calls.append((args, kwargs))
            return FamilyGenerationResult(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="测试完成",
                family=sentinel,
                requested_members=2,
                generated_members=0,
            )

        monkeypatch.setitem(family_sweep._ENTRIES, orbit_type, fake_entry)
        result = design_orbit(_orbit_family_request(orbit_type=orbit_type, n_orbits=2, **params))

        assert result.family_type == sentinel.family_type
        assert result.status is ConvergenceState.CONVERGED
        assert result.generated_members == 0
        assert len(calls) == 1
        args, kwargs = calls[0]
        uses_libration_point = orbit_type not in {
            "dro",
            "direct_prograde_orbit",
            "resonant_orbit",
        }
        if uses_libration_point:
            assert args == (expected_args[0],)
        else:
            assert args == ()
        expected_kwargs: dict[str, object] = {"n_orbits": 2}
        if orbit_type == "nrho":
            expected_kwargs.update(
                north_south=expected_args[1],
                perilune_height_max_km=expected_args[2],
                continuation_direction="toward-moon",
            )
        elif orbit_type in {"axial", "vertical"}:
            expected_kwargs.update(
                max_amplitude_km=expected_args[1],
                continuation_direction="increase-amplitude",
            )
        elif orbit_type == "lyapunov":
            expected_kwargs.update(
                min_amplitude_km=expected_args[1],
                max_amplitude_km=expected_args[2],
                continuation_direction="increase-amplitude",
            )
        elif orbit_type == "lissajous":
            expected_kwargs.update(
                amplitude_in_km=expected_args[1],
                amplitude_out_km=expected_args[2],
                phase_in=expected_args[3],
                phase_out=expected_args[4],
            )
        elif orbit_type in {"short_period_orbit", "long_period_orbit", "horseshoe"}:
            expected_kwargs.update(
                min_amplitude_km=expected_args[1],
                max_amplitude_km=expected_args[2],
                continuation_direction="decrease-x0",
                match_tolerance_km=50.0 if orbit_type == "horseshoe" else 20.0,
            )
        elif orbit_type in {"dro", "direct_prograde_orbit"}:
            expected_kwargs.update(
                min_amplitude_km=expected_args[0],
                max_amplitude_km=expected_args[1],
            )
            if orbit_type == "direct_prograde_orbit":
                expected_kwargs["continuation_direction"] = "decrease-x0"
        elif orbit_type == "resonant_orbit":
            expected_kwargs.update(
                p=expected_args[0],
                q=expected_args[1],
                min_amplitude_km=expected_args[2],
                max_amplitude_km=expected_args[3],
                direction="retrograde",
            )
        else:
            expected_kwargs.update(
                north_south=expected_args[1],
                min_x0_km=expected_args[2],
                max_x0_km=expected_args[3],
                continuation_direction="increase-x0",
            )
        assert kwargs == expected_kwargs

    def test_soft_failure_preserves_partial_family_and_status(self, monkeypatch):
        import e2m2e.algorithm.catalog_sweep as family_sweep

        partial = OrbitFamily(family_type="short_period_orbit")
        soft_failure = FamilyGenerationResult(
            status=ConvergenceState.STAGNATED,
            cause=FailureCause.STAGNATION_DETECTED,
            message="PAL 步长降至下限",
            family=partial,
            requested_members=5,
            generated_members=0,
        )
        monkeypatch.setitem(
            family_sweep._ENTRIES,
            "short_period_orbit",
            lambda *args, **kwargs: soft_failure,
        )

        result = design_orbit(
            _orbit_family_request(
                orbit_type="short_period_orbit",
                libration_point=4,
                min_amplitude_km=5000.0,
                max_amplitude_km=20000.0,
                n_orbits=5,
            )
        )

        assert result.family_type == partial.family_type
        assert result.generated_members == 0
        assert result.succeeded_members == 0
        assert result.failed_members == 0
        assert result.status is ConvergenceState.STAGNATED
        assert result.cause is FailureCause.STAGNATION_DETECTED
        assert result.members == []
        assert result.stop_reason.value == "continuation_failed"

    @pytest.mark.parametrize(
        "params",
        [
            {"orbit_type": "NOPE"},
            {"orbit_type": "halo", "libration_point": 4},
            {"orbit_type": "ring", "libration_point": 1},
            {"orbit_type": "figure_eight", "min_x0_km": 450000.0, "max_x0_km": 452000.0},
        ],
    )
    def test_invalid_family_input_is_rejected_by_model(self, params):
        with pytest.raises(ValidationError):
            _orbit_family_request(**params)

    def test_invalid_family_libration_point_type_is_rejected_by_model(self):
        with pytest.raises(ValidationError):
            _orbit_family_request(orbit_type="halo", libration_point="bad")


class TestToolFailureExceptionDetails:
    """#892：统一改写保留工具级错误码，details 补异常类型名供调用方机读。"""

    def test_e2m2e_error_keeps_tool_code_with_exception_type(self, monkeypatch):
        import e2m2e.algorithm.design as design_module
        from e2m2e.api.mcp import envelope
        from e2m2e.exceptions import RustExtensionUnavailableError

        def fail_design(*args, **kwargs):
            raise RustExtensionUnavailableError(
                "e2m2e._integrators 不可用（Rust 扩展未构建）。请先构建：make dev"
            )

        monkeypatch.setattr(design_module, "design_orbit", fail_design)
        env = envelope.invoke_tool(design_orbit, {"kind": "orbit_design", "orbit_type": "dro"})
        assert env["status"] == "error"
        assert env["error"]["code"] == "DESIGN_FAILED"
        assert "make dev" in env["error"]["message"]
        assert env["error"]["details"] == {"exception": "RustExtensionUnavailableError"}

    @pytest.mark.parametrize(
        ("error_type", "expected_name"),
        [(ValueError, "ValueError"), (TypeError, "TypeError")],
    )
    def test_bare_builtin_error_from_algorithm_is_not_invalid_params(
        self, monkeypatch, error_type, expected_name
    ):
        import e2m2e.algorithm.design as design_module
        from e2m2e.api.mcp import envelope

        def fail_design(*args, **kwargs):
            raise error_type("shape mismatch: (10, 3) vs (9, 3)")

        monkeypatch.setattr(design_module, "design_orbit", fail_design)
        env = envelope.invoke_tool(design_orbit, {"kind": "orbit_design", "orbit_type": "dro"})
        assert env["error"]["code"] == "DESIGN_FAILED"
        assert env["error"]["details"] == {"exception": expected_name}
        assert "shape mismatch" in env["error"]["message"]

    def test_transfer_not_implemented_keeps_exception_type(self, monkeypatch):
        import e2m2e.algorithm.transfer as transfer_module

        def fail_transfer(*args, **kwargs):
            raise NotImplementedError("转移路径未实现")

        monkeypatch.setattr(transfer_module, "transfer_orbit", fail_transfer)
        with pytest.raises(OrbitError) as exc_info:
            _transfer(
                transfer_type="hohmann",
                tli_epoch="2025-06-21T11:00:00",
                target_orbit_radius_km=42164.0,
            )
        assert exc_info.value.code == "NOT_IMPLEMENTED"
        assert exc_info.value.details == {"exception": "NotImplementedError"}

    def test_propagation_not_implemented_keeps_exception_type(self, monkeypatch):
        import e2m2e.algorithm.propagation as propagation_module

        def fail_propagation(*args, **kwargs):
            raise NotImplementedError("传播路径未实现")

        monkeypatch.setattr(propagation_module, "propagate_orbit", fail_propagation)
        with pytest.raises(OrbitError) as exc_info:
            orbit_propagation_call(
                initial_state=[7000.0, 0.0, 0.0, 0.0, 7.5, 0.0],
                epoch="2024-01-01T00:00:00",
                duration=3600.0,
            )
        assert exc_info.value.code == "NOT_IMPLEMENTED"
        assert exc_info.value.details == {"exception": "NotImplementedError"}

    def test_exception_own_details_survive_rewrite(self, monkeypatch):
        import e2m2e.algorithm.design as design_module
        from e2m2e.api.mcp import envelope
        from e2m2e.exceptions import E2M2EError

        class ContextBoom(E2M2EError):
            details = {"target": "MOON", "et": 1000.0}

        def fail_design(*args, **kwargs):
            raise ContextBoom("查询越界")

        monkeypatch.setattr(design_module, "design_orbit", fail_design)
        env = envelope.invoke_tool(design_orbit, {"kind": "orbit_design", "orbit_type": "dro"})
        assert env["error"]["code"] == "DESIGN_FAILED"
        assert env["error"]["details"] == {
            "target": "MOON",
            "et": 1000.0,
            "exception": "ContextBoom",
        }

    def test_family_failure_keeps_algorithm_exception_details(self, monkeypatch):
        import e2m2e.algorithm.catalog_sweep as family_sweep
        from e2m2e.api.mcp import envelope
        from e2m2e.exceptions import E2M2EError

        class FamilyContextBoom(E2M2EError):
            details = {"family": "halo", "attempt": 3}

        def fail_family(*args, **kwargs):
            raise FamilyContextBoom("族延拓失败")

        monkeypatch.setitem(family_sweep._ENTRIES, "halo", fail_family)
        env = envelope.invoke_tool(
            design_orbit,
            {
                "kind": "orbit_family",
                "orbit_type": "halo",
                "libration_point": 1,
                "max_amplitude_km": 3000.0,
            },
        )

        assert env["error"]["code"] == "FAMILY_GENERATION_FAILED"
        assert env["error"]["details"] == {
            "family": "halo",
            "attempt": 3,
            "exception": "FamilyContextBoom",
        }

    def test_result_contract_violation_is_tool_failure(self, monkeypatch):
        """响应约定校验失败属算法侧缺陷，不得报参数错误（#892）。"""
        import numpy as np

        from e2m2e.api.mcp import envelope
        from e2m2e.data.types.orbit import Orbit

        # Result 自身只校验成员数与状态三元组，requested < generated 留给
        # 响应模型的 validate_result_contract 拦下（lissajous 期望集为空，
        # 打标跳过分类器）。
        bad = FamilyGenerationResult(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="计数不一致",
            family=OrbitFamily(
                orbits=[
                    Orbit(states=np.eye(2, 6), times=np.linspace(0.0, 1.0, 2)),
                    Orbit(states=np.eye(2, 6), times=np.linspace(0.0, 1.0, 2)),
                ],
                family_type="lissajous",
            ),
            requested_members=1,
            generated_members=2,
        )

        import e2m2e.algorithm.catalog_sweep as family_sweep

        monkeypatch.setitem(family_sweep._ENTRIES, "halo", lambda *args, **kwargs: bad)
        env = envelope.invoke_tool(
            design_orbit,
            {
                "kind": "orbit_family",
                "orbit_type": "halo",
                "libration_point": 1,
                "max_amplitude_km": 3000.0,
            },
        )
        assert env["error"]["code"] == "FAMILY_GENERATION_FAILED"
        assert env["error"]["details"]["exception"] == "ValidationError"


class TestToolInventory:
    """独立工具提供者的工具清单与能力边界。"""

    def test_inventory_counts_seventeen_implemented_tools(self):
        inventory = tool_inventory(default_tool_providers())
        assert len(inventory) == 17
        assert all(tool.status == "implemented" for tool in inventory)
        assert not any(tool.name.startswith("spatiography_") for tool in inventory)

    def test_duplicate_tool_name_is_rejected(self):
        with pytest.raises(ValueError, match="工具名重复：design_orbit"):
            tool_inventory((design_orbit, design_orbit))

    def test_each_capability_keeps_its_domain(self):
        names = {tool.name for tool in tool_inventory(default_tool_providers())}
        assert {"design_orbit", "orbit_propagation", "control_orbit", "valid_ranges"} <= names
        assert set(mcp_tools(design_orbit)) == {"design_orbit"}
        assert set(mcp_tools(Catalog())) == {
            "catalog_query",
            "catalog_get",
            "catalog_delete",
            "catalog_tag",
            "catalog_terminology",
            "catalog_export",
        }
        assert set(mcp_tools(TimeFrameSystem())) == {
            "synodic_to_j2000",
            "j2000_to_synodic",
            "j2000_to_eppr",
            "eppr_to_j2000",
            "gcrs_to_ebcrs",
            "ebcrs_to_gcrs",
        }
        assert "spacetime_transform" not in names


class TestTransferTopN:
    """top-N 可行解约定（#583）：opt-in 翻译与默认零变化。"""

    @staticmethod
    def _fake_result_with_candidates(monkeypatch):
        import e2m2e.algorithm.transfer as transfer

        captured: dict[str, Any] = {}

        def fake_transfer(*args, **kwargs):
            captured.update(kwargs)
            return SimpleNamespace(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="任务完成",
                transfer_type="low_thrust",
                delta_v=1.0,
                trajectory=np.arange(6, dtype=float).reshape(1, 6),
                trajectory_times=np.array([0.0]),
                state_frame="force_model_state",
                maneuver_events=(),
                candidates=(
                    transfer.TransferCandidate(
                        delta_v_km_s=1.0,
                        tli_epoch=2460800.5,
                        tof_sec=86400.0,
                        trajectory=np.arange(6, dtype=float).reshape(1, 6),
                        trajectory_times=np.array([0.0]),
                        state_frame="force_model_state",
                        selected=True,
                        refined=True,
                    ),
                    transfer.TransferCandidate(
                        delta_v_km_s=1.4,
                        tli_epoch=2460800.5,
                        tof_sec=90000.0,
                        trajectory=None,
                        trajectory_times=None,
                        state_frame="force_model_state",
                        selected=False,
                        refined=False,
                    ),
                ),
                details={},
            )

        monkeypatch.setattr(transfer, "transfer_orbit", fake_transfer)
        return captured

    def test_top_n_passed_through_and_candidates_translated(self, monkeypatch):
        captured = self._fake_result_with_candidates(monkeypatch)
        response = _transfer(
            transfer_type="low_thrust",
            tli_epoch="2025-06-21T11:00:00",
            engine_config={"t_max": 0.5, "isp": 3000.0},
            initial_mass=1000.0,
            top_n=5,
        )
        # opt-in 参数原样传递给算法层
        assert captured["top_n"] == 5
        # 候选翻译为响应模型，ndarray 转 list，标记原样
        assert response.candidates is not None
        assert len(response.candidates) == 2
        selected, unrefined = response.candidates
        assert selected.selected is True and selected.refined is True
        assert selected.delta_v_km_s == pytest.approx(1.0)
        assert selected.trajectory == [[0.0, 1.0, 2.0, 3.0, 4.0, 5.0]]
        assert unrefined.selected is False and unrefined.refined is False
        assert unrefined.trajectory is None and unrefined.trajectory_times is None

    def test_default_response_carries_no_candidates(self, monkeypatch):
        import e2m2e.algorithm.transfer as transfer

        captured: dict[str, Any] = {}

        def fake_transfer(*args, **kwargs):
            captured.update(kwargs)
            return SimpleNamespace(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="任务完成",
                transfer_type="low_thrust",
                delta_v=1.0,
                trajectory=None,
                trajectory_times=None,
                state_frame="force_model_state",
                maneuver_events=(),
                details={},
            )

        monkeypatch.setattr(transfer, "transfer_orbit", fake_transfer)
        response = _transfer(
            transfer_type="low_thrust",
            tli_epoch="2025-06-21T11:00:00",
            engine_config={"t_max": 0.5, "isp": 3000.0},
            initial_mass=1000.0,
        )
        # 未开启时：不向算法层传 top_n（保持 None），响应无候选字段语义
        assert captured["top_n"] is None
        assert response.candidates is None

    @pytest.mark.parametrize("bad_top_n", [0, -3])
    def test_non_positive_top_n_is_invalid_params(self, bad_top_n):
        with pytest.raises(OrbitError, match="INVALID_PARAMS"):
            _transfer(
                transfer_type="hohmann",
                tli_epoch="2025-06-21T11:00:00",
                target_orbit_radius_km=42164.0,
                top_n=bad_top_n,
            )

    def test_candidates_survive_json_round_trip(self, monkeypatch):
        self._fake_result_with_candidates(monkeypatch)
        response = _transfer(
            transfer_type="low_thrust",
            tli_epoch="2025-06-21T11:00:00",
            engine_config={"t_max": 0.5, "isp": 3000.0},
            initial_mass=1000.0,
            top_n=5,
        )
        # MCP/JSON 序列化下新字段完整可读（模型往返逐字段相等）
        revived = TransferDesignResponse.model_validate_json(response.model_dump_json())
        assert revived.candidates == response.candidates


@pytest.mark.spice
@requires_spice
class TestOrbitPropagationDirection:
    """反向传播接口约定（#640）：direction 回显、带符号时间轴与末态。"""

    def test_backward_contract(self):
        resp = orbit_propagation_call(
            initial_state=[7000.0, 0.0, 0.0, 0.0, 7.7, 0.0],
            epoch="2025-06-21T11:00:06",
            duration=21600.0,
            direction="backward",
        )
        assert resp.direction == "backward"
        assert resp.duration_sec == 21600.0
        assert resp.time_sec[0] == 0.0
        assert resp.time_sec[-1] == pytest.approx(-21600.0)
        assert all(d > 0 for d in -np.diff(resp.time_sec))
        assert resp.n_points == 7
        assert resp.final_state == resp.position_km[-1] + resp.velocity_km_s[-1]

    def test_forward_default_unchanged(self):
        resp = orbit_propagation_call(
            initial_state=[7000.0, 0.0, 0.0, 0.0, 7.7, 0.0],
            epoch="2025-06-21T11:00:06",
            duration=21600.0,
        )
        assert resp.direction == "forward"
        assert all(d > 0 for d in np.diff(resp.time_sec))
        assert resp.time_sec[-1] == pytest.approx(21600.0)


@pytest.mark.spice
@requires_spice
class TestOrbitPropagationForceConfig:
    """力配置与原点不一致时，工具面返回传播失败而非收敛结果。

    #892：算法阶段抛出的裸 ValueError 不再报参数错误。
    """

    def test_inconsistent_force_config_reports_propagation_failure(self):
        force_config = {
            "version": 1,
            "forces": [
                {
                    "name": "earth",
                    "type": "PointMassGravity",
                    "enabled": True,
                    "params": {"body": "EARTH"},
                },
                {
                    "name": "moon",
                    "type": "PointMassGravity",
                    "enabled": True,
                    "params": {"body": "MOON"},
                },
            ],
        }
        with pytest.raises(OrbitError, match="PROPAGATION_FAILED"):
            orbit_propagation_call(
                initial_state=[7000.0, 0.0, 0.0, 0.0, 7.7, 0.0],
                epoch="2025-06-21T11:00:06",
                duration=3600.0,
                force_config=force_config,
            )
