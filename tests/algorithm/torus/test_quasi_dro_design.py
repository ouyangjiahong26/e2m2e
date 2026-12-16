"""拟 DRO 单条设计与单分支延拓测试（#897）。

断言按定义级性质：切片平均振幅命中目标、不变性与共轭性残差、二维与
三维分支使用同一套平均振幅定义、沿分支延拓保留已收敛成员、结构化
停止原因可区分。默认测试只使用小振幅与小网格，长振幅与密网格标定
放在独立脚本。
"""

from __future__ import annotations

import math
from dataclasses import replace

import pytest

import e2m2e.algorithm.torus.quasi_dro_design as quasi_dro_design_module
from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro, design_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.torus import (
    QuasiDroBranch,
    QuasiDroStopReason,
    TorusContinuationResult,
    continue_quasi_dro,
    design_quasi_dro,
)
from e2m2e.status import ConvergenceState, FailureCause
from tests.algorithm.dro_seed import DRO_X0

pytestmark = pytest.mark.orchestration


@pytest.fixture(scope="module")
def dro21_raw() -> tuple:
    """2:1 DRO 种子与标准地月动力学。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    standard = _correct_dro(dynamics, DRO_X0, None)
    orbit = _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, standard)
    return orbit, dynamics


@pytest.fixture
def dro21(dro21_raw) -> tuple:
    orbit, dynamics = dro21_raw
    return orbit.copy(), dynamics


class TestSingleDesign:
    def test_normal_branch_uses_slice_mean_w_z(self, dro21) -> None:
        orbit, dynamics = dro21
        target = 1e-3
        result = design_quasi_dro(
            orbit,
            w_xy=0.0,
            w_z=target,
            n_xy=1,
            n_z=17,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.CONVERGED
        assert result.cause is FailureCause.NONE
        assert result.branch is QuasiDroBranch.NORMAL
        assert result.surface_states.shape == (1, 17, 6)
        assert result.mean_amplitudes[0] == 0.0
        assert result.mean_amplitudes[1] == pytest.approx(target, rel=1e-2)
        assert result.max_deviations[1] > target
        assert result.invariance_residual <= 1e-9
        assert result.conjugacy_residual <= 1e-6
        assert result.strobe_period == pytest.approx(float(orbit.period), rel=1e-12)
        assert result.rotation_numbers[1] > 0.0
        assert result.second_periods[1] > 0.0
        assert result.lunar_distance_min > 0.0
        assert result.lunar_distance_max >= result.lunar_distance_min

    def test_phase_z_uses_section_phase_mapping(self, dro21) -> None:
        orbit, dynamics = dro21
        result = design_quasi_dro(
            orbit,
            w_xy=0.0,
            w_z=1e-3,
            n_xy=1,
            n_z=17,
            phase_z=1.5 * math.pi,
            sample_periods=1,
            samples_per_period=10,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.CONVERGED
        assert result.trajectory_states is not None
        assert result.trajectory_states[0][2] > 0.0
        assert result.trajectory_phases_z is not None
        assert result.trajectory_phases_z[0] == pytest.approx(math.pi, abs=1e-12)

    def test_planar_branch_uses_slice_mean_w_xy(self, dro21) -> None:
        orbit, dynamics = dro21
        target = 1e-3
        result = design_quasi_dro(
            orbit,
            w_xy=target,
            w_z=0.0,
            n_xy=17,
            n_z=1,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.CONVERGED
        assert result.branch is QuasiDroBranch.PLANAR
        assert result.surface_states.shape == (17, 1, 6)
        assert result.mean_amplitudes[0] == pytest.approx(target, rel=1e-2)
        assert result.mean_amplitudes[1] == 0.0
        assert result.invariance_residual <= 1e-9
        assert result.conjugacy_residual <= 1e-6

    def test_mixed_branch_converges_and_samples(self, dro21) -> None:
        orbit, dynamics = dro21
        result = design_quasi_dro(
            orbit,
            w_xy=1e-4,
            w_z=1e-4,
            n_xy=9,
            n_z=9,
            phase_xy=0.4,
            phase_z=1.1,
            sample_periods=1,
            samples_per_period=20,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.CONVERGED
        assert result.branch is QuasiDroBranch.MIXED
        assert result.surface_states.shape == (9, 9, 6)
        assert result.mean_amplitudes[0] == pytest.approx(1e-4, rel=5e-2)
        assert result.mean_amplitudes[1] == pytest.approx(1e-4, rel=5e-2)
        assert result.invariance_residual <= 1e-9
        assert result.conjugacy_residual <= 1e-4
        assert result.trajectory_states is not None
        assert result.trajectory_times is not None
        assert result.trajectory_states.shape == (21, 6)
        assert result.trajectory_times.shape == (21,)
        assert result.trajectory_phases_xy is not None
        assert result.trajectory_phases_z is not None
        assert result.trajectory_phases_xy.shape == (21,)
        assert result.trajectory_phases_z.shape == (21,)

    def test_public_46000_km_seed_designs_quasi_dro(self) -> None:
        dynamics = CR3BPDynamics(earth_moon_system())
        seed = design_dro(46000.0, dynamics=dynamics)
        result = design_quasi_dro(
            seed,
            w_xy=1e-3,
            w_z=0.0,
            n_xy=17,
            n_z=1,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.CONVERGED
        assert result.branch is QuasiDroBranch.PLANAR
        assert result.mean_amplitudes[0] == pytest.approx(1e-3, rel=1e-2)
        assert result.invariance_residual <= 1e-9


class TestContinuation:
    def test_normal_branch_continuation_stops_at_target(self, dro21) -> None:
        orbit, dynamics = dro21
        result = continue_quasi_dro(
            orbit,
            direction=(0.0, 1.0),
            start_amplitudes=(0.0, 2e-4),
            target_amplitudes=(0.0, 1e-3),
            max_members=6,
            n_xy=1,
            n_z=17,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.CONVERGED
        assert result.stop_reason is QuasiDroStopReason.TARGET_REACHED
        assert len(result.members) >= 2
        assert result.members[-1].mean_amplitudes[1] >= 1e-3 - 1e-12
        assert all(member.status is ConvergenceState.CONVERGED for member in result.members)

    def test_mixed_branch_continuation_reaches_target(self, dro21) -> None:
        orbit, dynamics = dro21
        result = continue_quasi_dro(
            orbit,
            direction=(1.0, 1.0),
            start_amplitudes=(1e-4, 1e-4),
            target_amplitudes=(2e-4, 2e-4),
            max_members=4,
            n_xy=9,
            n_z=9,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.CONVERGED
        assert result.stop_reason is QuasiDroStopReason.TARGET_REACHED
        assert len(result.members) >= 2
        assert result.members[-1].mean_amplitudes[0] >= 2e-4 - 1e-12
        assert result.members[-1].mean_amplitudes[1] >= 2e-4 - 1e-12

    def test_mixed_branch_seed_already_at_target(self, dro21) -> None:
        orbit, dynamics = dro21
        result = continue_quasi_dro(
            orbit,
            direction=(1.0, 1.0),
            start_amplitudes=(2e-4, 2e-4),
            target_amplitudes=(2e-4, 2e-4),
            max_members=4,
            n_xy=9,
            n_z=9,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.CONVERGED
        assert result.stop_reason is QuasiDroStopReason.TARGET_REACHED
        assert len(result.members) == 1

    def test_mixed_target_with_zero_component_is_unreachable(self, dro21) -> None:
        orbit, dynamics = dro21
        result = continue_quasi_dro(
            orbit,
            direction=(1.0, 1.0),
            start_amplitudes=(1e-4, 1e-4),
            target_amplitudes=(2e-4, 0.0),
            max_members=4,
            n_xy=9,
            n_z=9,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.INFEASIBLE
        assert result.stop_reason is QuasiDroStopReason.TARGET_UNREACHABLE
        assert len(result.members) == 1

    def test_direction_target_mismatch_preserves_start_member(self, dro21) -> None:
        orbit, dynamics = dro21
        result = continue_quasi_dro(
            orbit,
            direction=(1.0, 0.0),
            start_amplitudes=(2e-4, 0.0),
            target_amplitudes=(1e-3, 1e-3),
            max_members=4,
            n_xy=17,
            n_z=1,
            dynamics=dynamics,
        )
        assert result.stop_reason is QuasiDroStopReason.TARGET_UNREACHABLE
        assert len(result.members) == 1
        assert result.members[0].mean_amplitudes[0] == pytest.approx(2e-4, rel=1e-2)

    def test_boundary_stop_reason_preserves_members(
        self, dro21, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        orbit, dynamics = dro21

        def fake_continue(seed, *args, **kwargs):
            return TorusContinuationResult(
                ConvergenceState.STAGNATED,
                FailureCause.STAGNATION_DETECTED,
                "到达参数边界",
                (seed,),
            )

        monkeypatch.setattr(quasi_dro_design_module, "continue_invariant_torus", fake_continue)
        result = continue_quasi_dro(
            orbit,
            direction=(1.0, 0.0),
            start_amplitudes=(2e-4, 0.0),
            target_amplitudes=(1e-3, 0.0),
            max_members=4,
            n_xy=17,
            n_z=1,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.STAGNATED
        assert result.stop_reason is QuasiDroStopReason.PARAMETER_BOUNDARY
        assert len(result.members) == 1

    def test_iteration_failure_stop_reason_is_distinct(
        self, dro21, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        orbit, dynamics = dro21

        def fake_continue(seed, *args, **kwargs):
            return TorusContinuationResult(
                ConvergenceState.MAX_ITERATIONS,
                FailureCause.MAX_ITERATIONS_REACHED,
                "达到迭代上限",
                (seed,),
            )

        monkeypatch.setattr(quasi_dro_design_module, "continue_invariant_torus", fake_continue)
        result = continue_quasi_dro(
            orbit,
            direction=(1.0, 0.0),
            start_amplitudes=(2e-4, 0.0),
            target_amplitudes=(1e-3, 0.0),
            max_members=4,
            n_xy=17,
            n_z=1,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.MAX_ITERATIONS
        assert result.stop_reason is QuasiDroStopReason.ITERATION_FAILED
        assert len(result.members) == 1

    def test_resonance_stop_reason_is_distinct(
        self, dro21, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        orbit, dynamics = dro21

        def fake_continue(seed, *args, **kwargs):
            return TorusContinuationResult(
                ConvergenceState.FAILED,
                FailureCause.SINGULAR_JACOBIAN,
                "共振带边界",
                (replace(seed, rotation_number=math.pi),),
            )

        monkeypatch.setattr(quasi_dro_design_module, "continue_invariant_torus", fake_continue)
        result = continue_quasi_dro(
            orbit,
            direction=(1.0, 0.0),
            start_amplitudes=(2e-4, 0.0),
            target_amplitudes=(1e-3, 0.0),
            max_members=4,
            n_xy=17,
            n_z=1,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.FAILED
        assert result.stop_reason is QuasiDroStopReason.RESONANCE
        assert len(result.members) == 1
