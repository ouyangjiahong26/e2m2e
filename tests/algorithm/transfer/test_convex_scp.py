"""旋转脉动系同伦序列凸规划求解器验收测试。"""

from __future__ import annotations

import sys

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from e2m2e.algorithm.dynamics.rotating_pulsating import RotatingPulsatingDynamics
from e2m2e.algorithm.transfer.convex_scp import (
    ConvexSCPSolver,
    ConvexSolverUnavailableError,
    HomotopyConfig,
    MinimumDistanceConfig,
    SundmanConfig,
    sundman_time_map,
)
from e2m2e.status import ConvergenceState

pytestmark = pytest.mark.orchestration


def _propagate(model, state0, tau_total, epsilon=1.0):
    def rhs(tau, state):
        return model.rhs(tau, state, epsilon)

    sol = solve_ivp(rhs, (0.0, tau_total), state0, method="DOP853", rtol=1e-11, atol=1e-12)
    assert sol.success
    return sol.y[:, -1]


def _crtbp_problem(tof=0.2, shift=0.01):
    mu = 0.0121505856
    model = RotatingPulsatingDynamics.crtbp(mu=mu)
    initial_state = np.array([0.62, 0.05, 0.02, -0.08, 0.55, 0.03])
    ballistic_final = _propagate(model, initial_state, tof)
    target_state = ballistic_final.copy()
    target_state[3] += shift
    return model, initial_state, target_state, tof


def test_impulsive_scp_converges_on_crtbp_transfer():
    model, initial_state, target_state, tof = _crtbp_problem()
    solver = ConvexSCPSolver(
        model,
        initial_state,
        target_state,
        tof,
        mode="impulsive",
        num_segments=12,
        max_delta_v=0.05,
        max_iterations=20,
        tolerance=1e-5,
        trust_region=0.3,
    )
    result = solver.solve()
    assert result.status is ConvergenceState.CONVERGED, result.message
    assert result.cause.value == "none"
    assert result.trajectory.shape == (13, 6)
    assert result.impulses.shape == (12, 3)
    assert np.all(np.linalg.norm(result.impulses, axis=1) <= 0.05 + 1e-6)
    terminal_error = np.max(np.abs(result.trajectory[-1] - target_state))
    assert terminal_error < 2e-4
    assert result.solver_stats["iterations"] >= 1
    assert np.all(np.diff(result.trajectory_times) > 0.0)
    assert result.trajectory_times[-1] == pytest.approx(tof, rel=1e-6)


def test_impulsive_scp_nodes_are_uniform_without_sundman():
    model, initial_state, target_state, tof = _crtbp_problem()
    solver = ConvexSCPSolver(
        model,
        initial_state,
        target_state,
        tof,
        mode="impulsive",
        num_segments=11,
        max_delta_v=0.05,
        max_iterations=20,
        tolerance=1e-5,
        trust_region=0.3,
    )
    result = solver.solve()
    diffs = np.diff(result.trajectory_times)
    assert np.allclose(diffs, tof / 11.0, rtol=1e-9, atol=1e-12)
    assert result.sundman_mapping is None


def test_low_thrust_scp_converges_and_respects_thrust_and_mass():
    model, initial_state, target_state, tof = _crtbp_problem(tof=0.25, shift=0.008)
    solver = ConvexSCPSolver(
        model,
        initial_state,
        target_state,
        tof,
        mode="low_thrust",
        num_segments=12,
        max_thrust_n=8.0,
        initial_mass_kg=100.0,
        specific_impulse_s=300.0,
        max_iterations=25,
        tolerance=1e-5,
        trust_region=0.3,
    )
    result = solver.solve()
    assert result.status is ConvergenceState.CONVERGED, result.message
    assert result.controls.shape == (13, 4)
    assert result.impulses.shape == (0, 3)
    assert result.final_mass_kg is not None
    assert result.final_mass_kg <= 100.0
    assert result.final_mass_kg > 0.0
    control_norm = np.linalg.norm(result.controls[:-1, :3], axis=1)
    gamma = result.controls[:-1, 3]
    assert np.all(control_norm <= gamma + 1e-6)
    assert np.all(gamma >= -1e-7)
    terminal_error = np.max(np.abs(result.trajectory[-1, :6] - target_state))
    assert terminal_error < 3e-4
    omega = result.trajectory[:, 6]
    assert np.all(np.diff(omega) <= 1e-8)


def test_missing_convex_solver_raises_explicit_error(monkeypatch):
    model, initial_state, target_state, tof = _crtbp_problem()
    monkeypatch.setitem(sys.modules, "cvxpy", None)
    solver = ConvexSCPSolver(
        model,
        initial_state,
        target_state,
        tof,
        mode="impulsive",
        num_segments=6,
        max_delta_v=0.05,
    )
    with pytest.raises(ConvexSolverUnavailableError, match="cvxpy"):
        solver.solve()


def test_invalid_mode_and_missing_engine_rejected():
    model, initial_state, target_state, tof = _crtbp_problem()
    with pytest.raises(ValueError, match="mode"):
        ConvexSCPSolver(model, initial_state, target_state, tof, mode="warp")
    with pytest.raises(ValueError, match="max_thrust_n"):
        ConvexSCPSolver(
            model,
            initial_state,
            target_state,
            tof,
            mode="low_thrust",
            num_segments=4,
        )


def test_fixed_step_homotopy_records_epsilon_steps():
    mu = 0.0121505856
    model = RotatingPulsatingDynamics.bcrfbp(
        mu=mu,
        sun_mass=2.0,
        sun_distance=30.0,
        sun_angular_rate=-0.92,
        sun_phase0=0.2,
    )
    initial_state = np.array([0.62, 0.05, 0.02, -0.08, 0.55, 0.03])
    tof = 0.2
    target_state = _propagate(model, initial_state, tof, epsilon=1.0)
    solver = ConvexSCPSolver(
        model,
        initial_state,
        target_state,
        tof,
        mode="impulsive",
        num_segments=10,
        max_delta_v=0.02,
        homotopy=HomotopyConfig(strategy="fixed", step=0.5, max_steps=10),
        max_iterations=15,
        tolerance=1e-4,
        trust_region=0.4,
    )
    result = solver.solve()
    assert result.status is ConvergenceState.CONVERGED, result.message
    epsilons = [step.epsilon for step in result.homotopy_steps]
    assert len(epsilons) >= 3
    assert epsilons[0] == pytest.approx(0.0)
    assert epsilons[-1] == pytest.approx(1.0)
    assert all(b > a for a, b in zip(epsilons, epsilons[1:], strict=False))
    assert all(step.iterations >= 0 for step in result.homotopy_steps)
    assert result.epsilon_final == pytest.approx(1.0)


def test_sundman_time_map_is_monotonic_and_dense_near_primary():
    model = RotatingPulsatingDynamics.crtbp(mu=0.0121505856)
    tau_uniform = np.linspace(0.0, 1.0, 101)
    x_positions = np.linspace(0.9, -0.1, 101)
    positions = np.column_stack([x_positions, np.zeros(101), np.zeros(101)])
    s_map, tau_map = sundman_time_map(model, tau_uniform, positions, exponent=2.0)
    assert s_map.shape == tau_map.shape
    assert s_map[0] == pytest.approx(0.0)
    assert s_map[-1] == pytest.approx(1.0)
    assert tau_map[0] == pytest.approx(0.0)
    assert tau_map[-1] == pytest.approx(1.0)
    assert np.all(np.diff(s_map) > 0.0)
    assert np.all(np.diff(tau_map) > 0.0)
    spacing = np.diff(tau_map)
    close_index = int(np.argmin(np.abs(x_positions + model.mu)))
    assert spacing[min(close_index, len(spacing) - 1)] < 0.3 * spacing[0]


def test_sundman_enabled_solver_produces_nonuniform_nodes_and_mapping():
    model, initial_state, target_state, tof = _crtbp_problem()
    solver = ConvexSCPSolver(
        model,
        initial_state,
        target_state,
        tof,
        mode="impulsive",
        num_segments=12,
        max_delta_v=0.05,
        sundman=SundmanConfig(enabled=True, exponent=2.0),
        max_iterations=20,
        tolerance=1e-5,
        trust_region=0.3,
    )
    result = solver.solve()
    assert result.status is ConvergenceState.CONVERGED, result.message
    assert result.sundman_mapping is not None
    s_map, tau_map = result.sundman_mapping
    assert s_map.shape == tau_map.shape
    assert np.all(np.diff(s_map) > 0.0)
    assert np.all(np.diff(tau_map) > 0.0)
    diffs = np.diff(result.trajectory_times)
    assert np.all(diffs > 0.0)
    assert not np.allclose(diffs, diffs[0], rtol=1e-3)
    assert result.trajectory_times[-1] == pytest.approx(tof, rel=1e-6)


def test_minimum_distance_constraint_is_enforced():
    mu = 0.0121505856
    model = RotatingPulsatingDynamics.crtbp(mu=mu)
    tof = 0.3
    initial_state = np.array([1.10, 0.0, 0.0, -0.4, 0.4, 0.0])
    target_state = _propagate(model, initial_state, tof)
    radius = 0.09
    solver = ConvexSCPSolver(
        model,
        initial_state,
        target_state,
        tof,
        mode="impulsive",
        num_segments=30,
        max_delta_v=0.05,
        min_distance=MinimumDistanceConfig(radius=radius, bodies=("secondary",)),
        max_iterations=30,
        tolerance=1e-4,
        trust_region=0.5,
    )
    result = solver.solve()
    assert result.status is ConvergenceState.CONVERGED, result.message
    secondary_position = np.array([1.0 - mu, 0.0, 0.0])
    distances = np.linalg.norm(result.trajectory[1:-1, :3] - secondary_position, axis=1)
    assert np.min(distances) >= radius - 1e-3
    assert result.min_distance_margin is not None
    assert result.min_distance_margin >= -1e-3
    assert np.max(np.linalg.norm(result.impulses, axis=1)) > 0.0


def test_dynamic_resolution_homotopy_reaches_full_fidelity():
    mu = 0.0121505856
    model = RotatingPulsatingDynamics.bcrfbp(
        mu=mu,
        sun_mass=2.0,
        sun_distance=30.0,
        sun_angular_rate=-0.92,
        sun_phase0=0.2,
    )
    initial_state = np.array([0.62, 0.05, 0.02, -0.08, 0.55, 0.03])
    tof = 0.2
    target_state = _propagate(model, initial_state, tof, epsilon=1.0)
    solver = ConvexSCPSolver(
        model,
        initial_state,
        target_state,
        tof,
        mode="impulsive",
        num_segments=10,
        max_delta_v=0.02,
        homotopy=HomotopyConfig(
            strategy="dynamic_resolution",
            step=0.4,
            tolerance_guess=1e-2,
            max_steps=15,
        ),
        max_iterations=15,
        tolerance=1e-4,
        trust_region=0.4,
    )
    result = solver.solve()
    assert result.status is ConvergenceState.CONVERGED, result.message
    assert result.epsilon_final == pytest.approx(1.0)
    assert result.homotopy_steps[-1].converged
    assert result.homotopy_steps[0].epsilon == pytest.approx(0.0)


def test_missing_clarabel_raises_explicit_error(monkeypatch):
    model, initial_state, target_state, tof = _crtbp_problem()
    monkeypatch.setitem(sys.modules, "clarabel", None)
    solver = ConvexSCPSolver(
        model,
        initial_state,
        target_state,
        tof,
        mode="impulsive",
        num_segments=6,
        max_delta_v=0.05,
    )
    with pytest.raises(ConvexSolverUnavailableError, match="clarabel"):
        solver.solve()


def test_unreachable_minimum_distance_does_not_report_success():
    mu = 0.0121505856
    model = RotatingPulsatingDynamics.crtbp(mu=mu)
    tof = 0.2
    initial_state = np.array([1.10, 0.0, 0.0, -0.4, 0.4, 0.0])
    target_state = _propagate(model, initial_state, tof)
    solver = ConvexSCPSolver(
        model,
        initial_state,
        target_state,
        tof,
        mode="impulsive",
        num_segments=10,
        max_delta_v=0.01,
        min_distance=MinimumDistanceConfig(radius=1.0, bodies=("secondary",)),
        max_iterations=8,
        tolerance=1e-4,
        trust_region=0.5,
    )
    result = solver.solve()
    assert result.status is not ConvergenceState.CONVERGED
    assert result.cause.value != "none"


@pytest.mark.spice
def test_ephemeris_rpnbp_homotopy_converges(spice_manager, reference_epoch):
    duration_s = 2.0 * 86400.0
    model = RotatingPulsatingDynamics.from_ephemeris(
        spice=spice_manager,
        epoch_et=spice_manager.utc_to_et(reference_epoch),
        duration_s=duration_s,
        primary="EARTH",
        secondary="MOON",
        perturbers=["SUN"],
        n_grid=81,
    )
    tof = model.nondimensional_duration()
    initial_state = np.array([0.62, 0.05, 0.02, -0.08, 0.55, 0.03])
    target_state = _propagate(model, initial_state, tof, epsilon=1.0)
    solver = ConvexSCPSolver(
        model,
        initial_state,
        target_state,
        tof,
        mode="impulsive",
        num_segments=8,
        max_delta_v=0.05,
        homotopy=HomotopyConfig(strategy="fixed", step=0.5, max_steps=10),
        max_iterations=15,
        tolerance=5e-4,
        trust_region=0.5,
    )
    result = solver.solve()
    assert result.status is ConvergenceState.CONVERGED, result.message
    assert result.epsilon_final == pytest.approx(1.0)
    assert result.trajectory.shape == (9, 6)
    assert result.physical_times_s[0] == pytest.approx(0.0)
    assert result.physical_times_s[-1] == pytest.approx(duration_s, rel=1e-5)
