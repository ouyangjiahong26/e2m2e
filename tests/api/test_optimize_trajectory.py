"""optimize_trajectory 公开任务与模型验收测试。"""

from __future__ import annotations

import sys

import numpy as np
import pytest
from pydantic import ValidationError
from scipy.integrate import solve_ivp

from e2m2e.algorithm.dynamics.rotating_pulsating import RotatingPulsatingDynamics
from e2m2e.api import (
    OrbitError,
    default_tool_providers,
    optimize_trajectory,
    tool_inventory,
)
from e2m2e.api.models import (
    TrajectoryOptimizationRequest,
    TrajectoryOptimizationResponse,
)
from e2m2e.status import ConvergenceState

pytestmark = pytest.mark.interface


def _sample_problem():
    model = RotatingPulsatingDynamics.crtbp(mu=0.0121505856)
    initial_state = np.array([0.62, 0.05, 0.02, -0.08, 0.55, 0.03])
    tof = 0.2
    sol = solve_ivp(
        lambda tau, state: model.rhs(tau, state),
        (0.0, tof),
        initial_state,
        method="DOP853",
        rtol=1e-10,
        atol=1e-11,
    )
    target_state = sol.y[:, -1].copy()
    target_state[3] += 0.01
    return initial_state, target_state, tof


def test_impulsive_request_requires_max_delta_v():
    with pytest.raises(ValidationError, match="max_delta_v"):
        TrajectoryOptimizationRequest(
            mode="impulsive",
            dynamics_model="crtbp",
            mu=0.0121505856,
            initial_state=[0.6, 0.0, 0.0, 0.0, 0.5, 0.0],
            target_state=[0.6, 0.0, 0.0, 0.0, 0.5, 0.0],
            time_of_flight=0.1,
        )


def test_low_thrust_request_requires_engine_fields():
    with pytest.raises(ValidationError, match="max_thrust_n"):
        TrajectoryOptimizationRequest(
            mode="low_thrust",
            dynamics_model="crtbp",
            mu=0.0121505856,
            initial_state=[0.6, 0.0, 0.0, 0.0, 0.5, 0.0],
            target_state=[0.6, 0.0, 0.0, 0.0, 0.5, 0.0],
            time_of_flight=0.1,
        )


def test_optimize_trajectory_crtbp_impulsive_returns_response():
    initial_state, target_state, tof = _sample_problem()
    request = TrajectoryOptimizationRequest(
        mode="impulsive",
        dynamics_model="crtbp",
        mu=0.0121505856,
        initial_state=initial_state.tolist(),
        target_state=target_state.tolist(),
        time_of_flight=tof,
        num_segments=10,
        max_delta_v=0.05,
        max_iterations=15,
        tolerance=1e-4,
        trust_region=0.3,
    )
    response = optimize_trajectory(request)
    assert isinstance(response, TrajectoryOptimizationResponse)
    assert response.status is ConvergenceState.CONVERGED, response.message
    assert response.mode == "impulsive"
    assert response.dynamics_model == "crtbp"
    assert len(response.trajectory) == 11
    assert len(response.trajectory[0]) == 6
    assert len(response.impulses) == 10
    assert len(response.trajectory_times) == 11
    assert len(response.physical_times_s) == 11
    assert response.final_mass_kg is None
    assert len(response.homotopy_steps) >= 1
    assert np.max(np.abs(np.asarray(response.trajectory[-1]) - target_state)) < 1e-3


def test_optimize_trajectory_registered_in_tool_inventory():
    inventory = {info.name: info for info in tool_inventory(default_tool_providers())}
    assert "optimize_trajectory" in inventory
    info = inventory["optimize_trajectory"]
    assert info.mcp_exposed
    assert info.request_model is TrajectoryOptimizationRequest
    assert not info.long_running


def test_missing_convex_solver_maps_to_orbit_error(monkeypatch):
    initial_state, target_state, tof = _sample_problem()
    request = TrajectoryOptimizationRequest(
        mode="impulsive",
        dynamics_model="crtbp",
        mu=0.0121505856,
        initial_state=initial_state.tolist(),
        target_state=target_state.tolist(),
        time_of_flight=tof,
        num_segments=6,
        max_delta_v=0.05,
    )
    monkeypatch.setitem(sys.modules, "cvxpy", None)
    with pytest.raises(OrbitError) as error_info:
        optimize_trajectory(request)
    assert error_info.value.code == "CONVEX_SOLVER_UNAVAILABLE"
    assert error_info.value.details["error_type"] == "ConvexSolverUnavailableError"
