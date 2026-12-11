"""Lyapunov CR3BP 周期轨道设计的约定。"""

from __future__ import annotations

import numpy as np
import pytest

from e2m2e.algorithm.family import design_lyapunov
from e2m2e.algorithm.orbit_taxonomy import classify_orbit
from e2m2e.integrators import orbit_family_metric_py

pytestmark = pytest.mark.orchestration


def _measured_amplitude_km(orbit) -> float:
    system = orbit.system
    assert system is not None
    du = system.characteristic_length
    assert du is not None
    _, max_y = orbit_family_metric_py(
        float(system.mu),
        "y-amplitude",
        0,
        orbit.states[0],
        float(orbit.period),
        sample_count=1000,
    )
    return float(max_y) * du


def test_design_lyapunov_hits_amplitude_and_closes_planar_orbit() -> None:
    target_km = 12000.0
    orbit = design_lyapunov(1, target_km)

    assert orbit.period is not None
    assert orbit.closure_error is not None
    assert orbit.closure_error < 1e-6
    assert orbit.states[0, 2] == 0.0
    assert orbit.states[0, 5] == 0.0

    system = orbit.system
    assert system is not None
    du = system.characteristic_length
    assert du is not None
    _, max_y = orbit_family_metric_py(
        float(system.mu),
        "y-amplitude",
        0,
        orbit.states[0],
        float(orbit.period),
        sample_count=1000,
    )
    assert abs(float(max_y) * du - target_km) <= 20.0


@pytest.mark.parametrize("target_km", [5000.0, 12000.0, 30000.0, 95000.0])
def test_design_lyapunov_l3_hits_amplitude_across_envelope(target_km: float) -> None:
    """L3 的固定 x_0 延拓覆盖标定包络内的多个振幅点。"""
    orbit = design_lyapunov(3, target_km)

    assert orbit.period is not None
    assert orbit.closure_error is not None
    assert orbit.closure_error <= 1e-8
    # 平凡解在 x_L 处，vy0 为零。L3 延拓不得落回该分支。
    assert abs(float(orbit.states[0, 4])) > 1e-9
    assert np.allclose(orbit.states[:, 2], 0.0, atol=1e-12)
    assert np.allclose(orbit.states[:, 5], 0.0, atol=1e-12)
    assert abs(_measured_amplitude_km(orbit) - target_km) <= 20.0


def test_design_lyapunov_l3_classifies_as_lyapunov_l3() -> None:
    orbit = design_lyapunov(3, 5000.0)
    result = classify_orbit(orbit.states, period=orbit.period)
    assert [label.canonical for label in result.labels] == ["lyapunov_l3"]


def test_design_lyapunov_l3_adjacent_amplitudes_keep_jacobi_continuous() -> None:
    low = design_lyapunov(3, 12000.0)
    high = design_lyapunov(3, 13000.0)
    system = low.system
    assert system is not None
    low_c = float(system.get_jacobi_constant(low.states[0]))
    high_c = float(system.get_jacobi_constant(high.states[0]))
    assert abs(low_c - high_c) <= 0.02


@pytest.mark.parametrize(("point", "period_tu"), [(1, 2.707340), (2, 3.378107)])
def test_design_lyapunov_l1_l2_period_regression(point: int, period_tu: float) -> None:
    """ADR 0067：L3 分支不得改动 L1/L2 的既有周期。"""
    orbit = design_lyapunov(point, 12000.0)
    assert orbit.period == pytest.approx(period_tu, abs=1e-4)
