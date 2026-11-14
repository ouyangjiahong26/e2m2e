"""Lissajous 族生成：共线路径保持原样，L4/L5 走三模态有界性验证（ADR 0074）。"""

from __future__ import annotations

import numpy as np
import pytest

from e2m2e.algorithm.family import design_lissajous_family
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.orchestration


@pytest.mark.parametrize("point", [4, 5])
def test_triangular_family_fixes_out_of_plane_amplitude(point):
    result = design_lissajous_family(point, 20_000.0, 7_500.0, 0.01, 0.55, n_orbits=4)
    assert result.status is ConvergenceState.CONVERGED
    assert result.cause is FailureCause.NONE
    assert result.generated_members == 4
    family = result.family
    assert family.is_quasi_periodic
    assert family.metadata["boundedness"] == "nonlinear-propagation"
    frequencies = family.metadata["mode_frequencies_rad_per_tu"]
    assert frequencies["short_period"] == pytest.approx(0.954500858, abs=1e-8)
    assert frequencies["long_period"] == pytest.approx(0.298208170, abs=1e-8)
    assert frequencies["vertical"] == pytest.approx(1.0)
    nominal_period = 2.0 * np.pi / frequencies["short_period"]
    for index, orbit in enumerate(family.orbits):
        fraction = (index + 1) / 4.0
        assert orbit.parameters["amplitude_in_km"] == pytest.approx(fraction * 20_000.0)
        assert orbit.parameters["amplitude_out_km"] == pytest.approx(7_500.0)
        assert orbit.parameters["sampling_fraction"] == pytest.approx(fraction)
        assert orbit.period == pytest.approx(nominal_period)
        assert orbit.is_periodic is False
        assert orbit.closure_error is None
        assert orbit.states.shape == (180, 6)
        assert np.isfinite(orbit.states).all()
        # 有界性指标：最大偏离不超过 1.5 倍线性振幅和，Jacobi 漂移可忽略
        assert orbit.parameters["max_displacement_km"] <= 1.5 * (fraction * 20_000.0 + 7_500.0)
        assert orbit.parameters["jacobi_drift"] < 1e-9


def test_triangular_family_reports_boundedness_soft_failure():
    """包络外的面内振幅：成员未通过有界性验证，以状态三元组软失败。"""
    result = design_lissajous_family(4, 200_000.0, 7_500.0, 0.01, 0.55, n_orbits=3)
    assert result.status is ConvergenceState.INFEASIBLE
    assert result.cause is FailureCause.CONSTRAINT_VIOLATION
    assert result.generated_members == 0
    assert "有界性" in result.message
    assert result.family.metadata["mode_frequencies_rad_per_tu"]["vertical"] == pytest.approx(1.0)


def test_collinear_family_keeps_amplitude_scaling():
    result = design_lissajous_family(2, 2400.0, 7200.0, 0.01, 0.55, n_orbits=3)
    assert result.status is ConvergenceState.CONVERGED
    assert result.generated_members == 3
    assert "mode_frequencies_rad_per_tu" not in result.family.metadata
    for index, orbit in enumerate(result.family.orbits):
        fraction = (index + 1) / 3.0
        assert orbit.parameters["amplitude_in_km"] == pytest.approx(fraction * 2400.0)
        assert orbit.parameters["amplitude_out_km"] == pytest.approx(fraction * 7200.0)


def test_lissajous_rejects_point_outside_range():
    with pytest.raises(ValueError, match="libration_point"):
        design_lissajous_family(6, 1000.0, 2000.0, 0.0, 0.0)
