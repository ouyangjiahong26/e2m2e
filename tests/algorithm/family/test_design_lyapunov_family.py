"""Lyapunov 族生成的约定（issue #860）。

族生成是纯 CR3BP：成员为平面、x 轴对称的周期轨道，振幅为一个周期内
``max|y|``（km）。这里从公开入口观察行为，振幅用度量接口从状态复算，
不复用实现上报的成员参数，并与 ``design_lyapunov`` 单轨入口交叉核对。
"""

from __future__ import annotations

import pytest

from e2m2e.algorithm.family import design_lyapunov, design_lyapunov_family
from e2m2e.algorithm.orbit_taxonomy import classify_orbit
from e2m2e.integrators import orbit_family_metric_py
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.orchestration


def _amplitude_km(orbit) -> float:
    system = orbit.system
    assert system is not None
    du = system.characteristic_length
    assert du is not None
    _, maximum = orbit_family_metric_py(
        float(system.mu),
        "y-amplitude",
        0,
        orbit.states[0],
        float(orbit.period),
        sample_count=1000,
    )
    return float(maximum) * du


def test_lyapunov_family_covers_window_with_planar_closed_members() -> None:
    result = design_lyapunov_family(
        1,
        12000.0,
        30000.0,
        n_orbits=5,
        continuation_direction="increase-amplitude",
    )

    assert result.status is ConvergenceState.CONVERGED
    assert result.cause is FailureCause.NONE
    assert result.family.family_type == "lyapunov"
    assert 4 <= result.generated_members <= 5

    amplitudes = [_amplitude_km(orbit) for orbit in result.family.orbits]
    assert amplitudes == sorted(amplitudes)
    # 窗口跨种子振幅：两侧都有成员，不能只收集种子以上或以下
    assert min(amplitudes) < 14500.0
    assert max(amplitudes) > 16000.0
    periods = [orbit.period for orbit in result.family.orbits]
    assert periods == sorted(periods)
    jacobis = [orbit.system.get_jacobi_constant(orbit.states[0]) for orbit in result.family.orbits]
    for previous, current in zip(jacobis, jacobis[1:], strict=False):
        assert abs(current - previous) <= 0.02
    for orbit, amplitude in zip(result.family.orbits, amplitudes, strict=True):
        assert 12000.0 - 20.0 <= amplitude <= 30000.0 + 20.0
        assert orbit.period is not None
        assert orbit.closure_error is not None and orbit.closure_error <= 1e-8
        state = orbit.states[0]
        assert state[2] == 0.0 and state[5] == 0.0
        assert state[1] == 0.0 and state[3] == 0.0
        assert abs(state[4]) > 1e-6


@pytest.mark.parametrize(("point", "max_amplitude_km"), [(1, 40000.0), (2, 50000.0)])
def test_lyapunov_family_default_window_converges(point, max_amplitude_km) -> None:
    result = design_lyapunov_family(point, 5000.0, max_amplitude_km, n_orbits=10)

    assert result.status is ConvergenceState.CONVERGED
    assert result.cause is FailureCause.NONE
    assert result.generated_members == 10
    amplitudes = [_amplitude_km(orbit) for orbit in result.family.orbits]
    assert amplitudes == sorted(amplitudes)
    assert min(amplitudes) < 8000.0
    assert max(amplitudes) > 0.85 * max_amplitude_km
    for orbit in result.family.orbits:
        assert orbit.closure_error is not None and orbit.closure_error <= 1e-8


def test_lyapunov_family_matches_single_orbit_design() -> None:
    result = design_lyapunov_family(2, 12000.0, 24000.0, n_orbits=4)
    assert result.status is ConvergenceState.CONVERGED
    assert len(result.family.orbits) >= 3

    for member in result.family.orbits[:3]:
        amplitude = _amplitude_km(member)
        single = design_lyapunov(2, amplitude)
        assert abs(_amplitude_km(single) - amplitude) <= 20.0
        assert single.period is not None and member.period is not None
        assert abs(single.period / member.period - 1.0) <= 1e-3


def test_lyapunov_family_direction_does_not_change_member_set() -> None:
    increased = design_lyapunov_family(1, 10000.0, 20000.0, n_orbits=4)
    decreased = design_lyapunov_family(
        1, 10000.0, 20000.0, n_orbits=4, continuation_direction="decrease-amplitude"
    )

    assert increased.status is ConvergenceState.CONVERGED
    assert decreased.status is ConvergenceState.CONVERGED
    increased_amplitudes = [_amplitude_km(orbit) for orbit in increased.family.orbits]
    decreased_amplitudes = [_amplitude_km(orbit) for orbit in decreased.family.orbits]
    assert increased_amplitudes == pytest.approx(decreased_amplitudes, abs=1.0)


def test_lyapunov_family_stagnation_keeps_partial_members() -> None:
    # 窗口下端低于族行走可分辨范围：保留已收集成员与可查的停滞结局
    result = design_lyapunov_family(1, 10.0, 5000.0, n_orbits=5)

    assert result.status is ConvergenceState.STAGNATED
    assert result.cause is FailureCause.STAGNATION_DETECTED
    assert result.generated_members == 5
    amplitudes = [_amplitude_km(orbit) for orbit in result.family.orbits]
    assert amplitudes == sorted(amplitudes)
    for amplitude in amplitudes:
        assert 10.0 - 20.0 <= amplitude <= 5000.0 + 20.0


def test_lyapunov_family_unreachable_window_is_checkable_soft_failure() -> None:
    # 10 到 20 km 低于族行走可分辨的下端：不抛异常，返回可查的软失败
    result = design_lyapunov_family(1, 10.0, 20.0, n_orbits=3)

    assert result.status is ConvergenceState.INFEASIBLE
    assert result.cause is FailureCause.CONSTRAINT_VIOLATION
    assert result.generated_members == 0
    assert len(result.family) == 0


def test_lyapunov_family_l3_covers_window_and_classifies() -> None:
    result = design_lyapunov_family(3, 12000.0, 30000.0, n_orbits=5)

    assert result.status is ConvergenceState.CONVERGED
    assert result.cause is FailureCause.NONE
    assert result.family.family_type == "lyapunov"
    assert result.generated_members == 5

    amplitudes = [_amplitude_km(orbit) for orbit in result.family.orbits]
    assert amplitudes == sorted(amplitudes)
    assert min(amplitudes) < 16000.0
    assert max(amplitudes) > 27000.0
    jacobis = [orbit.system.get_jacobi_constant(orbit.states[0]) for orbit in result.family.orbits]
    for previous, current in zip(jacobis, jacobis[1:], strict=False):
        assert abs(current - previous) <= 0.02
    for orbit in result.family.orbits:
        assert 12000.0 - 20.0 <= _amplitude_km(orbit) <= 30000.0 + 20.0
        assert orbit.period is not None
        assert orbit.closure_error is not None and orbit.closure_error <= 1e-8
        state = orbit.states[0]
        assert state[2] == 0.0 and state[5] == 0.0
        assert abs(state[4]) > 1e-6
        labels = classify_orbit(orbit.states, period=orbit.period).labels
        assert [label.canonical for label in labels] == ["lyapunov_l3"]


def test_lyapunov_family_l3_default_window_converges() -> None:
    result = design_lyapunov_family(3, 5000.0, 40000.0, n_orbits=10)

    assert result.status is ConvergenceState.CONVERGED
    assert result.cause is FailureCause.NONE
    assert result.generated_members == 10
    amplitudes = [_amplitude_km(orbit) for orbit in result.family.orbits]
    assert amplitudes == sorted(amplitudes)
    assert min(amplitudes) < 8000.0
    assert max(amplitudes) > 0.85 * 40000.0
    for orbit in result.family.orbits:
        assert orbit.closure_error is not None and orbit.closure_error <= 1e-8


def test_lyapunov_family_l3_matches_single_orbit_design() -> None:
    result = design_lyapunov_family(3, 12000.0, 24000.0, n_orbits=4)
    assert result.status is ConvergenceState.CONVERGED
    assert len(result.family.orbits) >= 3

    for member in result.family.orbits[:3]:
        amplitude = _amplitude_km(member)
        single = design_lyapunov(3, amplitude)
        assert abs(_amplitude_km(single) - amplitude) <= 20.0
        assert single.period is not None and member.period is not None
        assert abs(single.period / member.period - 1.0) <= 1e-3


def test_lyapunov_family_l3_far_window_covers_envelope() -> None:
    # 远窗口需要足够的行程步数预算，不能受窗口宽度预算的限制。
    result = design_lyapunov_family(3, 150000.0, 200000.0, n_orbits=50)

    assert result.status is ConvergenceState.CONVERGED
    assert result.cause is FailureCause.NONE
    # 采样相位可能让成员数比预算少一条，覆盖要求由振幅两端保证。
    assert result.generated_members >= 45
    amplitudes = [_amplitude_km(orbit) for orbit in result.family.orbits]
    assert amplitudes == sorted(amplitudes)
    # 窗口两端由越过边界的行程成员确认覆盖，窗口内末成员可差一个采样步。
    assert 150000.0 - 20.0 <= min(amplitudes) < 150000.0 + 1100.0
    assert 200000.0 - 1100.0 <= max(amplitudes) <= 200000.0 + 20.0
    assert max(amplitudes) > 190000.0
