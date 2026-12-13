"""ERTBP 方程、变分方程、相对 CR3BP 的退化、周期强迫与惯性参照的等价测试。"""

from __future__ import annotations

import itertools

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp

from e2m2e.algorithm.dynamics import (
    CR3BPDynamics,
    CR3BPSystem,
    ERTBPDynamics,
    ERTBPSystem,
)
from e2m2e.data.constants import Datum

pytestmark = pytest.mark.theory

MU = Datum.DE421.mu


@pytest.fixture
def sample_state():
    return np.array([1.1202109158830986, 0.0, 0.0, 0.0, -0.46178983697629084, 0.0])


@pytest.fixture
def circular_dynamics():
    system = CR3BPSystem(mu=MU, primary="Earth", secondary="Moon")._with_default_scales()
    return CR3BPDynamics(system)


@pytest.fixture
def elliptic_dynamics():
    return ERTBPDynamics(ERTBPSystem.earth_moon(eccentricity=0.08))


def test_zero_eccentricity_reduces_to_cr3bp(circular_dynamics, sample_state):
    system = ERTBPSystem.earth_moon(eccentricity=0.0)
    dynamics = ERTBPDynamics(system)
    states = [
        sample_state,
        np.array([0.8, 0.1, 0.05, 0.2, 0.1, -0.03]),
        np.array([-0.5, -0.4, 0.1, 0.0, 0.3, 0.02]),
    ]
    for state in states:
        for time in (0.0, 0.7, 3.3):
            assert_allclose(
                dynamics.equations_of_motion(time, state),
                circular_dynamics.equations_of_motion(time, state),
                atol=1e-14,
            )
            assert_allclose(
                dynamics.compute_jacobian_A(time, state),
                circular_dynamics.compute_jacobian_A(state),
                atol=1e-14,
            )

    t_span = (0.0, 1.0)
    t_eval = np.linspace(*t_span, 21)
    elliptic = dynamics.propagate(sample_state, t_span, t_eval=t_eval)
    circular = circular_dynamics.propagate(sample_state, t_span, t_eval=t_eval)
    assert_allclose(elliptic["states"], circular["states"], atol=1e-9)


def test_equations_are_time_periodic_with_the_lunar_period(elliptic_dynamics, sample_state):
    for time in (0.0, 0.9, 2.4):
        assert_allclose(
            elliptic_dynamics.equations_of_motion(time, sample_state),
            elliptic_dynamics.equations_of_motion(time + 2.0 * np.pi, sample_state),
            rtol=1e-12,
            atol=1e-13,
        )

    assert not np.allclose(
        elliptic_dynamics.equations_of_motion(0.0, sample_state),
        elliptic_dynamics.equations_of_motion(1.0, sample_state),
        atol=1e-8,
    )


def test_jacobian_matches_finite_difference(elliptic_dynamics, sample_state):
    time = 0.7
    jacobian = elliptic_dynamics.compute_jacobian_A(time, sample_state)
    epsilon = 1e-7
    for column in range(6):
        plus = sample_state.copy()
        minus = sample_state.copy()
        plus[column] += epsilon
        minus[column] -= epsilon
        finite_difference = (
            elliptic_dynamics.equations_of_motion(time, plus)
            - elliptic_dynamics.equations_of_motion(time, minus)
        ) / (2.0 * epsilon)
        assert_allclose(jacobian[:, column], finite_difference, rtol=1e-6, atol=1e-8)


def test_stm_matches_a_small_initial_state_perturbation(elliptic_dynamics, sample_state):
    t_span = (0.0, 0.5)
    reference = elliptic_dynamics.propagate(sample_state, t_span, with_stm=True)
    delta = 1e-6
    direction = np.array([1.0, -2.0, 1.0, 0.5, -1.0, 2.0])
    direction /= np.linalg.norm(direction)
    perturbed = elliptic_dynamics.propagate(sample_state + delta * direction, t_span)

    assert_allclose(
        reference["stm"][-1] @ (delta * direction),
        perturbed["states"][-1] - reference["states"][-1],
        rtol=1e-4,
        atol=1e-9,
    )


def test_jacobi_constant_is_not_available(elliptic_dynamics, sample_state):
    with pytest.raises(NotImplementedError):
        elliptic_dynamics.propagate(sample_state, (0.0, 0.5), with_jacobi=True)
    with pytest.raises(NotImplementedError):
        elliptic_dynamics.compute_jacobi_constant(sample_state)


def test_collision_detection_is_rejected_because_the_primaries_move(
    elliptic_dynamics, sample_state
):
    """基类的碰撞面按 CR3BP 的固定中心构造，椭圆档主星沿径向移动，注入半径后也须拒绝。"""
    elliptic_dynamics.system.primary_radius_km = 6378.1366

    with pytest.raises(ValueError, match="径向移动"):
        elliptic_dynamics.propagate(
            sample_state, (0.0, 0.5), collision_detection=True, backend="scipy"
        )


def _rotate_about_z(angle: float) -> np.ndarray:
    """绕 z 轴的旋转矩阵。"""
    cos_angle, sin_angle = np.cos(angle), np.sin(angle)
    return np.array([[cos_angle, -sin_angle, 0.0], [sin_angle, cos_angle, 0.0], [0.0, 0.0, 1.0]])


def _relative_orbit_vector(system: ERTBPSystem, time: float) -> tuple[np.ndarray, np.ndarray]:
    """同一椭圆轨道相对位置与相对速度（惯性方向，近日点沿 x 轴）。"""
    phase = system.phase_state(time)
    rotation = _rotate_about_z(phase.true_anomaly)
    radial = rotation @ np.array([1.0, 0.0, 0.0])
    tangential = rotation @ np.array([0.0, 1.0, 0.0])
    position = phase.relative_distance * radial
    velocity = (
        phase.relative_distance_rate * radial
        + (phase.relative_distance * phase.angular_rate) * tangential
    )
    return position, velocity


def _inertial_reference(system: ERTBPSystem, state: np.ndarray, t_end: float) -> np.ndarray:
    """同一椭圆模型在惯性系积分的末态，换算回会合系。

    两主星按开普勒椭圆绕地月质心运动，航天器只受两主星引力。末态经绕 z 轴的
    反向旋转与科氏速度项换回会合系。参照只用系统给出的相位量，不调用 ERTBP 的
    运动方程。
    """
    mu = system.mu

    def rhs(time: float, inertial_state: np.ndarray) -> np.ndarray:
        relative, relative_rate = _relative_orbit_vector(system, time)
        primary = -mu * relative
        secondary = (1.0 - mu) * relative
        position = inertial_state[:3]
        acceleration = -mu * (position - secondary) / np.linalg.norm(position - secondary) ** 3
        primary_offset = position - primary
        acceleration = (
            acceleration - (1.0 - mu) * primary_offset / np.linalg.norm(primary_offset) ** 3
        )
        return np.concatenate([inertial_state[3:], acceleration])

    phase0 = system.phase_state(0.0)
    rotation = _rotate_about_z(phase0.true_anomaly)
    angular_velocity = np.array([0.0, 0.0, phase0.angular_rate])
    inertial_initial = np.concatenate(
        [
            rotation @ state[:3],
            rotation @ (state[3:] + np.cross(angular_velocity, state[:3])),
        ]
    )

    solution = solve_ivp(
        rhs, (0.0, t_end), inertial_initial, method="DOP853", rtol=1e-12, atol=1e-12
    )
    assert solution.success

    phase = system.phase_state(t_end)
    back_rotation = _rotate_about_z(-phase.true_anomaly)
    position = back_rotation @ solution.y[:3, -1]
    velocity = back_rotation @ solution.y[3:, -1] - np.cross(
        np.array([0.0, 0.0, phase.angular_rate]), position
    )
    return np.concatenate([position, velocity])


@pytest.mark.parametrize("eccentricity", [0.05, 0.2])
@pytest.mark.parametrize("mean_anomaly0", [0.0, 1.0])
def test_propagation_matches_inertial_reference_of_the_same_model(
    eccentricity, mean_anomaly0, sample_state
):
    """椭圆模型在会合系的传播与同一模型在惯性系的参照等价。"""
    system = ERTBPSystem.earth_moon(eccentricity=eccentricity, mean_anomaly0=mean_anomaly0)
    t_end = 2.0

    result = ERTBPDynamics(system).propagate(sample_state, (0.0, t_end))

    reference = _inertial_reference(system, sample_state, t_end)
    assert_allclose(result["states"][-1], reference, rtol=0.0, atol=1e-9)


def test_eccentricity_scan_shows_a_forced_response(sample_state):
    """偏心率作为显式参数可扫描，强迫响应在一阶上随偏心率线性增长。"""
    t_span = (0.0, 2.0 * np.pi)
    deviations = {}
    for eccentricity in (0.0, 1e-4, 2e-4, 1e-3, 1e-2):
        system = ERTBPSystem.earth_moon(eccentricity=eccentricity)
        dynamics = ERTBPDynamics(system)
        dynamics.rtol = 1e-13
        dynamics.atol = 1e-13
        dynamics.max_step = 0.01
        terminal = dynamics.propagate(sample_state, t_span)["states"][-1]
        deviations[eccentricity] = terminal

    reference = deviations[0.0]
    norms = {e: float(np.linalg.norm(state - reference)) for e, state in deviations.items()}

    assert norms[0.0] == 0.0
    ordered = [norms[e] for e in (1e-4, 2e-4, 1e-3, 1e-2)]
    assert all(later > earlier for earlier, later in itertools.pairwise(ordered))
    assert norms[2e-4] / norms[1e-4] == pytest.approx(2.0, rel=2e-2)
