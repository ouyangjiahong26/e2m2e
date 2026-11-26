"""BCR4BP 方程、变分方程、相对 CR3BP 的退化测试，以及与同一模型惯性参照的等价。"""

from __future__ import annotations

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp

from e2m2e.algorithm.dynamics import BCR4BPDynamics, BCR4BPSystem, CR3BPDynamics, CR3BPSystem
from e2m2e.algorithm.dynamics.potential import pseudo_potential_hessian
from e2m2e.data.constants import Datum

pytestmark = pytest.mark.theory


@pytest.fixture
def sample_state():
    return np.array([1.1202109158830986, 0.0, 0.0, 0.0, -0.46178983697629084, 0.0])


@pytest.fixture
def bcr4bp_dynamics():
    return BCR4BPDynamics(BCR4BPSystem.earth_moon())


@pytest.fixture
def cr3bp_dynamics():
    system = CR3BPSystem(
        mu=Datum.DE421.mu, primary="Earth", secondary="Moon"
    )._with_default_scales()
    return CR3BPDynamics(system)


@pytest.fixture
def zero_sun_dynamics():
    system = BCR4BPSystem.earth_moon()
    system.sun_mass = 0.0
    return BCR4BPDynamics(system)


def test_zero_solar_mass_reduces_bcr4bp_to_cr3bp(zero_sun_dynamics, cr3bp_dynamics, sample_state):
    states = [
        sample_state,
        np.array([0.8, 0.1, 0.05, 0.2, 0.1, -0.03]),
        np.array([-0.5, -0.4, 0.1, 0.0, 0.3, 0.02]),
    ]
    for state in states:
        for time in (0.0, 0.7, 3.3):
            assert_allclose(
                zero_sun_dynamics.equations_of_motion(time, state),
                cr3bp_dynamics.equations_of_motion(time, state),
                atol=1e-14,
            )
            assert_allclose(
                zero_sun_dynamics.compute_jacobian_A(time, state),
                cr3bp_dynamics.compute_jacobian_A(state),
                atol=1e-14,
            )


def test_zero_solar_mass_propagation_matches_cr3bp(zero_sun_dynamics, cr3bp_dynamics, sample_state):
    t_span = (0.0, 1.0)
    t_eval = np.linspace(*t_span, 21)
    bcr4bp = zero_sun_dynamics.propagate(sample_state, t_span, t_eval=t_eval)
    cr3bp = cr3bp_dynamics.propagate(sample_state, t_span, t_eval=t_eval)
    assert_allclose(bcr4bp["states"], cr3bp["states"], atol=1e-9)


def test_bcr4bp_jacobian_matches_finite_difference(bcr4bp_dynamics, sample_state):
    time = 0.7
    jacobian = bcr4bp_dynamics.compute_jacobian_A(time, sample_state)
    epsilon = 1e-7
    for column in range(6):
        plus = sample_state.copy()
        minus = sample_state.copy()
        plus[column] += epsilon
        minus[column] -= epsilon
        finite_difference = (
            bcr4bp_dynamics.equations_of_motion(time, plus)
            - bcr4bp_dynamics.equations_of_motion(time, minus)
        ) / (2.0 * epsilon)
        assert_allclose(jacobian[:, column], finite_difference, rtol=1e-6, atol=1e-8)


def test_solar_jacobian_block_matches_the_solar_acceleration_difference(
    bcr4bp_dynamics, sample_state
):
    time = 1.1
    jacobian = bcr4bp_dynamics.compute_jacobian_A(time, sample_state)
    hessian = pseudo_potential_hessian(Datum.DE421.mu, *sample_state[:3])
    solar_block = jacobian[3:, :3] - hessian
    epsilon = 1e-5

    for column in range(3):
        plus = sample_state[:3].copy()
        minus = sample_state[:3].copy()
        plus[column] += epsilon
        minus[column] -= epsilon
        finite_difference = (
            bcr4bp_dynamics.sun_acceleration(time, plus)
            - bcr4bp_dynamics.sun_acceleration(time, minus)
        ) / (2.0 * epsilon)
        assert_allclose(solar_block[:, column], finite_difference, rtol=1e-6, atol=1e-10)


def test_bcr4bp_is_explicitly_time_dependent(bcr4bp_dynamics, sample_state):
    assert not np.allclose(
        bcr4bp_dynamics.equations_of_motion(0.0, sample_state),
        bcr4bp_dynamics.equations_of_motion(1.0, sample_state),
        atol=1e-10,
    )


def test_bcr4bp_stm_matches_a_small_initial_state_perturbation(bcr4bp_dynamics, sample_state):
    t_span = (0.0, 0.5)
    reference = bcr4bp_dynamics.propagate(sample_state, t_span, with_stm=True)
    delta = 1e-6
    direction = np.array([1.0, -2.0, 1.0, 0.5, -1.0, 2.0])
    direction /= np.linalg.norm(direction)
    perturbed = bcr4bp_dynamics.propagate(sample_state + delta * direction, t_span)

    assert_allclose(
        reference["stm"][-1] @ (delta * direction),
        perturbed["states"][-1] - reference["states"][-1],
        rtol=1e-4,
        atol=1e-9,
    )


def test_bcr4bp_rejects_jacobi_constant(bcr4bp_dynamics, sample_state):
    with pytest.raises(NotImplementedError):
        bcr4bp_dynamics.propagate(sample_state, (0.0, 0.5), with_jacobi=True)
    with pytest.raises(NotImplementedError):
        bcr4bp_dynamics.compute_jacobi_constant(sample_state)


def _rotate_about_z(angle: float) -> np.ndarray:
    """绕 z 轴的旋转矩阵。"""
    cos_angle, sin_angle = np.cos(angle), np.sin(angle)
    return np.array([[cos_angle, -sin_angle, 0.0], [sin_angle, cos_angle, 0.0], [0.0, 0.0, 1.0]])


def _inertial_reference(system: BCR4BPSystem, state: np.ndarray, tau_end: float) -> np.ndarray:
    """同一双圆模型在惯性系积分的末态，换算回会合系。

    地球与月球沿圆轨道绕地月质心运动，角速度为 1，太阳在惯性系的角速度是会合系
    角速度 ``omega_s`` 加 1。航天器受三个天体的引力，并扣除太阳对质心的引力。末态经
    绕 z 轴的反向旋转与科氏速度项换回会合系。参照只用 ``BCR4BPSystem`` 的公开参数，
    是同一物理模型在另一参考系中的表示。
    """
    mu = system.mu
    sun_mass = system.sun_mass
    sun_distance = system.sun_distance
    sun_rate = system.sun_angular_rate + 1.0
    sun_phase0 = system.sun_phase0
    angular_velocity = np.array([0.0, 0.0, 1.0])

    def rhs(tau: float, inertial_state: np.ndarray) -> np.ndarray:
        rotation = _rotate_about_z(tau)
        earth = rotation @ np.array([-mu, 0.0, 0.0])
        moon = rotation @ np.array([1.0 - mu, 0.0, 0.0])
        sun_phase = sun_phase0 + sun_rate * tau
        sun = sun_distance * np.array([np.cos(sun_phase), np.sin(sun_phase), 0.0])
        position = inertial_state[:3]
        acceleration = -(1.0 - mu) * (position - earth) / np.linalg.norm(position - earth) ** 3
        acceleration = acceleration - mu * (position - moon) / np.linalg.norm(position - moon) ** 3
        acceleration = (
            acceleration - sun_mass * (position - sun) / np.linalg.norm(position - sun) ** 3
        )
        acceleration = acceleration + sun_mass * (-sun) / np.linalg.norm(sun) ** 3
        return np.concatenate([inertial_state[3:], acceleration])

    inertial_initial = np.concatenate(
        [state[:3], state[3:] + np.cross(angular_velocity, state[:3])]
    )
    solution = solve_ivp(
        rhs, (0.0, tau_end), inertial_initial, method="DOP853", rtol=1e-12, atol=1e-12
    )
    assert solution.success
    back_rotation = _rotate_about_z(-tau_end)
    position = back_rotation @ solution.y[:3, -1]
    velocity = back_rotation @ solution.y[3:, -1] - np.cross(angular_velocity, position)
    return np.concatenate([position, velocity])


@pytest.mark.parametrize("sun_phase0", [0.0, 1.0, np.pi])
def test_propagation_matches_inertial_reference_of_the_same_model(sun_phase0, sample_state):
    """双圆模型在会合系的传播与同一模型在惯性系的参照等价。"""
    system = BCR4BPSystem.earth_moon(sun_phase0=sun_phase0)
    tau_end = 2.0

    result = BCR4BPDynamics(system).propagate(sample_state, (0.0, tau_end))

    reference = _inertial_reference(system, sample_state, tau_end)
    assert_allclose(result["states"][-1], reference, rtol=0.0, atol=1e-9)
