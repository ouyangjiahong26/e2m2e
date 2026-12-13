"""QBCP 方程、变分方程、零偏心率退化，以及与同一模型非旋转参照系的等价测试。"""

from __future__ import annotations

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp

from e2m2e.algorithm.dynamics import BCR4BPDynamics, BCR4BPSystem, QBCPDynamics, QBCPSystem
from e2m2e.algorithm.dynamics.potential import pseudo_potential_hessian
from e2m2e.data.constants import PRIMER_SUN_ECC, Datum
from e2m2e.data.templates.enums import LibrationPoint

pytestmark = pytest.mark.theory


@pytest.fixture
def sample_state():
    return np.array([1.1202109158830986, 0.0, 0.0, 0.0, -0.46178983697629084, 0.0])


@pytest.fixture
def qbcp_dynamics():
    return QBCPDynamics(QBCPSystem.earth_moon())


def _rotate_about_z(angle: float) -> np.ndarray:
    cos_angle, sin_angle = np.cos(angle), np.sin(angle)
    return np.array([[cos_angle, -sin_angle, 0.0], [sin_angle, cos_angle, 0.0], [0.0, 0.0, 1.0]])


def _bicircular_counterpart(system: QBCPSystem) -> BCR4BPDynamics:
    """与 QBCP 零偏心率极限逐项对应的 BCR4BP 动力学。"""
    counterpart = BCR4BPSystem(
        mu=system.mu,
        primary=system.primary_body,
        secondary=system.secondary_body,
        sun_mass=system.sun_mass,
        sun_distance=system.sun_semi_major_axis,
        sun_angular_rate=system.sun_mean_motion - 1.0,
        sun_phase0=system.sun_perihelion_angle0 + system.sun_mean_anomaly0,
    )
    counterpart.set_characteristic_scales(
        distance=system.characteristic_length, period=system.orbital_period
    )
    return BCR4BPDynamics(counterpart)


def _eccentric_anomaly_by_bisection(mean_anomaly: float, eccentricity: float) -> float:
    """用二分法解开普勒方程，与被测实现的牛顿迭代相互独立。"""
    low, high = mean_anomaly - eccentricity, mean_anomaly + eccentricity
    for _ in range(200):
        middle = 0.5 * (low + high)
        if middle - eccentricity * np.sin(middle) < mean_anomaly:
            low = middle
        else:
            high = middle
    return 0.5 * (low + high)


def _non_rotating_reference(system: QBCPSystem, state: np.ndarray, tau_end: float) -> np.ndarray:
    """同一模型在不随会合系旋转的地月质心系里积分的末态，换算回会合系。

    地球与月球沿圆轨道绕地月质心运动，角速度为 1。太阳绕地月质心作开普勒椭圆，
    位置由开普勒方程的二分解独立给出，不调用 QBCP 的太阳位置查询。航天器受三个
    天体的引力，并扣除太阳对质心的引力。末态经绕 z 轴的反向旋转与科氏速度项换回
    会合系。
    """
    mu = system.mu
    sun_mass = system.sun_mass
    semi_major_axis = system.sun_semi_major_axis
    eccentricity = system.sun_eccentricity
    mean_motion = system.sun_mean_motion
    perihelion_angle0 = system.sun_perihelion_angle0
    mean_anomaly0 = system.sun_mean_anomaly0
    angular_velocity = np.array([0.0, 0.0, 1.0])

    def rhs(tau: float, non_rotating_state: np.ndarray) -> np.ndarray:
        rotation = _rotate_about_z(tau)
        earth = rotation @ np.array([-mu, 0.0, 0.0])
        moon = rotation @ np.array([1.0 - mu, 0.0, 0.0])
        eccentric_anomaly = _eccentric_anomaly_by_bisection(
            mean_anomaly0 + mean_motion * tau, eccentricity
        )
        sun = _rotate_about_z(perihelion_angle0) @ np.array(
            [
                semi_major_axis * (np.cos(eccentric_anomaly) - eccentricity),
                semi_major_axis * np.sqrt(1.0 - eccentricity**2) * np.sin(eccentric_anomaly),
                0.0,
            ]
        )
        position = non_rotating_state[:3]
        acceleration = -(1.0 - mu) * (position - earth) / np.linalg.norm(position - earth) ** 3
        acceleration = acceleration - mu * (position - moon) / np.linalg.norm(position - moon) ** 3
        acceleration = (
            acceleration - sun_mass * (position - sun) / np.linalg.norm(position - sun) ** 3
        )
        acceleration = acceleration + sun_mass * (-sun) / np.linalg.norm(sun) ** 3
        return np.concatenate([non_rotating_state[3:], acceleration])

    non_rotating_initial = np.concatenate(
        [state[:3], state[3:] + np.cross(angular_velocity, state[:3])]
    )
    solution = solve_ivp(
        rhs, (0.0, tau_end), non_rotating_initial, method="DOP853", rtol=1e-12, atol=1e-12
    )
    assert solution.success
    back_rotation = _rotate_about_z(-tau_end)
    position = back_rotation @ solution.y[:3, -1]
    velocity = back_rotation @ solution.y[3:, -1] - np.cross(angular_velocity, position)
    return np.concatenate([position, velocity])


@pytest.mark.parametrize("perihelion_angle0, mean_anomaly0", [(0.0, 0.0), (0.7, -0.3)])
def test_zero_eccentricity_equations_and_jacobian_match_the_bicircular_model(
    perihelion_angle0, mean_anomaly0
):
    system = QBCPSystem.earth_moon(
        sun_eccentricity=0.0,
        sun_perihelion_angle0=perihelion_angle0,
        sun_mean_anomaly0=mean_anomaly0,
    )
    qbcp = QBCPDynamics(system)
    bicircular = _bicircular_counterpart(system)
    states = [
        np.array([1.1202109158830986, 0.0, 0.0, 0.0, -0.46178983697629084, 0.0]),
        np.array([0.8, 0.1, 0.05, 0.2, 0.1, -0.03]),
        np.array([-0.5, -0.4, 0.1, 0.0, 0.3, 0.02]),
    ]
    for state in states:
        for time in (0.0, 0.7, 3.3):
            assert_allclose(
                qbcp.equations_of_motion(time, state),
                bicircular.equations_of_motion(time, state),
                atol=1e-14,
            )
            assert_allclose(
                qbcp.sun_acceleration(time, state[:3]),
                bicircular.sun_acceleration(time, state[:3]),
                atol=1e-14,
            )
            assert_allclose(
                qbcp.compute_jacobian_A(time, state),
                bicircular.compute_jacobian_A(time, state),
                atol=1e-14,
            )
            assert_allclose(
                qbcp.equations_with_stm(time, np.concatenate([state, np.eye(6).flatten()])),
                bicircular.equations_with_stm(time, np.concatenate([state, np.eye(6).flatten()])),
                atol=1e-14,
            )


def test_zero_eccentricity_propagation_matches_the_bicircular_model(sample_state):
    system = QBCPSystem.earth_moon(
        sun_eccentricity=0.0, sun_perihelion_angle0=0.7, sun_mean_anomaly0=-0.3
    )
    qbcp = QBCPDynamics(system)
    bicircular = _bicircular_counterpart(system)
    t_span = (0.0, 1.5)
    t_eval = np.linspace(*t_span, 31)

    result = qbcp.propagate(sample_state, t_span, t_eval=t_eval)

    # 用同一积分器设置积分 BCR4BP 的运动方程，不经过它的 Rust 快速路径。
    solution = solve_ivp(
        bicircular.equations_of_motion,
        t_span,
        sample_state,
        method=bicircular.integrator,
        t_eval=t_eval,
        rtol=bicircular.rtol,
        atol=bicircular.atol,
        max_step=bicircular.max_step,
    )
    assert_allclose(result["states"], solution.y.T, rtol=0.0, atol=1e-9)


def test_default_configuration_propagates_like_the_bicircular_defaults(sample_state):
    qbcp = QBCPDynamics(QBCPSystem.earth_moon(sun_eccentricity=0.0))
    bicircular = _bicircular_counterpart(QBCPSystem.earth_moon(sun_eccentricity=0.0))
    t_eval = np.linspace(0.0, 1.0, 11)
    result = qbcp.propagate(sample_state, (0.0, 1.0), t_eval=t_eval)
    solution = solve_ivp(
        bicircular.equations_of_motion,
        (0.0, 1.0),
        sample_state,
        method=bicircular.integrator,
        t_eval=t_eval,
        rtol=bicircular.rtol,
        atol=bicircular.atol,
        max_step=bicircular.max_step,
    )
    assert_allclose(result["states"], solution.y.T, rtol=0.0, atol=1e-9)


def test_qbcp_is_explicitly_time_dependent(qbcp_dynamics, sample_state):
    assert not np.allclose(
        qbcp_dynamics.equations_of_motion(0.0, sample_state),
        qbcp_dynamics.equations_of_motion(1.0, sample_state),
        atol=1e-10,
    )


@pytest.mark.parametrize("eccentricity", [PRIMER_SUN_ECC, 0.6])
def test_jacobian_matches_central_differences(eccentricity, sample_state):
    dynamics = QBCPDynamics(
        QBCPSystem.earth_moon(
            sun_eccentricity=eccentricity, sun_perihelion_angle0=0.7, sun_mean_anomaly0=-0.3
        )
    )
    for time in (0.7, 2.1):
        jacobian = dynamics.compute_jacobian_A(time, sample_state)
        epsilon = 1e-7
        for column in range(6):
            plus = sample_state.copy()
            minus = sample_state.copy()
            plus[column] += epsilon
            minus[column] -= epsilon
            finite_difference = (
                dynamics.equations_of_motion(time, plus) - dynamics.equations_of_motion(time, minus)
            ) / (2.0 * epsilon)
            assert_allclose(jacobian[:, column], finite_difference, rtol=1e-6, atol=1e-8)


def test_solar_jacobian_block_matches_the_solar_acceleration_difference(
    qbcp_dynamics, sample_state
):
    time = 1.1
    jacobian = qbcp_dynamics.compute_jacobian_A(time, sample_state)
    hessian = pseudo_potential_hessian(Datum.DE421.mu, *sample_state[:3])
    solar_block = jacobian[3:, :3] - hessian
    epsilon = 1e-5

    for column in range(3):
        plus = sample_state[:3].copy()
        minus = sample_state[:3].copy()
        plus[column] += epsilon
        minus[column] -= epsilon
        finite_difference = (
            qbcp_dynamics.sun_acceleration(time, plus) - qbcp_dynamics.sun_acceleration(time, minus)
        ) / (2.0 * epsilon)
        assert_allclose(solar_block[:, column], finite_difference, rtol=1e-6, atol=1e-10)


def test_stm_matches_a_small_initial_state_perturbation(qbcp_dynamics, sample_state):
    t_span = (0.0, 0.5)
    reference = qbcp_dynamics.propagate(sample_state, t_span, with_stm=True)
    assert reference["time"][0] == 0.0
    assert reference["time"][-1] == pytest.approx(t_span[1])
    assert reference["stm"].shape == (reference["time"].shape[0], 6, 6)
    assert_allclose(reference["stm"][0], np.eye(6), rtol=0.0, atol=0.0)
    delta = 1e-6
    direction = np.array([1.0, -2.0, 1.0, 0.5, -1.0, 2.0])
    direction /= np.linalg.norm(direction)
    perturbed = qbcp_dynamics.propagate(sample_state + delta * direction, t_span)

    assert_allclose(
        reference["stm"][-1] @ (delta * direction),
        perturbed["states"][-1] - reference["states"][-1],
        rtol=1e-4,
        atol=1e-9,
    )


def test_state_transition_matrix_depends_on_the_start_epoch(qbcp_dynamics, sample_state):
    from_origin = qbcp_dynamics.compute_state_transition_matrix(sample_state, 0.5, t0=0.0)
    from_later = qbcp_dynamics.compute_state_transition_matrix(sample_state, 2.5, t0=2.0)

    assert not np.allclose(from_origin, from_later, rtol=0.0, atol=1e-6)
    direct = qbcp_dynamics.propagate(sample_state, (2.0, 2.5), with_stm=True)
    assert_allclose(from_later, direct["stm"][-1], rtol=0.0, atol=0.0)


def test_qbcp_rejects_jacobi_constant(qbcp_dynamics, sample_state):
    with pytest.raises(NotImplementedError):
        qbcp_dynamics.compute_jacobi_constant(sample_state)
    with pytest.raises(NotImplementedError):
        qbcp_dynamics.propagate(sample_state, (0.0, 0.5), with_jacobi=True)
    with pytest.raises(NotImplementedError):
        qbcp_dynamics.propagate(sample_state, (0.0, 0.5), with_stm=True, with_jacobi=True)


@pytest.mark.parametrize(
    "eccentricity, perihelion_angle0, mean_anomaly0, tau_end",
    [
        (PRIMER_SUN_ECC, 0.0, 0.0, 2.0),
        (0.6, 0.7, 1.1, 2.0),
        (0.0, 0.3, -0.4, 3.0),
    ],
)
def test_propagation_matches_the_non_rotating_reference_of_the_same_model(
    eccentricity, perihelion_angle0, mean_anomaly0, tau_end, sample_state
):
    """QBCP 在会合系的传播与同一模型在不旋转的地月质心系里的参照等价。"""
    system = QBCPSystem.earth_moon(
        sun_eccentricity=eccentricity,
        sun_perihelion_angle0=perihelion_angle0,
        sun_mean_anomaly0=mean_anomaly0,
    )

    result = QBCPDynamics(system).propagate(sample_state, (0.0, tau_end))

    reference = _non_rotating_reference(system, sample_state, tau_end)
    assert_allclose(result["states"][-1], reference, rtol=0.0, atol=1e-9)


@pytest.mark.parametrize(
    "libration_point, x_offset, vy",
    [(LibrationPoint.L1, 0.01, 0.08), (LibrationPoint.L2, -0.01, -0.08)],
)
def test_solar_eccentricity_forcing_grows_linearly_near_the_libration_points(
    libration_point, x_offset, vy
):
    system = QBCPSystem.earth_moon()
    libration_x = system.compute_libration_points()[libration_point][0]
    initial_state = np.array([libration_x + x_offset, 0.0, 0.01, 0.0, vy, 0.01])
    synodic_period = 2.0 * np.pi / abs(system.sun_mean_motion - 1.0)

    def final_state(eccentricity: float) -> np.ndarray:
        dynamics = QBCPDynamics(QBCPSystem.earth_moon(sun_eccentricity=eccentricity))
        return dynamics.propagate(initial_state, (0.0, synodic_period))["states"][-1]

    reference = final_state(0.0)
    deviation = {
        eccentricity: np.linalg.norm(final_state(eccentricity) - reference)
        for eccentricity in (1e-3, 2e-3, PRIMER_SUN_ECC)
    }

    assert deviation[1e-3] < deviation[2e-3] < deviation[PRIMER_SUN_ECC]
    assert deviation[2e-3] / deviation[1e-3] == pytest.approx(2.0, rel=0.05)
