"""目标帧与 LVLH 参考体位置来源的测试（ADR 0068 决策 7）。"""

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BPSystem
from e2m2e.algorithm.dynamics.dynamics import CR3BPDynamics
from e2m2e.algorithm.proximity.relative_dynamics import RelativeDynamics, TargetOrbit
from e2m2e.data.constants import Datum
from e2m2e.data.templates.enums import LVLHReference
from e2m2e.data.types.orbit import Orbit

pytestmark = pytest.mark.orchestration


MU_EARTH_MOON = Datum.DE421.mu
NEAR_EARTH_RADIUS_KM = 7000.0


@pytest.fixture
def earth_moon_dynamics():
    system = CR3BPSystem(mu=MU_EARTH_MOON, primary="earth", secondary="moon")
    return CR3BPDynamics(system=system)


@pytest.fixture
def circular_orbit(earth_moon_dynamics):
    """L2 附近近似圆轨道，与既有 proximity 测试一致。"""
    x_l2 = 1.15568
    n_pts = 200
    period = 3.0
    times = np.linspace(0.0, period, n_pts)
    radius = 0.01
    omega = 2 * np.pi / period
    states = np.empty((n_pts, 6))
    for i, t in enumerate(times):
        th = omega * t
        states[i] = [
            x_l2 + radius * np.cos(th),
            radius * np.sin(th),
            0.0,
            -radius * omega * np.sin(th),
            radius * omega * np.cos(th),
            0.0,
        ]
    return Orbit(states=states, times=times), earth_moon_dynamics


def _icrs_state(radius: float, speed: float, angle: float) -> np.ndarray:
    return np.array(
        [
            radius * np.cos(angle),
            radius * np.sin(angle),
            0.0,
            -speed * np.sin(angle),
            speed * np.cos(angle),
            0.0,
        ]
    )


@pytest.fixture
def near_earth_target(spice_eph_system):
    """地心惯性近圆目标轨道，返回目标、起始历元与末历元。"""
    et0 = spice_eph_system.spice.utc_to_et("2025-06-21T11:00:06")
    earth_gm = spice_eph_system.get_gm("EARTH")
    mean_motion = np.sqrt(earth_gm / NEAR_EARTH_RADIUS_KM**3)
    speed = np.sqrt(earth_gm / NEAR_EARTH_RADIUS_KM)
    period = 2.0 * np.pi / mean_motion
    times = et0 + np.linspace(0.0, period, 400)
    angles = mean_motion * (times - et0)
    states = np.array([_icrs_state(NEAR_EARTH_RADIUS_KM, speed, a) for a in angles])
    target = TargetOrbit(Orbit(states=states, times=times), frame="gcrs_km")
    return target, float(times[0]), float(times[-1])


class _NoEphemerisSystem:
    """没有星历接口的系统。"""


class _NonEarthSystem:
    origin = "MOON"
    bodies = ["EARTH", "MOON"]

    def get_body_position(self, body: str, et: float) -> np.ndarray:
        return np.array([1.0, 2.0, 3.0])

    def get_gm(self, body: str) -> float:
        return 1.0


class _MoonMissingSystem(_NonEarthSystem):
    origin = "EARTH"
    bodies = ["EARTH"]


class _GmMissingSystem(_NonEarthSystem):
    origin = "EARTH"

    def get_gm(self, body: str) -> float:
        raise KeyError(body)


class _FakeDynamics:
    def __init__(self, system: object) -> None:
        self.system = system


@pytest.fixture
def icrs_target():
    times = np.array([7.9e8, 7.9e8 + 10.0])
    states = np.array(
        [
            [NEAR_EARTH_RADIUS_KM, 0.0, 0.0, 0.0, 7.6, 0.0],
            [NEAR_EARTH_RADIUS_KM, 0.0, 0.0, 0.0, 7.6, 0.0],
        ]
    )
    return TargetOrbit(Orbit(states=states, times=times), frame="gcrs_km")


class TestTargetOrbitFrame:
    """目标帧字段与取值校验。"""

    def test_default_frame(self, circular_orbit):
        orbit, _ = circular_orbit
        assert TargetOrbit(orbit).frame == "synodic_barycentric_nd"
        assert TargetOrbit(orbit, frame="synodic_barycentric_nd").frame == "synodic_barycentric_nd"
        assert TargetOrbit(orbit, frame="gcrs_km").frame == "gcrs_km"

    def test_invalid_frame_lists_allowed_values(self, circular_orbit):
        orbit, _ = circular_orbit
        with pytest.raises(ValueError, match="允许取值") as exc_info:
            TargetOrbit(orbit, frame="bogus")
        message = str(exc_info.value)
        assert "synodic_barycentric_nd" in message
        assert "gcrs_km" in message

    def test_cr3bp_frames_bitwise_identical(self, circular_orbit):
        """默认帧与显式会合系帧的传播和 LVLH 转换逐位相同。"""
        orbit, dynamics = circular_orbit
        default = RelativeDynamics(TargetOrbit(orbit), dynamics)
        explicit = RelativeDynamics(TargetOrbit(orbit, frame="synodic_barycentric_nd"), dynamics)
        t = 1.5
        rho_syn = np.array([1e-4, 2e-4, 1e-5, 1e-5, -1e-5, 0.0])

        for reference in LVLHReference:
            np.testing.assert_array_equal(
                default.lvlh_rotation(t, reference), explicit.lvlh_rotation(t, reference)
            )
            default_lvlh, default_dot = default.to_lvlh(rho_syn, t, reference=reference)
            explicit_lvlh, explicit_dot = explicit.to_lvlh(rho_syn, t, reference=reference)
            np.testing.assert_array_equal(default_lvlh, explicit_lvlh)
            np.testing.assert_array_equal(default_dot, explicit_dot)
            np.testing.assert_array_equal(
                default.from_lvlh(default_lvlh, default_dot, t, reference=reference),
                explicit.from_lvlh(explicit_lvlh, explicit_dot, t, reference=reference),
            )

        rho0 = np.array([1e-6, 0.0, 0.0, 0.0, 1e-6, 0.0])
        default_times, default_rhos = default.propagate(rho0, (0.0, 1.0), max_step=0.01)
        explicit_times, explicit_rhos = explicit.propagate(rho0, (0.0, 1.0), max_step=0.01)
        np.testing.assert_array_equal(default_times, explicit_times)
        np.testing.assert_array_equal(default_rhos, explicit_rhos)


class TestGcrsReferenceBodyErrors:
    """``gcrs_km`` 缺少星历能力、原点或月球数据时的错误。"""

    @pytest.mark.parametrize(
        ("system", "reference", "pattern"),
        [
            (_NoEphemerisSystem(), LVLHReference.PRIMARY, "缺少"),
            (_NonEarthSystem(), LVLHReference.PRIMARY, "原点为地球"),
            (_MoonMissingSystem(), LVLHReference.SECONDARY, "月球状态"),
            (_GmMissingSystem(), LVLHReference.BARYCENTER, "GM"),
        ],
    )
    def test_invalid_ephemeris_context(self, icrs_target, system, reference, pattern):
        rd = RelativeDynamics(icrs_target, _FakeDynamics(system))
        with pytest.raises(ValueError, match=pattern) as exc_info:
            rd.lvlh_rotation(7.9e8 + 1.0, reference=reference)
        message = str(exc_info.value)
        assert "gcrs_km" in message
        assert reference.name in message


class TestGcrsReferenceBodyPosition:
    """``gcrs_km`` 帧下三种参考体的位置来源。"""

    @pytest.mark.spice
    def test_primary_radial_along_geocentric_position(self, near_earth_target, spice_eph_dynamics):
        target, et0, et1 = near_earth_target
        rd = RelativeDynamics(target, spice_eph_dynamics)
        t = et0 + 0.3 * (et1 - et0)
        state = target.state_at(t)
        r_hat = state[:3] / np.linalg.norm(state[:3])

        rotation = rd.lvlh_rotation(t, reference=LVLHReference.PRIMARY)
        np.testing.assert_allclose(rotation[:, 0], r_hat, atol=1e-14)

        rho_syn = np.concatenate([1e-3 * r_hat, np.zeros(3)])
        rho_lvlh, _ = rd.to_lvlh(rho_syn, t, reference=LVLHReference.PRIMARY)
        np.testing.assert_allclose(rho_lvlh, [1e-3, 0.0, 0.0], atol=1e-14)

    @pytest.mark.spice
    def test_secondary_radial_along_moon_relative_position(
        self, near_earth_target, spice_eph_system, spice_eph_dynamics
    ):
        target, et0, et1 = near_earth_target
        rd = RelativeDynamics(target, spice_eph_dynamics)
        t = et0 + 0.4 * (et1 - et0)
        state = target.state_at(t)
        moon_position = spice_eph_system.get_body_position("MOON", t)
        r_rel = state[:3] - moon_position
        r_hat = r_rel / np.linalg.norm(r_rel)

        rotation = rd.lvlh_rotation(t, reference=LVLHReference.SECONDARY)
        np.testing.assert_allclose(rotation[:, 0], r_hat, atol=1e-14)
        expected_normal = np.cross(r_rel, state[3:])
        expected_normal = expected_normal / np.linalg.norm(expected_normal)
        np.testing.assert_allclose(rotation[:, 2], expected_normal, atol=1e-14)

        rho_syn = np.concatenate([1e-3 * r_hat, np.zeros(3)])
        rho_lvlh, _ = rd.to_lvlh(rho_syn, t, reference=LVLHReference.SECONDARY)
        np.testing.assert_allclose(rho_lvlh, [1e-3, 0.0, 0.0], atol=1e-14)

    @pytest.mark.spice
    def test_barycenter_radial_along_gm_weighted_center(
        self, near_earth_target, spice_eph_system, spice_eph_dynamics
    ):
        target, et0, et1 = near_earth_target
        rd = RelativeDynamics(target, spice_eph_dynamics)
        t = et0 + 0.5 * (et1 - et0)
        state = target.state_at(t)
        moon_position = spice_eph_system.get_body_position("MOON", t)
        earth_gm = spice_eph_system.get_gm("EARTH")
        moon_gm = spice_eph_system.get_gm("MOON")
        barycenter = moon_gm / (earth_gm + moon_gm) * moon_position
        r_rel = state[:3] - barycenter
        r_hat = r_rel / np.linalg.norm(r_rel)

        rotation = rd.lvlh_rotation(t, reference=LVLHReference.BARYCENTER)
        np.testing.assert_allclose(rotation[:, 0], r_hat, atol=1e-14)
        expected_normal = np.cross(r_rel, state[3:])
        expected_normal = expected_normal / np.linalg.norm(expected_normal)
        np.testing.assert_allclose(rotation[:, 2], expected_normal, atol=1e-14)

        rho_syn = np.concatenate([1e-3 * r_hat, np.zeros(3)])
        rho_lvlh, _ = rd.to_lvlh(rho_syn, t, reference=LVLHReference.BARYCENTER)
        np.testing.assert_allclose(rho_lvlh, [1e-3, 0.0, 0.0], atol=1e-14)

    @pytest.mark.spice
    def test_rotation_rate_uses_endpoint_epochs(self, near_earth_target, spice_eph_dynamics):
        """LVLH 旋转率的中心差分两端各用对应历元的月球位置。"""
        target, et0, et1 = near_earth_target
        rd = RelativeDynamics(target, spice_eph_dynamics)
        t = et0 + 0.55 * (et1 - et0)
        rho_syn = np.array([1e-3, 0.0, 0.0, 1e-6, 0.0, 0.0])

        _, rho_dot_lvlh = rd.to_lvlh(rho_syn, t, reference=LVLHReference.SECONDARY)

        dt = 1e-5
        R = rd.lvlh_rotation(t, reference=LVLHReference.SECONDARY)
        R_plus = rd.lvlh_rotation(t + dt, reference=LVLHReference.SECONDARY)
        R_minus = rd.lvlh_rotation(t - dt, reference=LVLHReference.SECONDARY)
        R_dot = (R_plus - R_minus) / (2.0 * dt)
        expected = R.T @ rho_syn[3:] + R_dot.T @ rho_syn[:3]
        np.testing.assert_allclose(rho_dot_lvlh, expected, rtol=1e-12, atol=1e-15)


class TestGcrsRelativePropagation:
    """``gcrs_km`` 目标加星历动力学的近地相对传播。"""

    @pytest.mark.spice
    def test_small_perturbation_and_lvlh_roundtrip(self, near_earth_target, spice_eph_dynamics):
        target, et0, et1 = near_earth_target
        rd = RelativeDynamics(target, spice_eph_dynamics)
        t0 = et0 + 0.1 * (et1 - et0)
        tf = t0 + 600.0

        rho0 = np.array([1e-3, 0.0, 0.0, 0.0, 1e-6, 0.0])
        times, rhos = rd.propagate(rho0, (t0, tf), max_step=30.0)

        assert times.shape[0] == rhos.shape[0]
        assert np.all(np.isfinite(rhos))
        assert np.max(np.abs(rhos[:, :3])) < 1e-2

        idx = len(times) // 2
        t_mid = float(times[idx])
        rho_mid = rhos[idx]
        rho_lvlh, rho_dot_lvlh = rd.to_lvlh(rho_mid, t_mid, reference=LVLHReference.PRIMARY)
        rho_back = rd.from_lvlh(rho_lvlh, rho_dot_lvlh, t_mid, reference=LVLHReference.PRIMARY)
        np.testing.assert_allclose(rho_back, rho_mid, rtol=1e-10, atol=1e-14)
