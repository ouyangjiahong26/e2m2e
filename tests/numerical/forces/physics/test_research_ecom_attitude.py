"""ECOM 姿态模式研究变体与 ABI 41 包内 ECOM 实现的帧的测试（#958）。

研究实现位于 ``scripts/research_ecom_attitude.py``。几何与公式测试使用合成
太阳位置，不需要 SPICE 内核。与包内 ECOM 实现的数值比对测试调用 ABI 41 的
``ecom_acceleration``，缺内核或原生符号时跳过。
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest
from kernel_helpers import requires_native_symbols
from numpy.testing import assert_allclose

# 研究脚本在仓库根的 scripts/ 下，不在已安装包里。按本文件位置计算仓库根，
# 不依赖调用方的当前目录。
_REPO_ROOT = Path(__file__).resolve().parents[4]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from scripts.research_ecom_attitude import (  # noqa: E402
    AU_KM,
    EcomAttitudeFrame,
    _rust_ecom_acceleration_si,
    _RustApi,
    build_frame,
    build_timeline,
    circular_orbit_state,
    compare_rust_ecom_production,
    dyb_term_axis,
    dyb_term_factor,
    ecom_acceleration_si,
    production_frame,
)

pytestmark = pytest.mark.force

EARTH_MU_KM3_S2 = 398600.4418
SUN_DISTANCE_KM = AU_KM
SUN_PRESSURE_N_M2 = 1367.0 / (299792.458 * 1000.0)


def _unit(vector: np.ndarray) -> np.ndarray:
    return vector / np.linalg.norm(vector)


def _sun_from_direction(sc_pos: np.ndarray, direction: np.ndarray) -> np.ndarray:
    """构造一个位于给定方向的太阳位置。"""
    return sc_pos + SUN_DISTANCE_KM * _unit(direction)


def _generic_state() -> tuple[np.ndarray, np.ndarray]:
    return circular_orbit_state(0.4)


def _production_frame(
    position: np.ndarray, velocity: np.ndarray, sun: np.ndarray
) -> EcomAttitudeFrame:
    d_hat, y_hat, b_hat, u, r_sun_km = production_frame(position, velocity, sun)
    return EcomAttitudeFrame("production", d_hat, y_hat, b_hat, u, r_sun_km)


def _assert_production_frame(frame: EcomAttitudeFrame) -> None:
    """断言 ABI 41 包内 ECOM 实现的帧的几何关系。D 与 Y 不要求正交。"""
    assert np.linalg.norm(frame.d) == pytest.approx(1.0, abs=1e-12)
    assert np.linalg.norm(frame.y) == pytest.approx(1.0, abs=1e-12)
    assert_allclose(frame.b, np.cross(frame.d, frame.y), atol=1e-12)
    assert float(np.dot(frame.b, frame.d)) == pytest.approx(0.0, abs=1e-12)
    assert float(np.dot(frame.b, frame.y)) == pytest.approx(0.0, abs=1e-12)
    expected_norm = math.sqrt(max(0.0, 1.0 - float(np.dot(frame.d, frame.y)) ** 2))
    assert np.linalg.norm(frame.b) == pytest.approx(expected_norm, abs=1e-12)


def _assert_panel_frame(frame: EcomAttitudeFrame) -> None:
    """断言姿态模式的 D、Y、B 为单位正交右手系。"""
    for axis in (frame.d, frame.y, frame.b):
        assert np.linalg.norm(axis) == pytest.approx(1.0, abs=1e-12)
    assert float(np.dot(frame.d, frame.y)) == pytest.approx(0.0, abs=1e-12)
    assert float(np.dot(frame.d, frame.b)) == pytest.approx(0.0, abs=1e-12)
    assert float(np.dot(frame.y, frame.b)) == pytest.approx(0.0, abs=1e-12)
    assert_allclose(frame.b, np.cross(frame.d, frame.y), atol=1e-12)


class TestProductionAngle:
    """ABI 41 包内 ECOM 实现的几何角 u。"""

    def test_u_is_pi_at_noon_and_zero_at_midnight(self) -> None:
        sun_dir = np.array([1.0, 0.0, 0.0])
        for angle, expected in (
            (0.0, math.pi),
            (math.pi / 2.0, math.pi / 2.0),
            (math.pi, 0.0),
            (3.0 * math.pi / 2.0, -math.pi / 2.0),
        ):
            position, velocity = circular_orbit_state(angle)
            sun = _sun_from_direction(position, sun_dir)
            frame = _production_frame(position, velocity, sun)
            assert frame.u == pytest.approx(expected, abs=1e-12)

    def test_u_decreases_one_revolution_over_one_orbit(self) -> None:
        sun_dir = np.array([1.0, 0.0, 0.0])
        angles = np.linspace(0.0, 2.0 * math.pi, 361)
        values = []
        for angle in angles:
            position, velocity = circular_orbit_state(float(angle))
            sun = _sun_from_direction(position, sun_dir)
            values.append(_production_frame(position, velocity, sun).u)
        unwrapped = np.unwrap(np.asarray(values))
        assert abs(unwrapped[-1] - unwrapped[0]) == pytest.approx(2.0 * math.pi, abs=1e-12)

    def test_u_zero_when_b_degenerate(self) -> None:
        position, velocity = circular_orbit_state(0.0)
        sun = _sun_from_direction(position, np.array([0.0, 0.0, 1.0]))
        frame = _production_frame(position, velocity, sun)
        assert np.linalg.norm(frame.b) < 1e-12
        assert frame.u == 0.0

    def test_degenerate_angular_momentum_falls_back_to_z_axis(self) -> None:
        position = np.array([7000.0, 0.0, 0.0])
        velocity = np.zeros(3)
        sun = _sun_from_direction(position, np.array([1.0, 0.0, 0.0]))
        frame = _production_frame(position, velocity, sun)
        _assert_production_frame(frame)
        assert_allclose(frame.y, np.array([0.0, -1.0, 0.0]), atol=1e-12)

    def test_degenerate_angular_momentum_falls_back_to_x_axis(self) -> None:
        position = np.array([0.0, 0.0, 7000.0])
        velocity = np.zeros(3)
        sun = _sun_from_direction(position, np.array([0.0, 0.0, 1.0]))
        frame = _production_frame(position, velocity, sun)
        _assert_production_frame(frame)
        assert_allclose(frame.y, np.array([0.0, 1.0, 0.0]), atol=1e-12)


class TestProductionFrame:
    """ABI 41 包内 ECOM 实现的 D、Y、B 构造。"""

    def test_frame_geometry(self) -> None:
        position, velocity = _generic_state()
        sun = _sun_from_direction(position, np.array([0.3, -0.4, 0.5]))
        frame = _production_frame(position, velocity, sun)
        _assert_production_frame(frame)
        assert_allclose(frame.d, _unit(position - sun), atol=1e-15)

    def test_y_is_orbit_normal(self) -> None:
        position, velocity = _generic_state()
        sun = _sun_from_direction(position, np.array([0.3, -0.4, 0.5]))
        frame = _production_frame(position, velocity, sun)
        assert_allclose(frame.y, _unit(np.cross(position, velocity)), atol=1e-15)

    def test_b_is_not_normalized(self) -> None:
        position, velocity = circular_orbit_state(0.0)
        sun = _sun_from_direction(position, np.array([0.3, -0.4, 0.5]))
        frame = _production_frame(position, velocity, sun)
        expected_norm = math.sqrt(max(0.0, 1.0 - float(np.dot(frame.d, frame.y)) ** 2))
        assert np.linalg.norm(frame.b) == pytest.approx(expected_norm, abs=1e-12)
        assert np.linalg.norm(frame.b) < 1.0


class TestAttitudeProfiles:
    """三类确定性姿态模式的轴定义与退化分支。"""

    @pytest.mark.parametrize("profile", ["production", "sun_pointing", "lvlh", "spin"])
    def test_profiles_produce_consistent_frames(self, profile: str) -> None:
        position, velocity = _generic_state()
        sun = _sun_from_direction(position, np.array([0.3, -0.4, 0.5]))
        frame = build_frame(profile, position, velocity, sun)  # type: ignore[arg-type]
        if profile == "production":
            _assert_production_frame(frame)
        else:
            _assert_panel_frame(frame)
        assert -math.pi <= frame.u <= math.pi

    def test_profiles_share_u_but_use_different_panel_axes(self) -> None:
        position, velocity = _generic_state()
        sun = _sun_from_direction(position, np.array([0.3, -0.4, 0.5]))
        frames = [
            build_frame(profile, position, velocity, sun)  # type: ignore[arg-type]
            for profile in ("production", "sun_pointing", "lvlh", "spin")
        ]
        for frame in frames[1:]:
            assert frame.u == pytest.approx(frames[0].u, abs=1e-12)
        for left in range(len(frames)):
            for right in range(left + 1, len(frames)):
                assert np.linalg.norm(frames[left].y - frames[right].y) > 1e-6

    def test_sun_pointing_panel_axis_is_projected_orbit_normal(self) -> None:
        position, velocity = _generic_state()
        sun = _sun_from_direction(position, np.array([0.3, -0.4, 0.5]))
        frame = build_frame("sun_pointing", position, velocity, sun)
        d_hat = _unit(position - sun)
        n_hat = _unit(np.cross(position, velocity))
        expected = _unit(n_hat - float(np.dot(n_hat, d_hat)) * d_hat)
        assert_allclose(frame.y, expected, atol=1e-12)

    def test_sun_pointing_degenerate_sun_normal_falls_back(self) -> None:
        position, velocity = circular_orbit_state(0.0)
        sun = _sun_from_direction(position, np.array([0.0, 0.0, 1.0]))
        first = build_frame("sun_pointing", position, velocity, sun)
        second = build_frame("sun_pointing", position, velocity, sun)
        _assert_panel_frame(first)
        assert_allclose(first.y, np.array([1.0, 0.0, 0.0]), atol=1e-12)
        assert_allclose(first.y, second.y, atol=0.0)

    def test_lvlh_panel_axis_is_projected_along_track_axis(self) -> None:
        position, velocity = _generic_state()
        sun = _sun_from_direction(position, np.array([0.3, -0.4, 0.5]))
        frame = build_frame("lvlh", position, velocity, sun)
        d_hat = _unit(position - sun)
        n_hat = _unit(np.cross(position, velocity))
        t_hat = _unit(np.cross(n_hat, _unit(position)))
        expected = _unit(t_hat - float(np.dot(t_hat, d_hat)) * d_hat)
        assert_allclose(frame.y, expected, atol=1e-12)

    def test_lvlh_degenerate_along_track_parallel_sun_falls_back(self) -> None:
        position, velocity = circular_orbit_state(0.0)
        sun = _sun_from_direction(position, np.array([0.0, 1.0, 0.0]))
        frame = build_frame("lvlh", position, velocity, sun)
        _assert_panel_frame(frame)
        assert_allclose(frame.y, np.array([1.0, 0.0, 0.0]), atol=1e-12)

    def test_lvlh_degenerate_falls_back_to_radial_not_inertial_axis(self) -> None:
        position, velocity = circular_orbit_state(0.7)
        r_hat = _unit(position)
        n_hat = _unit(np.cross(position, velocity))
        t_hat = _unit(np.cross(n_hat, r_hat))
        # 航天器到太阳的方向取沿迹轴，使 LVLH 候选轴与 D 平行。
        sun = _sun_from_direction(position, t_hat)
        frame = build_frame("lvlh", position, velocity, sun)
        _assert_panel_frame(frame)
        assert_allclose(frame.y, r_hat, atol=1e-12)
        # r_hat 不沿任一惯性轴，退回惯性轴不会得到 r_hat。
        for axis in np.eye(3):
            assert np.linalg.norm(r_hat - axis) > 1e-3

    def test_spin_frame_is_periodic_in_phase(self) -> None:
        position, velocity = _generic_state()
        sun = _sun_from_direction(position, np.array([0.3, -0.4, 0.5]))
        first = build_frame(
            "spin",
            position,
            velocity,
            sun,
            spin_axis=np.array([0.0, 0.0, 1.0]),
            spin_phase=0.3,
        )
        second = build_frame(
            "spin",
            position,
            velocity,
            sun,
            spin_axis=np.array([0.0, 0.0, 1.0]),
            spin_phase=0.3 + 2.0 * math.pi,
        )
        assert_allclose(first.y, second.y, atol=1e-12)
        assert_allclose(first.b, second.b, atol=1e-12)
        assert first.u == pytest.approx(second.u, abs=1e-12)

    def test_spin_degenerate_panel_axis_parallel_sun_falls_back(self) -> None:
        position, velocity = circular_orbit_state(0.0)
        sun = _sun_from_direction(position, np.array([1.0, 0.0, 0.0]))
        first = build_frame(
            "spin",
            position,
            velocity,
            sun,
            spin_axis=np.array([0.0, 0.0, 1.0]),
            spin_phase=0.0,
        )
        second = build_frame(
            "spin",
            position,
            velocity,
            sun,
            spin_axis=np.array([0.0, 0.0, 1.0]),
            spin_phase=0.0,
        )
        _assert_panel_frame(first)
        assert_allclose(first.y, np.array([0.0, 1.0, 0.0]), atol=1e-12)
        assert_allclose(first.y, second.y, atol=0.0)

    def test_unknown_profile_is_rejected(self) -> None:
        position, velocity = _generic_state()
        sun = _sun_from_direction(position, np.array([0.3, -0.4, 0.5]))
        with pytest.raises(ValueError, match="未知姿态模式"):
            build_frame("unknown", position, velocity, sun)  # type: ignore[arg-type]


class TestDybTerms:
    """9 个 dyb 分量逐项作用。"""

    def test_term_axis_layout_matches_rust(self) -> None:
        expected = ("D", "D", "D", "D", "D", "Y", "Y", "B", "B")
        assert tuple(dyb_term_axis(index) for index in range(9)) == expected

    def test_term_factors_match_rust_formula_at_nonzero_u(self) -> None:
        u = 0.7
        factors = [dyb_term_factor(index, u) for index in range(9)]
        assert factors[0] == 1.0
        assert factors[1] == pytest.approx(math.cos(u))
        assert factors[2] == pytest.approx(math.sin(u))
        assert factors[3] == pytest.approx(math.cos(2.0 * u))
        assert factors[4] == pytest.approx(math.sin(2.0 * u))
        assert factors[5] == pytest.approx(math.cos(u))
        assert factors[6] == pytest.approx(math.sin(u))
        assert factors[7] == 1.0
        assert factors[8] == pytest.approx(math.cos(u))

    def test_each_dyb_term_maps_to_expected_axis_and_factor(self) -> None:
        frame = EcomAttitudeFrame(
            profile="synthetic",
            d=np.array([1.0, 0.0, 0.0]),
            y=np.array([0.0, 1.0, 0.0]),
            b=np.array([0.0, 0.0, 1.0]),
            u=0.7,
            r_sun_km=AU_KM,
        )
        a0 = SUN_PRESSURE_N_M2
        axes = {
            "D": np.array([1.0, 0.0, 0.0]),
            "Y": np.array([0.0, 1.0, 0.0]),
            "B": np.array([0.0, 0.0, 1.0]),
        }
        base = np.zeros(9)
        base[0] = 1.0
        base_acceleration = ecom_acceleration_si(base, frame)
        assert_allclose(base_acceleration, a0 * axes["D"], atol=1e-30)

        for index in range(1, 9):
            coefficients = base.copy()
            coefficients[index] = 1.0
            delta = ecom_acceleration_si(coefficients, frame) - base_acceleration
            expected = a0 * dyb_term_factor(index, 0.7) * axes[dyb_term_axis(index)]
            assert_allclose(delta, expected, atol=1e-30)
            if index in (2, 4, 6):
                assert np.linalg.norm(expected) > 0.0

    def test_unnormalized_b_scales_b_terms(self) -> None:
        angle = 0.4
        frame = EcomAttitudeFrame(
            profile="synthetic",
            d=np.array([1.0, 0.0, 0.0]),
            y=np.array([math.cos(angle), math.sin(angle), 0.0]),
            b=np.array([0.0, 0.0, math.sin(angle)]),
            u=0.3,
            r_sun_km=AU_KM,
        )
        assert np.linalg.norm(frame.b) == pytest.approx(math.sin(angle), abs=1e-12)
        base = np.zeros(9)
        base[0] = 1.0
        base_acceleration = ecom_acceleration_si(base, frame)
        coefficients = base.copy()
        coefficients[7] = 1.0
        delta = ecom_acceleration_si(coefficients, frame) - base_acceleration
        expected = SUN_PRESSURE_N_M2 * frame.b
        assert_allclose(delta, expected, atol=1e-30)

    def test_wrong_dyb_length_is_rejected(self) -> None:
        frame = EcomAttitudeFrame(
            profile="synthetic",
            d=np.array([1.0, 0.0, 0.0]),
            y=np.array([0.0, 1.0, 0.0]),
            b=np.array([0.0, 0.0, 1.0]),
            u=0.0,
            r_sun_km=AU_KM,
        )
        with pytest.raises(ValueError, match="长度 9"):
            ecom_acceleration_si([0.0] * 8, frame)


class TestFormulaProperties:
    """通用公式的性质。"""

    def test_sin_terms_vanish_at_u_zero(self) -> None:
        position, velocity = _generic_state()
        sun = _sun_from_direction(position, np.array([0.3, -0.4, 0.5]))
        frame = build_frame("production", position, velocity, sun, u_override=0.0)
        base = np.zeros(9)
        base[0] = 1.0
        base_acceleration = ecom_acceleration_si(base, frame)
        for index in (2, 4, 6):
            coefficients = base.copy()
            coefficients[index] = 1.0
            delta = ecom_acceleration_si(coefficients, frame) - base_acceleration
            assert np.linalg.norm(delta) < 1e-12
        for index in (1, 3, 5, 7, 8):
            coefficients = base.copy()
            coefficients[index] = 1.0
            delta = ecom_acceleration_si(coefficients, frame) - base_acceleration
            assert np.linalg.norm(delta) > 0.0

    def test_cannonball_only_dyb_is_along_d(self) -> None:
        position, velocity = _generic_state()
        sun = _sun_from_direction(position, np.array([0.3, -0.4, 0.5]))
        frame = build_frame("production", position, velocity, sun)
        dyb = np.zeros(9)
        dyb[0] = 0.01
        acceleration = ecom_acceleration_si(dyb, frame)
        distance = np.linalg.norm(position - sun)
        expected_magnitude = SUN_PRESSURE_N_M2 * (AU_KM / distance) ** 2 * 0.01
        assert_allclose(acceleration, expected_magnitude * frame.d, atol=1e-30)


class TestTimeline:
    """时间线构造与形状约定。"""

    def test_timeline_has_consistent_shapes_and_frames(self) -> None:
        radius = 42164.0
        mean_motion = math.sqrt(EARTH_MU_KM3_S2 / radius**3)
        times = np.linspace(0.0, 2.0 * math.pi / mean_motion, 12, endpoint=False)
        states = np.empty((times.shape[0], 6))
        sun_positions = np.empty((times.shape[0], 3))
        for row, time_s in enumerate(times):
            position, velocity = circular_orbit_state(mean_motion * float(time_s), radius_km=radius)
            states[row, :3] = position
            states[row, 3:] = velocity
            sun_positions[row] = _sun_from_direction(position, np.array([0.3, -0.4, 0.5]))
        dyb = np.array([0.01, 0.2, 0.15, 0.1, 0.08, 0.12, 0.09, 0.05, 0.04])
        timeline = build_timeline(
            "spin",
            times,
            states,
            sun_positions,
            dyb,
            spin_rate=2.0 * math.pi / 600.0,
        )
        assert timeline.time_s.shape == times.shape
        assert timeline.u.shape == times.shape
        assert timeline.d.shape == (times.shape[0], 3)
        assert timeline.y.shape == (times.shape[0], 3)
        assert timeline.b.shape == (times.shape[0], 3)
        assert timeline.acceleration.shape == (times.shape[0], 3)
        for row in range(times.shape[0]):
            frame = EcomAttitudeFrame(
                "spin",
                timeline.d[row],
                timeline.y[row],
                timeline.b[row],
                float(timeline.u[row]),
                float(np.linalg.norm(states[row, :3] - sun_positions[row])),
            )
            _assert_panel_frame(frame)


class TestRustApiGuard:
    """_RustApi 在使用扩展符号前调用仓库的扩展门禁。"""

    def test_constructor_calls_require_rust_extension(self, monkeypatch) -> None:
        import e2m2e.integrators as integrators

        calls: list[tuple[str, ...]] = []

        def fake_require(*symbols: str) -> None:
            calls.append(symbols)

        monkeypatch.setattr(integrators, "require_rust_extension", fake_require)
        api = _RustApi()
        # 独立列出期望符号，避免与被测常量共用同一份名字表而一起写错。
        assert calls == [
            (
                "ecom_acceleration",
                "spice_furnsh",
                "spice_spkezr",
                "spice_unload",
            )
        ]
        assert api.ecom_acceleration is integrators.ecom_acceleration
        assert api.spice_spkezr is integrators.spice_spkezr

    def test_constructor_propagates_unavailable_extension_error(self, monkeypatch) -> None:
        import e2m2e.integrators as integrators
        from e2m2e.exceptions import RustExtensionUnavailableError

        def fake_require(*symbols: str) -> None:
            raise RustExtensionUnavailableError(
                "e2m2e._integrators 不可用（Rust 扩展未构建）。请先构建：make dev"
            )

        monkeypatch.setattr(integrators, "require_rust_extension", fake_require)
        with pytest.raises(RustExtensionUnavailableError, match="make dev"):
            _RustApi()


def _b_degenerate_state(sun_pos: np.ndarray) -> np.ndarray:
    """构造 B 为零的状态，使 D 与轨道法向平行。

    取 r 满足 r 点乘 (r - sun) 等于 0，再取 v 等于 D 叉乘 r，则 r 叉乘 v
    与 D 平行，B 等于 D 叉乘 Y 为零。
    """
    sun_dir = _unit(sun_pos)
    reference = (
        np.array([0.0, 0.0, 1.0]) if abs(float(sun_dir[2])) < 0.9 else np.array([1.0, 0.0, 0.0])
    )
    e_hat = _unit(np.cross(sun_pos, reference))
    position = 0.5 * sun_pos + 0.5 * np.linalg.norm(sun_pos) * e_hat
    d_hat = _unit(position - sun_pos)
    velocity = np.cross(d_hat, position)
    return np.concatenate([position, velocity])


class _FakeEcomApi:
    """只返回固定加速度的 ecom_acceleration 替身。"""

    def __init__(self, acceleration_km_s2: list[float]) -> None:
        self.acceleration_km_s2 = np.asarray(acceleration_km_s2, dtype=np.float64)
        self.calls: list[tuple[object, ...]] = []

    def ecom_acceleration(self, *args: object) -> list[float]:
        self.calls.append(args)
        return [float(value) for value in self.acceleration_km_s2]


class TestRustEcomWrapper:
    """_rust_ecom_acceleration_si 的参数与单位换算。"""

    def test_converts_units_and_passes_empty_shadow_bodies(self) -> None:
        api = _FakeEcomApi([1e-9, 2e-9, -3e-9])
        state = np.array([7000.0, 0.0, 0.0, 0.0, 7.5, 0.0])
        dyb = np.arange(9, dtype=np.float64)
        result = _rust_ecom_acceleration_si(api, 123.0, state, dyb)
        assert_allclose(result, [1e-6, 2e-6, -3e-6], atol=0.0)
        assert len(api.calls) == 1
        et, position, velocity, coefficients, shadow_bodies, observer = api.calls[0]
        assert et == 123.0
        assert position == [7000.0, 0.0, 0.0]
        assert velocity == [0.0, 7.5, 0.0]
        assert coefficients == [float(value) for value in range(9)]
        assert shadow_bodies == []
        assert observer == "EARTH"


@pytest.mark.spice
@requires_native_symbols("ecom_acceleration", "spice_furnsh", "spice_spkezr", "spice_unload")
class TestProductionComparison:
    """数值比对所用包装与 ABI 41 ecom_acceleration 的正常与退化路径。"""

    @pytest.fixture
    def rust_api(self, spice_kernel_path: str):
        api = _RustApi()
        api.spice_furnsh(spice_kernel_path)
        try:
            yield api
        finally:
            api.spice_unload(spice_kernel_path)

    @staticmethod
    def _sun(api: _RustApi, et: float) -> np.ndarray:
        state, _ = api.spice_spkezr("SUN", et, "J2000", "NONE", "EARTH")
        return np.asarray(state[:3], dtype=np.float64)

    def test_normal_path_matches_abi41(self, rust_api: _RustApi) -> None:
        et = 0.0
        sun = self._sun(rust_api, et)
        states = [
            np.array([42164.0, 0.0, 0.0, 0.0, 3.074666284127684, 0.0]),
            np.array([200000.0, 50000.0, 10000.0, 0.0, 1.0, 0.0]),
        ]
        dyb_cases = [
            np.array([0.01, 0.2, 0.15, 0.1, 0.08, 0.12, 0.09, 0.05, 0.04]),
            np.array([0.02, 0.0, 0.3, 0.0, 0.0, 0.1, 0.05, 0.02, 0.01]),
        ]
        worst, residuals = compare_rust_ecom_production(rust_api, et, sun, states, dyb_cases)
        assert len(residuals) == len(states) * len(dyb_cases)
        assert worst < 1e-12

    def test_all_zero_dyb_is_zero_in_both_paths(self, rust_api: _RustApi) -> None:
        et = 0.0
        sun = self._sun(rust_api, et)
        state = np.array([42164.0, 0.0, 0.0, 0.0, 3.074666284127684, 0.0])
        zeros = np.zeros(9)
        worst, residuals = compare_rust_ecom_production(rust_api, et, sun, [state], [zeros])
        assert len(residuals) == 1
        assert worst < 1e-12
        assert np.linalg.norm(_rust_ecom_acceleration_si(rust_api, et, state, zeros)) < 1e-30
        frame = build_frame("production", state[:3], state[3:], sun)
        assert np.linalg.norm(ecom_acceleration_si(zeros, frame)) == 0.0

    def test_b_degenerate_state_matches(self, rust_api: _RustApi) -> None:
        et = 0.0
        sun = self._sun(rust_api, et)
        state = _b_degenerate_state(sun)
        frame = build_frame("production", state[:3], state[3:], sun)
        assert np.linalg.norm(frame.b) < 1e-9
        assert frame.u == 0.0
        dyb = np.array([0.01, 0.2, 0.15, 0.1, 0.08, 0.12, 0.09, 0.05, 0.04])
        worst, residuals = compare_rust_ecom_production(rust_api, et, sun, [state], [dyb])
        assert len(residuals) == 1
        assert worst < 1e-12
