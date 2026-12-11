"""orbit_class 类别分支测试（ADR 0068 决策 1、2、5）。

判据级用例用解析二体轨迹构造 GCRS 状态与月球状态，不依赖星历。ELFO
用例取设计侧成员，验证按月心平均根数与长期漂移判定的冻结轨道路径。
"""

from __future__ import annotations

import numpy as np
import pytest
from kernel_helpers import requires_spice

from e2m2e.algorithm.orbit_taxonomy import classify_orbit
from e2m2e.data.catalog.terminology import ORBIT_CLASSES
from e2m2e.data.constants import Datum
from e2m2e.data.templates import EARTH_ORBIT_CLASS_BY_TYPE

pytestmark = pytest.mark.theory

EARTH_GM = Datum.DE421.earth_gm
MOON_GM = Datum.DE421.moon_gm
EARTH_RADIUS_KM = Datum.WGS84.earth_radius_km
MOON_RADIUS_KM = 1738.0
MOON_DISTANCE_KM = 384_400.0
LOW_LUNAR_RHO_MAX_KM = 0.031 * Datum.DE421.char_length_km


def _kepler_states(
    semi_major_axis_km: float,
    eccentricity: float,
    mu: float,
    *,
    samples: int = 64,
) -> tuple[np.ndarray, np.ndarray]:
    """解析二体椭圆轨道：返回（GCRS 或月心惯性状态，秒）。"""
    a = float(semi_major_axis_km)
    e = float(eccentricity)
    period = 2.0 * np.pi * np.sqrt(a**3 / mu)
    times = np.linspace(0.0, period, samples, endpoint=False)
    mean_anomaly = 2.0 * np.pi * times / period
    eccentric_anomaly = mean_anomaly.copy()
    for _ in range(50):
        eccentric_anomaly -= (eccentric_anomaly - e * np.sin(eccentric_anomaly) - mean_anomaly) / (
            1.0 - e * np.cos(eccentric_anomaly)
        )
    radius = a * (1.0 - e * np.cos(eccentric_anomaly))
    true_anomaly = 2.0 * np.arctan2(
        np.sqrt(1.0 + e) * np.sin(eccentric_anomaly / 2.0),
        np.sqrt(1.0 - e) * np.cos(eccentric_anomaly / 2.0),
    )
    position = np.column_stack(
        [
            radius * np.cos(true_anomaly),
            radius * np.sin(true_anomaly),
            np.zeros_like(radius),
        ]
    )
    speed_factor = np.sqrt(mu * a) / radius
    velocity = np.column_stack(
        [
            -speed_factor * np.sin(eccentric_anomaly),
            speed_factor * np.sqrt(1.0 - e * e) * np.cos(eccentric_anomaly),
            np.zeros_like(radius),
        ]
    )
    return np.column_stack([position, velocity]), times


def _moon_states(count: int) -> np.ndarray:
    """恒定月球 GCRS 状态：合成用例的月球参考状态。"""
    moon = np.zeros((count, 6))
    moon[:, 0] = MOON_DISTANCE_KM
    return moon


def _earth_states(
    semi_major_axis_km: float, eccentricity: float = 0.0
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    states, times = _kepler_states(semi_major_axis_km, eccentricity, EARTH_GM)
    return states, times, _moon_states(len(states))


def _lunar_states(
    semi_major_axis_km: float, eccentricity: float = 0.0
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    relative, times = _kepler_states(semi_major_axis_km, eccentricity, MOON_GM)
    moon = _moon_states(len(relative))
    return relative + moon, times, moon


def _classify(states: np.ndarray, times: np.ndarray, moon: np.ndarray) -> str | None:
    result = classify_orbit(states, times, frame="gcrs_km", moon_states=moon)
    assert result.status.value == "converged", result.message
    assert result.labels == ()
    assert result.unclassified_reason is None
    return result.orbit_class


def test_orbit_class_closed_values():
    """类别闭值与 ADR 0068 决策 1 逐字一致。"""
    assert ORBIT_CLASSES == (
        "low_earth_orbit",
        "medium_earth_orbit",
        "highly_elliptical_orbit",
        "elliptical_lunar_frozen_orbit",
        "low_lunar_orbit",
        "distant_lunar_orbit",
    )
    assert set(EARTH_ORBIT_CLASS_BY_TYPE.values()) <= set(ORBIT_CLASSES)


def test_low_earth_orbit_at_apogee_boundary():
    """LEO 边界：远地点高度 2000 km 仍为低地轨道。"""
    radius = EARTH_RADIUS_KM + 2000.0
    states, times, moon = _earth_states(radius)
    assert _classify(states, times, moon) == "low_earth_orbit"


def test_medium_earth_orbit_above_boundary():
    """LEO 边界负例：2000 km 以上进入中地轨道。"""
    radius = EARTH_RADIUS_KM + 2001.0
    states, times, moon = _earth_states(radius)
    assert _classify(states, times, moon) == "medium_earth_orbit"


def test_medium_earth_orbit_altitude():
    """中地轨道：远地点高度 10000 km 的圆轨道。"""
    radius = EARTH_RADIUS_KM + 10_000.0
    states, times, moon = _earth_states(radius)
    assert _classify(states, times, moon) == "medium_earth_orbit"


def test_highly_elliptical_orbit_by_eccentricity():
    """高椭圆轨道按偏心率判定，不落入按远地点高度划分的类别。"""
    states, times, moon = _earth_states(26_560.0, eccentricity=0.7)
    assert _classify(states, times, moon) == "highly_elliptical_orbit"


def test_low_lunar_orbit_below_threshold():
    """低月轨：全程月心距不超过 0.031 DU。"""
    states, times, moon = _lunar_states(MOON_RADIUS_KM + 1000.0)
    assert _classify(states, times, moon) == "low_lunar_orbit"


def test_distant_lunar_orbit_above_threshold():
    """远月轨：全程月心距超过 0.031 DU。"""
    states, times, moon = _lunar_states(20_000.0)
    state = classify_orbit(states, times, frame="gcrs_km", moon_states=moon)
    assert state.orbit_class == "distant_lunar_orbit"
    assert state.diagnostics["max_moon_distance_km"] > LOW_LUNAR_RHO_MAX_KM


def test_synodic_family_branch_leaves_orbit_class_empty():
    """会合系周期族分支只产出族标签，orbit_class 留空。"""
    mu = Datum.DE421.mu
    moon_x = 1.0 - mu
    radius = 0.02
    rate = -2.0 * np.pi / 2.2
    times = np.linspace(0.0, 2.2, 64)
    states = np.column_stack(
        [
            moon_x + radius * np.cos(rate * times),
            radius * np.sin(rate * times),
            np.zeros_like(times),
            -radius * rate * np.sin(rate * times),
            radius * rate * np.cos(rate * times),
            np.zeros_like(times),
        ]
    )
    result = classify_orbit(states, times)
    assert result.primary is not None
    assert result.primary.canonical == "low_retrograde"
    assert result.orbit_class is None


def test_gcrs_missing_moon_state_is_invalid():
    states, times, _ = _earth_states(EARTH_RADIUS_KM + 500.0)
    result = classify_orbit(states, times, frame="gcrs_km")
    assert result.status.value == "failed"
    assert result.cause.value == "invalid_input"


def test_gcrs_requires_at_least_two_states():
    states, times, moon = _earth_states(EARTH_RADIUS_KM + 500.0)
    result = classify_orbit(states[:1], times[:1], frame="gcrs_km", moon_states=moon[:1])
    assert result.status.value == "failed"
    assert result.cause.value == "invalid_input"


def test_gcrs_rejects_mismatched_moon_states():
    states, times, moon = _earth_states(EARTH_RADIUS_KM + 500.0)
    result = classify_orbit(states, times, frame="gcrs_km", moon_states=moon[:-1])
    assert result.status.value == "failed"
    assert result.cause.value == "invalid_input"


def test_gcrs_rejects_mismatched_times():
    states, times, moon = _earth_states(EARTH_RADIUS_KM + 500.0)
    result = classify_orbit(states, times[:-1], frame="gcrs_km", moon_states=moon)
    assert result.status.value == "failed"
    assert result.cause.value == "invalid_input"


def test_gcrs_unmatched_class_returns_unclassified():
    """逃逸速度的地球中心输入无匹配类别：CONVERGED、orbit_class 空与原因。"""
    position = np.array([EARTH_RADIUS_KM + 500.0, 0.0, 0.0])
    velocity = np.array([0.0, 12.0, 0.0])
    states = np.stack(
        [
            np.concatenate([position, velocity]),
            np.concatenate([position + velocity * 60.0, velocity]),
        ]
    )
    times = np.array([0.0, 60.0])
    result = classify_orbit(states, times, frame="gcrs_km", moon_states=_moon_states(2))
    assert result.status.value == "converged"
    assert result.orbit_class is None
    assert result.labels == ()
    assert result.unclassified_reason == "no_matching_class"


def test_gcrs_rejects_non_monotonic_times():
    states, times, moon = _earth_states(EARTH_RADIUS_KM + 500.0)
    bad_times = times.copy()
    bad_times[1] = bad_times[0]
    result = classify_orbit(states, bad_times, frame="gcrs_km", moon_states=moon)
    assert result.status.value == "failed"
    assert result.cause.value == "invalid_input"


def test_gcrs_rejects_non_finite_states():
    states, times, moon = _earth_states(EARTH_RADIUS_KM + 500.0)
    bad = states.copy()
    bad[0, 0] = np.inf
    result = classify_orbit(bad, times, frame="gcrs_km", moon_states=moon)
    assert result.status.value == "failed"
    assert result.cause.value == "invalid_input"


def test_unknown_frame_is_invalid():
    states, times, _ = _earth_states(EARTH_RADIUS_KM + 500.0)
    result = classify_orbit(states, times, frame="eci_km")
    assert result.status.value == "failed"
    assert result.cause.value == "invalid_input"


@pytest.mark.spice
@requires_spice
def test_design_elfo_member_is_elliptical_lunar_frozen():
    """ELFO 用例取设计侧成员：月心平均根数与长期漂移判据生效。"""
    from e2m2e.algorithm.design import design_orbit
    from e2m2e.algorithm.design.design_orbit import load_design_kernels
    from e2m2e.data.kernels.manager import SPICEManager
    from tests.algorithm.design.conftest import make_design_request

    duration = 86_400.0
    step = 600.0
    spice = SPICEManager()
    loaded = load_design_kernels(spice)
    try:
        result = design_orbit(
            make_design_request(
                orbit_type="elliptical_lunar_frozen_orbit",
                semi_major_axis=3000.0,
                inclination=75.0,
                arg_of_pericenter=270.0,
                perilune_height=200.0,
                duration=duration,
                output_step=step,
            ),
            spice=spice,
        )
        ephemeris = result.ephemeris
        count = len(ephemeris)
        et0 = spice.utc_to_et("2024-01-01T00:00:00")
        times = et0 + np.arange(count) * step
        states = np.column_stack([ephemeris.position_km, ephemeris.velocity_mps / 1000.0])
        moon = np.array([spice.get_body_state("MOON", float(et), "J2000", "EARTH") for et in times])
        classified = classify_orbit(states, times, frame="gcrs_km", moon_states=moon)
        assert classified.status.value == "converged", classified.message
        assert classified.orbit_class == "elliptical_lunar_frozen_orbit", classified.diagnostics
        assert result.orbit_class == "elliptical_lunar_frozen_orbit"
        # 设计侧请求 e=1-(1738+200)/3000=0.354、i=75°、近月点高度 200 km，
        # 四项 ELFO 判据逐项核对（漂移率阈值之外的三项按平均根数核对）。
        assert abs(classified.diagnostics["mean_eccentricity"] - 0.354) < 0.01
        assert abs(classified.diagnostics["mean_inclination_deg"] - 75.0) < 1.0
        assert abs(classified.diagnostics["mean_perilune_altitude_km"] - 200.0) < 20.0
        secular = classified.diagnostics["secular_aop_rate_deg_per_year"]
        assert isinstance(secular, float)
        assert np.isfinite(secular)
    finally:
        for path in reversed(loaded):
            spice.unload_kernel(path)
