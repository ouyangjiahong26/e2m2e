"""SRP / Shadow 系统感知路径集成测试（需 SPICE 内核）。

验证 Rust ``srp_acceleration`` 绑定通过 SPICE 取太阳位置后，与阴影几何
``flux_factor`` 及 cannonball 公式一致；并验证跨阴影边界的整段 STM 与
按事件时刻分段的 STM 一致。
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from e2m2e._integrators import srp_acceleration

from e2m2e.algorithm.forces import ForceModel, PointMassGravity, SolarRadiationPressure
from e2m2e.algorithm.forces.shadow import ConicalShadowModel
from e2m2e.data.constants import AU_KM, SOLAR_PRESSURE_1AU
from e2m2e.data.constants.bodies import EARTH, SUN

pytestmark = pytest.mark.force


def _sun_pos_rel_earth(system, et):
    """太阳相对地心的 J2000 位置（km）。"""
    return system.spice.get_body_state("SUN", et, "J2000", "EARTH")[:3]


@pytest.mark.spice
def test_shadow_flux_factor_matches_manual(earth_icrf_system) -> None:
    """flux_factor(t, state, system) 与手算（SPICE 取位 + _body_flux_factor）一致。"""
    system = earth_icrf_system
    et = system.spice.utc_to_et("2025-06-21T11:00:06")

    # 400 km 圆轨道位置（任意相位）
    sc_pos = np.array([6778.0, 0.0, 0.0])
    state = np.array([6778.0, 0.0, 0.0, 0.0, 7.7, 0.0])

    shadow = ConicalShadowModel(bodies=["EARTH"])
    flux_system = shadow.flux_factor(et, state, system)

    sun_pos = _sun_pos_rel_earth(system, et)
    flux_manual = shadow._body_flux_factor(
        sc_pos, np.zeros(3), sun_pos, EARTH.gravity_ref_radius_km, SUN.mean_radius_km
    )
    np.testing.assert_allclose(flux_system, flux_manual, rtol=1e-12)


@pytest.mark.spice
def test_shadow_flux_factor_umbra_for_anti_sun_leo(earth_icrf_system) -> None:
    """反日点 LEO（400 km）→ 系统路径 flux_factor approx 0（地影）。"""
    system = earth_icrf_system
    et = system.spice.utc_to_et("2025-06-21T11:00:06")

    sun_pos = _sun_pos_rel_earth(system, et)
    sun_dir = sun_pos / np.linalg.norm(sun_pos)
    # 反日方向、400 km 高度
    sc_pos = -sun_dir * 6778.0
    state = np.array([*sc_pos, 0.0, 0.0, 0.0])

    shadow = ConicalShadowModel(bodies=["EARTH"])
    flux = shadow.flux_factor(et, state, system)
    assert flux == pytest.approx(0.0, abs=1e-9)


@pytest.mark.spice
def test_srp_rust_binding_matches_cannonball_formula(earth_icrf_system) -> None:
    """Rust ``srp_acceleration`` 与 cannonball 公式 + 阴影 flux 一致。"""
    system = earth_icrf_system
    et = system.spice.utc_to_et("2025-06-21T11:00:06")
    state = np.array([6778.0, 0.0, 0.0, 0.0, 7.7, 0.0])

    area, mass, cr = 10.0, 1000.0, 1.5
    acc = srp_acceleration(et, state[:3].tolist(), area, mass, cr, ["EARTH"], "EARTH")

    # 手算
    sun_pos = _sun_pos_rel_earth(system, et)
    sun_to_sc = state[:3] - sun_pos
    r = np.linalg.norm(sun_to_sc)
    shadow = ConicalShadowModel(bodies=["EARTH"])
    flux = shadow.flux_factor(et, state, system)
    expected_si = flux * SOLAR_PRESSURE_1AU * (AU_KM / r) ** 2 * cr * area / mass
    expected_km = expected_si / 1000.0
    expected_dir = sun_to_sc / r

    np.testing.assert_allclose(np.linalg.norm(acc), expected_km, rtol=1e-10)
    cos_angle = np.dot(acc, expected_dir) / (np.linalg.norm(acc) * np.linalg.norm(expected_dir))
    assert cos_angle == pytest.approx(1.0, abs=1e-9)


@pytest.mark.spice
def test_srp_acceleration_points_away_from_sun(earth_icrf_system) -> None:
    """SRP 加速度在 ICRF 中指向远离太阳（与 Sun→SC 同向）。"""
    system = earth_icrf_system
    et = system.spice.utc_to_et("2025-06-21T11:00:06")
    state = np.array([6778.0, 0.0, 0.0, 0.0, 7.7, 0.0])

    acc = srp_acceleration(et, state[:3].tolist(), 10.0, 1000.0, 1.5, [], "EARTH")

    sun_pos = _sun_pos_rel_earth(system, et)
    sun_to_sc = state[:3] - sun_pos
    cos_angle = np.dot(acc, sun_to_sc) / (np.linalg.norm(acc) * np.linalg.norm(sun_to_sc))
    assert cos_angle == pytest.approx(1.0, abs=1e-9)


# --------------------------- 阴影边界 STM 分段 ---------------------------

_LEO_RADIUS_KM = 6778.0
_SHADOW_EPOCH = "2025-06-21T11:00:06"


def _shadow_crossing_arc(system):
    """构造一条穿越地影的圆轨道短弧。

    轨道平面由太阳方向与垂直方向张成，半径 6778 km，圆轨道速度取系统
    引力参数。起点在背日侧之前 1.30 rad，终点在背日侧之后 1.30 rad，整段
    约 2300 s，依次穿过半影进入、本影进入、本影离开与半影离开。
    """
    et = system.spice.utc_to_et(_SHADOW_EPOCH)
    sun_direction = _sun_pos_rel_earth(system, et)
    sun_direction = sun_direction / np.linalg.norm(sun_direction)
    transverse = np.cross(sun_direction, np.array([0.0, 0.0, 1.0]))
    transverse = transverse / np.linalg.norm(transverse)
    speed = math.sqrt(system.gravitational_parameter("EARTH") / _LEO_RADIUS_KM)
    start_angle = math.pi - 1.30
    end_angle = math.pi + 1.30
    tf = et + (end_angle - start_angle) * _LEO_RADIUS_KM / speed

    def state_at(angle: float) -> np.ndarray:
        position = _LEO_RADIUS_KM * (math.cos(angle) * sun_direction + math.sin(angle) * transverse)
        velocity = speed * (-math.sin(angle) * sun_direction + math.cos(angle) * transverse)
        return np.concatenate([position, velocity])

    return et, tf, state_at(start_angle)


def _shadow_category(flux: float) -> int:
    """把光照份额归为全光照、半影与本影三类。"""
    if flux >= 1.0:
        return 2
    if flux <= 0.0:
        return 0
    return 1


def _scan_shadow_boundaries(force_model, shadow, system, state, t0, tf, samples=1201):
    """扫描通量类别跃变并用二分细化事件时刻。

    扫描间隔约 1.9 s，短于近地轨道上约 8 s 的半影带宽度，保证四个边界都被
    单独捕获。二分从跃变区间左端的状态向前传播，避免跨过更早的事件。
    """
    t_eval = np.linspace(t0, tf, samples)
    scan = force_model.propagate(state, (t0, tf), t_eval=t_eval)
    flux = np.array(
        [
            shadow.flux_factor(t, s, system)
            for t, s in zip(scan["time"], scan["states"], strict=True)
        ]
    )
    boundaries: list[float] = []
    for index in range(1, flux.size):
        left_category = _shadow_category(flux[index - 1])
        if left_category == _shadow_category(flux[index]):
            continue
        left_time = scan["time"][index - 1]
        left_state = scan["states"][index - 1]
        lo, hi = left_time, scan["time"][index]
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            segment = force_model.propagate(left_state, (left_time, mid), t_eval=[left_time, mid])
            category = _shadow_category(shadow.flux_factor(mid, segment["states"][-1], system))
            if category == left_category:
                lo = mid
            else:
                hi = mid
        boundaries.append(0.5 * (lo + hi))
    return flux, boundaries


def _segmented_stm(force_model, state, t0, boundaries, tf):
    """按事件时刻逐段积分 STM，返回拼接矩阵与各段终点状态。"""
    total = np.eye(6)
    current_time = t0
    current_state = np.asarray(state, dtype=float)
    segment_end_states = []
    for next_time in [*boundaries, tf]:
        segment = force_model.propagate(
            current_state,
            (current_time, next_time),
            t_eval=[current_time, next_time],
            with_stm=True,
        )
        total = segment["stm"][-1] @ total
        current_state = segment["states"][-1]
        current_time = next_time
        segment_end_states.append(current_state)
    return total, segment_end_states


@pytest.mark.spice
def test_stm_segmentation_across_shadow_boundaries(earth_icrf_system) -> None:
    """跨阴影边界的整段 STM 与按事件时刻分段的 STM 对比。

    固定步长策略是整段 ``with_stm=True`` 传播，步长上限取 ``ForceModel.max_step``
    默认值 60 s，输出网格只含两端时刻，由积分器按自身步长跨越四个边界。
    事件检测策略以约 1.9 s 间隔扫描 ``ConicalShadowModel.flux_factor``
    的通量类别，对每个类别跃变用二分细化事件时刻。分段积分策略在四个事件处
    切段，逐段积分 STM 后按时间顺序左乘拼接。

    面积质量比取 1000 m^2/kg 放大阴影项，弧段约 2300 s。四个边界处的通量
    依次接近 1、0、0、1。整段 STM 有限，与分段结果的相对差约 6e-6，低于
    1e-4 的声明阈值。分段是推荐用法：它把全光照与本影弧段分开，不依赖跨
    边界的差分雅可比。

    6D 与 7D 编译传播没有 ``max_step`` 参数，步长上限是 ``h_init``，这一
    行为与 STM/IAS15 路径的差异见 ``docs/guide/propagation.md``。
    """
    system = earth_icrf_system
    shadow = ConicalShadowModel(bodies=["EARTH"])
    et, tf, state = _shadow_crossing_arc(system)
    force_model = ForceModel(
        system,
        [
            PointMassGravity("EARTH"),
            SolarRadiationPressure(1000.0, 1.0, 2.0, shadow=shadow),
        ],
    )
    force_model.max_step = 60.0

    _, boundaries = _scan_shadow_boundaries(force_model, shadow, system, state, et, tf)
    assert len(boundaries) == 4
    assert np.all(np.diff(boundaries) > 0.0)

    composed, segment_end_states = _segmented_stm(force_model, state, et, boundaries, tf)
    boundary_flux = [
        shadow.flux_factor(t, s, system)
        for t, s in zip(boundaries, segment_end_states[:4], strict=True)
    ]
    np.testing.assert_allclose(boundary_flux, [1.0, 0.0, 0.0, 1.0], atol=1e-5)

    # 输出网格只含两端时刻，整段传播由积分器按自身步长跨越边界。
    whole = force_model.propagate(
        state,
        (et, tf),
        t_eval=[et, tf],
        with_stm=True,
    )
    assert np.all(np.isfinite(whole["stm"]))
    relative = np.linalg.norm(whole["stm"][-1] - composed) / np.linalg.norm(composed)
    assert relative < 1e-4
    assert np.max(np.abs(whole["stm"][-1] - composed)) < 0.1

    midpoints = [
        0.5 * (boundaries[0] + boundaries[1]),
        0.5 * (boundaries[1] + boundaries[2]),
        0.5 * (boundaries[2] + boundaries[3]),
    ]
    mid_flux = []
    for event_time in midpoints:
        segment = force_model.propagate(state, (et, event_time), t_eval=[et, event_time])
        mid_flux.append(shadow.flux_factor(event_time, segment["states"][-1], system))
    assert 0.0 < mid_flux[0] < 1.0
    assert mid_flux[1] == pytest.approx(0.0, abs=1e-12)
    assert 0.0 < mid_flux[2] < 1.0
