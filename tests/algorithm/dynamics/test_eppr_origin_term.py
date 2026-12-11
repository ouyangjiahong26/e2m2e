"""EPPR 质心平动加速度项定义的回归（issue #935）。

``EPPRDynamics`` 的质心平动加速度 ``a_bc`` 取星历地月质心的绝对加速度，含星历里的全部
天体。前两条用例固定这一定义，期望值由太阳系质心系的星历状态独立求出，不经被测实现，
``a_bc`` 改取所配置第三体的点质量引力之和时都失败：

1. ``a_bc`` 等于地月质心位置的二阶中心差分。
2. ``a_bc`` 减所配置第三体对地月质心的点质量引力，等于未列入行星对地月质心的直接引力。
   历元处实测 2.1e-10 km/s^2。

第三条用例核对模块文档的结论：两侧天体列表一致时，EPPR 与 ``EphemerisDynamics`` 是同
一个点质量模型。两侧都来自被测实现，属一致性检查，没有独立期望值，也不随 ``a_bc`` 的
定义变化，列表一致时两种定义是同一个模型。

3. 两侧都取地月日加七颗行星时，0.05 TU 的地心末态一致到 1e-3 km，实测 3e-5 km。
"""

from __future__ import annotations

import numpy as np
import pytest
from numpy.testing import assert_allclose

from e2m2e.algorithm.coordinate import EPPRJ2000System
from e2m2e.algorithm.dynamics import (
    EphemerisDynamics,
    EphemerisSystem,
    EPPRDynamics,
    EPPRSystem,
)
from e2m2e.data.constants import SECONDS_PER_DAY, Datum
from e2m2e.data.templates.enums import ReferenceFrame

pytestmark = [pytest.mark.theory, pytest.mark.spice]

SSB = "SOLAR SYSTEM BARYCENTER"
EARTH_MOON_SUN = ("EARTH", "MOON", "SUN")
UNLISTED = ("MERCURY", "VENUS", "MARS", "JUPITER", "SATURN", "URANUS", "NEPTUNE")
#: 两侧一致的天体列表：EPPR 的第三体与 ``EphemerisDynamics`` 的天体都取太阳加七颗行星。
MATCHED_THIRD_BODIES = ("SUN", *UNLISTED)
MATCHED_BODIES = (*EARTH_MOON_SUN, *UNLISTED)
#: issue #935 的历元，JD 2459000.0（2020-05-30 TDB）。
ET0 = (2459000.0 - 2451545.0) * SECONDS_PER_DAY
#: 地心 J2000 初值，km 与 km/s。
GEOCENTRIC = np.array([380000.0, 0.0, 0.0, 0.0, 1.0, 0.0])
#: 短弧长度，无量纲时间。
TAU_END = 0.05
#: 地月质心位置取二阶中心差分的步长，秒。300 s 使星历位置舍入放大后的残差低于
#: 未列入行星引力的 1%。
BARYCENTER_POSITION_STEP = 300.0
TIME_UNIT = Datum.DE421.char_time_s


def _state(spice, body: str, et: float) -> np.ndarray:
    """天体相对太阳系质心的 J2000 状态，前 3 维为 km，后 3 维为 km/s。"""
    return np.asarray(spice.get_body_state(body, et, ReferenceFrame.J2000.value, SSB), dtype=float)


def _barycenter_position(spice, mu: float, et: float) -> np.ndarray:
    """地月质心相对太阳系质心的 J2000 位置 (3,)，km，由地球与月球的星历状态合成。"""
    earth = _state(spice, "EARTH", et)[:3]
    moon = _state(spice, "MOON", et)[:3]
    return earth + mu * (moon - earth)


def _pull(spice, body: str, probe: np.ndarray, et: float) -> np.ndarray:
    """``body`` 对 ``probe`` 处质点的点质量引力加速度，km/s^2。"""
    offset = np.asarray(probe, dtype=float) - _state(spice, body, et)[:3]
    return -float(spice.get_gm(body)) * offset / np.linalg.norm(offset) ** 3


def _default_frame_model(spice, earth_moon_system):
    """默认配置的 EPPR 帧量模型，第三体只有太阳。"""
    return EPPRSystem(earth_moon_system, spice, et0=ET0).frame_model


def test_barycenter_accel_is_ephemeris_barycenter_second_derivative(
    spice_manager, earth_moon_system
):
    """``a_bc`` 等于地月质心位置的二阶中心差分。

    ``a_bc`` 改取所配置第三体的点质量引力之和时，差值就是未列入行星对地月质心的直接
    引力，超出按它取的 1% 容差。
    """
    step = BARYCENTER_POSITION_STEP
    mu = float(earth_moon_system.mu)
    near, center, far = (
        _barycenter_position(spice_manager, mu, ET0 + offset) for offset in (-step, 0.0, step)
    )
    second_derivative = (near - 2.0 * center + far) / step**2
    unlisted_pull = sum(_pull(spice_manager, body, center, ET0) for body in UNLISTED)

    frame_state = _default_frame_model(spice_manager, earth_moon_system).frame_state(ET0)

    residual = np.linalg.norm(frame_state.barycenter_accel - second_derivative)
    assert residual < 0.01 * np.linalg.norm(unlisted_pull)


def test_unlisted_bodies_enter_barycenter_accel_at_full_strength(spice_manager, earth_moon_system):
    """``a_bc`` 减所配置第三体对地月质心的点质量引力，等于未列入行星对地月质心的直接引力。

    星历地月质心的加速度含全部天体，默认配置的直接引力只有地月日，两者之差就是行星对
    地月质心的直接引力。``a_bc`` 改取所配置第三体的点质量引力之和时残差为零，超出 1%
    的相对容差。
    """
    barycenter = _barycenter_position(spice_manager, float(earth_moon_system.mu), ET0)
    frame_model = _default_frame_model(spice_manager, earth_moon_system)
    listed_pull = sum(
        _pull(spice_manager, body, barycenter, ET0) for body in frame_model.third_bodies
    )
    unlisted_pull = sum(_pull(spice_manager, body, barycenter, ET0) for body in UNLISTED)

    barycenter_accel = frame_model.frame_state(ET0).barycenter_accel

    residual = barycenter_accel - listed_pull
    assert np.linalg.norm(residual - unlisted_pull) < 0.01 * np.linalg.norm(unlisted_pull)


def test_matched_body_lists_match_ephemeris_dynamics(spice_manager, earth_moon_system):
    """两侧天体列表一致时，EPPR 与 ``EphemerisDynamics`` 的 0.05 TU 地心末态一致到 1e-3 km。"""
    system = EPPRSystem(
        earth_moon_system, spice_manager, et0=ET0, third_bodies=MATCHED_THIRD_BODIES
    )
    dynamics = EPPRDynamics(system)
    dynamics.rtol = 1e-11
    dynamics.atol = 1e-11
    dynamics.max_step = 0.002
    converter = EPPRJ2000System(cr3bp_system=earth_moon_system, spice=spice_manager)
    state_eppr0 = converter.j2000_to_eppr(GEOCENTRIC, 0.0, ET0)

    result = dynamics.propagate(state_eppr0, (0.0, TAU_END), t_eval=np.linspace(0.0, TAU_END, 6))
    eppr_geocentric = converter.eppr_to_j2000(result["states"][-1], TAU_END, ET0)

    geocentric = EphemerisDynamics(
        EphemerisSystem(bodies=list(MATCHED_BODIES), spice=spice_manager, origin="EARTH")
    )
    geocentric.rtol = 1e-12
    geocentric.atol = 1e-9
    geocentric.max_step = 600.0
    restricted = np.asarray(
        geocentric.propagate(GEOCENTRIC, (ET0, ET0 + TAU_END * TIME_UNIT))["states"][-1],
        dtype=float,
    )

    assert_allclose(eppr_geocentric[:3], restricted[:3], rtol=0.0, atol=1e-3)
