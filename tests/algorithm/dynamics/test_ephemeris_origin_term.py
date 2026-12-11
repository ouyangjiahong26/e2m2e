"""星历受限 N 体原点加速度项定义的回归（issue #931）。

``EphemerisDynamics`` 的间接项取所列摄动天体对原点天体的点质量引力之和。前两条用例固定
这一定义，期望值由太阳系质心系的星历状态独立求出，不经被测实现。第三条用例核对
同一运动的 Rust 传播与 Python 运动方程一致，两侧都来自被测实现，属一致性检查：

1. 地心加速度减去所列天体对航天器的直接引力，等于所列摄动天体对地球的点质量引力之和
   的相反数。
2. 再加上星历地球加速度，等于未列入行星对地球的直接引力。历元处实测 2.1e-10 km/s^2，
   这是在太阳系质心系按同一列表积分再减去星历地球状态的参照与受限定义的差值来源。
3. Rust 传播与 Python 运动方程走 scipy 的一天弧末态一致，包内实现与运动方程定义一致，
   这一条没有独立期望值。
"""

from __future__ import annotations

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp

from e2m2e.algorithm.dynamics import EphemerisDynamics, EphemerisSystem
from e2m2e.data.constants import SECONDS_PER_DAY
from e2m2e.data.templates.enums import ReferenceFrame

pytestmark = [pytest.mark.theory, pytest.mark.spice]

SSB = "SOLAR SYSTEM BARYCENTER"
LISTED = ("EARTH", "MOON", "SUN")
UNLISTED = ("MERCURY", "VENUS", "MARS", "JUPITER", "SATURN", "URANUS", "NEPTUNE")
#: issue #931 的历元，JD 2459000.0（2020-05-30 TDB）。
ET0 = (2459000.0 - 2451545.0) * SECONDS_PER_DAY
#: 地心 J2000 初值，km 与 km/s。
GEOCENTRIC = np.array([380000.0, 0.0, 0.0, 0.0, 1.0, 0.0])
#: 星历地球加速度取速度中心差分的步长，秒。
EARTH_ACCELERATION_STEP = 60.0


def _state(spice, body: str, et: float) -> np.ndarray:
    """天体相对太阳系质心的 J2000 状态，前 3 维为 km，后 3 维为 km/s。"""
    return np.asarray(spice.get_body_state(body, et, ReferenceFrame.J2000.value, SSB), dtype=float)


def _pull(spice, body: str, probe: np.ndarray, et: float) -> np.ndarray:
    """``body`` 对 ``probe`` 处质点的点质量引力加速度，km/s^2。"""
    offset = np.asarray(probe, dtype=float) - _state(spice, body, et)[:3]
    return -float(spice.get_gm(body)) * offset / np.linalg.norm(offset) ** 3


def _geocentric_dynamics(spice) -> EphemerisDynamics:
    """地月日受限 N 体动力学，积分容差取包内实现的量级。"""
    dynamics = EphemerisDynamics(EphemerisSystem(bodies=list(LISTED), spice=spice, origin="EARTH"))
    dynamics.rtol = 1e-12
    dynamics.atol = 1e-9
    dynamics.max_step = 600.0
    return dynamics


def _indirect_term(spice, et: float) -> np.ndarray:
    """被测实现给出的间接项：地心加速度减去所列天体对航天器的直接引力。"""
    acceleration = _geocentric_dynamics(spice).equations_of_motion(et, GEOCENTRIC)[3:]
    spacecraft = _state(spice, "EARTH", et)[:3] + GEOCENTRIC[:3]
    direct = sum(_pull(spice, body, spacecraft, et) for body in LISTED)
    return acceleration - direct


def test_indirect_term_is_point_mass_pull_of_listed_bodies_on_origin(spice_manager):
    """间接项等于所列摄动天体对地球的点质量引力之和的相反数。"""
    earth = _state(spice_manager, "EARTH", ET0)[:3]
    pull_on_earth = sum(_pull(spice_manager, body, earth, ET0) for body in LISTED[1:])

    indirect = _indirect_term(spice_manager, ET0)

    assert_allclose(indirect, -pull_on_earth, rtol=1e-12, atol=1e-20)


def test_ephemeris_earth_acceleration_residual_is_unlisted_planets_pull(spice_manager):
    """间接项补上星历地球加速度后，等于未列入行星对地球的直接引力。

    星历地球的加速度含全部天体，所列天体的点质量引力之和只含地月日，两者之差就是
    行星对地球的直接引力。间接项改取星历二阶导时残差为零，删去间接项时残差为星历地球
    加速度本身，两种改法都超出 1% 的相对容差。
    """
    step = EARTH_ACCELERATION_STEP
    earth_acceleration = (
        _state(spice_manager, "EARTH", ET0 + step)[3:]
        - _state(spice_manager, "EARTH", ET0 - step)[3:]
    ) / (2.0 * step)
    earth = _state(spice_manager, "EARTH", ET0)[:3]
    planets = sum(_pull(spice_manager, body, earth, ET0) for body in UNLISTED)

    residual = _indirect_term(spice_manager, ET0) + earth_acceleration

    assert np.linalg.norm(residual - planets) < 0.01 * np.linalg.norm(planets)


def test_rust_propagation_matches_python_equations_of_motion(spice_manager):
    """Rust 传播与 Python 运动方程走 scipy 的一天弧末态一致。"""
    dynamics = _geocentric_dynamics(spice_manager)
    t_span = (ET0, ET0 + SECONDS_PER_DAY)

    rust = np.asarray(dynamics.propagate(GEOCENTRIC, t_span)["states"][-1], dtype=float)
    solution = solve_ivp(
        dynamics.equations_of_motion,
        t_span,
        GEOCENTRIC,
        method="DOP853",
        rtol=1e-12,
        atol=1e-9,
        max_step=600.0,
    )

    assert solution.success
    assert_allclose(rust, solution.y[:, -1], rtol=1e-10, atol=1e-6)
