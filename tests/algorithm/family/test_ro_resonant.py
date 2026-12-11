"""恒星共振轨道（RO）设计入口的功能测试（issue #627、#862）。

RO = 绕地质心的平面周期轨道，p:q = 航天器惯性圈数绝对值:月球圈数：
q 个恒星月内绕地 |p| 圈（Vaquero & Howell 2014 式（7）），会合系周期
T = 2 pi q。净卷绕顺行 w = p-q、逆行 w = -(p+q)，与 resonant.csv 目录
各族的精确成员同支。顺行内共振走偏心族入口加割线法固定周期，外共振与
逆行走固定半周期入口。指定振幅时再以 +x 轴穿越点 x0 沿族行走。
"""

from __future__ import annotations

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family import (
    design_resonant_orbit,
    design_resonant_orbit_family,
    earth_moon_system,
    registry,
)
from e2m2e.algorithm.family.orbits.walk import _earth_distance_minmax
from e2m2e.data.templates import RO_SUPPORTED_RESONANCES
from e2m2e.status import ConvergenceState

pytestmark = pytest.mark.orchestration

#: 3:1 精确共振成员的标称振幅（km，距地心距离 min/max 均值，实测值）
_RO_31_ANCHOR_AMPLITUDE_KM = 180113.0
#: 3:2 精确共振成员的标称振幅（与上一条同一定义的实测值）
_RO_32_ANCHOR_AMPLITUDE_KM = 294506.0


def _amplitude_km(dynamics: CR3BPDynamics, orbit) -> float:
    """距地心距离 min/max 均值（km），与设计入口同一测量函数。"""
    d_min, d_max = _earth_distance_minmax(dynamics, orbit)
    return 0.5 * (d_min + d_max) * dynamics.system.characteristic_length


def _winding_revolutions(orbit) -> float:
    """会合系净卷绕数（绕质心，单位 2 pi），从修正轨迹采样直接测量。"""
    theta = np.unwrap(np.arctan2(orbit.states[:, 1], orbit.states[:, 0]))
    return float((theta[-1] - theta[0]) / (2.0 * np.pi))


def _member_winding(dynamics: CR3BPDynamics, orbit) -> float:
    """族成员只有单点状态：传播一个周期后测量会合系净卷绕。"""
    assert orbit.period is not None
    period = float(orbit.period)
    times = np.linspace(0.0, period, 2001)
    states = dynamics.propagate(orbit.states[0], (0.0, period), t_eval=times)["states"]
    theta = np.unwrap(np.arctan2(states[:, 1], states[:, 0]))
    return float((theta[-1] - theta[0]) / (2.0 * np.pi))


@pytest.mark.parametrize(("p", "q", "direction"), sorted(RO_SUPPORTED_RESONANCES))
def test_design_resonant_orbit_exact_resonance_member(p: int, q: int, direction: str) -> None:
    """精确成员：周期 T=2 pi q、卷绕按方向、闭合与 Kepler 量级达标。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = design_resonant_orbit(p, q, direction=direction, dynamics=dynamics)
    expected_period = 2.0 * np.pi * q
    assert orbit.period is not None
    assert abs(orbit.period - expected_period) / expected_period < 1e-9, (
        f"{p}:{q}（{direction}）周期 {orbit.period:.6f} 偏离目标 {expected_period:.6f}"
    )
    assert orbit.closure_error is not None and orbit.closure_error < 1e-6
    assert orbit.is_periodic
    expected_winding = -(p + q) if direction == "retrograde" else p - q
    assert abs(_winding_revolutions(orbit) - expected_winding) < 0.01
    measured_du = _amplitude_km(dynamics, orbit) / dynamics.system.characteristic_length
    a_kepler = ((1.0 - dynamics.system.mu) * (q / p) ** 2) ** (1.0 / 3.0)
    assert abs(measured_du - a_kepler) / a_kepler <= 0.1
    # 方向由质心角动量符号判定：会合系速度换算到惯性系后
    # v_inertial_y = vy0 + x0，h_z = x0·v_inertial_y（t=0 处 y=0）
    x0 = float(orbit.states[0, 0])
    inertia_angular_momentum = x0 * (float(orbit.states[0, 4]) + x0)
    if direction == "retrograde":
        assert inertia_angular_momentum < 0.0
    else:
        assert inertia_angular_momentum > 0.0
    # 偏心形态闸只对顺行内共振生效。外共振与逆行成员接近圆
    d_min, d_max = _earth_distance_minmax(dynamics, orbit)
    if direction == "prograde" and p > q:
        assert d_max / d_min >= 1.2


def test_design_resonant_orbit_rejects_unsupported_resonance() -> None:
    """不支持（或非法）的共振比与方向组合明确拒绝，不静默改设计别的轨道。"""
    with pytest.raises(ValueError, match="不支持的共振比 1:3"):
        design_resonant_orbit(1, 3)
    with pytest.raises(ValueError, match="不支持的共振比 1:2（retrograde）"):
        design_resonant_orbit(1, 2, direction="retrograde")
    with pytest.raises(ValueError, match="共振方向必须为"):
        design_resonant_orbit(2, 1, direction="prograde-ish")


def test_design_resonant_orbit_amplitude_target_walks_family() -> None:
    """指定振幅时沿族行走命中目标：振幅在容差内、轨道仍严格闭合。

    选 3:2 族（x0–vy0 映射平缓，行走区实测稳定）。3:1/4:1 的陡峭区
    行走由割线逐点重建种子承担，此处只需证明行走机制本身。
    """
    dynamics = CR3BPDynamics(earth_moon_system())
    target_km = _RO_32_ANCHOR_AMPLITUDE_KM - 700.0
    orbit = design_resonant_orbit(3, 2, amplitude_km=target_km, tol_km=100.0, dynamics=dynamics)
    assert orbit.closure_error is not None and orbit.closure_error < 1e-6
    measured = _amplitude_km(dynamics, orbit)
    assert abs(measured - target_km) <= 100.0, (
        f"振幅 {measured:.0f} km 未命中目标 {target_km:.0f} km"
    )
    # 行走离开精确通约点，周期随振幅漂移。
    assert orbit.period is not None
    assert abs(orbit.period - 4.0 * np.pi) > 0.005


def test_design_resonant_orbit_default_returns_exact_member() -> None:
    """不指定振幅时返回 3:1 精确成员。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = design_resonant_orbit(3, 1, dynamics=dynamics)
    assert orbit.period is not None
    assert abs(orbit.period - 2.0 * np.pi) / (2.0 * np.pi) < 1e-9
    measured = _amplitude_km(dynamics, orbit)
    assert abs(measured - _RO_31_ANCHOR_AMPLITUDE_KM) < 100.0


def test_registry_dispatches_ro() -> None:
    """族注册表含 RO 条目，按请求参数形状分发。"""
    assert "resonant_orbit" in registry
    orbit = registry["resonant_orbit"](resonance_p=3, resonance_q=1)
    assert orbit.period is not None
    assert abs(orbit.period - 2.0 * np.pi) / (2.0 * np.pi) < 1e-9


def test_design_resonant_orbit_family_continuation_chain() -> None:
    """RO 族延拓链：窗口内多成员、按振幅升序、相邻成员自然延拓连续。

    选 4:1 族的平缓行走区（振幅随 x0 每步约 20 km）。
    """
    result = design_resonant_orbit_family(4, 1, 151000.0, 151800.0, n_orbits=4)
    assert result.status is ConvergenceState.CONVERGED, result.message
    family = result.family
    assert family.family_type == "resonant_orbit"
    members = list(family.orbits)
    assert len(members) >= 3
    amplitudes = [orbit.parameters["amplitude_km"] for orbit in members]
    assert amplitudes == sorted(amplitudes)
    assert all(151000.0 <= amp <= 151800.0 for amp in amplitudes)
    # 相邻成员自然延拓：x0 步长即名义延拓步长（0.004），链上无跳支
    x0s = [float(orbit.states[0, 0]) for orbit in members]
    assert x0s == sorted(x0s)  # 振幅随 x0 单调
    gaps = np.diff(x0s)
    assert np.all(gaps <= 0.005 + 1e-12)
    # 全部成员严格周期闭合
    for orbit in members:
        assert orbit.closure_error is not None and orbit.closure_error < 1e-6
        assert orbit.period is not None
    # 精确共振成员在链上（窗口跨种子振幅）
    assert any(abs(orbit.period - 2.0 * np.pi) < 1e-6 for orbit in members), (
        "族链应包含 4:1 精确共振成员（T = 2 pi q = 2 pi）"
    )
    # 成员参数携带共振比作为来源信息
    assert all(orbit.parameters["resonance_p"] == 4 for orbit in members)


def test_design_resonant_orbit_family_outer_and_retrograde_windows() -> None:
    """外共振 1:2 与逆行 2:1 的族生成：窗口、周期与实测卷绕方向。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    outer = design_resonant_orbit_family(1, 2, 610000.0, 620000.0, n_orbits=3, dynamics=dynamics)
    assert outer.status is ConvergenceState.CONVERGED, outer.message
    outer_members = list(outer.family.orbits)
    assert outer_members
    assert all(610000.0 <= orbit.parameters["amplitude_km"] <= 620000.0 for orbit in outer_members)
    assert any(
        orbit.period is not None and abs(orbit.period - 4.0 * np.pi) < 1e-6
        for orbit in outer_members
    )
    assert all(orbit.parameters["resonance_direction"] == "prograde" for orbit in outer_members)
    # 方向不只靠请求回显：逐成员传播一个周期实测卷绕
    for orbit in outer_members:
        assert abs(_member_winding(dynamics, orbit) + 1.0) < 0.01

    retro = design_resonant_orbit_family(
        2, 1, 235000.0, 250000.0, direction="retrograde", n_orbits=3, dynamics=dynamics
    )
    assert retro.status is ConvergenceState.CONVERGED, retro.message
    retro_members = list(retro.family.orbits)
    assert retro_members
    retro_amplitudes = [orbit.parameters["amplitude_km"] for orbit in retro_members]
    assert retro_amplitudes == sorted(retro_amplitudes)
    assert all(235000.0 <= amp <= 250000.0 for amp in retro_amplitudes)
    assert any(
        orbit.period is not None and abs(orbit.period - 2.0 * np.pi) < 1e-6
        for orbit in retro_members
    )
    assert all(orbit.parameters["resonance_direction"] == "retrograde" for orbit in retro_members)
    for orbit in retro_members:
        assert orbit.closure_error is not None and orbit.closure_error < 1e-6
        assert abs(_member_winding(dynamics, orbit) + 3.0) < 0.01


@pytest.mark.parametrize(
    ("p", "q", "direction", "target_km", "expected_winding"),
    [
        (1, 2, "prograde", 610000.0, -1.0),
        (2, 1, "retrograde", 240000.0, -3.0),
    ],
)
def test_design_resonant_orbit_amplitude_walk_on_new_branches(
    p: int, q: int, direction: str, target_km: float, expected_winding: float
) -> None:
    """外共振与逆行成员走 Python 单轨振幅行走：命中振幅且保持卷绕。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = design_resonant_orbit(
        p,
        q,
        amplitude_km=target_km,
        tol_km=50.0,
        direction=direction,
        dynamics=dynamics,
    )
    assert orbit.closure_error is not None and orbit.closure_error < 1e-6
    measured = _amplitude_km(dynamics, orbit)
    assert abs(measured - target_km) <= 50.0, f"振幅 {measured:.0f} km 未命中 {target_km:.0f} km"
    assert abs(_winding_revolutions(orbit) - expected_winding) < 0.01
    assert orbit.period is not None


def test_design_resonant_orbit_amplitude_walk_retries_probe_on_branch_hop() -> None:
    """2:1 族试探步跳到异方向支时减半步长重试，仍返回同方向成员。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    seed = design_resonant_orbit(2, 1, dynamics=dynamics)
    anchor = _amplitude_km(dynamics, seed)
    orbit = design_resonant_orbit(2, 1, amplitude_km=anchor - 5.0, tol_km=1.0, dynamics=dynamics)
    assert orbit.closure_error is not None and orbit.closure_error < 1e-6
    assert abs(_amplitude_km(dynamics, orbit) - (anchor - 5.0)) <= 1.0
    assert abs(_winding_revolutions(orbit) - 1.0) < 0.01


def test_cr3bp_shape_dispatch_forwards_resonance_direction() -> None:
    """design_orbit 的 CR3BP 形状分派把 direction 传给 design_resonant_orbit。"""
    from e2m2e.algorithm.design.design_orbit import _cr3bp_orbit_for

    dynamics = CR3BPDynamics(earth_moon_system())
    params = {"resonance_p": 2, "resonance_q": 1}
    prograde = _cr3bp_orbit_for("resonant_orbit", params, dynamics)
    retrograde = _cr3bp_orbit_for(
        "resonant_orbit", params, dynamics, resonance_direction="retrograde"
    )
    assert abs(_winding_revolutions(prograde) - 1.0) < 0.01
    assert abs(_winding_revolutions(retrograde) + 3.0) < 0.01


def test_design_resonant_orbit_family_rejects_unsupported_resonance() -> None:
    with pytest.raises(ValueError, match="不支持的共振比"):
        design_resonant_orbit_family(1, 3, 151000.0, 151800.0)
    with pytest.raises(ValueError, match="不支持的共振比"):
        design_resonant_orbit_family(1, 2, 610000.0, 620000.0, direction="retrograde")
