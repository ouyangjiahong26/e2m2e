"""torus 测试共享夹具。"""

from __future__ import annotations

import pytest

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family import design_halo
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.data.types.orbit import Orbit
from tests.algorithm.dro_seed import DRO_X0


@pytest.fixture(scope="session")
def halo_seed_raw() -> tuple[Orbit, CR3BPDynamics]:
    """L2 北族 Halo（面外振幅 3000 km）与地月动力学，session 级只读缓存。

    该成员单值矩阵恰有一个非平凡单位模复对（面内双曲对 1206/0.0008），
    是环面构造的单中心对形态。
    """
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = design_halo(2, 3000.0, dynamics=dynamics)
    return orbit, dynamics


@pytest.fixture
def halo_seed(halo_seed_raw: tuple[Orbit, CR3BPDynamics]) -> tuple[Orbit, CR3BPDynamics]:
    """L2 Halo 种子与地月动力学，函数级返回轨道副本。"""
    orbit, dynamics = halo_seed_raw
    return orbit.copy(), dynamics


@pytest.fixture(scope="session")
def dro_seed_raw() -> tuple[Orbit, CR3BPDynamics]:
    """标准种子 DRO 与地月动力学，session 级只读缓存。

    双中心对形态（面内与法向各一个单位模对）：面内规范行固定被奴役的
    面内振幅方向后，小振幅构造真实收敛（第二阶段，ADR 0063 修订）。
    """
    from e2m2e.algorithm.family.orbits.dro import _correct_dro

    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, DRO_X0, None)
    return orbit, dynamics


@pytest.fixture
def dro_seed(dro_seed_raw: tuple[Orbit, CR3BPDynamics]) -> tuple[Orbit, CR3BPDynamics]:
    """标准种子 DRO 与地月动力学，函数级返回轨道副本。"""
    orbit, dynamics = dro_seed_raw
    return orbit.copy(), dynamics
