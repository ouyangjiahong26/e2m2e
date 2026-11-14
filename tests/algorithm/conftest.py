"""算法测试共享 fixtures。

包含跨文件共享的通用 fixture（reference_et、cr3bp_system、cr3bp_dynamics）、
DRO 种子轨道修正场景的预配置 fixture，以及会话级缓存的副本约定：昂贵的
轨道只按会话缓存一次（``_*_cached``），对外夹具返回函数级副本。
"""

from __future__ import annotations

import copy

import numpy as np
import pytest
from systems import earth_moon_de421

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.strategies import symmetric_2d_fixed_x0
from e2m2e.algorithm.solver.continuation import Continuation
from e2m2e.algorithm.solver.differential_correction import DifferentialCorrection
from e2m2e.data.types.orbit import Orbit
from tests.algorithm.dro_seed import DRO_PERIOD, DRO_VY0, DRO_X0


# =============================================================================
# 跨文件共享 fixtures（DRO / NRHO / multiple shooting / patch point 通用）
# =============================================================================
@pytest.fixture
def reference_et(spice_manager, reference_epoch):
    """参考历元 ET"""
    return spice_manager.utc_to_et(reference_epoch)


@pytest.fixture
def cr3bp_system():
    """地月 CR3BP 系统（DE421 口径，新建实例，测试可随意修改）"""
    return earth_moon_de421()


@pytest.fixture
def cr3bp_dynamics(cr3bp_system):
    """CR3BP 动力学"""
    return CR3BPDynamics(system=cr3bp_system)


@pytest.fixture(scope="session")
def _dro_seed_state_cached() -> np.ndarray:
    """DRO 种子状态向量 [x, y, z, vx, vy, vz]，无量纲 CR3BP 单位（只读缓存）。"""
    return np.array([DRO_X0, 0.0, 0.0, 0.0, DRO_VY0, 0.0])


@pytest.fixture
def dro_seed_state(_dro_seed_state_cached) -> np.ndarray:
    """每个测试都拿到种子状态向量的独立副本。"""
    return _dro_seed_state_cached.copy()


@pytest.fixture(scope="session")
def _dro_seed_orbit_cached() -> Orbit:
    """DRO 种子 Orbit（单点轨道），可直接用于微分修正（只读缓存）。"""
    state = np.array([DRO_X0, 0.0, 0.0, 0.0, DRO_VY0, 0.0])
    orbit = Orbit(states=[state], times=[0])
    orbit.period = DRO_PERIOD
    return orbit


@pytest.fixture
def dro_seed_orbit(_dro_seed_orbit_cached) -> Orbit:
    """每个测试都拿到 DRO 种子轨道的全新 deepcopy（可安全修改）。"""
    return copy.deepcopy(_dro_seed_orbit_cached)


@pytest.fixture(scope="session")
def _corrected_dro_cached(_dro_seed_orbit_cached) -> Orbit:
    """每会话计算一次修正后的 DRO；种子即周期解，1 次迭代收敛。

    在此处（而非经 dro_corrector）构造修正器，使缓存结果不依赖
    function 作用域的 fixture。
    """
    system = earth_moon_de421()
    dynamics = CR3BPDynamics(system)
    corrector = DifferentialCorrection(dynamics)
    corrector.configure(symmetric_2d_fixed_x0(DRO_X0))
    return corrector.iterate_correction(copy.deepcopy(_dro_seed_orbit_cached), verbose=False).orbit


@pytest.fixture
def corrected_dro(_corrected_dro_cached) -> Orbit:
    """每个测试都拿到修正后 DRO 的全新 deepcopy（可安全修改）。"""
    return copy.deepcopy(_corrected_dro_cached)


@pytest.fixture
def dro_corrector() -> DifferentialCorrection:
    """按标准 DRO 修正配置的全新 DifferentialCorrection。"""
    system = earth_moon_de421()
    dynamics = CR3BPDynamics(system)
    corrector = DifferentialCorrection(dynamics)
    corrector.configure(symmetric_2d_fixed_x0(DRO_X0))
    return corrector


@pytest.fixture
def dro_dynamics() -> CR3BPDynamics:
    """DRO 算法测试用的地月 CR3BP 动力学。"""
    return CR3BPDynamics(earth_moon_de421())


@pytest.fixture
def dro_continuation(dro_corrector) -> Continuation:
    """为 DRO 族生成配置的 Continuation 实例。"""
    return Continuation(corrector=dro_corrector, step=0.001)


# =============================================================================
# 2:1 DRO 的 Floquet 模态场景（proximity 与 station_keeping 共用，#832/#843）
# =============================================================================


@pytest.fixture(scope="session")
def dro21_raw() -> tuple[Orbit, CR3BPDynamics]:
    """2:1 地月 DRO（月心近侧穿越 −0.192 LU）与地月动力学，只读缓存。"""
    from e2m2e.algorithm.family.orbits.dro import _correct_dro
    from e2m2e.algorithm.family.orbits.walk import earth_moon_system

    dynamics = CR3BPDynamics(earth_moon_system())
    seed = _correct_dro(dynamics, DRO_X0, None)
    orbit = _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, seed)
    return orbit, dynamics


@pytest.fixture
def dro21(dro21_raw: tuple[Orbit, CR3BPDynamics]) -> tuple[Orbit, CR3BPDynamics]:
    """2:1 地月 DRO 与地月动力学，函数级返回轨道副本。"""
    orbit, dynamics = dro21_raw
    return orbit.copy(), dynamics


@pytest.fixture(scope="session")
def modes21(dro21_raw: tuple[Orbit, CR3BPDynamics]):
    """2:1 DRO 的 Floquet 模态，session 级只读缓存。"""
    from e2m2e.algorithm.proximity import floquet_modes

    orbit, dynamics = dro21_raw
    return floquet_modes(orbit, dynamics)
