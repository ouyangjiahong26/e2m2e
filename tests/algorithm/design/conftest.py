"""tests/algorithm/design 共享 fixture。

地月 CR3BP 系统/动力学采用 qiao 文献参数（mu=0.01215058560962404）与
DE421 默认特征尺度，来源见 ``systems.earth_moon_qiao``。
``earth_moon_system`` 直接取 ``systems`` 里的同名夹具定义（函数级新建），
与 normal_form 工作项共用一份。动力学按 session 缓存，对外夹具返回函数级
deepcopy（测试可安全修改），与根 conftest 的同名函数级夹具保持同样的
可变性约定。

阶段 2 追加代表轨道的 session 缓存（``_corrected_*_cached``，session
内只修正一次）+ 函数级 deepcopy 包装（``corrected_*``，供单测安全改写）。

axial_l1 代表轨道已按 ADR 0037 移出默认套件：单次微分修正固有
~2 min，超出默认套件可容的耗时（见 continuation/test_continuation_per_family.py）。
"""

import copy
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest
from systems import earth_moon_qiao, earth_moon_system  # noqa: F401

from e2m2e.algorithm.dynamics import CR3BPDynamics, CR3BPSystem
from e2m2e.algorithm.family.halo_initial_guess import compute_halo_initial_guess
from e2m2e.algorithm.family.spo_initial_guess import compute_spo_initial_guess
from e2m2e.algorithm.family.strategies import (
    halo_fixed_z0,
    short_period_orbit_fixed_x0,
    symmetric_2d_fixed_t,
    symmetric_2d_fixed_x0,
)
from e2m2e.algorithm.solver.differential_correction import (
    DifferentialCorrection,
    DifferentialCorrectionResult,
)
from e2m2e.data.templates import SEGMENTED_CORRECTION_ORBIT_TYPES
from e2m2e.data.types.orbit import Orbit
from e2m2e.integrators import collinear_center_modes_py
from tests.algorithm.design import seeds
from tests.algorithm.dro_seed import DRO_PERIOD, DRO_VY0, DRO_X0


def make_design_request(orbit_type: str, **overrides) -> SimpleNamespace:
    """构造 ``design_orbit`` 的 duck-typed 设计请求。

    ``e2m2e.algorithm.design.design_orbit`` 运行期只按属性读取请求（对
    ``OrbitDesignTaskRequest`` 的类型标注在 TYPE_CHECKING 下）。接口层模型的
    校验与按类型默认值填充由 tests/api 覆盖。本工厂固定算法入口实际读取
    的字段集与公共默认值：字段或默认值语义变动时，本目录的集成测试会
    立即暴露。形状参数默认 None，由调用方按场景显式给定。

    ``correction_method`` 默认镜像请求校验层的族级分派（halo/nrho/
    direct_prograde_orbit/lyapunov 与顺行低月轨对应 segmented，其余对应
    two_level）：算法入口要求请求已按族规范化，未规范化的不稳定族请求
    会被入口防御检查拒绝（test_correction_method_contract）。
    """
    selection = orbit_type
    direction = overrides.get("direction")
    if direction is None and selection == "low_lunar_orbit":
        direction = "prograde"
    if selection == "low_lunar_orbit":
        correction_method = "segmented" if direction == "prograde" else "two_level"
    else:
        correction_method = (
            "segmented" if selection in SEGMENTED_CORRECTION_ORBIT_TYPES else "two_level"
        )
    fields = {
        "orbit_type": orbit_type,
        "amplitude": None,
        "phase": None,
        "direction": direction,
        "collinear_point": None,
        "north_south": None,
        "amplitude_in": None,
        "amplitude_out": None,
        "phase_in": None,
        "phase_out": None,
        "perilune_height": None,
        "resonance_p": None,
        "resonance_q": None,
        "resonance_direction": None,
        "inclination": None,
        "arg_of_pericenter": None,
        "semi_major_axis": None,
        "eccentricity": None,
        "right_ascension_of_ascending_node": None,
        "argument_of_perigee": None,
        "true_anomaly": None,
        "epoch": (2024, 1, 1, 0, 0, 0.0),
        "duration": None,
        "output_step": 3600.0,
        "perturbation": None,
        "dyb": None,
        "earth_degree": 10,
        "moon_degree": 10,
        "correction_method": correction_method,
        "correction_revolutions": 1,
    }
    fields.update(overrides)
    return SimpleNamespace(**fields)


@pytest.fixture(scope="session")
def _earth_moon_system_cached() -> CR3BPSystem:
    """按 qiao 文献参数的地月 CR3BP 系统（session 级，只读复用）。"""
    return earth_moon_qiao()


# ``earth_moon_system`` 从 ``systems`` 导入，与 normal_form 工作项共用同一份定义。


@pytest.fixture(scope="session")
def _earth_moon_dynamics_cached(_earth_moon_system_cached: CR3BPSystem) -> CR3BPDynamics:
    """按 qiao 文献参数的地月 CR3BP 动力学（session 级，只读复用）。"""
    return CR3BPDynamics(system=_earth_moon_system_cached)


@pytest.fixture
def earth_moon_dynamics(_earth_moon_dynamics_cached: CR3BPDynamics) -> CR3BPDynamics:
    """每个测试拿到动力学的全新 deepcopy（含自有 system，可安全修改）。"""
    return copy.deepcopy(_earth_moon_dynamics_cached)


# =============================================================================
# 阶段 2：代表轨道 session 缓存
#
# 每条 ``_corrected_*_cached`` 用对应 setup + 标准种子 iterate_correction
# （SPO 用 iterate_full_period_correction）修正一次，session 内复用。
# ``corrected_*`` 是其 deepcopy，供单测改写。修正耗时主要在 STM 传播，
# 缓存后 correction/ 测试只 deepcopy + 断言，durations 应集中在 setup。
# =============================================================================


def _seed_orbit(dynamics: CR3BPDynamics, state: np.ndarray, period: float) -> Orbit:
    """构造单点种子 Orbit（t=0 初态 + 周期猜测）。"""
    orbit = Orbit(
        states=np.asarray(state, dtype=float).reshape(1, -1),
        times=np.array([0.0]),
        system=dynamics.system,
    )
    orbit.period = period
    return orbit


def _lyapunov_l1_seed(dynamics: CR3BPDynamics) -> tuple[np.ndarray, float]:
    """Lyapunov L1 平面种子：面内线性模态构造，满足 y(0)=x_dot(0)=0。

    与 ``axial_initial_guess._correct_lyapunov_fixed_x0`` 的 guess=None 分支
    同构：相位 phi 使 y(0)=0，x0 = x_L1 - offset，vy0 由特征向量定出。
    """
    system = dynamics.system
    x_l, omega_xy, _, y_ratio = collinear_center_modes_py(float(system.mu), seeds.LYAPUNOV_POINT)
    t_lin = 2.0 * np.pi / omega_xy
    x0 = x_l - seeds.LYAPUNOV_OFFSET
    vy0 = (x0 - x_l) * (-omega_xy * y_ratio)
    state = np.array([x0, 0.0, 0.0, 0.0, vy0, 0.0])
    return state, t_lin


@pytest.fixture(scope="session")
def _corrected_dro_cached(
    _earth_moon_dynamics_cached: CR3BPDynamics,
) -> tuple[Orbit, DifferentialCorrectionResult]:
    """DRO 地月：固定 x0，自由 vy0 与半周期（种子为周期轨道真值）。"""
    dynamics = _earth_moon_dynamics_cached
    state = np.array([DRO_X0, 0.0, 0.0, 0.0, DRO_VY0, 0.0])
    seed = _seed_orbit(dynamics, state, DRO_PERIOD)
    corrector = DifferentialCorrection(dynamics)
    corrector.configure(symmetric_2d_fixed_x0(DRO_X0))
    result = corrector.iterate_correction(seed, verbose=False)
    orbit = result.orbit
    assert orbit is not None, "DRO 修正未收敛"
    return orbit, result


@pytest.fixture(scope="session")
def _corrected_halo_l1_cached(
    _earth_moon_dynamics_cached: CR3BPDynamics,
) -> tuple[Orbit, DifferentialCorrectionResult]:
    """Halo L1 北族：固定 z0，自由 x0/vy0/半周期。Richardson 种子。"""
    dynamics = _earth_moon_dynamics_cached
    g = compute_halo_initial_guess(
        mu=dynamics.system.mu,
        z_amplitude=seeds.HALO_SEED_Z0,
        L=1,
        halo_class=seeds.HALO_SEED_CLASS,
    )
    state = np.array([g["x0"], 0.0, seeds.HALO_SEED_Z0, 0.0, g["vy0"], 0.0])
    seed = _seed_orbit(dynamics, state, 2.0 * g["T_half"])
    corrector = DifferentialCorrection(dynamics)
    corrector.configure(halo_fixed_z0(seeds.HALO_SEED_Z0, 1))
    result = corrector.iterate_correction(seed, verbose=False)
    orbit = result.orbit
    assert orbit is not None, "Halo L1 修正未收敛"
    return orbit, result


@pytest.fixture(scope="session")
def _corrected_halo_l2_cached(
    _earth_moon_dynamics_cached: CR3BPDynamics,
) -> tuple[Orbit, DifferentialCorrectionResult]:
    """Halo L2 北族：固定 z0，自由 x0/vy0/半周期。Richardson 种子。"""
    dynamics = _earth_moon_dynamics_cached
    g = compute_halo_initial_guess(
        mu=dynamics.system.mu,
        z_amplitude=seeds.HALO_SEED_Z0,
        L=2,
        halo_class=seeds.HALO_SEED_CLASS,
    )
    state = np.array([g["x0"], 0.0, seeds.HALO_SEED_Z0, 0.0, g["vy0"], 0.0])
    seed = _seed_orbit(dynamics, state, 2.0 * g["T_half"])
    corrector = DifferentialCorrection(dynamics)
    corrector.configure(halo_fixed_z0(seeds.HALO_SEED_Z0, 2))
    result = corrector.iterate_correction(seed, verbose=False)
    orbit = result.orbit
    assert orbit is not None, "Halo L2 修正未收敛"
    return orbit, result


@pytest.fixture(scope="session")
def _corrected_lyapunov_l1_cached(
    _earth_moon_dynamics_cached: CR3BPDynamics,
) -> tuple[Orbit, DifferentialCorrectionResult]:
    """Lyapunov L1 平面族：固定 x0，自由 vy0 与半周期。面内线性模态种子。"""
    dynamics = _earth_moon_dynamics_cached
    state, period = _lyapunov_l1_seed(dynamics)
    seed = _seed_orbit(dynamics, state, period)
    corrector = DifferentialCorrection(dynamics)
    corrector.configure(symmetric_2d_fixed_x0(float(state[0])))
    result = corrector.iterate_correction(seed, verbose=False)
    orbit = result.orbit
    assert orbit is not None, "Lyapunov L1 修正未收敛"
    return orbit, result


@pytest.fixture(scope="session")
def _corrected_dpo_cached(
    _earth_moon_dynamics_cached: CR3BPDynamics,
) -> tuple[Orbit, DifferentialCorrectionResult]:
    """DPO 地月（顺行）：固定 x0，自由 vy0 与半周期。标准种子。"""
    dynamics = _earth_moon_dynamics_cached
    state = np.array([seeds.DPO_X0, 0.0, 0.0, 0.0, seeds.DPO_VY0, 0.0])
    seed = _seed_orbit(dynamics, state, seeds.DPO_PERIOD)
    corrector = DifferentialCorrection(dynamics)
    corrector.configure(symmetric_2d_fixed_x0(seeds.DPO_X0))
    result = corrector.iterate_correction(seed, verbose=False)
    orbit = result.orbit
    assert orbit is not None, "DPO 修正未收敛"
    return orbit, result


@pytest.fixture(scope="session")
def _corrected_triangular_l4_cached(
    _earth_moon_dynamics_cached: CR3BPDynamics,
) -> tuple[Orbit, DifferentialCorrectionResult]:
    """三角平动点区域周期轨道：SPO L4（短周期族），全周期闭合修正。

    三模态 Triangular 初猜是拟周期的（无周期修正 setup）。L4/L5 区域可用
    全周期闭合修正的周期族是 SPO，故以此代表 Triangular L4 的修正行为。
    """
    dynamics = _earth_moon_dynamics_cached
    state, period = compute_spo_initial_guess(
        dynamics.system, seeds.SPO_SEED_POINT, seeds.SPO_SEED_AMPLITUDE_KM
    )
    seed = _seed_orbit(dynamics, state, period)
    corrector = DifferentialCorrection(dynamics)
    corrector.configure(short_period_orbit_fixed_x0(float(state[0]), seeds.SPO_SEED_POINT))
    result = corrector.iterate_full_period_correction(seed, verbose=False)
    orbit = result.orbit
    assert orbit is not None, "SPO L4 修正未收敛"
    return orbit, result


@pytest.fixture(scope="session")
def _corrected_ro_31_cached(
    _earth_moon_dynamics_cached: CR3BPDynamics,
) -> tuple[Orbit, DifferentialCorrectionResult]:
    """RO 3:1 比值的 w=1 近圆支代表解（固定半周期对称修正的机制样本，
    design_resonant_orbit 的 3:1 锚定 resonant.csv 31 族的 w=2 偏心支）。"""
    dynamics = _earth_moon_dynamics_cached
    mu = float(dynamics.system.mu)
    a = ((1.0 - mu) * (1.0 / 3.0) ** 2) ** (1.0 / 3.0)
    x0 = a - mu
    state = np.array([x0, 0.0, 0.0, 0.0, float(np.sqrt((1.0 - mu) / a)) - x0, 0.0])
    period = np.pi  # w=1 近圆支的闭合周期 T = 2 pi q/(p-q)
    seed = _seed_orbit(dynamics, state, period)
    corrector = DifferentialCorrection(dynamics)
    corrector.configure(symmetric_2d_fixed_t(period / 2.0))
    result = corrector.iterate_correction(seed, verbose=False)
    orbit = result.orbit
    assert orbit is not None, "RO 3:1 修正未收敛"
    return orbit, result


# ---- 函数级 deepcopy 包装：单测可安全改写，session 缓存不受影响 ----


def _copy_correction(
    cached: tuple[Orbit, DifferentialCorrectionResult],
) -> tuple[Orbit, DifferentialCorrectionResult]:
    """复制缓存结果对。``result.orbit`` 与返回的 orbit 指向同一份副本。

    结果对象是 frozen dataclass，除 orbit 外的字段不可变，``replace`` 返回
    新对象即可，不必再深拷贝整份结果。
    """
    orbit = copy.deepcopy(cached[0])
    return orbit, replace(cached[1], orbit=orbit)


@pytest.fixture
def corrected_dro(_corrected_dro_cached):
    return _copy_correction(_corrected_dro_cached)


@pytest.fixture
def corrected_halo_l1(_corrected_halo_l1_cached):
    return _copy_correction(_corrected_halo_l1_cached)


@pytest.fixture
def corrected_halo_l2(_corrected_halo_l2_cached):
    return _copy_correction(_corrected_halo_l2_cached)


@pytest.fixture
def corrected_lyapunov_l1(_corrected_lyapunov_l1_cached):
    return _copy_correction(_corrected_lyapunov_l1_cached)


@pytest.fixture
def corrected_dpo(_corrected_dpo_cached):
    return _copy_correction(_corrected_dpo_cached)


@pytest.fixture
def corrected_triangular_l4(_corrected_triangular_l4_cached):
    return _copy_correction(_corrected_triangular_l4_cached)


@pytest.fixture
def corrected_ro_31(_corrected_ro_31_cached):
    return _copy_correction(_corrected_ro_31_cached)
