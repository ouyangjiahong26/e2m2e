"""高保真相对 STM 与帧适配的回归测试（#953）。

研究适配层在 ``scripts/research/high_fidelity_relative.py``。本文件覆盖
会合系相对 STM 对 1 m 位置中心差分、CR3BP 解析 STM 对数值 STM、目标 LVLH
法向的定义，以及 ``t_eval`` 不含 ``t0`` 时相对轨迹与 LVLH 共轭的初值约定。
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

from e2m2e.algorithm.coordinate.standard_dynamic_axes import lvlh_basis
from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.data.templates.seed import _DRO_SEED_X0

pytestmark = pytest.mark.theory

_MODULE_PATH = (
    Path(__file__).resolve().parents[3] / "scripts" / "research" / "high_fidelity_relative.py"
)


def _load_research_module():
    """按文件路径加载研究层，避免把 ``scripts`` 加进包搜索路径。"""
    spec = importlib.util.spec_from_file_location("high_fidelity_relative", _MODULE_PATH)
    if spec is None or spec.loader is None:
        raise ImportError(f"无法加载研究层 {_MODULE_PATH}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    try:
        spec.loader.exec_module(module)
    except Exception:
        sys.modules.pop(spec.name, None)
        raise
    return module


hfr = _load_research_module()

#: 3:1 DRO 会合系固定状态，用于独立的 CR3BP 回归。
DRO_31_STATE = np.array([1.1202109158830986, 0.0, 0.0, 0.0, -0.46178983697629084, 0.0])


def _two_to_one_dro(spice_syn_j2000):
    """在夹具的 CR3BP 系统上修正 2:1 DRO，返回首点会合系状态。"""
    dynamics = CR3BPDynamics(spice_syn_j2000.cr3bp_system)
    standard = _correct_dro(dynamics, _DRO_SEED_X0, None)
    orbit = _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, standard)
    return np.asarray(orbit.states[0], dtype=float)


def _relative_error(reference: np.ndarray, candidate: np.ndarray) -> float:
    """返回 Frobenius 范数意义下的相对误差。"""
    return float(np.linalg.norm(candidate - reference) / np.linalg.norm(reference))


def _short_pair(spice_manager, spice_syn_j2000, reference_epoch, duration):
    """构造短弧目标与 1 km 径向偏移追踪器，返回传播所需对象。"""
    et0 = spice_manager.utc_to_et(reference_epoch)
    frame = hfr.SynodicFrame.from_system(spice_syn_j2000, et0)
    target_syn = _two_to_one_dro(spice_syn_j2000)
    target0 = frame.to_j2000(target_syn, et0)
    moon0 = np.asarray(
        spice_manager.get_body_state("MOON", et0, "J2000", "EARTH"),
        dtype=float,
    )
    radial = target0[:3] - moon0[:3]
    radial /= np.linalg.norm(radial)
    tracker0 = target0.copy()
    tracker0[:3] += 1.0 * radial

    model = hfr.build_force_model(
        spice_manager,
        earth_degree=0,
        moon_degree=0,
        extra_third_bodies=("VENUS", "JUPITER"),
        srp_area=5.0,
    )
    return et0, frame, target0, tracker0, model, (et0, et0 + duration)


@pytest.mark.spice
def test_synodic_relative_stm_matches_one_meter_central_difference(
    spice_manager,
    spice_syn_j2000,
    reference_epoch,
):
    """会合系相对 STM 与 1 m 位置中心差分的 6x6 相对误差小于 1e-6。

    位置列半宽取 1 m，速度列半宽取 1 mm/s，合并成完整 6x6 中心差分。
    弧长取 60 s。600 s 时 1 m 位置差分的误差实测约 2.475e-5，超过验收
    阈值。该误差随步长减小而增大，并随积分容差变化，来源是 STM 路径与
    状态传播路径的积分差在 1/(2h) 下的放大，不是中心差分的截断误差，
    所以验收弧长不能用 600 s。力模型取地球与月球质点、太阳与金星木星
    第三体、太阳光压，避开需要 body-fixed 帧内核的球谐项。
    """
    et0, frame, target0, _, model, et_span = _short_pair(
        spice_manager,
        spice_syn_j2000,
        reference_epoch,
        60.0,
    )

    stm = hfr.propagate_relative_stm(
        model,
        frame,
        target0,
        et_span,
        t_eval=[et_span[1]],
    )
    flow = hfr.make_synodic_relative_flow(model, frame, target0, et_span)
    position_step = 1e-3 / frame.characteristic_length(et0)
    velocity_step = 1e-6 / frame.velocity_unit(et0)
    steps = np.array([position_step] * 3 + [velocity_step] * 3)
    numerical = hfr.central_difference_stm(flow, np.zeros(6), steps)
    analytical = stm.stm_synodic[-1]

    error = _relative_error(analytical, numerical)
    assert np.all(np.isfinite(analytical))
    assert error < 1e-6, f"1 m 位置中心差分 6x6 相对误差 {error:.3e}"


def test_cr3bp_analytic_stm_matches_central_difference(earth_moon_dynamics):
    """CR3BP 解析 STM 与数值 STM 的相对误差小于 1e-8。"""
    t_span = (0.0, 0.5)
    analytical = np.asarray(
        earth_moon_dynamics.propagate(
            DRO_31_STATE,
            t_span,
            t_eval=[t_span[1]],
            with_stm=True,
        )["stm"],
        dtype=float,
    )[-1]

    def flow(initial_state: np.ndarray) -> np.ndarray:
        result = earth_moon_dynamics.propagate(
            initial_state,
            t_span,
            t_eval=[t_span[1]],
        )
        return np.asarray(result["states"], dtype=float)[-1]

    numerical = hfr.central_difference_stm(flow, DRO_31_STATE, 1e-6)
    error = _relative_error(analytical, numerical)
    assert error < 1e-8, f"CR3BP 数值 STM 相对误差 {error:.3e}"


def test_target_lvlh_normal_follows_target_velocity_only():
    """目标 LVLH 法向只随目标速度变化，不随月球速度变化。"""
    target = np.array([1.0, 0.2, 0.1, 0.0, 1.0, 0.2])
    moon = np.array([0.8, 0.1, 0.0, 0.0, 0.9, 0.1])
    normal = hfr.target_lvlh_rotation(target, moon)[:, 2]

    moon_velocity_changed = moon.copy()
    moon_velocity_changed[3:] += np.array([0.1, -0.05, 0.02])
    normal_moon_changed = hfr.target_lvlh_rotation(target, moon_velocity_changed)[:, 2]
    np.testing.assert_allclose(normal_moon_changed, normal)

    target_velocity_changed = target.copy()
    target_velocity_changed[3:] += np.array([0.1, -0.05, 0.02])
    normal_target_changed = hfr.target_lvlh_rotation(target_velocity_changed, moon)[:, 2]
    assert not np.allclose(normal_target_changed, normal)

    relative_velocity = lvlh_basis(target[:3] - moon[:3], target[3:] - moon[3:])
    assert not np.allclose(normal, relative_velocity[:, 2])


@pytest.mark.spice
def test_target_lvlh_stm_maps_a_ten_meter_offset_state(
    spice_manager,
    spice_syn_j2000,
    reference_epoch,
):
    """目标 LVLH 的 J2000 相对状态与 STM 变换一致到 1e-6。"""
    et0, frame, target0, _, model, et_span = _short_pair(
        spice_manager,
        spice_syn_j2000,
        reference_epoch,
        120.0,
    )

    stm = hfr.propagate_relative_stm(
        model,
        frame,
        target0,
        et_span,
        t_eval=[et_span[1]],
    )
    target_end = stm.target_j2000[-1]
    rotation0, rate0 = hfr.target_lvlh_rotation_and_rate(
        model,
        frame,
        target0,
        et0,
    )
    rotation1, rate1 = hfr.target_lvlh_rotation_and_rate(
        model,
        frame,
        target_end,
        et_span[1],
    )
    stm_lvlh = hfr.relative_stm_to_lvlh(
        stm.phi_j2000[-1],
        rotation0,
        rate0,
        rotation1,
        rate1,
    )

    relative_lvlh0 = np.array([1e-2, 0.0, 0.0, 0.0, 1e-6, 0.0])
    mapping0 = np.zeros((6, 6))
    mapping0[:3, :3] = rotation0
    mapping0[3:, :3] = rate0
    mapping0[3:, 3:] = rotation0
    relative_j2000 = mapping0 @ relative_lvlh0

    tracker_end = np.asarray(
        model.propagate(
            target0 + relative_j2000,
            et_span,
            t_eval=[et_span[1]],
            max_steps=100_000,
        )["states"],
        dtype=float,
    )[-1]
    actual_lvlh = hfr.relative_state_to_lvlh(
        tracker_end - target_end,
        rotation1,
        rate1,
    )
    predicted_lvlh = stm_lvlh @ relative_lvlh0
    error = _relative_error(predicted_lvlh, actual_lvlh)
    assert error < 1e-6, f"LVLH 相对状态与 STM 的相对误差 {error:.3e}"


@pytest.mark.spice
def test_relative_trajectory_uses_initial_epoch_for_linear_prediction(
    spice_manager,
    spice_syn_j2000,
    reference_epoch,
):
    """``t_eval`` 只含终值时，线性外推仍以 ``t0`` 相对状态为初值。"""
    et0, frame, target0, tracker0, model, et_span = _short_pair(
        spice_manager,
        spice_syn_j2000,
        reference_epoch,
        120.0,
    )
    tf = et_span[1]
    trajectory = hfr.propagate_relative_trajectory(
        model,
        frame,
        target0,
        tracker0,
        et_span,
        t_eval=[tf],
    )
    assert trajectory.et.shape == (1,)
    assert trajectory.et0 == et0

    initial_relative = frame.from_j2000_matrix(et0) @ (tracker0 - target0)
    stm = hfr.propagate_relative_stm(model, frame, target0, et_span, t_eval=[tf])
    expected_linear = stm.stm_synodic[0] @ initial_relative
    np.testing.assert_allclose(trajectory.rho_synodic_initial, initial_relative)
    np.testing.assert_allclose(trajectory.rho_synodic_linear[0], expected_linear)

    expected_terminal = frame.from_j2000_matrix(tf) @ (
        trajectory.tracker_j2000[0] - trajectory.target_j2000[0]
    )
    np.testing.assert_allclose(trajectory.rho_synodic[0], expected_terminal)


@pytest.mark.spice
def test_relative_trajectory_to_target_lvlh_uses_initial_basis(
    spice_manager,
    spice_syn_j2000,
    reference_epoch,
):
    """``t_eval`` 只含终值时，LVLH 共轭仍用 ``t0`` 的基。"""
    et0, frame, target0, tracker0, model, et_span = _short_pair(
        spice_manager,
        spice_syn_j2000,
        reference_epoch,
        120.0,
    )
    tf = et_span[1]
    trajectory = hfr.propagate_relative_trajectory(
        model,
        frame,
        target0,
        tracker0,
        et_span,
        t_eval=[tf],
    )
    target_end = trajectory.target_j2000[0]
    rho_lvlh, stm_lvlh = hfr.relative_trajectory_to_target_lvlh(
        model,
        frame,
        trajectory,
    )

    rotation0, rate0 = hfr.target_lvlh_rotation_and_rate(model, frame, target0, et0)
    rotation1, rate1 = hfr.target_lvlh_rotation_and_rate(model, frame, target_end, tf)
    expected_rho = hfr.relative_state_to_lvlh(
        trajectory.tracker_j2000[0] - target_end,
        rotation1,
        rate1,
    )
    expected_stm = hfr.relative_stm_to_lvlh(
        trajectory.phi_j2000[0],
        rotation0,
        rate0,
        rotation1,
        rate1,
    )
    np.testing.assert_allclose(rho_lvlh, expected_rho)
    np.testing.assert_allclose(stm_lvlh, expected_stm)
