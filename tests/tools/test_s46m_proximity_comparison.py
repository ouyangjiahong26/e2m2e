"""S46m 抵近观测对比算例的低阶回归（#1001）。

默认 pytest 不跑长弧。本文件覆盖纯线性代数与几何约定：脉冲到准 Floquet 坐标
的映射、两脉冲拼接、相位网格、包络缩放所用的坐标构造与任务参数校验。完整
高保真算例由 ``scripts/research/s46m_proximity_comparison.py`` 单独运行。
"""

from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from e2m2e.algorithm.dynamics import CR3BPDynamics  # noqa: E402
from e2m2e.algorithm.family.orbits.walk import earth_moon_system  # noqa: E402
from scripts.research.s46m_proximity_comparison import (  # noqa: E402
    LU,
    TU,
    MissionConfig,
    _cr3bp_nominal_trajectory,
    _nominal_increment,
    _phase_pair,
    dv_m_s,
    solve_two_impulse,
    z_impulse,
)
from scripts.research.six_parameter import J_S, SYMPLECTIC_J  # noqa: E402


def _permutation_basis() -> np.ndarray:
    """满足 ``B^T J B = J_s`` 的置换基。

    把 (q1, p1, q2, p2, q3, p3) 排成 (q1, q2, q3, p1, p2, p3)。
    """
    basis = np.zeros((6, 6))
    for row, column in enumerate((0, 2, 4, 1, 3, 5)):
        basis[row, column] = 1.0
    return basis


@pytest.mark.orchestration
def test_impulse_maps_to_the_velocity_block_through_the_basis() -> None:
    """``B z_impulse`` 等于嵌入的 ``[0, dv]``。"""
    b = _permutation_basis()
    dv = np.array([1.0, -2.0, 0.5])

    embedded = np.concatenate([np.zeros(3), dv])

    assert b @ z_impulse(b, dv) == pytest.approx(embedded, rel=0, abs=1e-15)


@pytest.mark.orchestration
def test_permutation_basis_satisfies_the_symplectic_form() -> None:
    """测试基满足 ``B^T J B = J_s``。"""
    b = _permutation_basis()

    assert b.T @ SYMPLECTIC_J @ b == pytest.approx(J_S, rel=0, abs=1e-15)


@pytest.mark.orchestration
def test_two_impulse_mapping_hits_the_target_and_skips_p1() -> None:
    """两脉冲映射把自由漂移状态送到 ``p1 = 0`` 的目标坐标。"""
    b = _permutation_basis()
    free = np.eye(6)
    for first, second in ((0, 1), (2, 3), (4, 5)):
        free[first, second] = 0.4
    target = np.array([0.0, 0.0, 0.3, -0.1, 0.05, 0.02])
    solution = solve_two_impulse(b, b, free, np.zeros(6), target)

    assert solution.status.name == "CONVERGED"
    assert solution.residual < 1e-12
    assert solution.condition >= 1.0
    achieved = b @ (free @ z_impulse(b, solution.dv_start) + z_impulse(b, solution.dv_end))
    assert achieved == pytest.approx(b @ target, rel=0, abs=1e-12)


@pytest.mark.orchestration
def test_two_impulse_mapping_reports_the_free_drift() -> None:
    """自由段映射参与右端项，零脉冲只在目标等于自由漂移时成立。"""
    b = _permutation_basis()
    free = np.eye(6)
    start = np.array([0.1, 0.0, 0.0, 0.0, 0.0, 0.0])
    solution = solve_two_impulse(b, b, free, start, start)

    assert solution.residual < 1e-12
    assert solution.cost_m_s == pytest.approx(0.0, abs=1e-15)


@pytest.mark.orchestration
def test_two_impulse_mapping_rejects_malformed_shapes() -> None:
    """形状不对直接报错，不做隐式广播。"""
    with pytest.raises(ValueError):
        solve_two_impulse(np.eye(5), np.eye(6), np.eye(6), np.zeros(6), np.zeros(6))
    with pytest.raises(ValueError):
        solve_two_impulse(np.eye(6), np.eye(6), np.eye(6), np.zeros(5), np.zeros(6))


@pytest.mark.orchestration
def test_phase_pair_uses_unit_action_angles() -> None:
    """面内与法向各占一对作用量-角，其余分量为零。"""
    pair = _phase_pair(0.3, 1.2)

    assert pair.shape == (2, 6)
    assert pair[0] == pytest.approx([0, 0, np.cos(0.3), np.sin(0.3), 0, 0], abs=1e-15)
    assert pair[1] == pytest.approx([0, 0, 0, 0, np.cos(1.2), np.sin(1.2)], abs=1e-15)


@pytest.mark.orchestration
def test_nominal_increment_matches_only_impulse_epochs() -> None:
    """只有落在脉冲时刻容差内的段首才取标称脉冲。"""
    times = np.array([0.0, 1.0, 9.0, 10.0])
    dvs = np.array([[1.0, 0, 0], [0, 2.0, 0], [0, 0, 3.0], [4.0, 0, 0]])

    assert _nominal_increment(times, dvs, 1.0, 1e-9).tolist() == [0.0, 2.0, 0.0]
    assert _nominal_increment(times, dvs, 0.5, 1e-9).tolist() == [0.0, 0.0, 0.0]


@pytest.mark.orchestration
def test_dv_m_s_uses_the_s46m_characteristic_scales() -> None:
    """无量纲速度 1 对应 ``LU / TU`` km/s。"""
    assert dv_m_s([1.0, 0.0, 0.0]) == pytest.approx(LU / TU * 1000.0, rel=1e-14)


@pytest.mark.orchestration
def test_mission_config_rejects_impossible_geometry() -> None:
    """接近距离不得小于绕飞面内尺度，相位点数至少为 2。"""
    with pytest.raises(ValueError):
        MissionConfig(approach_km=0.5).validate()
    with pytest.raises(ValueError):
        MissionConfig(phase_points=1).validate()


@pytest.mark.orchestration
def test_mission_config_reports_the_flyaround_window() -> None:
    """绕飞时长为总窗口减去接近与撤离。"""
    config = MissionConfig(periods=10.0, approach_periods=1.0, departure_periods=1.0)

    assert config.flyaround_periods == pytest.approx(8.0)
    assert config.minimum_distance_km == pytest.approx(0.2)


@pytest.mark.orchestration
def test_cr3bp_nominal_relative_applies_the_first_impulse_at_zero() -> None:
    """起点查询包含接近出发脉冲，相对速度等于首脉冲。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    seed = np.array([0.8, 0.0, 0.0, 0.0, 0.5, 0.0])
    times = np.array([0.0, 1.0, 9.0, 10.0])
    dvs = np.array([[0.01, 0.0, 0.0], [0.0, 0.02, 0.0], [0.0, 0.0, 0.03], [0.0, 0.0, 0.04]])
    plan = SimpleNamespace(
        times=times,
        dvs_synodic=dvs,
        start_state_synodic=seed.copy(),
        nominal_terminal_relative_synodic=np.zeros(6),
        phase_dv_m_s=np.array([1.0, 2.0, 3.0, 4.0]),
    )
    frame = SimpleNamespace(to_j2000=lambda state, et: np.asarray(state, dtype=float))
    nominal = _cr3bp_nominal_trajectory(dynamics, seed, plan, frame, 0.0, 1.0)

    relative = nominal.relative(np.array([0.0]))

    assert relative[0, :3] == pytest.approx(np.zeros(3), abs=1e-15)
    assert relative[0, 3:] == pytest.approx(dvs[0], rel=0, abs=1e-15)
