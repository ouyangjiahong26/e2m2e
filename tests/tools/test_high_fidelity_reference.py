"""高保真参考轨迹脚本的低阶回归（#954）。

用 CR3BP 代替全模型，用单位映射帧代替会合系与 J2000 的仿射变换，验证
多重打靶求解器能从受扰初值收敛并闭合。全模型入口只在研究脚本里运行，
不进入默认测试成本。
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.data.templates.seed import _DRO_SEED_X0
from e2m2e.status import ConvergenceState, FailureCause

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.high_fidelity_reference import (  # noqa: E402
    ReferenceSolution,
    _Evaluation,
    _meets_requirement,
    _node_epochs,
    _PeriodicShooting,
    _physical_residual_scale,
    _seed_nodes_on_grid,
    cr3bp_node_guess,
    solve_periodic_reference,
    solve_periodic_reference_least_squares,
)


class _UnitSynodicAxes:
    """单位长度尺度，供单位映射帧使用。"""

    @staticmethod
    def characteristic_length(et: float) -> float:
        return 1.0


class _UnitSystem:
    """帧接口只读取 ``system.synodic_axes``。"""

    synodic_axes = _UnitSynodicAxes()


class _IdentityFrame:
    """会合系与 J2000 相同的测试帧。"""

    et0 = 0.0
    time_unit = 1.0
    system = _UnitSystem()

    @staticmethod
    def to_j2000(state: np.ndarray, et: float) -> np.ndarray:
        return np.asarray(state, dtype=float).copy()

    @staticmethod
    def from_j2000(state: np.ndarray, et: float) -> np.ndarray:
        return np.asarray(state, dtype=float).copy()

    @staticmethod
    def to_j2000_matrix(et: float) -> np.ndarray:
        return np.eye(6)

    @staticmethod
    def from_j2000_matrix(et: float) -> np.ndarray:
        return np.eye(6)


class _DynamicsModel:
    """把 CR3BP 动力学适配成求解器要求的 propagate 形状。"""

    def __init__(self, dynamics: CR3BPDynamics) -> None:
        self._dynamics = dynamics

    def propagate(
        self,
        state: np.ndarray,
        t_span: tuple[float, float],
        t_eval: np.ndarray | None = None,
        with_stm: bool = False,
        max_steps: int | None = None,
    ) -> dict:
        return self._dynamics.propagate(state, t_span, t_eval=t_eval, with_stm=with_stm)


class _StuckModel:
    """传播端点与输入无关，STM 为零，用于覆盖迭代上限分支。"""

    def __init__(self, endpoint: np.ndarray) -> None:
        self._endpoint = np.asarray(endpoint, dtype=float)

    def propagate(
        self,
        state: np.ndarray,
        t_span: tuple[float, float],
        t_eval: np.ndarray | None = None,
        with_stm: bool = False,
        max_steps: int | None = None,
    ) -> dict:
        result: dict[str, np.ndarray] = {"states": self._endpoint.reshape(1, 6)}
        if with_stm:
            result["stm"] = np.zeros((1, 6, 6))
        return result


@pytest.mark.orchestration
def test_solver_closes_dro_from_perturbed_state() -> None:
    """初始状态有微小偏移时，求解器应回到 DRO 并闭合。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, _DRO_SEED_X0, None)
    assert orbit.period is not None
    state = np.asarray(orbit.states[0], dtype=float)
    period = float(orbit.period)
    guess = cr3bp_node_guess(dynamics, state, period, 4)
    guess[0, 1] += 1e-5

    solution = solve_periodic_reference(
        _DynamicsModel(dynamics),
        _IdentityFrame(),
        guess,
        period,
        max_iterations=8,
        target_position_km=1e-6,
        target_velocity_km_s=1e-9,
    )

    assert solution.status is ConvergenceState.CONVERGED
    assert solution.closure_position_km <= 1e-3
    assert solution.closure_velocity_km_s <= 1e-6
    assert solution.period_tu == pytest.approx(period, rel=1e-4)
    assert len(solution.residual_history) == solution.iterations + 1


@pytest.mark.orchestration
def test_least_squares_solver_closes_dro_with_gauge() -> None:
    """带法向规范的最小二乘求解器应闭合 CR3BP DRO。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, _DRO_SEED_X0, None)
    assert orbit.period is not None
    state = np.asarray(orbit.states[0], dtype=float)
    period = float(orbit.period)
    guess = cr3bp_node_guess(dynamics, state, period, 4)
    guess[0, 1] += 1e-5

    solution = solve_periodic_reference_least_squares(
        _DynamicsModel(dynamics),
        _IdentityFrame(),
        guess,
        period,
        max_nfev=100,
        gauge_z=float(state[2]),
        target_position_km=1e-6,
        target_velocity_km_s=1e-9,
    )

    assert solution.status is ConvergenceState.CONVERGED
    assert solution.closure_position_km <= 1e-3
    assert solution.closure_velocity_km_s <= 1e-6
    assert solution.period_tu == pytest.approx(period, rel=1e-4)


@pytest.mark.orchestration
def test_seed_nodes_are_sampled_on_the_solver_grid_in_cr3bp_time() -> None:
    """种子节点按求解器节点历元对应的 CR3BP 时间采样。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, _DRO_SEED_X0, None)
    state = np.asarray(orbit.states[0], dtype=float)
    grid_period = float(orbit.period) * 1.7
    nodes = 4
    time_unit = 2.5
    et0 = 123.0
    epochs = _node_epochs(et0, grid_period, nodes, time_unit)
    times = (epochs - et0) / time_unit

    expected = dynamics.propagate(state, (0.0, float(times[-1])), t_eval=times)["states"]
    sampled = _seed_nodes_on_grid(dynamics, state, grid_period, nodes)

    np.testing.assert_allclose(sampled, expected, rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(times, np.arange(nodes) * grid_period / nodes)


@pytest.mark.orchestration
def test_node_epochs_use_the_frame_time_unit() -> None:
    """节点历元按网格周期和帧时间单位换算，不使用未缩放的时间。"""
    epochs = _node_epochs(et0=123.0, grid_period_tu=7.5, nodes=4, time_unit_s=2.5)
    np.testing.assert_allclose(epochs, [123.0, 127.6875, 132.375, 137.0625])


@pytest.mark.orchestration
def test_physical_residual_scale_separates_position_and_velocity() -> None:
    """位置按 km、速度按 mm/s 缩放，物理单位下两者权重不同。"""
    scale = _physical_residual_scale(2, l_c=365131.0, time_unit_s=379000.0).reshape(2, 6)
    np.testing.assert_allclose(scale[:, :3], np.full((2, 3), 365131.0))
    np.testing.assert_allclose(scale[:, 3:], np.full((2, 3), 365131.0 / 379000.0 * 1e6))


def _make_solution(
    *,
    closure_position_km: float = 0.1,
    closure_velocity_km_s: float = 1e-7,
    continuity_position_km: float = 0.1,
    continuity_velocity_km_s: float = 1e-7,
) -> ReferenceSolution:
    """构造用于验收判据测试的已收敛结果对象。"""
    return ReferenceSolution(
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message="测试",
        initial_synodic=np.zeros(6),
        node_states_synodic=np.zeros((1, 6)),
        period_tu=1.0,
        iterations=1,
        closure_position_km=closure_position_km,
        closure_velocity_km_s=closure_velocity_km_s,
        max_continuity_position_km=continuity_position_km,
        max_continuity_velocity_km_s=continuity_velocity_km_s,
    )


@pytest.mark.orchestration
def test_meets_requirement_rejects_continuity_violation() -> None:
    """闭环达标但中间段跳变超限时，不得标成达到验收判据。"""
    solution = _make_solution(
        closure_position_km=0.2,
        closure_velocity_km_s=1e-8,
        continuity_position_km=2.0,
        continuity_velocity_km_s=1e-8,
    )
    assert not _meets_requirement(solution)


@pytest.mark.orchestration
def test_meets_requirement_accepts_all_residuals_within_target() -> None:
    """闭环与连续残差都在判据内时才接受。"""
    solution = _make_solution()
    assert _meets_requirement(solution)


@pytest.mark.orchestration
def test_free_period_cannot_cross_the_final_segment_start() -> None:
    """自由周期不得小于等于末段起点，避免末段反向积分。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    shooting = _PeriodicShooting(
        _DynamicsModel(dynamics),
        _IdentityFrame(),
        np.zeros((4, 6)),
        1.0,
        free_period=True,
    )
    unknowns = shooting.initial_unknowns()
    unknowns[-1] = shooting.minimum_period_tu
    with pytest.raises(ValueError, match="末段起点"):
        shooting.evaluate(unknowns, with_stm=False)


@pytest.mark.orchestration
def test_free_period_least_squares_respects_the_lower_bound() -> None:
    """最小二乘的自由周期在边界内，不会跨过末段起点。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, _DRO_SEED_X0, None)
    assert orbit.period is not None
    state = np.asarray(orbit.states[0], dtype=float)
    period = float(orbit.period)
    guess = cr3bp_node_guess(dynamics, state, period, 4)
    guess[0, 1] += 1e-5

    solution = solve_periodic_reference_least_squares(
        _DynamicsModel(dynamics),
        _IdentityFrame(),
        guess,
        period,
        max_nfev=100,
        free_period=True,
        target_position_km=1e-6,
        target_velocity_km_s=1e-9,
    )

    assert solution.status is ConvergenceState.CONVERGED
    assert solution.cause is FailureCause.NONE
    assert solution.period_tu > period * (4 - 1) / 4
    assert solution.closure_position_km <= 1e-6
    assert solution.closure_velocity_km_s <= 1e-9
    assert solution.max_continuity_position_km <= 1e-6
    assert solution.max_continuity_velocity_km_s <= 1e-9


@pytest.mark.orchestration
def test_newton_solver_reports_max_iterations_without_a_step() -> None:
    """迭代上限为零时按 MAX_ITERATIONS 如实报告，不标成收敛。"""
    solution = solve_periodic_reference(
        _StuckModel(np.ones(6)),
        _IdentityFrame(),
        np.zeros((4, 6)),
        1.0,
        max_iterations=0,
    )

    assert solution.status is ConvergenceState.MAX_ITERATIONS
    assert solution.cause is FailureCause.MAX_ITERATIONS_REACHED
    assert not _meets_requirement(solution)


@pytest.mark.orchestration
def test_newton_solver_reports_stagnation_without_a_descent_step(monkeypatch) -> None:
    """没有下降步时按 STAGNATED 报告，并保留未达标状态。"""

    def constant_evaluation(self, unknowns, *, with_stm):
        return _Evaluation(
            residual=np.ones(24),
            jacobian=np.zeros((24, 25)),
            metric=1.0,
            closure_position_km=1.0,
            closure_velocity_km_s=1.0,
            max_continuity_position_km=1.0,
            max_continuity_velocity_km_s=1.0,
        )

    monkeypatch.setattr(_PeriodicShooting, "evaluate", constant_evaluation)

    solution = solve_periodic_reference(
        _StuckModel(np.zeros(6)),
        _IdentityFrame(),
        np.zeros((4, 6)),
        1.0,
        max_iterations=2,
    )

    assert solution.status is ConvergenceState.STAGNATED
    assert solution.cause is FailureCause.STAGNATION_DETECTED
    assert not _meets_requirement(solution)
