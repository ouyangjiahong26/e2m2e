"""高保真参考轨迹脚本的低阶回归（#954）。

用 CR3BP 代替全模型，用单位映射帧代替会合系与 J2000 的仿射变换，验证
多重打靶求解器能从受扰初值收敛并闭合。全模型入口只在研究脚本里运行，
不在默认 pytest 里运行。
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.data.templates.seed import _DRO_SEED_X0
from e2m2e.exceptions import PropagationFailure
from e2m2e.status import ConvergenceState, FailureCause

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

import scripts.research.high_fidelity_reference as reference_module  # noqa: E402
from scripts.research.high_fidelity_reference import (  # noqa: E402
    EpochResult,
    InvalidPeriodError,
    ReferenceSolution,
    _dump_json,
    _Evaluation,
    _exit_code,
    _format_markdown,
    _json_payload,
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
    """参考闭合残差达标但中间段跳变超限时，不得标成达到验收判据。"""
    solution = _make_solution(
        closure_position_km=0.2,
        closure_velocity_km_s=1e-8,
        continuity_position_km=2.0,
        continuity_velocity_km_s=1e-8,
    )
    assert not _meets_requirement(solution)


@pytest.mark.orchestration
def test_meets_requirement_accepts_all_residuals_within_target() -> None:
    """参考闭合残差与连续残差都在判据内时才接受。"""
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


@pytest.mark.orchestration
def test_solver_reports_infeasible_period(monkeypatch: pytest.MonkeyPatch) -> None:
    """求解器遇到非法末段周期时返回 INFEASIBLE/INVALID_PERIOD。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, _DRO_SEED_X0, None)
    assert orbit.period is not None
    state = np.asarray(orbit.states[0], dtype=float)
    period = float(orbit.period)
    guess = cr3bp_node_guess(dynamics, state, period, 4)

    def invalid_unknowns(shooting: _PeriodicShooting) -> np.ndarray:
        values = np.concatenate([shooting.guess.ravel(), [shooting.period_guess]])
        values[-1] = 0.5 * shooting.minimum_period_tu
        return values

    monkeypatch.setattr(_PeriodicShooting, "initial_unknowns", invalid_unknowns)
    solution = solve_periodic_reference(_DynamicsModel(dynamics), _IdentityFrame(), guess, period)

    assert solution.status is ConvergenceState.INFEASIBLE
    assert solution.cause is FailureCause.INVALID_PERIOD
    assert "末段起点" in solution.message


@pytest.mark.orchestration
def test_non_positive_period_reported() -> None:
    """非正初始周期返回 INFEASIBLE/INVALID_PERIOD。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, _DRO_SEED_X0, None)
    assert orbit.period is not None
    guess = cr3bp_node_guess(
        dynamics, np.asarray(orbit.states[0], dtype=float), float(orbit.period), 4
    )
    solution = solve_periodic_reference(_DynamicsModel(dynamics), _IdentityFrame(), guess, 0.0)
    assert solution.status is ConvergenceState.INFEASIBLE
    assert solution.cause is FailureCause.INVALID_PERIOD


@pytest.mark.orchestration
def test_invalid_node_count_raises() -> None:
    """节点数非正时构造多重打靶直接报错。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    with pytest.raises(ValueError, match="节点数"):
        _PeriodicShooting(
            _DynamicsModel(dynamics),
            _IdentityFrame(),
            np.zeros((0, 6)),
            1.0,
        )


def _epoch_result(*, meets: bool, status: str, cause: str) -> EpochResult:
    """构造用于报告路径测试的历元结果。"""
    return EpochResult(
        epoch="2026-01-01T00:00:00",
        et0=0.0,
        time_unit_s=1.0,
        node_epochs=[0.0],
        characteristic_length_km=1.0,
        seed_j2000=np.zeros(6),
        seed_synodic=np.zeros(6),
        initial_j2000=np.zeros(6),
        initial_synodic=np.zeros(6),
        period_guess_tu=1.0,
        period_tu=1.0,
        period_seed_tu=1.0,
        status=status,
        cause=cause,
        message="test",
        converged=meets,
        meets_requirement=meets,
        closure_position_km=0.0 if meets else 123.0,
        closure_velocity_km_s=0.0 if meets else 1e-3,
        max_continuity_position_km=0.0 if meets else 321.0,
        max_continuity_velocity_km_s=0.0,
        correction_position_km=0.0,
        correction_velocity_m_s=0.0,
        arc_max_position_km=0.0,
        arc_max_velocity_m_s=0.0,
        iterations=1,
        elapsed_s=1.0,
        residual_history=[1.0, 2.0],
        node_states_synodic=np.zeros((1, 6)),
    )


def _report_config() -> dict:
    """返回报告路径测试使用的完整求解配置。"""
    return {
        "epochs": ["2026-01-01T00:00:00"],
        "nodes": 16,
        "grid": 33,
        "amplitude": 0.0255,
        "section_phase_z": 1.5 * np.pi,
        "earth_degree": 10,
        "moon_degree": 360,
        "srp_area": 5.0,
        "srp_mass": 500.0,
        "srp_cr": 1.5,
        "solver": "least-squares",
        "free_period": False,
        "gauge_z": True,
        "gauge_weight": 100.0,
        "max_iterations": 2,
        "max_nfev": 200,
        "max_steps": 200000,
    }


@pytest.mark.orchestration
def test_markdown_json_and_exit_code_report_status() -> None:
    """报告表同时给出收敛状态与 cause，JSON 带完整配置。"""
    failed = _epoch_result(meets=False, status="stagnated", cause="stagnation_detected")
    config = _report_config()
    text = _format_markdown([failed], config)
    assert "stagnated/stagnation_detected" in text
    assert "未闭合" in text
    assert "solver=least-squares" in text
    assert "free_period=False" in text
    assert "max_iterations=2" in text

    payload = _json_payload([failed], config)
    assert payload["config"]["solver"] == "least-squares"
    assert payload["config"]["free_period"] is False
    assert payload["config"]["gauge_z"] is True
    assert payload["config"]["max_iterations"] == 2
    assert payload["config"]["max_nfev"] == 200
    assert payload["config"]["max_steps"] == 200000
    assert _exit_code([failed]) == 1

    ok = _epoch_result(meets=True, status="converged", cause="none")
    assert "converged/none" in _format_markdown([ok], config)
    assert "已闭合" in _format_markdown([ok], config)
    assert _exit_code([ok]) == 0


def _constant_evaluation(metric: float = 1.0, size: int = 24, columns: int = 25) -> _Evaluation:
    """返回不下降的常量评估，用于线搜索与预算测试。"""
    return _Evaluation(
        residual=np.ones(size),
        jacobian=np.zeros((size, columns)),
        metric=metric,
        closure_position_km=1.0,
        closure_velocity_km_s=1.0,
        max_continuity_position_km=1.0,
        max_continuity_velocity_km_s=1.0,
    )


@pytest.mark.orchestration
def test_line_search_mixed_invalid_and_valid_candidates_stays_stagnated(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """部分候选非法但有合法候选未下降时，不报 INFEASIBLE。"""
    calls = {"count": 0}

    def mixed_evaluation(self, unknowns, *, with_stm):
        calls["count"] += 1
        if calls["count"] == 2:
            raise InvalidPeriodError(0.0, 1.0)
        return _constant_evaluation()

    monkeypatch.setattr(_PeriodicShooting, "evaluate", mixed_evaluation)
    solution = solve_periodic_reference(
        _StuckModel(np.zeros(6)),
        _IdentityFrame(),
        np.zeros((4, 6)),
        1.0,
        max_iterations=2,
    )

    assert calls["count"] > 2
    assert solution.status is ConvergenceState.STAGNATED
    assert solution.cause is FailureCause.STAGNATION_DETECTED
    assert "INVALID_PERIOD" not in solution.message


@pytest.mark.orchestration
def test_line_search_all_invalid_candidates_report_infeasible(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """线搜索全部候选周期非法时才返回 INFEASIBLE。"""
    calls = {"count": 0}

    def all_invalid_evaluation(self, unknowns, *, with_stm):
        calls["count"] += 1
        if calls["count"] == 1:
            return _constant_evaluation()
        raise InvalidPeriodError(0.0, 1.0)

    monkeypatch.setattr(_PeriodicShooting, "evaluate", all_invalid_evaluation)
    solution = solve_periodic_reference(
        _StuckModel(np.zeros(6)),
        _IdentityFrame(),
        np.zeros((4, 6)),
        1.0,
    )

    assert solution.status is ConvergenceState.INFEASIBLE
    assert solution.cause is FailureCause.INVALID_PERIOD


@pytest.mark.orchestration
def test_attempt_budget_exhaustion_reports_stagnation(monkeypatch: pytest.MonkeyPatch) -> None:
    """信赖域未到下限但尝试预算先耗尽时按停滞报告。"""

    def constant_evaluation(self, unknowns, *, with_stm):
        return _constant_evaluation()

    monkeypatch.setattr(_PeriodicShooting, "evaluate", constant_evaluation)
    solution = solve_periodic_reference(
        _StuckModel(np.zeros(6)),
        _IdentityFrame(),
        np.zeros((4, 6)),
        1.0,
        max_iterations=1,
    )

    assert solution.status is ConvergenceState.STAGNATED
    assert solution.cause is FailureCause.STAGNATION_DETECTED
    assert "尝试预算耗尽" in solution.message


class _FailingModel:
    """传播抛真实 PropagationFailure 的模型，用于失败状态测试。"""

    @staticmethod
    def propagate(*args, **kwargs):
        raise PropagationFailure("步长塌缩到机器精度地板")


class _LateStmFailingModel(_DynamicsModel):
    """状态传播正常，STM 调用超过预算后抛真实 PropagationFailure。"""

    def __init__(self, dynamics: CR3BPDynamics, stm_budget: int) -> None:
        super().__init__(dynamics)
        self._stm_budget = stm_budget
        self._stm_calls = 0

    def propagate(
        self,
        state: np.ndarray,
        t_span: tuple[float, float],
        t_eval: np.ndarray | None = None,
        with_stm: bool = False,
        max_steps: int | None = None,
    ) -> dict:
        if with_stm:
            self._stm_calls += 1
            if self._stm_calls > self._stm_budget:
                raise PropagationFailure("步长塌缩到机器精度地板")
        return super().propagate(
            state, t_span, t_eval=t_eval, with_stm=with_stm, max_steps=max_steps
        )


@pytest.mark.orchestration
def test_least_squares_propagation_failure_reported() -> None:
    """最小二乘传播失败时返回 FAILED/INTEGRATION_FAILED。"""
    solution = solve_periodic_reference_least_squares(
        _FailingModel(),
        _IdentityFrame(),
        np.zeros((4, 6)),
        1.0,
        max_nfev=2,
    )

    assert solution.status is ConvergenceState.FAILED
    assert solution.cause is FailureCause.INTEGRATION_FAILED
    assert "传播失败" in solution.message
    assert "PropagationFailure" in solution.message


@pytest.mark.orchestration
def test_least_squares_non_positive_period_reported() -> None:
    """最小二乘入口遇到非正初始周期时返回 INFEASIBLE。"""
    solution = solve_periodic_reference_least_squares(
        _StuckModel(np.zeros(6)),
        _IdentityFrame(),
        np.zeros((4, 6)),
        0.0,
        max_nfev=2,
    )

    assert solution.status is ConvergenceState.INFEASIBLE
    assert solution.cause is FailureCause.INVALID_PERIOD
    assert "末段起点" in solution.message


@pytest.mark.orchestration
def test_dump_json_writes_null_for_non_finite_values(tmp_path: Path) -> None:
    """INFEASIBLE 的 NaN 残差写入文件时转成 null，输出严格 JSON。"""
    failed = _epoch_result(meets=False, status="infeasible", cause="invalid_period")
    failed = replace(
        failed,
        closure_position_km=float("nan"),
        closure_velocity_km_s=float("nan"),
        max_continuity_position_km=float("nan"),
        max_continuity_velocity_km_s=float("nan"),
        residual_history=[float("nan"), 1.0],
    )
    text = _dump_json([failed], _report_config())
    assert "NaN" not in text
    assert "Infinity" not in text

    path = tmp_path / "reference.json"
    path.write_text(text, encoding="utf-8")
    payload = json.loads(path.read_text(encoding="utf-8"))
    result = payload["results"][0]
    assert result["closure_position_km"] is None
    assert result["closure_velocity_km_s"] is None
    assert result["max_continuity_position_km"] is None
    assert result["residual_history"][0] is None
    assert result["residual_history"][1] == 1.0


@pytest.mark.orchestration
def test_newton_initial_propagation_failure_reported() -> None:
    """牛顿初始评估遇到真实 PropagationFailure 时返回 FAILED/INTEGRATION_FAILED。"""
    solution = solve_periodic_reference(
        _FailingModel(),
        _IdentityFrame(),
        np.zeros((4, 6)),
        1.0,
        max_iterations=1,
    )

    assert solution.status is ConvergenceState.FAILED
    assert solution.cause is FailureCause.INTEGRATION_FAILED
    assert "PropagationFailure" in solution.message


@pytest.mark.orchestration
def test_newton_line_search_propagation_failure_reported(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """牛顿线搜索全部候选传播失败时返回 FAILED/INTEGRATION_FAILED。"""
    calls = {"count": 0}

    def failing_evaluation(self, unknowns, *, with_stm):
        calls["count"] += 1
        if calls["count"] == 1:
            return _constant_evaluation()
        raise PropagationFailure("步长塌缩到机器精度地板")

    monkeypatch.setattr(_PeriodicShooting, "evaluate", failing_evaluation)
    solution = solve_periodic_reference(
        _StuckModel(np.zeros(6)),
        _IdentityFrame(),
        np.zeros((4, 6)),
        1.0,
        max_iterations=1,
    )

    assert solution.status is ConvergenceState.FAILED
    assert solution.cause is FailureCause.INTEGRATION_FAILED
    assert "PropagationFailure" in solution.message


@pytest.mark.orchestration
def test_newton_stm_failure_after_accepted_candidate_reported() -> None:
    """状态传播成功、补算 STM 失败时返回 FAILED 并保留已有历史。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, _DRO_SEED_X0, None)
    assert orbit.period is not None
    state = np.asarray(orbit.states[0], dtype=float)
    period = float(orbit.period)
    guess = cr3bp_node_guess(dynamics, state, period, 4)
    guess[0, 1] += 1e-5
    model = _LateStmFailingModel(dynamics, stm_budget=guess.shape[0])

    solution = solve_periodic_reference(
        model,
        _IdentityFrame(),
        guess,
        period,
        max_iterations=1,
        target_position_km=1e-6,
        target_velocity_km_s=1e-9,
    )

    assert solution.status is ConvergenceState.FAILED
    assert solution.cause is FailureCause.INTEGRATION_FAILED
    assert "PropagationFailure" in solution.message
    assert solution.residual_history


class _StmFailingModel:
    """状态传播成功、取 STM 时抛指定异常的模型。"""

    def __init__(self, error: BaseException) -> None:
        self._error = error

    def propagate(self, *args, **kwargs):
        if kwargs.get("with_stm"):
            raise self._error
        return {"states": np.zeros((1, 6))}


@pytest.mark.orchestration
def test_least_squares_capability_error_reported() -> None:
    """with_stm 能力不支持时返回 FAILED/BACKEND_FAILURE 并保留历史。"""
    solution = solve_periodic_reference_least_squares(
        _StmFailingModel(NotImplementedError("with_stm unsupported")),
        _IdentityFrame(),
        np.zeros((4, 6)),
        1.0,
        max_nfev=2,
    )

    assert solution.status is ConvergenceState.FAILED
    assert solution.cause is FailureCause.BACKEND_FAILURE
    assert "NotImplementedError" in solution.message
    assert solution.residual_history


@pytest.mark.orchestration
def test_least_squares_input_error_reported() -> None:
    """模型输入或配置错误返回 FAILED/INVALID_INPUT 并保留历史。"""
    solution = solve_periodic_reference_least_squares(
        _StmFailingModel(ValueError("bad config")),
        _IdentityFrame(),
        np.zeros((4, 6)),
        1.0,
        max_nfev=2,
    )

    assert solution.status is ConvergenceState.FAILED
    assert solution.cause is FailureCause.INVALID_INPUT
    assert "ValueError" in solution.message
    assert solution.residual_history


@pytest.mark.orchestration
def test_least_squares_internal_error_reported(monkeypatch: pytest.MonkeyPatch) -> None:
    """least_squares 自身错误单独报 FAILED/UNKNOWN，保留已有残差历史。"""

    def fake_least_squares(fun, x0, **kwargs):
        fun(np.asarray(x0, dtype=float))
        raise ValueError("scipy 初始化失败")

    monkeypatch.setattr(reference_module, "least_squares", fake_least_squares)
    solution = solve_periodic_reference_least_squares(
        _StuckModel(np.zeros(6)),
        _IdentityFrame(),
        np.zeros((4, 6)),
        1.0,
        max_nfev=2,
    )

    assert solution.status is ConvergenceState.FAILED
    assert solution.cause is FailureCause.UNKNOWN
    assert "least_squares 失败" in solution.message
    assert solution.residual_history
