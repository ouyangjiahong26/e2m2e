"""Rust solve_ivp_events 绑定约定测试。

覆盖终止事件步内求精、非终止事件、方向过滤、多事件与空事件列表。
事件语义与 scipy solve_ivp 一致（ADR 0023 允许的差异除外）。
经 Dynamics 编排层的事件测试见 ``tests/algorithm/dynamics/test_events.py``。
"""

import sys

import numpy as np
import pytest

from e2m2e.integrators import RkMethod, solve_ivp_events

pytestmark = pytest.mark.integrator


def _falling(t, state):  # noqa: ARG001
    """y'' = -1：y(t) = 1 - t^2/2，v(t) = -t。"""
    return np.array([state[1], -1.0])


def _falling_ground(t, state):  # noqa: ARG001
    """地面事件：y = 0 时 t = sqrt(2)。"""
    return state[0]


def test_terminal_event_refines_in_step():
    """终止事件应返回事件索引、步内求精时刻与事件态。"""
    result = solve_ivp_events(
        (0.0, 5.0),
        [1.0, 0.0],
        np.linspace(0.0, 5.0, 6),
        1e-12,
        1e-12,
        _falling,
        [(_falling_ground, True, 0.0)],
        method=RkMethod.PD45,
        max_step=0.01,
    )

    assert result["terminal_event"] == 0
    assert result["time"][-1] == pytest.approx(np.sqrt(2.0), abs=1e-3)
    assert result["states"][-1][0] == pytest.approx(0.0, abs=1e-3)
    assert result["t_events"][0][0] == pytest.approx(np.sqrt(2.0), abs=1e-3)


def test_nonterminal_event_continues_to_tf():
    """非终止事件记录触发时刻，积分继续到 t_span 终点。"""
    result = solve_ivp_events(
        (0.0, 5.0),
        [1.0, 0.0],
        np.linspace(0.0, 5.0, 6),
        1e-12,
        1e-12,
        _falling,
        [(_falling_ground, False, 0.0)],
        method=RkMethod.PD45,
        max_step=0.01,
    )

    assert result["terminal_event"] is None
    assert result["time"][-1] == pytest.approx(5.0)
    assert result["t_events"][0][0] == pytest.approx(np.sqrt(2.0), abs=1e-3)


def test_direction_filter_records_only_upward_crossings():
    """direction=+1 只记上行穿越（g 由负到正）。

    谐振子 y = cos t 在 [0, 2 pi] 内两次过零：pi/2 下行（由正变负）、
    3 pi/2 上行（由负变正）。direction=+1 应只记 3 pi/2。
    """

    def harmonic(t, state):  # noqa: ARG001
        return np.array([state[1], -state[0]])

    def crossing(t, state):  # noqa: ARG001
        return state[0]

    result = solve_ivp_events(
        (0.0, 2.0 * np.pi),
        [1.0, 0.0],
        np.linspace(0.0, 2.0 * np.pi, 21),
        1e-12,
        1e-12,
        harmonic,
        [(crossing, False, 1.0)],
        method=RkMethod.PD45,
        max_step=0.01,
    )

    assert result["terminal_event"] is None
    assert len(result["t_events"][0]) == 1
    assert result["t_events"][0][0] == pytest.approx(3.0 * np.pi / 2.0, abs=1e-3)


def test_multiple_events_recorded_per_event():
    """多个事件各自记录在独立列表（t_events[i] 对应 events[i]）。"""

    def half_way(t, state):  # noqa: ARG001
        """y = 0.5 时 t = 1。"""
        return state[0] - 0.5

    result = solve_ivp_events(
        (0.0, 5.0),
        [1.0, 0.0],
        np.linspace(0.0, 5.0, 6),
        1e-12,
        1e-12,
        _falling,
        [(_falling_ground, False, 0.0), (half_way, False, 0.0)],
        method=RkMethod.PD45,
        max_step=0.01,
    )

    assert result["terminal_event"] is None
    assert len(result["t_events"]) == 2
    assert result["t_events"][0][0] == pytest.approx(np.sqrt(2.0), abs=1e-3)
    assert result["t_events"][1][0] == pytest.approx(1.0, abs=1e-3)


def test_no_events_behaves_like_plain_integration():
    """events=[] 时等价普通积分，事件键为空。"""
    result = solve_ivp_events(
        (0.0, 5.0),
        [1.0, 0.0],
        np.linspace(0.0, 5.0, 6),
        1e-12,
        1e-12,
        _falling,
        [],
        method=RkMethod.PD45,
    )

    assert result["terminal_event"] is None
    assert len(result["t_events"]) == 0
    assert len(result["y_events"]) == 0
    assert result["time"][-1] == pytest.approx(5.0)


def _oscillator(t, state):  # noqa: ARG001
    """y'' = -y：y(t) = A cos t，v(t) = -A sin t。"""
    return np.array([state[1], -state[0]])


def _oscillator_step_count_and_error(amplitude, rtol, atol, method, max_step=10.0):
    """积分区间 0 到 10 的谐振子，返回 ``(步数, 末态误差的 L2 范数)``。"""
    t_end = 10.0
    result = solve_ivp_events(
        (0.0, t_end),
        [amplitude, 0.0],
        [0.0, t_end],
        rtol,
        atol,
        _oscillator,
        [],
        method=method,
        max_step=max_step,
    )
    exact = amplitude * np.array([np.cos(t_end), -np.sin(t_end)])
    error = np.linalg.norm(np.asarray(result["states"][-1]) - exact)
    return result["n_steps"], error


@pytest.mark.parametrize("method", [RkMethod.RK89, RkMethod.PD78])
def test_step_count_grows_as_rtol_tightens(method):
    """每步误差判据含 rtol：rtol 收紧时步数依次增加。"""
    steps = [
        _oscillator_step_count_and_error(1.0, rtol, 1e-14, method)[0]
        for rtol in (1e-2, 1e-6, 1e-10)
    ]

    assert steps[0] < steps[1] < steps[2], f"步数未随 rtol 收紧而增加：{steps}"


@pytest.mark.parametrize("method", [RkMethod.RK89, RkMethod.PD78])
def test_tighter_rtol_lowers_end_state_error(method):
    """rtol 取 1e-10 的末态误差比取 1e-2 时至少小两个数量级。"""
    _, loose = _oscillator_step_count_and_error(1.0, 1e-2, 1e-14, method)
    _, tight = _oscillator_step_count_and_error(1.0, 1e-10, 1e-14, method)

    assert tight < loose / 100.0, f"末态误差未随 rtol 收紧而下降：{loose=:.3e} {tight=:.3e}"


def test_step_count_grows_as_atol_tightens_when_atol_governs():
    """每步误差判据含 atol：atol 支配判据时步数随 atol 收紧而增加。

    振幅 1e-6 下 rtol * |y| 约为 1e-16，远小于两个 atol 取值，判据由 atol 决定。
    """
    steps = [
        _oscillator_step_count_and_error(1e-6, 1e-10, atol, RkMethod.RK89)[0]
        for atol in (1e-12, 1e-14)
    ]

    assert steps[0] < steps[1], f"步数未随 atol 收紧而增加：{steps}"


def test_small_amplitude_error_does_not_depend_on_max_step():
    """小量级解的精度由容差控制而不依赖 max_step：相对末态误差不超过 1e-8。"""
    amplitude = 1e-6
    _, error = _oscillator_step_count_and_error(
        amplitude, 1e-10, 1e-18, RkMethod.RK89, max_step=None
    )

    assert error / amplitude < 1e-8, f"相对末态误差 {error / amplitude:.3e}"


def _bounded_oscillator(t, state):
    """y'' = -y，右端只在 t <= 1 时有效（issue #937 的复现脚本）。"""
    if t > 1.0:
        raise ValueError(f"右端在 t={t!r} 被求值，超出 [0, 1]")
    return np.array([state[1], -state[0]])


def _unit_interval_t_eval():
    return np.linspace(0.0, 1.0, 11)


def test_rk89_rhs_failure_raises_instead_of_truncating():
    """RK89 末步越过区间终点时抛出右端异常，不静默返回 10 / 11 个点（#937）。"""
    with pytest.raises(ValueError, match=r"超出 \[0, 1\]") as excinfo:
        solve_ivp_events(
            (0.0, 1.0),
            [1.0, 0.0],
            _unit_interval_t_eval(),
            1e-10,
            1e-12,
            _bounded_oscillator,
            [],
            method=RkMethod.RK89,
            max_step=0.1,
        )

    # 3.11 起把失败时刻写进异常说明，调用方不必再靠比较返回点数发现问题。
    if sys.version_info >= (3, 11):
        notes = excinfo.value.__notes__
        assert any("t=" in note for note in notes), notes


def test_rhs_failure_at_initial_point_raises():
    """右端在初值处失败时抛出，不返回只含初值的结果。"""

    def broken(t, state):  # noqa: ARG001
        raise RuntimeError("初值处不可用")

    with pytest.raises(RuntimeError, match="初值处不可用"):
        solve_ivp_events((0.0, 1.0), [1.0, 0.0], _unit_interval_t_eval(), 1e-10, 1e-12, broken, [])


def test_pd78_never_evaluates_rhs_outside_interval():
    """节点不超过 1 的 PD78 在区间终点收步，右端求值不越界，返回全部输出点。"""
    evaluated = []

    def recording(t, state):
        evaluated.append(t)
        return np.array([state[1], -state[0]])

    result = solve_ivp_events(
        (0.0, 1.0),
        [1.0, 0.0],
        _unit_interval_t_eval(),
        1e-10,
        1e-12,
        recording,
        [],
        method=RkMethod.PD78,
        max_step=0.1,
    )

    assert len(result["time"]) == 11
    assert max(evaluated) <= 1.0
