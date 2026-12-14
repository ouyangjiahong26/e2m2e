"""固定状态转移终端测试。"""

from __future__ import annotations

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.transfer.terminal import StateTerminal

pytestmark = pytest.mark.orchestration


@pytest.fixture
def dynamics(earth_moon_system):
    return CR3BPDynamics(system=earth_moon_system)


@pytest.fixture
def fixed_state():
    return np.array([0.9, 0.1, 0.0, 0.0, 0.5, 0.0])


def test_get_initial_state_returns_copy(fixed_state):
    """固定状态可以读出，修改返回值不会改动终端。"""
    terminal = StateTerminal(fixed_state, time=5.0)
    state = terminal.get_initial_state()
    state[0] = 999.0

    np.testing.assert_array_equal(terminal.state, fixed_state)


def test_get_arrival_state_ignores_time_and_dynamics(fixed_state, dynamics):
    """固定终端直接返回位置与速度。"""
    terminal = StateTerminal(fixed_state, time=5.0)
    pos1, vel1 = terminal.get_arrival_state(t_ins=0.0, dynamics=dynamics)
    pos2, vel2 = terminal.get_arrival_state(t_ins=100.0, dynamics=dynamics)

    np.testing.assert_array_equal(pos1, fixed_state[:3])
    np.testing.assert_array_equal(vel1, fixed_state[3:6])
    np.testing.assert_array_equal(pos1, pos2)
    np.testing.assert_array_equal(vel1, vel2)


def test_state_and_time_are_normalized():
    """列表状态和整数时刻转换为计算使用的数值类型。"""
    terminal = StateTerminal([1, 2, 3, 4, 5, 6], time=5)

    assert terminal.state.dtype == np.float64
    assert isinstance(terminal.time, float)
