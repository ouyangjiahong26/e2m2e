"""传播与几何绑定的参数校验约定。

覆盖三类此前会穿越到 Python 的缺陷：低推力与分段入口对空 ``t_eval``
的越界 panic、低推力入口对递减 ``t_eval`` 的静默空返回、几何入口对空
轨迹的越界 panic。另固定 6D 主循环步数耗尽的错误语义，防止静默截断
被当成成功结果。
"""

from __future__ import annotations

import math

import pytest
from kernel_helpers import requires_native_symbols

pytest.importorskip("e2m2e._integrators")

from e2m2e.integrators import (
    RkMethod,
    compute_distance_series_py,
    compute_min_distance_py,
    detect_intersection_py,
    propagate_compiled,
    propagate_compiled_lowthrust,
    propagate_compiled_lowthrust_sensitivity,
    propagate_segments_py,
)

pytestmark = pytest.mark.integrator

EARTH_MU = 398600.435507

# 6778 km 圆轨道，7D 低推力状态附初始质量 1000 kg。
_Y0_6 = [6778.0, 0.0, 0.0, 0.0, 7.668, 0.0]
_Y0_7 = [*_Y0_6, 1000.0]
_FORCES = [("point_mass", EARTH_MU)]
_THRUST = (0.5, 300.0, 0.1, 1.0, 0.0, 0.0)


@requires_native_symbols("propagate_compiled_lowthrust")
def test_lowthrust_rejects_empty_t_eval():
    """空 ``t_eval`` 应报 ValueError，而不是 Rust 侧下标越界 panic。"""
    with pytest.raises(ValueError, match="t_eval"):
        propagate_compiled_lowthrust(
            RkMethod.PD45,
            0.0,
            _Y0_7,
            10.0,
            1e-9,
            [],
            "EARTH",
            _FORCES,
            _THRUST,
            1000,
        )


@requires_native_symbols("propagate_compiled_lowthrust_sensitivity")
def test_lowthrust_sensitivity_rejects_empty_t_eval():
    """灵敏度入口同样应在进入主循环前拒绝空 ``t_eval``。"""
    with pytest.raises(ValueError, match="t_eval"):
        propagate_compiled_lowthrust_sensitivity(
            RkMethod.PD45,
            0.0,
            _Y0_7,
            10.0,
            1e-9,
            [],
            "EARTH",
            _FORCES,
            (0.5, 300.0, 0.1, 1.0, 0.0),
            1000,
        )


@requires_native_symbols("propagate_compiled_lowthrust")
def test_lowthrust_rejects_backward_t_eval():
    """递减 ``t_eval`` 不得把空轨迹当作成功返回，应明确报不支持反向。"""
    with pytest.raises(ValueError, match="backward|increase"):
        propagate_compiled_lowthrust(
            RkMethod.PD45,
            0.0,
            _Y0_7,
            10.0,
            1e-9,
            [100.0, 0.0],
            "EARTH",
            _FORCES,
            _THRUST,
            1000,
        )


@requires_native_symbols("propagate_segments_py")
def test_segments_reject_empty_segment_t_eval():
    """分段入口任一段 ``t_eval`` 为空时应报 ValueError 并指出段索引。"""
    with pytest.raises(ValueError, match="segment 0: t_eval"):
        propagate_segments_py(
            "EARTH",
            _FORCES,
            [0.0],
            [100.0],
            [_Y0_6],
            [[]],
            rtol=1e-9,
        )


@requires_native_symbols("propagate_compiled")
def test_propagate_compiled_reports_step_exhaustion():
    """步数耗尽必须报错，不得返回缺少 t_eval 末点的静默截断结果。"""
    with pytest.raises(RuntimeError, match="max_steps"):
        propagate_compiled(
            RkMethod.PD45,
            0.0,
            _Y0_6,
            10.0,
            1e-9,
            [0.0, 100.0],
            "EARTH",
            _FORCES,
            1,
        )


@pytest.mark.parametrize(
    ("func", "args"),
    [
        (compute_distance_series_py, ([], [1.0, 0.0, 0.0, 0.0, 1.0, 0.0])),
        (compute_min_distance_py, ([], [1.0, 0.0, 0.0, 0.0, 1.0, 0.0])),
        (detect_intersection_py, ([], [1.0, 0.0, 0.0, 0.0, 1.0, 0.0], 1.0)),
    ],
)
def test_geometry_rejects_empty_trajectory(func, args):
    """空轨迹或空轨道采样应报 ValueError，而不是索引越界 panic。"""
    with pytest.raises(ValueError):
        func(*args)


def test_geometry_rejects_empty_orbit_samples():
    """空轨道采样与空轨迹同等对待。"""
    with pytest.raises(ValueError):
        compute_min_distance_py([*_Y0_6], [])


@requires_native_symbols("propagate_segments_py")
def test_segments_support_zero_velocity_initial_state():
    """零速度初值不得被 1e-6 倍区间的小步上限拆成上百万步后报错。"""
    state = [6778.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    segments = propagate_segments_py(
        "EARTH",
        _FORCES,
        [0.0],
        [1.0],
        [state],
        [[0.0, 1.0]],
        rtol=1e-9,
    )
    states = segments[0]
    assert len(states) == 2
    assert all(math.isfinite(x) for x in states[1])
    # 径向自由下落 1 秒，位置应略小于初始半径
    assert states[1][0] < state[0]


@requires_native_symbols("propagate_segments_py")
def test_segments_accept_first_point_within_t0_tolerance():
    """段首点落在 seg_t0 容差内时按 t0 处理，不得把步长设成反号。"""
    state = [6778.0, 0.0, 0.0, 0.0, 7.668, 0.0]
    segments = propagate_segments_py(
        "EARTH",
        _FORCES,
        [0.0],
        [1.0],
        [state],
        [[-5e-7, 1.0]],
        rtol=1e-9,
    )
    assert len(segments[0]) == 2
    assert all(math.isfinite(x) for x in segments[0][-1])


@requires_native_symbols("propagate_compiled")
def test_propagate_compiled_rejects_non_monotonic_t_eval():
    """正向积分收到回折的 t_eval 应报 ValueError，而不是静默错位输出。"""
    with pytest.raises(ValueError, match="monotonically increasing"):
        propagate_compiled(
            RkMethod.PD45, 0.0, _Y0_6, 10.0, 1e-9, [0.0, 10.0, 8.0, 12.0], "EARTH", _FORCES, 1000
        )


@requires_native_symbols("propagate_compiled")
def test_propagate_compiled_rejects_out_of_range_backward_t_eval():
    """反向 t_eval 不得落在 t0 的顺向一侧。"""
    with pytest.raises(ValueError, match="within"):
        propagate_compiled(
            RkMethod.PD45, 10.0, _Y0_6, 10.0, 1e-9, [12.0, 1.0], "EARTH", _FORCES, 1000
        )


@requires_native_symbols("propagate_compiled")
def test_propagate_compiled_rejects_reversed_backward_t_eval():
    """反向 t_eval 必须单调递减，回折时应报 ValueError。"""
    with pytest.raises(ValueError, match="monotonically decreasing"):
        propagate_compiled(
            RkMethod.PD45, 10.0, _Y0_6, 10.0, 1e-9, [5.0, 5.5, 1.0], "EARTH", _FORCES, 1000
        )


@requires_native_symbols("propagate_compiled")
def test_propagate_compiled_supports_backward_t_eval():
    """单调递减的 t_eval 仍按反向积分执行，输出时间与输入逐点对应。"""
    result = propagate_compiled(
        RkMethod.PD45, 10.0, _Y0_6, 10.0, 1e-9, [10.0, 5.0, 0.0], "EARTH", _FORCES, 1000
    )
    assert result["time"] == [10.0, 5.0, 0.0]
    assert all(math.isfinite(x) for state in result["states"] for x in state)
