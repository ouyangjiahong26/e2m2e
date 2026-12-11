"""高保真相对 STM 线性有效域脚本的低阶回归（#956）。

用 CR3BP 与合成误差向量验证误差定义、阈值边界与方向映射。SPICE 全模型
与长弧算例只在研究脚本里运行，不在默认 pytest 里运行。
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

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.linear_validity_domain import (  # noqa: E402
    CaseResult,
    ThresholdBoundary,
    _boundary_from_item,
    _boundary_text,
    _format_error,
    _json_safe,
    _propagate_state,
    build_study_model,
    direction_offset_j2000,
    error_matrix,
    relative_state_error,
    threshold_boundary,
)

pytestmark = pytest.mark.orchestration


def test_direction_offset_uses_lvlh_columns() -> None:
    """径向、沿轨与法向分别取旋转矩阵的三列，相对速度为零。"""
    rotation = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, 0.0, -1.0],
            [0.0, 1.0, 0.0],
        ]
    )
    radial = direction_offset_j2000(rotation, "radial", 2.5)
    along_track = direction_offset_j2000(rotation, "along_track", 2.5)
    normal = direction_offset_j2000(rotation, "normal", 2.5)

    np.testing.assert_allclose(radial, [2.5, 0.0, 0.0, 0.0, 0.0, 0.0])
    np.testing.assert_allclose(along_track, [0.0, 0.0, 2.5, 0.0, 0.0, 0.0])
    np.testing.assert_allclose(normal, [0.0, -2.5, 0.0, 0.0, 0.0, 0.0])

    with pytest.raises(ValueError, match="未知方向"):
        direction_offset_j2000(rotation, "cross_track", 1.0)
    with pytest.raises(ValueError, match="不能为负"):
        direction_offset_j2000(rotation, "radial", -1.0)


def test_relative_state_error_falls_back_to_initial_magnitude() -> None:
    """终值范数小于初始范数时，分母改用初始范数。"""
    linear = np.array([0.1, 0.0, 0.0, 1e-6, 0.0, 0.0])
    nonlinear = np.zeros(6)
    initial = np.array([1.0, 0.0, 0.0, 1e-3, 0.0, 0.0])

    position, velocity, pos_denom, vel_denom, floor_used = relative_state_error(
        linear, nonlinear, initial
    )

    assert position == pytest.approx(0.1)
    assert velocity == pytest.approx(1e-3)
    assert pos_denom == pytest.approx(1.0)
    assert vel_denom == pytest.approx(1e-3)
    assert floor_used


def test_relative_state_error_returns_none_for_zero_denominator() -> None:
    """终值与初始状态都为零时不做除法，返回空值。"""
    position, velocity, pos_denom, vel_denom, floor_used = relative_state_error(
        np.ones(6), np.zeros(6), np.zeros(6)
    )

    assert position is None
    assert velocity is None
    assert pos_denom == 0.0
    assert vel_denom == 0.0
    assert not floor_used


def test_threshold_boundary_interpolates_in_log_space() -> None:
    """边界落在两格点之间时按 log10 误差插值。"""
    boundary = threshold_boundary(
        [0.1, 1.0, 10.0, 100.0],
        [1e-4, 1e-3, 0.1, 1.0],
        0.05,
    )

    assert boundary.status == "ok"
    assert boundary.value == pytest.approx(7.071, rel=1e-3)
    assert boundary.lower == 1.0
    assert boundary.upper == 10.0


def test_threshold_boundary_reports_grid_edges() -> None:
    """全部超阈值或全部在阈值内时，如实标记网格外边界。"""
    below = threshold_boundary([0.1, 1.0], [0.2, 0.3], 0.05)
    above = threshold_boundary([0.1, 1.0], [0.01, 0.02], 0.05)
    empty = threshold_boundary([0.1, 1.0], [np.nan, np.nan], 0.05)

    assert below == ThresholdBoundary(value=None, status="below_grid", upper=0.1)
    assert above.status == "above_grid"
    assert above.value == 1.0
    assert above.lower == 1.0
    assert empty.status == "no_data"
    assert empty.value is None

    with pytest.raises(ValueError, match="须为正数"):
        threshold_boundary([0.1, 1.0], [0.01, 0.02], 0.0)


def _cr3bp_relative_error(
    dynamics: CR3BPDynamics,
    state: np.ndarray,
    period: float,
    separation_km: float,
) -> float:
    """沿会合系 x 方向偏移，返回一周期后的位置相对误差。"""
    result = dynamics.propagate(state, (0.0, period), t_eval=[period], with_stm=True)
    target_end = np.asarray(result["states"], dtype=float)[-1]
    stm = np.asarray(result["stm"], dtype=float)[-1]
    delta = np.zeros(6)
    delta[0] = separation_km / float(dynamics.system.characteristic_length)
    tracker_end = np.asarray(
        dynamics.propagate(state + delta, (0.0, period), t_eval=[period])["states"],
        dtype=float,
    )[-1]
    rho_nonlinear = tracker_end - target_end
    rho_linear = stm @ delta
    position, _, _, _, _ = relative_state_error(rho_linear, rho_nonlinear, delta)
    assert position is not None
    return position


def test_cr3bp_error_grows_with_separation() -> None:
    """一周期 CR3BP 相对误差随分离量单调增长，阈值边界落在网格内。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, _DRO_SEED_X0, None)
    state = np.asarray(orbit.states[0], dtype=float)
    assert orbit.period is not None
    period = float(orbit.period)

    separations = [1.0, 10.0, 100.0, 1000.0]
    errors = [
        _cr3bp_relative_error(dynamics, state, period, separation) for separation in separations
    ]

    assert all(later > earlier for earlier, later in zip(errors[:-1], errors[1:], strict=True))
    one_percent = threshold_boundary(separations, errors, 0.01)
    five_percent = threshold_boundary(separations, errors, 0.05)

    assert one_percent.status == "ok"
    assert one_percent.value is not None
    assert 100.0 < one_percent.value < 1000.0
    assert five_percent.status == "above_grid"
    assert five_percent.value == 1000.0


def _case(
    direction: str,
    separation_km: float,
    periods: float,
    position_error: float | None,
    velocity_error: float | None,
) -> CaseResult:
    """构造只关心误差字段的格点结果。"""
    return CaseResult(
        direction=direction,
        separation_km=separation_km,
        periods=periods,
        arc_seconds=periods,
        status="ok" if position_error is not None else "failed",
        message="",
        position_error=position_error,
        velocity_error=velocity_error,
        position_denominator_km=1.0,
        velocity_denominator_km_s=1.0,
        denominator_floor_used=False,
        absolute_position_error_km=0.0,
        absolute_velocity_error_km_s=0.0,
        nonlinear_position_km=1.0,
        nonlinear_velocity_km_s=1.0,
        floor_position_km=0.0,
        floor_velocity_km_s=0.0,
        floor_dominated=False,
        elapsed_s=0.0,
    )


def test_error_matrix_ignores_failed_and_missing_cells() -> None:
    """失败与空值格点填 nan，不参与阈值边界。"""
    cases = [
        _case("radial", 1.0, 0.1, 1e-3, 2e-3),
        _case("radial", 1.0, 1.0, None, None),
        _case("along_track", 1.0, 0.1, 5e-3, 6e-3),
    ]

    matrix = error_matrix(cases, "radial", "position", (1.0, 10.0), (0.1, 1.0))

    assert matrix[0, 0] == pytest.approx(1e-3)
    assert np.isnan(matrix[0, 1])
    assert np.isnan(matrix[1, :]).all()


def test_json_safe_converts_non_finite_and_numpy_scalars() -> None:
    """JSON 输出把非有限浮点写成空值，numpy 标量转成 Python 标量。"""
    value = _json_safe(
        {
            "nan": float("nan"),
            "infinite": np.float64(np.inf),
            "float": np.float64(1.5),
            "integer": np.int64(2),
            "flag": np.bool_(True),
        }
    )

    assert value == {
        "nan": None,
        "infinite": None,
        "float": 1.5,
        "integer": 2,
        "flag": True,
    }


def test_build_study_model_rejects_mixed_massless_and_harmonic_degrees() -> None:
    """一个阶次为零、另一个非零时在构造力模型前报错。"""
    with pytest.raises(ValueError, match="同时为零"):
        build_study_model(None, earth_degree=0, moon_degree=10)  # type: ignore[arg-type]


def test_threshold_boundary_uses_first_crossing_on_non_monotonic_errors() -> None:
    """误差首次越界后又回落时，边界取首次越界点并标记非单调。"""
    boundary = threshold_boundary(
        [0.1, 1.0, 10.0, 100.0],
        [0.001, 0.2, 0.01, 0.3],
        0.05,
    )

    assert boundary.status == "ok"
    assert boundary.non_monotonic
    assert boundary.lower == 0.1
    assert boundary.upper == 1.0
    assert boundary.value is not None
    assert 0.1 < boundary.value < 1.0


def test_format_error_distinguishes_empty_denominator_from_failure() -> None:
    """零分母空值显示为无归一化尺度，真实失败仍显示失败。"""
    assert _format_error(None, "ok") == "无归一化尺度"
    assert _format_error(None, "failed") == "失败"
    assert _format_error(0.1, "ok") == "10%"


class _RecordingModel:
    """记录 propagate 参数并返回固定状态的测试模型。"""

    max_step = 123.0

    def __init__(self) -> None:
        self.kwargs: dict[str, object] = {}

    def propagate(
        self,
        state: np.ndarray,
        t_span: tuple[float, float],
        t_eval: np.ndarray | None = None,
        initial_step: float | None = None,
        max_steps: int | None = None,
    ) -> dict:
        self.kwargs = {
            "state": state,
            "t_span": t_span,
            "t_eval": t_eval,
            "initial_step": initial_step,
            "max_steps": max_steps,
        }
        return {"states": np.zeros((1, 6))}


def test_propagate_state_passes_configured_initial_step() -> None:
    """纯状态传播显式使用模型最大步长，并保留终点输出。"""
    model = _RecordingModel()
    state = np.arange(6, dtype=float)
    end = _propagate_state(model, state, (10.0, 20.0), max_steps=7)

    np.testing.assert_allclose(end, np.zeros(6))
    assert model.kwargs["initial_step"] == 123.0
    assert model.kwargs["max_steps"] == 7
    np.testing.assert_allclose(model.kwargs["t_eval"], [20.0])


def test_boundary_text_marks_non_monotonic_data() -> None:
    """非单调边界在 Markdown 单元格中带标记。"""
    boundary = ThresholdBoundary(value=0.5, status="ok", lower=0.1, upper=1.0, non_monotonic=True)
    assert _boundary_text(boundary, "km") == "0.5 km（非单调）"


def test_boundary_from_item_preserves_non_monotonic_flag() -> None:
    """边界字典还原时保留非单调标记，Markdown 表不会丢标记。"""
    item = {
        "value": 0.5,
        "status": "ok",
        "lower": 0.1,
        "upper": 1.0,
        "non_monotonic": True,
    }
    boundary = _boundary_from_item(item)
    assert boundary.non_monotonic
    assert _boundary_text(boundary, "km") == "0.5 km（非单调）"
