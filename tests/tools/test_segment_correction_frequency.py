"""高保真逐段修正频率脚本的低阶回归（#963）。

用合成 STM、合成相对轨迹与合成脉冲计划验证分段边界、STM 组合、终端
位置打靶、脉冲统计、放大统计与几何指标，不加载 SPICE 内核。全模型
长算例留在研究脚本。
"""

from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.data.templates.seed import _DRO_SEED_X0

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.segment_correction_frequency import (  # noqa: E402
    FINE_SEGMENTS_PER_PERIOD,
    TERMINAL_PROTOCOL,
    CaseConfig,
    CaseResult,
    QuasiDroSeed,
    SegmentRecord,
    TrajectoryMetrics,
    _case_from_payload,
    _case_payload,
    _format_markdown,
    _law_description,
    _terminal_protocol_description,
    _validate_merge_payloads,
    compose_segment_stms,
    correction_increment,
    geometric_metrics,
    impulse_cost_m_s,
    nominal_velocity_increment,
    replay_nominal_relative_states,
    segment_amplification_summary,
    segment_boundaries,
    segment_lower_bound,
    segment_phase,
    solve_terminal_position_increment,
)


@pytest.mark.orchestration
def test_segment_boundaries_cover_window_and_nominal_impulses() -> None:
    """段边界覆盖十周期窗口，并包含接近、绕飞与撤离的标称脉冲时刻。"""
    period = 3.4
    boundaries = segment_boundaries(10.0, 7, period)

    assert boundaries.shape == (71,)
    assert boundaries[0] == pytest.approx(0.0)
    assert boundaries[-1] == pytest.approx(10.0 * period)
    np.testing.assert_allclose(np.diff(boundaries), period / 7.0)
    for nominal in (1.0 * period, 9.0 * period, 10.0 * period):
        assert np.min(np.abs(boundaries - nominal)) == pytest.approx(0.0, abs=1e-12)


@pytest.mark.orchestration
def test_segment_boundaries_reject_non_integer_counts() -> None:
    """段数乘周期不是整数时无法铺满窗口，应拒绝。"""
    with pytest.raises(ValueError, match="整数"):
        segment_boundaries(1.5, 7, 3.4)
    with pytest.raises(ValueError, match="正整数"):
        segment_boundaries(1.0, 0, 3.4)


@pytest.mark.orchestration
def test_compose_segment_stms_matches_matrix_product() -> None:
    """相邻段 STM 按时间顺序左乘，等价于直接相乘。"""
    first = np.eye(6)
    first[:3, 3:] = 0.5 * np.eye(3)
    second = np.eye(6)
    second[3:, :3] = 0.25 * np.eye(3)

    composed = compose_segment_stms([first, second])

    np.testing.assert_allclose(composed, second @ first)
    with pytest.raises(ValueError, match="不能为空"):
        compose_segment_stms([])


@pytest.mark.orchestration
def test_terminal_position_targeting_zeroes_predicted_position_error() -> None:
    """修正脉冲让线性预测段末位置命中标称位置。"""
    stm = np.eye(6)
    stm[:3, 3:] = 0.5 * np.eye(3)
    relative = np.array([0.1, -0.2, 0.05, 0.02, -0.01, 0.03])
    nominal_terminal = np.array([0.3, 0.1, -0.2, 0.0, 0.0, 0.0])

    dv, predicted, residual = solve_terminal_position_increment(stm, relative, nominal_terminal)

    expected = (nominal_terminal[:3] - relative[:3]) / 0.5 - relative[3:]
    np.testing.assert_allclose(dv, expected, atol=1e-14)
    np.testing.assert_allclose(predicted[:3], nominal_terminal[:3], atol=1e-14)
    assert residual == pytest.approx(0.0, abs=1e-14)


@pytest.mark.orchestration
def test_terminal_position_targeting_includes_nominal_increment() -> None:
    """段首标称脉冲计入段末预测，修正量相应减小。"""
    stm = np.eye(6)
    stm[:3, 3:] = np.eye(3)
    relative = np.zeros(6)
    nominal_terminal = np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    nominal_increment = np.array([0.4, 0.0, 0.0])

    dv, predicted, residual = solve_terminal_position_increment(
        stm, relative, nominal_terminal, nominal_increment
    )

    np.testing.assert_allclose(dv, [0.6, 0.0, 0.0], atol=1e-15)
    np.testing.assert_allclose(predicted[:3], nominal_terminal[:3], atol=1e-15)
    assert residual == pytest.approx(0.0, abs=1e-15)


@pytest.mark.orchestration
def test_terminal_position_targeting_reports_singular_velocity_block() -> None:
    """速度到位置的映射为零时退回最小二乘，残差如实返回。"""
    stm = np.eye(6)
    relative = np.zeros(6)
    nominal_terminal = np.array([0.2, 0.0, 0.0, 0.0, 0.0, 0.0])

    dv, predicted, residual = solve_terminal_position_increment(stm, relative, nominal_terminal)

    np.testing.assert_allclose(dv, 0.0)
    np.testing.assert_allclose(predicted[:3], 0.0)
    assert residual == pytest.approx(0.2)


@pytest.mark.orchestration
def test_nominal_velocity_increment_matches_epochs() -> None:
    """标称脉冲只在匹配历元返回，非脉冲历元返回零矢量。"""
    times = np.array([0.0, 3.0, 30.0, 34.0])
    increments = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 3.0], [0.0, 0.0, 0.5]])

    np.testing.assert_allclose(
        nominal_velocity_increment(times, increments, 3.0, tolerance=1e-9),
        [0.0, 2.0, 0.0],
    )
    np.testing.assert_allclose(
        nominal_velocity_increment(times, increments, 10.0, tolerance=1e-9),
        np.zeros(3),
    )
    with pytest.raises(ValueError, match="多个"):
        nominal_velocity_increment([1.0, 1.0], increments[:2], 1.0, tolerance=1e-9)


@pytest.mark.orchestration
def test_impulse_cost_uses_characteristic_scales() -> None:
    """无量纲速度增量按特征长度与时间单位换成 m/s。"""
    cost = impulse_cost_m_s([3.0, 4.0, 0.0], 384400.0, 375190.0)

    assert cost == pytest.approx(5.0 * 384400.0 / 375190.0 * 1000.0)
    with pytest.raises(ValueError, match="须为正"):
        impulse_cost_m_s([1.0, 0.0, 0.0], 0.0, 1.0)


@pytest.mark.orchestration
def test_segment_amplification_summary_groups_by_period() -> None:
    """段放大取各段 2 范数，周期放大按每周期段数组合。"""
    scale = np.eye(6)
    stms = [2.0 * scale, 3.0 * scale, 4.0 * scale, 5.0 * scale]

    max_segment, mean_segment, max_period, mean_period = segment_amplification_summary(stms, 2)

    assert max_segment == pytest.approx(5.0)
    assert mean_segment == pytest.approx(float((2.0 * 3.0 * 4.0 * 5.0) ** 0.25))
    assert max_period == pytest.approx(20.0)
    assert mean_period == pytest.approx(float(np.sqrt(6.0 * 20.0)))


@pytest.mark.orchestration
def test_segment_lower_bound_matches_log10_formula() -> None:
    """单周期 3e6 倍放大在每段 10 倍下给出 7 段下限。"""
    assert segment_lower_bound(3.0e6) == 7
    assert segment_lower_bound(1.0e6) == 6
    assert segment_lower_bound(9.0) == 1
    with pytest.raises(ValueError, match="范数"):
        segment_lower_bound(0.0)
    with pytest.raises(ValueError, match="大于 1"):
        segment_lower_bound(1.0e6, 1.0)


@pytest.mark.orchestration
def test_geometric_metrics_counts_keep_out_and_visibility() -> None:
    """禁入球违约只计严格小于半径的采样，走廊可见性按半角统计。"""
    relative = np.array(
        [
            [0.05, 0.0, 0.0],
            [0.1, 0.0, 0.0],
            [0.2, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ]
    )
    radial = np.tile([1.0, 0.0, 0.0], (4, 1))
    antisun = np.tile([-1.0, 0.0, 0.0], (4, 1))
    times = np.array([0.0, 1.0, 2.0, 3.0])

    metrics = geometric_metrics(
        relative,
        radial,
        antisun,
        times,
        flyaround_start_et=0.5,
        flyaround_end_et=2.5,
        corridor_scan_deg=(30.0, 60.0, 90.0),
        keep_out_km=0.1,
        terminal_distance_km=0.2,
    )

    assert metrics.min_distance_km == pytest.approx(0.05)
    assert metrics.keep_out_violation_fraction == pytest.approx(0.25)
    assert metrics.flyaround_keep_out_violation_fraction == pytest.approx(0.0)
    assert metrics.visibility_radial[30.0] == pytest.approx(0.75)
    assert metrics.visibility_radial[90.0] == pytest.approx(1.0)
    assert metrics.visibility_antisun[90.0] == pytest.approx(0.25)
    assert metrics.terminal_distance_km == pytest.approx(0.2)


@pytest.mark.orchestration
def test_geometric_metrics_rejects_shape_mismatch() -> None:
    """相对位置与参考方向形状不一致时应拒绝。"""
    with pytest.raises(ValueError, match="形状"):
        geometric_metrics(
            np.zeros((2, 3)),
            np.zeros((1, 3)),
            np.zeros((2, 3)),
            np.array([0.0, 1.0]),
            flyaround_start_et=0.0,
            flyaround_end_et=1.0,
            corridor_scan_deg=(60.0,),
            keep_out_km=0.1,
            terminal_distance_km=0.0,
        )


@pytest.mark.orchestration
def test_velocity_law_nulls_boundary_velocity() -> None:
    """速度反馈律把段首速度差清零，位置差留待下一段。"""
    stm = np.eye(6)
    relative = np.array([0.2, 0.0, 0.0, 0.05, 0.0, 0.0])
    nominal_terminal = np.array([0.2, 0.0, 0.0, -0.01, 0.0, 0.0])
    nominal_increment = np.array([0.02, 0.0, 0.0])

    dv, predicted, residual = correction_increment(
        "velocity", stm, relative, nominal_terminal, nominal_increment
    )

    np.testing.assert_allclose(dv, [-0.08, 0.0, 0.0], atol=1e-15)
    np.testing.assert_allclose(predicted[3:], nominal_terminal[3:], atol=1e-15)
    assert residual == pytest.approx(0.0)


@pytest.mark.orchestration
def test_state_law_corrects_velocity_when_position_is_unobservable() -> None:
    """单位 STM 下位置不受脉冲影响，全状态律只把速度拉到标称。"""
    stm = np.eye(6)
    relative = np.array([0.2, 0.0, 0.0, 0.05, 0.0, 0.0])
    nominal_terminal = np.array([0.2, 0.0, 0.0, -0.01, 0.0, 0.0])

    dv, predicted, residual = correction_increment(
        "state", stm, relative, nominal_terminal, position_weight=10.0
    )

    np.testing.assert_allclose(dv, [-0.06, 0.0, 0.0], atol=1e-15)
    np.testing.assert_allclose(predicted[3:], nominal_terminal[3:], atol=1e-15)
    assert residual == pytest.approx(0.0)


@pytest.mark.orchestration
def test_state_law_rejects_nonpositive_position_weight() -> None:
    """全状态律的位置权重须为正。"""
    with pytest.raises(ValueError, match="位置权重"):
        correction_increment("state", np.eye(6), np.zeros(6), np.zeros(6), position_weight=0.0)


@pytest.mark.orchestration
def test_correction_increment_rejects_unknown_law() -> None:
    """未知修正律应拒绝。"""
    with pytest.raises(ValueError, match="未知修正律"):
        correction_increment("pid", np.eye(6), np.zeros(6), np.zeros(6))


@pytest.mark.orchestration
def test_segment_phase_uses_boundary_times() -> None:
    """段首时刻按接近、绕飞与撤离边界分阶段，边界归入后一阶段。"""
    assert segment_phase(0.5, 1.0, 9.0, 1e-9) == "approach"
    assert segment_phase(1.0, 1.0, 9.0, 1e-9) == "flyaround"
    assert segment_phase(8.9, 1.0, 9.0, 1e-9) == "flyaround"
    assert segment_phase(9.0, 1.0, 9.0, 1e-9) == "departure"


@pytest.mark.orchestration
def test_case_payload_round_trip_keeps_metrics_and_thresholds() -> None:
    """结果字典往返保留配置、段诊断、指标与判定字段。"""
    metrics = TrajectoryMetrics(
        min_distance_km=0.2,
        keep_out_violation_fraction=0.0,
        flyaround_min_distance_km=0.21,
        flyaround_max_distance_km=1.1,
        flyaround_keep_out_violation_fraction=0.0,
        visibility_radial={60.0: 0.3},
        visibility_antisun={60.0: 0.2},
        flyaround_visibility_radial={60.0: 0.25},
        terminal_distance_km=50.0,
    )
    segment = SegmentRecord(
        index=0,
        start_tu=0.0,
        nominal_dv_m_s=0.02,
        correction_dv_m_s=0.01,
        combined_dv_m_s=0.03,
        position_error_km=0.0,
        velocity_error_m_s=0.0,
        stm_norm=2.0,
        phase="approach",
    )
    result = CaseResult(
        config=CaseConfig(
            force_subset="full",
            inplane_km=1.0,
            normal_km=0.4,
            segments_per_period=7,
            corrected=True,
            law="position",
        ),
        segments=(segment,),
        total_dv_m_s=0.5,
        correction_dv_m_s=0.05,
        approach_correction_dv_m_s=0.05,
        flyaround_correction_dv_m_s=0.0,
        departure_correction_dv_m_s=0.0,
        open_loop_dv_m_s=0.45,
        dv_increase_ratio=0.111,
        terminal_position_error_km=0.05,
        terminal_velocity_error_m_s=0.01,
        terminal_error_lvlh=np.array([0.05, 0.0, 0.0, 0.0, 0.0, 0.0]),
        terminal_relative_lvlh=np.array([50.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
        metrics=metrics,
        max_segment_stm_norm=2.0,
        mean_segment_stm_norm=2.0,
        max_period_stm_norm=4.0,
        mean_period_stm_norm=3.0,
        meets_position=True,
        meets_dv_increase=False,
        meets_keep_out=True,
        elapsed_s=1.0,
    )

    rebuilt = _case_from_payload(_case_payload(result))

    assert rebuilt.config == result.config
    assert rebuilt.segments == result.segments
    assert rebuilt.metrics.visibility_radial[60.0] == pytest.approx(0.3)
    assert rebuilt.terminal_position_error_km == pytest.approx(0.05)
    assert rebuilt.approach_correction_dv_m_s == pytest.approx(0.05)
    assert rebuilt.meets_position is True
    assert rebuilt.meets_dv_increase is False


@pytest.mark.orchestration
def test_fine_grid_is_divisible_by_default_segment_counts() -> None:
    """默认段数 7、14、21 都整除细网格，修正段可由细段组合。"""
    for count in (7, 14, 21):
        assert FINE_SEGMENTS_PER_PERIOD % count == 0


def _formatter_case(law: str, force_subset: str = "full") -> CaseResult:
    """构造供 Markdown 生成测试使用的最小算例结果。"""
    metrics = TrajectoryMetrics(
        min_distance_km=0.2,
        keep_out_violation_fraction=0.0,
        flyaround_min_distance_km=0.21,
        flyaround_max_distance_km=1.1,
        flyaround_keep_out_violation_fraction=0.0,
        visibility_radial={60.0: 0.3},
        visibility_antisun={60.0: 0.2},
        flyaround_visibility_radial={60.0: 0.25},
        terminal_distance_km=50.0,
    )
    segment = SegmentRecord(
        index=0,
        start_tu=0.0,
        nominal_dv_m_s=0.02,
        correction_dv_m_s=0.01,
        combined_dv_m_s=0.03,
        position_error_km=0.0,
        velocity_error_m_s=0.0,
        stm_norm=2.0,
        phase="approach",
    )
    return CaseResult(
        config=CaseConfig(
            force_subset=force_subset,
            inplane_km=1.0,
            normal_km=0.4,
            segments_per_period=7,
            corrected=True,
            law=law,
        ),
        segments=(segment,),
        total_dv_m_s=0.5,
        correction_dv_m_s=0.05,
        approach_correction_dv_m_s=0.05,
        flyaround_correction_dv_m_s=0.0,
        departure_correction_dv_m_s=0.0,
        open_loop_dv_m_s=0.45,
        dv_increase_ratio=0.111,
        terminal_position_error_km=0.05,
        terminal_velocity_error_m_s=0.01,
        terminal_error_lvlh=np.array([0.05, 0.0, 0.0, 0.0, 0.0, 0.0]),
        terminal_relative_lvlh=np.array([50.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
        metrics=metrics,
        max_segment_stm_norm=2.0,
        mean_segment_stm_norm=2.0,
        max_period_stm_norm=4.0,
        mean_period_stm_norm=3.0,
        meets_position=True,
        meets_dv_increase=False,
        meets_keep_out=True,
        elapsed_s=1.0,
    )


def _formatter_seed() -> QuasiDroSeed:
    """构造供 Markdown 生成测试使用的 9 点种子。"""
    return QuasiDroSeed(
        section_synodic=np.zeros(6),
        period_tu=1.0,
        rotation_number=0.0,
        amplitude=0.001,
        grid=9,
    )


def _render_markdown(
    results: list[CaseResult],
    *,
    earth_degree: int = 2,
    moon_degree: int = 10,
) -> str:
    """用固定配置渲染 Markdown。"""
    return _format_markdown(
        _formatter_seed(),
        CR3BPDynamics(earth_moon_system()),
        48.8,
        2,
        results,
        epoch="2026-01-01T00:00:00",
        periods=3.0,
        approach_periods=1.0,
        departure_periods=1.0,
        earth_degree=earth_degree,
        moon_degree=moon_degree,
        sample_points_per_period=120,
        total_elapsed_s=1.0,
    )


@pytest.mark.orchestration
def test_law_description_follows_results() -> None:
    """判读中的修正律说明由本批结果实际使用的法则生成。"""
    position = _formatter_case("position")
    velocity = _formatter_case("velocity")

    assert "终端位置打靶" in _law_description([position])
    assert "速度反馈" in _law_description([velocity])
    assert "混用修正律" in _law_description([position, velocity])
    assert "修正律未评估" in _law_description([])


@pytest.mark.orchestration
def test_markdown_without_full_subset_does_not_claim_failure() -> None:
    """没有全模型算例时不得输出全模型全部不满足的结论。"""
    text = _render_markdown([_formatter_case("position", "point_mass")])

    assert "未评估全模型的三项门限" in text
    assert "全模型下没有算例同时满足三项门限" not in text


@pytest.mark.orchestration
def test_markdown_uses_actual_law_and_degrees() -> None:
    """判读按实际修正律与力模型阶次生成，不写死位置打靶与月球 60 阶。"""
    text = _render_markdown([_formatter_case("velocity")])

    assert "段首速度反馈" in text
    assert "月球 10 阶" in text
    assert "月球 60 阶" not in text
    assert "段首单脉冲终端位置打靶" not in text
    assert "终端位置由最后一段段首修正打靶" not in text
    assert "终端协议不含标称计划第四脉冲" in text
    assert "本批只测试了 7 段每周期" in text


@pytest.mark.orchestration
def test_replay_can_exclude_terminal_pulse() -> None:
    """复飞可以跳过计划末脉冲，终端相对速度差等于该脉冲。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, _DRO_SEED_X0, None)
    assert orbit.period is not None
    period = float(orbit.period)
    state = np.asarray(orbit.states[0], dtype=float)
    plan = SimpleNamespace(
        times=np.array([0.0, period]),
        dvs_synodic=np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1e-3]]),
        start_state_synodic=state.copy(),
    )
    times = np.array([0.0, period])

    include = replay_nominal_relative_states(dynamics, state, plan, times, tolerance=1e-9 * period)
    exclude = replay_nominal_relative_states(
        dynamics,
        state,
        plan,
        times,
        tolerance=1e-9 * period,
        exclude_terminal_pulse=True,
    )

    np.testing.assert_allclose(include[-1, :3], exclude[-1, :3], atol=1e-12)
    np.testing.assert_allclose(include[-1, 3:] - exclude[-1, 3:], [0.0, 0.0, 1e-3], atol=1e-12)


@pytest.mark.orchestration
def test_terminal_protocol_description_follows_law() -> None:
    """终端协议说明按实际修正律生成，速度与全状态律不声称位置命中。"""
    position = _terminal_protocol_description([_formatter_case("position")])
    velocity = _terminal_protocol_description([_formatter_case("velocity")])
    state = _terminal_protocol_description([_formatter_case("state")])

    assert "终端位置由最后一段段首修正打靶" in position
    assert "终端位置由最后一段段首修正打靶" not in velocity
    assert "终端位置与速度都不再由最后一段保证" in velocity
    assert "加权最小二乘" in state
    assert "终端位置不保证命中" in state


def _merge_payload(
    force_subset: str = "full",
    *,
    seed_period: float = 1.0,
    law: str = "position",
    include_protocol: bool = True,
) -> dict:
    """构造供合并校验测试使用的最小结果字典。"""
    payload: dict = {
        "seed": {
            "section_synodic": [0.0] * 6,
            "period_tu": seed_period,
            "rotation_number": 0.0,
            "amplitude": 0.001,
            "grid": 9,
        },
        "config": {
            "epoch": "2026-01-01T00:00:00",
            "periods": 3.0,
            "approach_periods": 1.0,
            "departure_periods": 1.0,
            "earth_degree": 2,
            "moon_degree": 10,
            "samples_per_period": 120,
            "law": law,
            "position_weight": 10.0,
            "fine_segments_per_period": 42,
            "max_step": 1800.0,
            "terminal_pulse": False,
            "force_subsets": [force_subset],
            "inplane_km": [1.0],
        },
        "stm_bound": {"monodromy_norm": 48.8, "lower_bound": 2},
        "results": [],
    }
    if include_protocol:
        payload["terminal_protocol"] = dict(TERMINAL_PROTOCOL)
    return payload


@pytest.mark.orchestration
def test_merge_validation_accepts_matching_shards() -> None:
    """同一协议、种子与关键配置的分片可以合并。"""
    _validate_merge_payloads([_merge_payload("full"), _merge_payload("point_mass")])


@pytest.mark.orchestration
def test_merge_validation_rejects_old_protocol() -> None:
    """没有 terminal_protocol 的旧版结果必须拒绝。"""
    payload = _merge_payload(include_protocol=False)
    with pytest.raises(ValueError, match="终端协议"):
        _validate_merge_payloads([payload])


@pytest.mark.orchestration
def test_merge_validation_rejects_seed_and_config_mismatch() -> None:
    """种子或关键配置不一致的分片必须拒绝。"""
    with pytest.raises(ValueError, match="seed.period_tu"):
        _validate_merge_payloads([_merge_payload(), _merge_payload(seed_period=2.0)])
    with pytest.raises(ValueError, match="config.law"):
        _validate_merge_payloads([_merge_payload(), _merge_payload(law="velocity")])
