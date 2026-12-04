"""三条抵近观测求解路线对比脚本的低阶回归（#966）。

用合成算例验证门限判定、排序、缺失数据、脉冲协议与来源字段，不加载
SPICE 内核。来源数值与全模型结果留在研究脚本与结果文档，按 ADR 0055
只作人工对照，不在测试中做字面断言。
"""

from __future__ import annotations

import json
import math
import sys
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.route_comparison import (  # noqa: E402
    DEFAULT_CASES,
    DEFAULT_TASK,
    DEFAULT_THRESHOLDS,
    DEFAULT_VARIANTS,
    FOUR_IMPULSE_OPEN_LOOP_DV_M_S,
    PROTOCOL_FOUR_IMPULSE,
    PROTOCOL_LABELS,
    PROTOCOL_THREE_IMPULSE,
    ROUTE_LABELS,
    ROUTE_SEGMENT,
    THREE_IMPULSE_OPEN_LOOP_DV_M_S,
    TRUTH_MODEL_LABELS,
    TWO_KM_THREE_IMPULSE_OPEN_LOOP_DV_M_S,
    ComparisonThresholds,
    GateStatus,
    RouteCase,
    build_comparison,
    comparison_payload,
    dv_increase_ratio,
    evaluate_gates,
    json_payload,
    main,
    render_markdown,
    render_table,
    unified_three_impulse_ratio,
)

pytestmark = pytest.mark.orchestration


def _case(**overrides: Any) -> RouteCase:
    """构造合成路线结果，未覆盖字段取满足门限的缺省值。"""
    values: dict[str, Any] = {
        "key": "synthetic",
        "route": ROUTE_SEGMENT,
        "label": "合成算例",
        "truth_model": "high_fidelity",
        "pulse_protocol": PROTOCOL_FOUR_IMPULSE,
        "open_loop_dv_m_s": FOUR_IMPULSE_OPEN_LOOP_DV_M_S,
        "source_issue": 963,
        "source_mr": 1008,
        "source_detail": "合成数据",
        "terminal_position_error_km": 0.05,
        "terminal_velocity_error_m_s": 0.1,
        "total_dv_m_s": 0.45,
        "phase_dv_m_s": None,
        "phase_dv_kind": "unreported",
        "keep_out_violation_fraction": 0.0,
        "corridor_visibility_60deg": 0.3,
        "segments_per_period": 7,
        "notes": "",
    }
    values.update(overrides)
    return RouteCase(**values)


def test_task_model_matches_961_defaults() -> None:
    """对比脚本沿用 #961 的任务窗口、绕飞尺度与走廊。"""
    assert DEFAULT_TASK.periods == pytest.approx(10.0)
    assert DEFAULT_TASK.approach_periods == pytest.approx(1.0)
    assert DEFAULT_TASK.flyaround_periods == pytest.approx(8.0)
    assert DEFAULT_TASK.departure_periods == pytest.approx(1.0)
    assert DEFAULT_TASK.inplane_km == pytest.approx(1.0)
    assert DEFAULT_TASK.normal_km == pytest.approx(0.4)
    assert DEFAULT_TASK.keep_out_km == pytest.approx(0.1)
    assert DEFAULT_TASK.approach_km == pytest.approx(10.0)
    assert DEFAULT_TASK.departure_km == pytest.approx(50.0)
    assert DEFAULT_TASK.corridor_deg == pytest.approx(60.0)
    assert DEFAULT_TASK.corridor_scan_deg == (30.0, 45.0, 60.0, 75.0)


def test_dv_increase_ratio_formula() -> None:
    """增加比例为总量除基准减一，正值与负值都按公式计算。"""
    assert dv_increase_ratio(1.2, 1.0) == pytest.approx(0.2)
    assert dv_increase_ratio(0.5, 1.0) == pytest.approx(-0.5)
    assert dv_increase_ratio(3.0, 2.0) == pytest.approx(0.5)


def test_dv_increase_ratio_uses_given_baseline() -> None:
    """同一总量换用不同基准得到不同增加比例。"""
    assert dv_increase_ratio(0.45, 0.30) == pytest.approx(0.5)
    assert dv_increase_ratio(0.45, 0.36) == pytest.approx(0.25)


def test_unified_three_impulse_ratio_uses_three_impulse_baseline() -> None:
    """四脉冲算例统一到三脉冲基准，三脉冲算例直接用自身基准。"""
    four = _case(total_dv_m_s=0.6, open_loop_dv_m_s=FOUR_IMPULSE_OPEN_LOOP_DV_M_S)
    three = _case(
        pulse_protocol=PROTOCOL_THREE_IMPULSE,
        total_dv_m_s=0.6,
        open_loop_dv_m_s=THREE_IMPULSE_OPEN_LOOP_DV_M_S,
    )
    expected = 0.6 / THREE_IMPULSE_OPEN_LOOP_DV_M_S - 1.0
    assert unified_three_impulse_ratio(four) == pytest.approx(expected)
    assert unified_three_impulse_ratio(three) == pytest.approx(expected)


def test_dv_increase_ratio_rejects_invalid_baseline() -> None:
    """基准为零、负值或非有限数时拒绝计算。"""
    with pytest.raises(ValueError, match="须为正"):
        dv_increase_ratio(0.5, 0.0)
    with pytest.raises(ValueError, match="须为正"):
        dv_increase_ratio(0.5, -1.0)
    with pytest.raises(ValueError, match="有限"):
        dv_increase_ratio(math.inf, FOUR_IMPULSE_OPEN_LOOP_DV_M_S)
    with pytest.raises(ValueError, match="有限"):
        dv_increase_ratio(0.5, math.nan)


def test_gate_status_requires_all_three_thresholds() -> None:
    """三项都通过才算满足，缺数据不能算通过。"""
    feasible = evaluate_gates(_case(), DEFAULT_THRESHOLDS, 0.0)
    assert feasible == GateStatus(position=True, dv_increase=True, keep_out=True)
    assert feasible.feasible is True
    assert feasible.met == 3
    assert feasible.known == 3

    over_budget = evaluate_gates(_case(total_dv_m_s=0.5), DEFAULT_THRESHOLDS, 0.118)
    assert over_budget.position is True
    assert over_budget.dv_increase is False
    assert over_budget.keep_out is True
    assert over_budget.feasible is False
    assert over_budget.met == 2

    missing = evaluate_gates(_case(keep_out_violation_fraction=None), DEFAULT_THRESHOLDS, 0.0)
    assert missing.keep_out is None
    assert missing.feasible is False
    assert missing.met == 2
    assert missing.known == 2


def test_gate_thresholds_are_inclusive_and_missing_position_is_unknown() -> None:
    """门限取不超过，边界值通过，缺失位置不能判定。"""
    assert (
        evaluate_gates(_case(terminal_position_error_km=0.1), DEFAULT_THRESHOLDS, 0.0999).position
        is True
    )
    assert (
        evaluate_gates(
            _case(terminal_position_error_km=0.1000001), DEFAULT_THRESHOLDS, 0.0999
        ).position
        is False
    )
    assert (
        evaluate_gates(_case(keep_out_violation_fraction=0.05), DEFAULT_THRESHOLDS, 0.0999).keep_out
        is True
    )

    missing = evaluate_gates(_case(terminal_position_error_km=None), DEFAULT_THRESHOLDS, 0.0999)
    assert missing.position is None
    assert missing.feasible is False


def test_ranking_puts_feasible_first_then_position_then_dv() -> None:
    """可行算例优先，组内按终端位置误差再按总速度增量排序。"""
    feasible = _case(
        key="feasible",
        terminal_position_error_km=0.09,
        total_dv_m_s=0.44,
    )
    tiny_error = _case(
        key="tiny_error",
        terminal_position_error_km=1.0e-6,
        total_dv_m_s=5.0,
    )
    larger_error = _case(
        key="larger_error",
        terminal_position_error_km=0.2,
        total_dv_m_s=0.44,
    )
    smaller_dv = _case(
        key="smaller_dv",
        terminal_position_error_km=0.2,
        total_dv_m_s=0.4,
    )
    missing_position = _case(
        key="missing_position",
        terminal_position_error_km=None,
        total_dv_m_s=0.4,
    )

    entries = build_comparison(
        (missing_position, larger_error, tiny_error, feasible, smaller_dv),
        DEFAULT_THRESHOLDS,
    )

    assert [entry.case.key for entry in entries] == [
        "feasible",
        "tiny_error",
        "smaller_dv",
        "larger_error",
        "missing_position",
    ]
    assert entries[0].gates.feasible is True
    assert all(entry.gates.feasible is False for entry in entries[1:])


def test_protocol_specific_baselines_are_not_mixed() -> None:
    """同样的总速度增量按各自协议基准得到不同的相对增加。"""
    total = 0.6
    three = _case(
        key="three",
        pulse_protocol=PROTOCOL_THREE_IMPULSE,
        open_loop_dv_m_s=THREE_IMPULSE_OPEN_LOOP_DV_M_S,
        total_dv_m_s=total,
    )
    four = _case(
        key="four",
        pulse_protocol=PROTOCOL_FOUR_IMPULSE,
        open_loop_dv_m_s=FOUR_IMPULSE_OPEN_LOOP_DV_M_S,
        total_dv_m_s=total,
    )
    entries = {entry.case.key: entry for entry in build_comparison((three, four))}

    assert entries["three"].dv_increase_ratio == pytest.approx(
        total / THREE_IMPULSE_OPEN_LOOP_DV_M_S - 1.0
    )
    assert entries["four"].dv_increase_ratio == pytest.approx(
        total / FOUR_IMPULSE_OPEN_LOOP_DV_M_S - 1.0
    )


def test_reported_ratio_must_match_computed_value() -> None:
    """来源百分比与总量、基准复算值不一致时拒绝。"""
    inconsistent = _case(
        reported_dv_increase_ratio=9.0,
        total_dv_m_s=0.45,
        open_loop_dv_m_s=FOUR_IMPULSE_OPEN_LOOP_DV_M_S,
    )
    with pytest.raises(ValueError, match="不一致"):
        build_comparison((inconsistent,))


def test_gate_uses_computed_ratio_not_reported_rounding() -> None:
    """来源舍入把临界值写成 10% 时，门限仍按复算值判为不满足。"""
    total = FOUR_IMPULSE_OPEN_LOOP_DV_M_S * 1.1005
    case = _case(
        total_dv_m_s=total,
        open_loop_dv_m_s=FOUR_IMPULSE_OPEN_LOOP_DV_M_S,
        reported_dv_increase_ratio=0.10,
    )
    entry = build_comparison((case,))[0]

    assert entry.case.reported_dv_increase_ratio == pytest.approx(0.10)
    assert entry.dv_increase_ratio == pytest.approx(0.10)
    assert entry.gates.dv_increase is False
    assert entry.gates.feasible is False


def test_render_table_rejects_non_60_corridor() -> None:
    """算例只保存 60 度可见性，其他走廊半角必须拒绝。"""
    entries = build_comparison((_case(),))
    with pytest.raises(ValueError, match="60"):
        render_table(entries, task=replace(DEFAULT_TASK, corridor_deg=45.0))


def test_render_table_prints_60deg_visibility_value() -> None:
    """通用表格的 60 度列输出算例保存的可见性值。"""
    entries = build_comparison((_case(corridor_visibility_60deg=0.42),))
    text = render_table(entries)

    assert "60 度径向可见性" in text
    assert "0.4200" in text


def test_build_comparison_rejects_duplicate_keys() -> None:
    """算例键重复时拒绝排序，避免结果不可复现。"""
    with pytest.raises(ValueError, match="重复"):
        build_comparison((_case(key="same"), _case(key="same")))


def test_default_cases_cover_three_routes_with_source_fields() -> None:
    """主表覆盖三条路线，每个算例都带协议、基准与来源说明。"""
    assert {case.route for case in DEFAULT_CASES} == set(ROUTE_LABELS)
    for case in (*DEFAULT_CASES, *DEFAULT_VARIANTS):
        assert case.source_issue > 0
        assert case.source_mr > 0
        assert case.source_detail
        assert case.route in ROUTE_LABELS
        assert case.truth_model in TRUTH_MODEL_LABELS
        assert case.pulse_protocol in PROTOCOL_LABELS
        assert case.open_loop_dv_m_s > 0.0
        assert case.notes


def test_closed_loop_missing_metrics_have_explicit_semantics() -> None:
    """闭环最好档已报告的指标不为 None，未报告的分阶段口径保持 None。"""
    closed_loop = next(case for case in DEFAULT_CASES if case.key == "closed_loop_best")
    assert closed_loop.keep_out_violation_fraction is not None
    assert closed_loop.corridor_visibility_60deg is not None
    assert closed_loop.phase_dv_m_s is None
    assert closed_loop.pulse_protocol == PROTOCOL_FOUR_IMPULSE
    assert closed_loop.open_loop_dv_m_s == pytest.approx(FOUR_IMPULSE_OPEN_LOOP_DV_M_S)


def test_variant_cases_have_structure() -> None:
    """2 km 补充算例带三脉冲协议、基准与缺失的分阶段口径。"""
    variants = {case.key: case for case in DEFAULT_VARIANTS}
    assert set(variants) == {"segment_2km_7", "segment_2km_14", "segment_2km_21"}
    for case in variants.values():
        assert case.pulse_protocol == PROTOCOL_THREE_IMPULSE
        assert case.open_loop_dv_m_s == pytest.approx(TWO_KM_THREE_IMPULSE_OPEN_LOOP_DV_M_S)
        assert case.phase_dv_m_s is None


def test_markdown_reports_missing_metrics_as_unreported() -> None:
    """缺失指标写为未报告，不按零处理。"""
    case = _case(
        key="missing",
        terminal_position_error_km=None,
        terminal_velocity_error_m_s=None,
        total_dv_m_s=None,
        keep_out_violation_fraction=None,
        corridor_visibility_60deg=None,
        phase_dv_m_s=None,
    )
    entries = build_comparison((case,))
    text = render_table(entries)
    assert "未报告" in text
    assert "全部门限 | 来源" in text

    payload = comparison_payload(entries, DEFAULT_TASK, DEFAULT_THRESHOLDS)
    metrics = payload["cases"][0]["metrics"]
    assert metrics["terminal_position_error_km"] is None
    assert metrics["terminal_velocity_error_m_s"] is None
    assert metrics["total_dv_m_s"] is None
    assert metrics["keep_out_violation_fraction"] is None
    assert metrics["corridor_visibility_60deg"] is None
    assert metrics["phase_dv_m_s"] is None
    assert payload["cases"][0]["gates"]["feasible"] is False
    assert payload["cases"][0]["gates"]["known"] == 0


def test_json_payload_contains_protocol_sources_ranking_and_scan_summary() -> None:
    """JSON 结果带协议基准、排名、门限、来源、扫描摘要与限制。"""
    payload = json_payload()
    assert payload["protocol_baselines"]["three_impulse_1km_m_s"] == pytest.approx(
        THREE_IMPULSE_OPEN_LOOP_DV_M_S
    )
    assert payload["protocol_baselines"]["four_impulse_m_s"] == pytest.approx(
        FOUR_IMPULSE_OPEN_LOOP_DV_M_S
    )
    assert payload["protocol_baselines"]["three_impulse_2km_m_s"] == pytest.approx(
        TWO_KM_THREE_IMPULSE_OPEN_LOOP_DV_M_S
    )
    assert payload["thresholds"]["terminal_position_km"] == pytest.approx(0.1)
    assert payload["thresholds"]["dv_increase_ratio"] == pytest.approx(0.10)
    assert payload["thresholds"]["keep_out_violation_fraction"] == pytest.approx(0.05)
    assert len(payload["cases"]) == len(DEFAULT_CASES)
    assert [case["rank"] for case in payload["cases"]] == list(range(1, len(payload["cases"]) + 1))
    for case in payload["cases"]:
        assert case["source"]["issue"] > 0
        assert case["source"]["mr"] > 0
        assert case["source"]["detail"]
        assert case["pulse_protocol"] in PROTOCOL_LABELS
        assert case["open_loop_dv_m_s"] > 0.0
        assert "gates" in case
        assert "metrics" in case
        assert "computed_dv_increase_ratio" in case
        assert "reported_dv_increase_ratio" in case

    assert payload["scan_summary"]
    assert payload["route_notes"]
    assert payload["limitations"]
    json.dumps(payload, ensure_ascii=False)


def test_variant_gates_match_build_comparison() -> None:
    """补充算例的门限判定与主表复用同一复算口径。"""
    payload = json_payload()
    variants = {item["key"]: item for item in payload["variants"]}
    for case in DEFAULT_VARIANTS:
        entry = build_comparison((case,))[0]
        assert variants[case.key]["gates"] == {
            "terminal_position": entry.gates.position,
            "dv_increase": entry.gates.dv_increase,
            "keep_out": entry.gates.keep_out,
            "feasible": entry.gates.feasible,
            "met": entry.gates.met,
            "known": entry.gates.known,
        }


def test_markdown_obeys_quote_and_punctuation_rules() -> None:
    """生成的 Markdown 不使用直角引号、破折号、箭头、加粗与分号。"""
    text = render_markdown()
    for codepoint in (0x300C, 0x300D, 0x300E, 0x300F, 0x2014, 0x2192):
        assert chr(codepoint) not in text
    for token in ("**", ";"):
        assert token not in text
    assert "满足全部硬门限的有" in text
    assert "排序先按是否满足全部硬门限分组" in text


def test_markdown_mentions_protocols_routes_and_sources() -> None:
    """Markdown 覆盖脉冲协议、三条路线、来源编号与已知限制。"""
    text = render_markdown()
    for label in ROUTE_LABELS.values():
        assert label in text
    for protocol in PROTOCOL_LABELS.values():
        assert protocol in text
    for source in ("#961 / !1006", "#963 / !1008", "#964 / !1010"):
        assert source in text
    assert "统一到三脉冲基线" in text
    assert "已知限制" in text
    assert "未扫描其他观测节拍" in text


def test_main_writes_markdown_and_json(tmp_path: Path) -> None:
    """命令行入口写出 Markdown 与 JSON，退出码表示报告生成成功。"""
    markdown_path = tmp_path / "route.md"
    json_path = tmp_path / "route.json"
    assert main(["--output", str(markdown_path), "--json", str(json_path)]) == 0

    text = markdown_path.read_text(encoding="utf-8")
    assert text.startswith("# 三条抵近观测求解路线对比")
    payload = json.loads(json_path.read_text(encoding="utf-8"))
    assert len(payload["cases"]) == len(DEFAULT_CASES)


def test_threshold_dataclass_defaults_match_evidence_standard() -> None:
    """默认门限与 #963 证据标准一致。"""
    thresholds = ComparisonThresholds()
    assert thresholds.terminal_position_km == pytest.approx(0.1)
    assert thresholds.dv_increase_ratio == pytest.approx(0.10)
    assert thresholds.keep_out_violation_fraction == pytest.approx(0.05)
    assert thresholds.corridor_deg == pytest.approx(60.0)
