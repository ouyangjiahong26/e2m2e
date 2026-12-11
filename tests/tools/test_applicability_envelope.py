"""模型适用包络脚本的低阶回归（#967）。

脚本只聚合已运行的研究常量，不加载 SPICE，不传播轨道。测试覆盖阈值判定、
空包络、绑定约束排序、1%、5%、10% 敏感性插值与来源字段。
"""

from __future__ import annotations

import json
import math
import sys
from dataclasses import replace
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research import applicability_envelope as envelope_module  # noqa: E402
from scripts.research.applicability_envelope import (  # noqa: E402
    MISSION_CASES,
    SENSITIVITY_ANCHORS,
    THRESHOLDS,
    CaseRecord,
    Observation,
    SourceRef,
    evaluate_envelope,
    interpolate_sensitivity,
    minimum_segments,
    render_markdown,
)

pytestmark = pytest.mark.orchestration


def test_thresholds_match_issue_967() -> None:
    """十条硬阈值与 #967 的数值一致。"""
    assert THRESHOLDS["linear_error"].threshold == 0.05
    assert THRESHOLDS["segment_amplification"].threshold == 10.0
    assert THRESHOLDS["modal_coefficient_drift"].threshold == 0.05
    assert THRESHOLDS["eigenvalue_modulus_error"].threshold == 0.05
    assert THRESHOLDS["subspace_angle"].threshold == 5.0
    assert THRESHOLDS["closure_position"].threshold == 1.0
    assert THRESHOLDS["closure_velocity"].threshold == 1.0
    assert THRESHOLDS["terminal_position"].threshold == 0.1
    assert THRESHOLDS["keep_out_violation"].threshold == 0.05
    assert THRESHOLDS["delta_v_increase"].threshold == 0.10
    assert len(THRESHOLDS) == 10


def test_minimum_segments_matches_reference_norms() -> None:
    """本种子范数给 2 段，参考量级 3e6 给 7 段。"""
    assert minimum_segments(48.80147) == 2
    assert minimum_segments(3.0e6) == 7
    with pytest.raises(ValueError, match="正有限"):
        minimum_segments(0.0)
    with pytest.raises(ValueError, match="大于 1"):
        minimum_segments(10.0, allowed_amplification=1.0)


def test_envelope_is_empty() -> None:
    """参考闭合残差与模态阈值先于任务阈值把包络压空。"""
    payload = evaluate_envelope()
    assert payload["feasible"] is False
    assert payload["envelope"]["separation_km"] is None
    assert payload["envelope"]["arc_periods"] is None
    assert payload["envelope"]["inplane_amplitude_km"] is None
    assert payload["envelope"]["force_subset"] is None
    assert all(row["feasible"] is False for row in payload["dimensions"])
    assert {row["key"] for row in payload["dimensions"]} == {
        "separation",
        "arc",
        "amplitude",
        "force_subset",
    }


def test_binding_constraints_are_sorted_by_violation_ratio() -> None:
    """绑定约束按阈值比降序，前三项为两个闭合阈值与特征值。"""
    binding = evaluate_envelope()["binding"]
    keys = [item["key"] for item in binding]
    ratios = [item["ratio"] for item in binding]
    assert keys[:3] == [
        "closure_velocity",
        "closure_position",
        "eigenvalue_modulus_error",
    ]
    assert keys[3] == "delta_v_increase"
    assert ratios == sorted(ratios, reverse=True)
    assert ratios[0] == pytest.approx(796.0)
    assert ratios[1] == pytest.approx(469.0)


def test_passing_constraints_are_not_binding() -> None:
    """线性误差、终端位置与禁入球阈值在 7 段算例上通过。"""
    constraints = {item["key"]: item for item in evaluate_envelope()["constraints"]}
    assert constraints["linear_error"]["status"] == "pass"
    assert constraints["terminal_position"]["status"] == "pass"
    assert constraints["keep_out_violation"]["status"] == "pass"
    assert constraints["segment_amplification"]["status"] == "fail"
    assert constraints["delta_v_increase"]["status"] == "fail"


def test_sensitivity_anchors_match_linear_validity_results() -> None:
    """1%、5%、10% 锚点与 #956 的十周期边界一致。"""
    assert interpolate_sensitivity(0.05, "radial", "position") == pytest.approx(2.54)
    assert interpolate_sensitivity(0.05, "radial", "velocity") == pytest.approx(3.47)
    assert interpolate_sensitivity(0.05, "along_track", "position") == pytest.approx(33.5)
    assert interpolate_sensitivity(0.05, "along_track", "velocity") == pytest.approx(46.3)
    assert SENSITIVITY_ANCHORS[0.01][("radial", "position")] == pytest.approx(0.489)
    assert SENSITIVITY_ANCHORS[0.10][("along_track", "velocity")] == pytest.approx(94.3)


def test_sensitivity_interpolates_in_log_space() -> None:
    """锚点之间按 log10 阈值与 log10 分离量线性插值。"""
    radial = interpolate_sensitivity(0.02, "radial", "position")
    along = interpolate_sensitivity(0.075, "along_track", "position")
    assert radial == pytest.approx(0.994188, rel=1e-5)
    assert along == pytest.approx(50.8181, rel=1e-5)
    assert 0.489 < radial < 2.54
    assert 33.5 < along < 68.3


def test_sensitivity_clamps_outside_anchor_range() -> None:
    """低于 1% 与高于 10% 的阈值取端点，不外推。"""
    assert interpolate_sensitivity(0.001, "radial", "position") == pytest.approx(0.489)
    assert interpolate_sensitivity(0.5, "radial", "position") == pytest.approx(5.21)
    with pytest.raises(ValueError, match="正有限"):
        interpolate_sensitivity(0.0)
    with pytest.raises(ValueError, match="未知方向"):
        interpolate_sensitivity(0.05, "cross_track", "position")


def test_every_constraint_carries_source_fields() -> None:
    """每条阈值都有 issue、MR 与来源文档，来源覆盖阈值相关 issue。"""
    payload = evaluate_envelope()
    assert len(payload["constraints"]) == len(THRESHOLDS)
    for item in payload["constraints"]:
        assert item["source_issue"].startswith("#")
        assert item["source_mr"].startswith("!")
        assert item["source_document"].strip()
    assert {item["source_issue"] for item in payload["constraints"]} == {
        "#954",
        "#955",
        "#956",
        "#963",
    }
    source_issues = {item["issue"] for item in payload["sources"]}
    assert {"#954", "#955", "#956", "#957", "#960", "#963"} <= source_issues


def test_context_results_record_other_sources() -> None:
    """差分光压、力项差分预算与三方法对比作为相关结果保留来源。"""
    context = evaluate_envelope()["context"]
    assert {item["issue"] for item in context} == {"#957", "#960", "#966"}
    assert any(item["quantity"] == "十周期差分光压归因位置" for item in context)
    assert any(item["issue"] == "#966" for item in context)


def test_closest_case_is_seven_segment_full_model() -> None:
    """最接近算例取全模型 1 km、7 段，通过三项任务级阈值。"""
    closest = evaluate_envelope()["closest_case"]
    assert closest["key"] == "full_1km_7"
    assert closest["segments"] == 7
    assert closest["inplane_km"] == pytest.approx(1.0)
    assert closest["statuses"]["linear_error"] == "pass"
    assert closest["statuses"]["terminal_position"] == "pass"
    assert closest["statuses"]["keep_out_violation"] == "pass"
    assert closest["statuses"]["segment_amplification"] == "fail"
    assert closest["statuses"]["delta_v_increase"] == "fail"
    assert closest["terminal_position_km"] == pytest.approx(0.000219)


def test_near_miss_records_ukf_delta_v() -> None:
    """闭环 UKF 四脉冲增量 10.28% 是最接近 10% 阈值的观测。"""
    near = {item["key"]: item for item in evaluate_envelope()["near_misses"]}
    delta = near["delta_v_increase"]
    assert "UKF" in delta["case"]
    assert delta["observed"] == pytest.approx(0.1028, abs=1e-4)
    assert delta["ratio"] == pytest.approx(1.028, rel=1e-2)
    terminal = near["terminal_position"]
    assert terminal["observed"] == pytest.approx(0.230)
    assert terminal["ratio"] == pytest.approx(2.3)


def test_force_subsets_all_fail_delta_v() -> None:
    """四种力项子集都不满足 10%，差异小于 0.2%。"""
    rows = evaluate_envelope()["force_subsets"]
    assert len(rows) == 4
    assert all(row["passes_delta_v"] is False for row in rows)
    values = [row["total_dv_m_s"] for row in rows]
    assert max(values) - min(values) < 0.002 * min(values)
    assert {row["force_subset"] for row in rows} == {
        "full",
        "point_mass",
        "earth_non_spherical",
        "moon_non_spherical",
    }


def test_markdown_and_json_are_complete() -> None:
    """Markdown 含结论、绑定排序与敏感性表，JSON 可无 NaN 序列化。"""
    payload = evaluate_envelope()
    markdown = render_markdown(payload)
    assert "不存在满足全部硬阈值的包络" in markdown
    assert "## 绑定约束排序" in markdown
    assert "## 线性误差敏感性" in markdown
    assert "| 1% | 0.489 | 0.665 | 6.45 | 8.92 |" in markdown
    assert "| 10% | 5.21 | 7.08 | 68.3 | 94.3 |" in markdown
    encoded = json.dumps(payload, ensure_ascii=False, allow_nan=False)
    restored = json.loads(encoded)
    assert restored["feasible"] is False
    assert len(restored["constraints"]) == len(THRESHOLDS)


def test_all_mission_cases_have_finite_metrics() -> None:
    """每个任务级算例都有有限指标，未报告项显式标记。"""
    for case in MISSION_CASES:
        assert case.label
        assert case.source.issue.startswith("#")
        if case.terminal_position_km is not None:
            assert math.isfinite(case.terminal_position_km)
        if case.total_dv_m_s is not None:
            assert math.isfinite(case.total_dv_m_s)


def _synthetic_source() -> SourceRef:
    """构造合成来源，避免测试依赖来源 issue 数据。"""
    return SourceRef("#1", "!1", "合成数据", "合成")


def _synthetic_observations() -> dict[str, tuple[Observation, ...]]:
    """构造全部通过的参考与模态观测。"""
    source = _synthetic_source()
    keys = (
        "closure_position",
        "closure_velocity",
        "eigenvalue_modulus_error",
        "subspace_angle",
        "modal_coefficient_drift",
    )
    return {
        key: (Observation(THRESHOLDS[key].threshold * 0.5, "合成观测", source),) for key in keys
    }


def _synthetic_case(**overrides: object) -> CaseRecord:
    """构造全部通过的任务级算例，可按需覆盖单项。"""
    case = CaseRecord(
        key="synth",
        label="合成算例",
        segments=7,
        inplane_km=1.0,
        normal_km=0.4,
        force_subset="full",
        protocol="three_pulse",
        terminal_position_km=0.05,
        total_dv_m_s=0.31,
        baseline_dv_m_s=0.3,
        segment_amplification=5.0,
        keep_out_violation=0.0,
        linear_error_pass=True,
        source=_synthetic_source(),
    )
    return replace(case, **overrides)  # type: ignore[arg-type]


def test_envelope_all_pass_reports_insufficient_data(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """全部阈值通过而边界未求解时，明确报告数据不足，维度表随判定变化。"""
    monkeypatch.setattr(envelope_module, "REFERENCE_OBSERVATIONS", _synthetic_observations())
    monkeypatch.setattr(envelope_module, "MISSION_CASES", (_synthetic_case(),))

    payload = evaluate_envelope()

    assert payload["feasible"] is True
    assert payload["envelope"]["status"] == "insufficient_data"
    assert all(row["feasible"] for row in payload["dimensions"])
    markdown = render_markdown(payload)
    assert "既有观测全部通过" in markdown
    json.dumps(payload, ensure_ascii=False, allow_nan=False)


def test_unreported_case_metric_is_not_counted_as_pass(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """未报告的算例指标标为 not_reported，排序时不当作通过。"""
    monkeypatch.setattr(envelope_module, "REFERENCE_OBSERVATIONS", _synthetic_observations())
    monkeypatch.setattr(
        envelope_module,
        "MISSION_CASES",
        (
            _synthetic_case(key="complete"),
            _synthetic_case(key="partial", linear_error_pass=None),
        ),
    )

    payload = evaluate_envelope()

    statuses = {case["key"]: case["statuses"] for case in payload["cases"]}
    assert statuses["partial"]["linear_error"] == "not_reported"
    assert payload["closest_case"]["key"] == "complete"
    assert payload["feasible"] is True
