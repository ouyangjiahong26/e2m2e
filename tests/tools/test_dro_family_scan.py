"""DRO 族扫描的判定、共振距离与 A2 常数性回归（#1000）。

扫描本身是全时段重计算，默认 pytest 不跑。这里用解析构造的 B、STM 与合成频率核对
判定逻辑，不需要内核。
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.linalg import expm

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.dro_family_scan import (  # noqa: E402
    A2_TOLERANCE,
    RECORDED_INDICES,
    MemberMetrics,
    _crop_reference,
    _json_text,
    _row_from_payload,
    _write_members_csv,
    evaluate_member,
    member_payload,
    nearest_resonance,
    passing_interval,
    render_svg,
    resonance_roots,
)
from scripts.research.ephem_dro_kernel import DAY_S, TU  # noqa: E402
from scripts.research.ephem_dro_reference import SYMPLECTIC_J  # noqa: E402
from scripts.research.floquet_start import J_S  # noqa: E402
from scripts.research.long_term_b import (  # noqa: E402
    LongTermB,
    ReferenceGrid,
    constant_normal_form_defect,
)
from scripts.research.six_parameter import PhysicalScales, canonical_invariants  # noqa: E402

pytestmark = pytest.mark.orchestration

#: 把 (q1, p1, q2, p2, q3, p3) 的分块辛形式换到 (q1, q2, q3, p1, p2, p3) 的置换。
_PERMUTATION = np.eye(6)[[0, 2, 4, 1, 3, 5]]
_SCALES = PhysicalScales(
    c_theta=2.0,
    c_theta_rel_resid_median=0.0,
    c_theta_rel_resid_max=0.0,
    s_a=3.0,
    s_r=4.0,
    tangent_mean_radial=0.0,
    k_p=5.0,
    k_v=6.0,
    kappa=-0.5,
    omega_d=3.5,
)


def _grid(segments: int) -> ReferenceGrid:
    """2 天节点、0.5 天采样的空网格。"""
    node_et = np.arange(segments + 1) * 2.0 * DAY_S - 0.5 * DAY_S
    sample_et = node_et[0] + 0.5 * DAY_S * np.arange(4 * segments + 1)
    return ReferenceGrid(
        node_et=node_et,
        sample_et=sample_et,
        sample_states=np.zeros((sample_et.size, 6)),
        stm_rotating=np.zeros((segments, 4, 6, 6)),
    )


def _long_term_b(node_b: np.ndarray, d: np.ndarray, segments: int) -> LongTermB:
    """只带 A2 要用的字段的长期准 Floquet 变换 B(t)。"""
    node_et = np.arange(segments + 1) * 2.0 * DAY_S - 0.5 * DAY_S
    sample_et = node_et[0] + 0.5 * DAY_S * np.arange(4 * segments + 1)
    return LongTermB(
        b0=np.eye(6),
        d=d,
        kappa=float(d[0, 1]),
        nu_p=float(abs(d[2, 3])),
        nu_v=float(abs(d[4, 5])),
        theta=np.zeros(24),
        ratio=1.0,
        lambda0=1.0,
        stride=1,
        select_window=(-1.0, 1.0),
        node_et=node_et,
        sample_et=sample_et,
        node_b=node_b,
        sample_b=np.zeros((sample_et.size, 6, 6)),
        sample_states=np.zeros((sample_et.size, 6)),
        anchor_index=0,
        continuity=np.zeros(segments),
        symplectic=np.zeros(sample_et.size),
        normalized_defect=np.zeros(sample_et.size),
        node_defect=0.0,
        sample_defect=0.0,
        cost0=0.0,
        cost_stage1=0.0,
        cost1=0.0,
        lm_evaluations=(0, 0, 0, 0),
        lm_status=(1, 1, 1, 1),
        stm_defect_before=0.0,
        stm_defect_after=0.0,
    )


def test_a2_is_zero_for_constant_normal_form() -> None:
    """按 B_{j+1} exp(D h) B_j^-1 构造的 STM 给出零的 A2 残差。"""
    segments = 3
    grid = _grid(segments)
    step = 2.0 * DAY_S / TU
    d = np.zeros((6, 6))
    d[0, 1] = -0.7
    d[2, 3] = 0.9
    d[4, 5] = -0.4
    assert np.allclose(_PERMUTATION @ J_S @ _PERMUTATION.T, SYMPLECTIC_J)
    node_b = np.repeat(_PERMUTATION[None, :, :], segments + 1, axis=0)
    evolution = expm(d * step)
    for index in range(segments):
        grid.stm_rotating[index, 3] = _PERMUTATION @ evolution @ _PERMUTATION.T
    defects = constant_normal_form_defect(grid, _long_term_b(node_b, d, segments))
    assert defects.shape == (segments,)
    assert float(np.max(defects)) < 1e-11


def test_a2_detects_one_bad_segment() -> None:
    """单段的 STM 被扰动后，残差集中在该段并超过判据。"""
    segments = 3
    grid = _grid(segments)
    step = 2.0 * DAY_S / TU
    d = np.diag([0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    d[0, 1] = -0.3
    node_b = np.repeat(_PERMUTATION[None, :, :], segments + 1, axis=0)
    evolution = expm(d * step)
    for index in range(segments):
        grid.stm_rotating[index, 3] = _PERMUTATION @ evolution @ _PERMUTATION.T
    grid.stm_rotating[1, 3] = grid.stm_rotating[1, 3] @ (np.eye(6) + 1e-4 * np.eye(6))
    defects = constant_normal_form_defect(grid, _long_term_b(node_b, d, segments))
    assert defects[1] > A2_TOLERANCE
    assert defects[0] < 1e-11 and defects[2] < 1e-11


def test_a2_rejects_mismatched_segment_count() -> None:
    """STM 的段数与节点不符时报错。"""
    grid = _grid(3)
    with pytest.raises(ValueError, match="STM"):
        constant_normal_form_defect(
            grid, _long_term_b(np.repeat(np.eye(6)[None], 3, 0), np.zeros((6, 6)), 2)
        )


def test_canonical_invariants_are_gauge_independent() -> None:
    """三个规范不变量在 b1 乘 s、b2 除以 s 的变换下不变，乘积也与规范无关。"""
    values = canonical_invariants(_SCALES, 7.5)
    scaled = PhysicalScales(
        c_theta=_SCALES.c_theta * 2.0,
        c_theta_rel_resid_median=0.0,
        c_theta_rel_resid_max=0.0,
        s_a=_SCALES.s_a,
        s_r=_SCALES.s_r / 2.0,
        tangent_mean_radial=0.0,
        k_p=_SCALES.k_p,
        k_v=_SCALES.k_v,
        kappa=_SCALES.kappa / 4.0,
        omega_d=_SCALES.omega_d,
    )
    transformed = canonical_invariants(scaled, 7.5)
    for name in ("c_theta_s_r", "c_theta_kappa_over_s_r", "kappa_over_s_r_squared"):
        assert values[name] == pytest.approx(transformed[name], rel=1e-14)
    assert values["rms_b1_rms_b2"] == pytest.approx(7.5)


def test_nearest_resonance_finds_crossing() -> None:
    """合成频率在 46,500 km 处穿过格点谱线时，零点表里出现它。"""
    sizes = [45000.0, 46000.0, 47000.0]
    roots = resonance_roots(
        sizes,
        [3.5, 3.5, 3.5],
        [0.99154828857 + (size - 46500.0) * 1e-3 for size in sizes],
        [0.5, 0.5, 0.5],
    )
    exact = [label for root, label in roots if abs(root - 46500.0) < 1e-6]
    assert exact
    assert all(label.startswith("P(") for label in exact)
    rows = [
        MemberMetrics(
            label=f"S{int(size)}",
            target_km=size,
            mean_km=size,
            omega_d=3.5,
            nu_p=0.99154828857 + (size - 46500.0) * 1e-3,
            nu_v=0.5,
        )
        for size in sizes
    ]
    nearest_resonance(rows)
    assert all(row.resonance.startswith("P(") for row in rows)
    assert all(row.resonance_km >= 0.0 for row in rows)


def test_passing_interval_uses_longest_run() -> None:
    """通过区间取最长的连续通过成员，失败成员把区间切开。"""
    rows = [
        MemberMetrics(label="a", target_km=1.0, mean_km=44100.0, passed=False),
        MemberMetrics(label="b", target_km=2.0, mean_km=45200.0, passed=True),
        MemberMetrics(label="c", target_km=3.0, mean_km=45800.0, passed=False),
        MemberMetrics(label="d", target_km=4.0, mean_km=46500.0, passed=True),
        MemberMetrics(label="e", target_km=5.0, mean_km=46800.0, passed=True),
        MemberMetrics(label="f", target_km=6.0, mean_km=47900.0, passed=False),
    ]
    assert passing_interval(rows) == (46500.0, 46800.0)
    assert passing_interval([rows[0], rows[5]]) is None


def _passing_row(label: str = "S46000") -> MemberMetrics:
    """四条判据都通过的合成成员。"""
    indices = RECORDED_INDICES.get(label, (1.0, 0.2, 0.3))
    return MemberMetrics(
        label=label,
        target_km=46000.0,
        mean_km=46000.0,
        omega_d=3.5,
        nu_p=0.94,
        nu_v=0.72,
        free_lines_km=(0.1, 0.05, 0.01),
        i_p=indices[0],
        i_v=indices[1],
        i_t=indices[2],
        torus_rms_km=5.0,
        params_round_trip=1e-11,
        action_drift=1e-3,
        a2_max=1e-12,
        a2_median=1e-13,
        continuity_max=1e-15,
        reference_converged=True,
        structure_passed=True,
    )


def test_evaluate_member_passes_all_thresholds() -> None:
    """满足四条判据的成员通过，检查项与失败模式为空。"""
    row = evaluate_member(_passing_row())
    assert row.passed
    assert row.failure_modes == []
    assert len(row.checks) == 4


@pytest.mark.parametrize(
    ("change", "mode"),
    [
        ({"continuity_max": 1e-13}, "reference"),
        ({"structure_passed": False}, "structure"),
        ({"free_lines_km": (0.1, 1.2, 0.01)}, "spectrum"),
        ({"torus_rms_km": 12.0}, "characterization"),
        ({"params_round_trip": 1e-9}, "characterization"),
        ({"action_drift": 0.02}, "characterization"),
    ],
)
def test_evaluate_member_reports_first_failure(change: dict, mode: str) -> None:
    """每类判据单独不满足时只在对应项失败。"""
    row = _passing_row()
    for key, value in change.items():
        setattr(row, key, value)
    evaluate_member(row)
    assert not row.passed
    assert row.failure_modes == [mode]


def test_evaluate_member_compares_indices_with_record() -> None:
    """有记录的成员在指数偏离量级时失败，无记录的成员只要求有限非负。"""
    row = _passing_row("S46m")
    row.i_p = 0.05 * RECORDED_INDICES["S46m"][0]
    evaluate_member(row)
    assert "spectrum" in row.failure_modes
    other = _passing_row("S46000")
    other.i_p = 100.0
    evaluate_member(other)
    assert other.passed


def test_evaluate_member_keeps_stage_failure() -> None:
    """构造阶段失败的成员不进入判据判定，失败原因原样保留。"""
    row = evaluate_member(MemberMetrics(label="S45000", target_km=45000.0, failure="逃逸"))
    assert not row.passed
    assert row.failure_modes == ["逃逸"]
    assert row.checks == []


def test_crop_reference_keeps_contiguous_nodes_and_samples() -> None:
    """裁剪后的网格从首个节点起仍是 0.5 天采样。"""
    node_et = np.arange(-5, 6) * 2.0 * DAY_S
    sample_et = node_et[0] + 0.5 * DAY_S * np.arange(4 * (node_et.size - 1) + 1)
    orbit = SimpleNamespace(
        node_et=node_et,
        sample_et=sample_et,
        sample_states=np.arange(sample_et.size * 6, dtype=float).reshape(-1, 6),
        stm_rotating=np.arange((node_et.size - 1) * 4 * 36, dtype=float).reshape(-1, 4, 6, 6),
    )
    grid = _crop_reference(orbit, half_years=4.0 / 365.25)
    assert np.array_equal(grid.node_et, node_et[2:9])
    assert grid.sample_et[0] == grid.node_et[0]
    assert grid.sample_et.size == 4 * (grid.node_et.size - 1) + 1
    assert grid.stm_rotating.shape == (grid.node_et.size - 1, 4, 6, 6)


def test_members_csv_has_one_row_per_member(tmp_path: Path) -> None:
    """成员表按平均月心距排序，写出判定与失败模式。"""
    rows = [
        MemberMetrics(
            label="b", target_km=2.0, mean_km=47000.0, passed=False, failure_modes=["spectrum"]
        ),
        _passing_row("S46000"),
    ]
    path = tmp_path / "members.csv"
    _write_members_csv(path, rows)
    lines = path.read_text(encoding="utf-8").strip().splitlines()
    assert lines[0].startswith("label,mean_km")
    assert lines[1].startswith("S46000,46000.000")
    assert lines[2].startswith("b,47000.000")
    assert "no" in lines[2] and "spectrum" in lines[2]


def test_failed_member_round_trips_through_strict_json() -> None:
    """失败成员的摘要写成 null，读回是 NaN，不出现 JSON 的 NaN 字面量。"""
    row = evaluate_member(
        MemberMetrics(label="S44600", target_km=44600.0, mean_km=44600.0, failure="逃逸")
    )
    text = _json_text(member_payload(row))
    assert "NaN" not in text
    restored = _row_from_payload(json.loads(text))
    assert restored.failure == "逃逸"
    assert math.isnan(restored.omega_d)
    assert restored.mean_km == 44600.0


def test_render_svg_writes_members_and_interval(tmp_path: Path) -> None:
    """图里有成员名、通过区间的底色与四条序列的图例。"""
    rows = [
        _passing_row("S45400"),
        _passing_row("S46000"),
        MemberMetrics(label="S47900", target_km=47900.0, mean_km=47900.0, passed=False),
    ]
    path = render_svg(rows, tmp_path / "size_error.svg")
    content = path.read_text(encoding="utf-8")
    assert "S45400" in content and "S46000" in content
    assert "free line" in content and "action drift" in content
    assert content.startswith("<svg") and content.rstrip().endswith("</svg>")
