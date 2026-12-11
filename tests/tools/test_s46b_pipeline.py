"""S46b 完整计算流程的常量与结果文件读写核对（#1002）。

完整计算流程的重计算在默认 pytest 之外。这里检查研究记录的预设、四条判据的说明文案、
长期准 Floquet 变换 B(t) 的字段读写与指数判定的辅助函数。
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.long_term_b import LongTermB  # noqa: E402
from scripts.research.s46b_pipeline import (  # noqa: E402
    RECORDED_MODAL_PROJECTION_NEWTON_KM,
    S46B_CHECKS,
    S46B_RECORD,
    S46B_RECORDED_PRESET,
    _indices_match,
    _load_b,
    _relative,
    _save_b,
)

pytestmark = pytest.mark.orchestration


def _synthetic_b() -> LongTermB:
    """一个字段齐全的最小长期准 Floquet 变换 B(t)，用于字段读写。"""
    node_et = np.array([-2.0, 0.0, 2.0]) * 86400.0
    sample_et = node_et[0] + 0.5 * 86400.0 * np.arange(9)
    return LongTermB(
        b0=np.eye(6),
        d=np.zeros((6, 6)),
        kappa=-0.65,
        nu_p=0.94,
        nu_v=0.72,
        theta=np.zeros(24),
        ratio=1.0,
        lambda0=41.0,
        stride=1,
        select_window=(-2.0, 2.0),
        node_et=node_et,
        sample_et=sample_et,
        node_b=np.zeros((3, 6, 6)),
        sample_b=np.zeros((9, 6, 6)),
        sample_states=np.zeros((9, 6)),
        anchor_index=1,
        continuity=np.zeros(2),
        symplectic=np.zeros(9),
        normalized_defect=np.zeros(9),
        node_defect=0.0,
        sample_defect=0.0,
        cost0=1.0,
        cost_stage1=1.0,
        cost1=1.0,
        lm_evaluations=(1, 1, 1, 1),
        lm_status=(1, 1, 1, 1),
        stm_defect_before=0.0,
        stm_defect_after=0.0,
    )


def test_recorded_preset_matches_research() -> None:
    """S46b 的预设与四条判据的定义来自研究记录。"""
    assert S46B_RECORDED_PRESET.expect["omega_d"] == S46B_RECORD["omega_d"]
    assert S46B_RECORDED_PRESET.nu_p == S46B_RECORD["nu_p"]
    assert S46B_RECORDED_PRESET.mean_moon_distance_km == 46772.0
    assert len(S46B_CHECKS) == 4
    assert RECORDED_MODAL_PROJECTION_NEWTON_KM["S46b"] == 1.2793
    assert S46B_RECORD["indices"] == (0.25, 0.33, 2.1)


def test_relative_and_indices_match() -> None:
    """相对差与量级判定。"""
    assert _relative(1.5, 1.0) == pytest.approx(0.5)
    assert _indices_match((0.3, 0.4, 2.0), (0.25, 0.33, 2.1))
    assert not _indices_match((0.0, 0.4, 2.0), (0.25, 0.33, 2.1))


def test_long_term_b_field_round_trip(tmp_path: Path) -> None:
    """长期准 Floquet 变换 B(t) 按字段读写后各数组一致。"""
    long_term_b = _synthetic_b()
    path = tmp_path / "long_term_b.npz"
    _save_b(long_term_b, path)
    loaded = _load_b(path)
    assert loaded.kappa == pytest.approx(long_term_b.kappa)
    assert loaded.select_window == long_term_b.select_window
    assert np.allclose(loaded.sample_b, long_term_b.sample_b)
    assert loaded.lm_status == long_term_b.lm_status
