"""剪切规范修正的解析核对（#1002）。

修正只需要长期准 Floquet 变换 B(t) 的采样与节点数组，这里用解析构造的 B 检查 gamma
的定义、滑动平均的边界、修正后尺寸列与切向列正交，以及剪切系数的相对变化。
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.b_gauge import (  # noqa: E402
    DIAGNOSTIC_WINDOW_YEARS,
    ShearGauge,
    moving_mean,
    shear_gauge,
    write_products,
)
from scripts.research.ephem_dro_kernel import DAY_S, TU  # noqa: E402
from scripts.research.long_term_b import LongTermB  # noqa: E402

pytestmark = pytest.mark.orchestration

#: 合成 B 的节点数，跨度约 88 年，两端各留出一个滑动窗口仍有足够内部样本。
_NODES = 16000
#: 切向列的固定方向。
_TANGENT = np.array([1.0, 0.2, 0.0, 0.1, 0.0, 0.0])
_TANGENT = _TANGENT / np.linalg.norm(_TANGENT)


def _synthetic_b() -> tuple[LongTermB, np.ndarray, np.ndarray]:
    """构造 b2 = gamma(t) b1 + 正交分量的长期准 Floquet 变换 B(t)，返回 B、gamma 与年份。"""
    sample_et = -(_NODES - 1) * 2.0 * DAY_S + 0.5 * DAY_S * np.arange(4 * (_NODES - 1) + 1)
    node_et = sample_et[::4]
    years = sample_et / DAY_S / 365.25
    gamma = -0.1 + 0.02 * years
    orthogonal = np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
    b1 = np.tile(_TANGENT, (sample_et.size, 1))
    b2 = gamma[:, None] * b1 + orthogonal
    sample_b = np.zeros((sample_et.size, 6, 6))
    sample_b[:, :, 0] = b1
    sample_b[:, :, 1] = b2
    sample_b[:, :, 2] = 1.0
    node_b = sample_b[::4]
    long_term_b = LongTermB(
        b0=np.eye(6),
        d=np.zeros((6, 6)),
        kappa=1.0,
        nu_p=0.94,
        nu_v=0.72,
        theta=np.zeros(24),
        ratio=1.0,
        lambda0=1.0,
        stride=1,
        select_window=(float(years[0]), float(years[-1])),
        node_et=node_et,
        sample_et=sample_et,
        node_b=node_b,
        sample_b=sample_b,
        sample_states=np.zeros((sample_et.size, 6)),
        anchor_index=int(np.argmin(np.abs(node_et))),
        continuity=np.zeros(node_et.size - 1),
        symplectic=np.zeros(sample_et.size),
        normalized_defect=np.zeros(sample_et.size),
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
    return long_term_b, gamma, years


def test_moving_mean_shrinks_at_edges() -> None:
    """两端窗口收缩，与逐点手工平均一致。"""
    values = np.arange(10, dtype=float)
    result = moving_mean(values, 3)
    expected = np.array(
        [
            values[:2].mean(),
            values[:3].mean(),
            values[1:4].mean(),
            values[2:5].mean(),
            values[3:6].mean(),
            values[4:7].mean(),
            values[5:8].mean(),
            values[6:9].mean(),
            values[7:10].mean(),
            values[8:].mean(),
        ]
    )
    assert np.allclose(result, expected)


def test_moving_mean_rejects_bad_window() -> None:
    """窗口不是正数时报错。"""
    with pytest.raises(ValueError):
        moving_mean(np.zeros(5), 0)


def test_gauge_recovers_gamma_and_removes_shear() -> None:
    """gamma 按定义复现，修正后尺寸列与切向列正交，剪切系数变化符合斜率。"""
    long_term_b, gamma, years = _synthetic_b()
    gauge = shear_gauge(long_term_b, window_years=10.0)
    assert isinstance(gauge, ShearGauge)
    recovered = np.sum(
        gauge.corrected.sample_b[:, :, 0] * gauge.corrected.sample_b[:, :, 1], axis=1
    ) / np.sum(gauge.corrected.sample_b[:, :, 0] ** 2, axis=1)
    inside = (years >= DIAGNOSTIC_WINDOW_YEARS[0]) & (years <= DIAGNOSTIC_WINDOW_YEARS[1])
    window = int(round(10.0 * 365.25 * DAY_S / (0.5 * DAY_S)))
    interior = np.zeros_like(inside)
    interior[window:-window] = True
    interior &= inside
    assert np.max(np.abs(recovered[interior])) < 1e-12
    # 斜率 0.02 每年，kappa 取 1 时剪切系数的相对变化是该斜率换算到每个 TU。
    per_tu = 0.02 * TU / (365.25 * DAY_S)
    assert gauge.kappa_relative_mean == pytest.approx(per_tu, rel=0.15)
    assert gauge.kappa_relative_max >= gauge.kappa_relative_mean
    # 两端滑动窗口收缩造成的偏差落在端点，内部 gamma 与滑动平均一致。
    assert np.max(np.abs(gauge.gamma - gauge.gamma_mean)[interior]) < 1e-12
    assert gauge.residual_max >= gauge.residual_smoothed_max
    assert np.isfinite(gauge.residual_max) and np.isfinite(gauge.residual_smoothed_max)
    assert gauge.residual_max < 0.1


def test_gauge_products_are_written(tmp_path: Path) -> None:
    """结果文件含诊断量与校验和。"""
    long_term_b, _gamma, _years = _synthetic_b()
    gauge = shear_gauge(long_term_b)
    manifest = write_products(tmp_path, gauge, command=["test"])
    payload = json.loads(manifest.read_text(encoding="utf-8"))
    assert payload["window_years"] == 10.0
    assert payload["diagnostics"]["kappa"] == 1.0
    assert (tmp_path / "shear_gauge.npz").is_file()
    assert payload["files"][0]["sha256"]
