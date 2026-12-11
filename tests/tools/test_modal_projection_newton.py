"""长窗口模态投影牛顿法的合成核对（#1002）。

全时段结果文件不在默认 pytest 里。这里用解析构造的模板与信号核对频带系数、自由模态坐标
的最小二乘与初值修正，并检查结果文件读写。
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research import modal_projection_newton as module  # noqa: E402
from scripts.research.ephem_dro_kernel import DAY_S  # noqa: E402
from scripts.research.long_term_b import LongTermB  # noqa: E402
from scripts.research.modal_projection_newton import (  # noqa: E402
    PRODUCT_NAME,
    band_coefficient,
    load_products,
    modal_projection_newton,
    write_products,
)

pytestmark = pytest.mark.orchestration

_NODES = 15001
_NU_P = 0.944
_NU_V = 0.725
_OMEGA_D = 3.5286520814
_OMEGA_E = np.array([0.99154828857, 0.07480066375, 0.92519871658, 1.00402177967])


def _long_term_b() -> tuple[LongTermB, np.ndarray, np.ndarray]:
    """构造采样列按载频振荡的长期准 Floquet 变换 B(t)，返回 B、采样历元与模板。"""
    sample_et = -(_NODES - 1) * 2.0 * DAY_S + 0.5 * DAY_S * np.arange(4 * (_NODES - 1) + 1)
    node_et = sample_et[::4]
    t = sample_et / 375699.843898365
    sample_b = np.zeros((sample_et.size, 6, 6))
    sample_b[:, 0, 0] = 1.0
    sample_b[:, 1, 1] = 1.0
    sample_b[:, 0, 2] = np.cos(_NU_P * t)
    sample_b[:, 1, 2] = np.sin(_NU_P * t)
    sample_b[:, 0, 3] = -np.sin(_NU_P * t)
    sample_b[:, 1, 3] = np.cos(_NU_P * t)
    sample_b[:, 2, 4] = np.cos(_NU_V * t)
    sample_b[:, 2, 5] = -np.sin(_NU_V * t)
    d = np.zeros((6, 6))
    d[0, 1] = -0.7
    d[3, 2] = _NU_P
    d[5, 4] = _NU_V
    long_term_b = LongTermB(
        b0=np.eye(6),
        d=d,
        kappa=-0.7,
        nu_p=_NU_P,
        nu_v=_NU_V,
        theta=np.zeros(24),
        ratio=1.0,
        lambda0=1.0,
        stride=1,
        select_window=(float(node_et[0] / DAY_S / 365.25), float(node_et[-1] / DAY_S / 365.25)),
        node_et=node_et,
        sample_et=sample_et,
        node_b=sample_b[::4],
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
    templates = sample_b[:, :3, 2:6]
    return long_term_b, sample_et, templates


def test_band_coefficient_recovers_carrier_amplitude() -> None:
    """载频处的复系数与格点谱线同时拟合，仍能读回载频幅度。"""
    t = np.arange(20000) * 0.2
    carrier = 0.9
    amplitude = 0.02 - 0.01j
    signal = amplitude * np.exp(1j * carrier * t) + 1e-3 * np.exp(1j * (_OMEGA_D + _OMEGA_E[0]) * t)
    coefficient, lines = band_coefficient(t, signal, carrier, _OMEGA_D, 0)
    assert abs(coefficient - amplitude) / abs(amplitude) < 1e-3
    assert lines >= 1


def test_modal_projection_newton_recovers_coordinates(monkeypatch: pytest.MonkeyPatch) -> None:
    """解析模板上的自由模态坐标与初值修正按构造复现。"""
    monkeypatch.setattr(module, "LATTICE_MAX_ORDER", 6)
    monkeypatch.setattr(module, "LOWPASS_YEARS", 1.0)
    monkeypatch.setattr(module, "DECIMATION_DAYS", 30.0)
    monkeypatch.setattr(
        module,
        "_exp_plus",
        lambda d, t: np.broadcast_to(np.eye(6), (np.size(t), 6, 6)).copy(),
    )
    long_term_b, sample_et, templates = _long_term_b()
    y_true = np.array([0.01, -0.004, 0.003, 0.002])
    rho = np.einsum("kmj,j->km", templates, y_true)
    reference = {
        "node_et": long_term_b.node_et,
        "sample_et": sample_et,
        "sample_axes": np.broadcast_to(np.eye(3), (sample_et.size, 3, 3)).copy(),
        "moon_relative_position": rho,
    }
    x0 = np.array([-0.68, -0.62, -0.18, 0.88, -0.88, -0.40])
    result = modal_projection_newton(reference, long_term_b, _OMEGA_D, x0, step=2)
    assert np.allclose(result.coordinates, y_true, atol=1e-8)
    assert np.allclose(result.correction_rotating, -long_term_b.b0[:, 2:6] @ y_true, atol=1e-8)
    assert np.allclose(result.x0_corrected, x0 + result.correction_inertial)
    assert result.correction_km == pytest.approx(
        float(np.linalg.norm(result.correction_inertial[:3]) * 384747.981)
    )
    assert result.residual_relative < 1e-8


def _result() -> Any:
    """一个手工构造的自由模态结果，供结果文件读写使用。"""
    from scripts.research.modal_projection_newton import ModalProjectionNewtonResult

    x0 = np.array([-0.68, -0.62, -0.18, 0.88, -0.88, -0.40])
    coordinates = np.array([0.01, -0.004, 0.003, 0.002])
    correction = np.array([0.0, 0.0, -0.003, 0.0, 0.0, -0.002])
    return ModalProjectionNewtonResult(
        omega_d=_OMEGA_D,
        nu_p=_NU_P,
        nu_v=_NU_V,
        carriers=np.array([-_NU_P, _NU_P, _NU_V, _OMEGA_D - _NU_V, _OMEGA_D + _NU_V]),
        amplitudes=np.zeros(5, dtype=complex),
        template_response=np.zeros((5, 4), dtype=complex),
        coordinates=coordinates,
        correction_rotating=correction,
        correction_inertial=correction,
        correction_km=float(np.linalg.norm(correction[:3]) * 384747.981),
        correction_m_s=0.0,
        residual_relative=0.1,
        lines_per_band=np.ones(5, dtype=int),
        x0=x0,
        x0_corrected=x0 + correction,
        seconds=1.0,
    )


def test_products_round_trip(tmp_path: Path) -> None:
    """结果文件按 manifest 读回，篡改时拒绝。"""
    result = _result()
    manifest = write_products(tmp_path, result, command=["test"])
    loaded = load_products(manifest)
    assert np.allclose(loaded.x0, result.x0)
    assert np.allclose(loaded.coordinates, result.coordinates)
    payload = json.loads(manifest.read_text(encoding="utf-8"))
    assert payload["settings"]["lattice_max_order"] == 14
    product = tmp_path / PRODUCT_NAME
    product.write_bytes(product.read_bytes() + b"x")
    with pytest.raises(ValueError):
        load_products(manifest)
