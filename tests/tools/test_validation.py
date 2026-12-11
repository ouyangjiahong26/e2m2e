"""研究包三组验证的回归（#1004）。

默认 pytest 只跑解析构造的数据：标准形指数、B2 的二阶漂移代数、目标定义与报告生成，
不跑 100 年长弧，也不依赖 DE430 内核。长弧由 ``scripts/research/run_validation.py``
单独运行。
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.dro_model.manifest import write_manifest  # noqa: E402
from scripts.research.dro_model.products import PhysicalScales  # noqa: E402
from scripts.research.ephem_dro_kernel import DAY_S, TU  # noqa: E402
from scripts.research.run_validation import build_report  # noqa: E402
from scripts.research.validation import (  # noqa: E402
    NonlinearValidation,
    _exp_d,
    action_drift,
    target_objects,
)

#: 一年折合的 TU。
_YEAR_TU = 365.25 * 86400.0 / TU


def _scales() -> PhysicalScales:
    """一组用于解析检查的换算系数。"""
    return PhysicalScales(
        c_theta=8.0,
        c_theta_rel_resid_median=1e-4,
        c_theta_rel_resid_max=2e-4,
        s_a=4.6e4,
        s_r=3.2e5,
        tangent_mean_radial=0.0,
        k_p=5.0e5,
        k_v=1.6e5,
        kappa=-1.5,
        omega_d=3.58,
    )


@pytest.mark.theory
def test_exp_d_matches_matrix_exponential() -> None:
    """分块对角的 D 的解析指数与 scipy 的 expm 一致。"""
    d = np.zeros((6, 6))
    d[0, 1] = -1.37
    d[2, 3] = -0.94
    d[3, 2] = 0.94
    d[4, 5] = 0.72
    d[5, 4] = -0.72
    t = np.linspace(-12.0, 12.0, 7)
    analytic = _exp_d(d, t)
    for index, value in enumerate(t):
        assert np.allclose(analytic[index], expm(d * value), rtol=0.0, atol=1e-12)


@pytest.mark.theory
def test_target_objects_reproduce_research_definitions() -> None:
    """22 个目标的编号、相位与真实参数与 ``dm_val_targets`` 一致。"""
    scales = _scales()
    definitions = target_objects(scales)
    assert len(definitions) == 22
    assert [item.index for item in definitions] == list(range(1, 23))
    assert definitions[0].kind == "torus"
    assert definitions[0].d_theta == pytest.approx(np.pi / 2.0)
    assert definitions[0].true_d_s_km == pytest.approx(scales.s_a * np.pi / 2.0)
    size = definitions[5]
    assert size.z[1] == pytest.approx(100.0 / scales.s_r)
    assert size.true_d_r_km == pytest.approx(100.0)
    in_plane = definitions[18]
    assert in_plane.true_a_p_km == pytest.approx(1.0)
    assert in_plane.true_d_s_km == pytest.approx(0.0)
    combined = definitions[9]
    assert combined.true_d_r_km == pytest.approx(30.0)
    assert combined.true_a_p_km == pytest.approx(10.0)
    assert combined.true_a_v_km == pytest.approx(10.0)
    assert combined.true_d_s_km == pytest.approx(scales.s_a * np.pi / 2.0)
    assert definitions[1].true_d_s_km == pytest.approx(scales.s_a * np.pi)


def _synthetic_validation(
    *,
    kappa: float = -1.5,
    c_in_plane: float = -7.0,
    c_vertical: float = -17.0,
    c_mixed: float = -265.0,
) -> NonlinearValidation:
    """按二阶漂移律构造 20 条轨迹的正常型坐标。"""
    amplitudes = np.array([0.1, 1.0, 10.0, 100.0, 1000.0])
    directions = np.array(
        [
            [0.0, 0.0, 1.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 1.0, 1.0],
            [0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, -1.0, 1.0, -1.0],
        ]
    )
    t = np.linspace(0.0, 100.0 * _YEAR_TU, 401)
    meta: list[tuple[int, float]] = []
    columns: list[np.ndarray] = []
    nu_p = 0.94
    nu_v = 0.72
    for direction, _vector in enumerate(directions):
        for amplitude in amplitudes:
            radius = 1.0e-6 * amplitude
            z = np.zeros((6, t.size))
            if direction in (0, 3):
                phase = nu_p * t
                z[2] = radius * np.cos(phase)
                z[3] = radius * np.sin(phase)
            if direction in (1, 3):
                phase = nu_v * t
                z[4] = radius * np.cos(phase)
                z[5] = radius * np.sin(phase)
            ip = float((z[2, 0] ** 2 + z[3, 0] ** 2) / 2.0)
            iv = float((z[4, 0] ** 2 + z[5, 0] ** 2) / 2.0)
            if direction == 2:
                z[1] = radius
                z[0] = kappa * radius * t
            else:
                coefficient = (c_in_plane, c_vertical, c_mixed)[(0, 1, 3).index(direction)]
                action = iv if direction == 1 else ip
                z[0] = kappa * z[1] * t + coefficient * action * t
            columns.append(z)
            meta.append((direction, float(amplitude)))
    z_nl = np.stack(columns, axis=2)
    d = np.zeros((6, 6))
    d[0, 1] = kappa
    d[3, 2] = nu_p
    d[5, 4] = -nu_v
    return NonlinearValidation(
        tag="synthetic",
        years=100.0,
        amps_km=amplitudes,
        directions=directions,
        direction_names=("面内", "面外", "剪切 p1", "混合"),
        meta=np.asarray(meta, dtype=float),
        z0=z_nl[:, 0, :],
        t_tu=t,
        yr=t * TU / DAY_S / 365.25,
        err_nl=np.zeros((t.size, z_nl.shape[2])),
        err_lin=np.zeros_like(np.zeros((t.size, z_nl.shape[2]))),
        predicted_norm=np.ones((t.size, z_nl.shape[2])),
        z_nl=z_nl,
        d=d,
        t0_tu=0.0,
        node_count=0,
    )


@pytest.mark.theory
def test_action_drift_recovers_second_order_law() -> None:
    """B2 从解析正常型坐标恢复三个方向的二阶漂移系数。"""
    scales = _scales()
    result = action_drift(_synthetic_validation(), scales)
    assert result.coef_by_direction[0] == pytest.approx(-7.0, rel=1e-9)
    assert result.coef_by_direction[1] == pytest.approx(-17.0, rel=1e-9)
    assert result.coef_by_direction[3] == pytest.approx(-265.0, rel=1e-9)
    shear = _synthetic_validation().meta[:, 0] == 2
    assert np.all(np.isfinite(result.coef_direction[~shear]))
    assert np.all(np.isnan(result.coef_direction[shear]))
    assert result.t_exceed.shape == (20, 2, 2)


def _manifest_sections(reference: str) -> dict[str, object]:
    """一份覆盖六个阶段的最小摘要。"""
    return {
        "reference": reference,
        "a1_fourier": {
            "tag": reference,
            "lattice_fraction": 0.915,
            "lattice_lines": 400,
            "total_lines": 440,
            "in_plane_residual_min": 0.09,
            "in_plane_residual_max": 0.20,
            "vertical_residual_max": 0.06,
        },
        "a3_nonlinear": {
            "tag": reference,
            "relative_error_in_plane_1km": {
                "10d": 6.5e-5,
                "1y": 2.5e-3,
                "100y": 7.6e-2,
            },
            "table": [
                {
                    "direction": "面内",
                    "amplitude_km": 1.0,
                    "relative_error_1y": 2.5e-3,
                    "linear_relative_error_1y": 1.0e-3,
                }
            ],
        },
        "b2_action_drift": {
            "tag": reference,
            "coef_by_direction": {"0": -7.19, "1": -17.09, "3": -265.0},
            "conservation_median": {"a_p": 1e-6, "a_v": 2e-6, "d_r_km": 1e-4},
            "drift_km_per_year_1km": [-0.001, -0.002, -0.01],
        },
        "b3_phase_shift": {
            "tag": reference,
            "defect": [0.0021, 0.0005, 0.014, 0.041, 0.084, 0.098, 0.168],
        },
        "b4_family": {
            "reference": reference,
            "neighbor": "S46b",
            "d_r_true_km": 685.2,
            "d_r_mean_km": 680.0,
            "d_r_std_km": 20.0,
            "a_p_mean_km": 1.0,
            "a_v_mean_km": 0.1,
        },
        "c0a_targets": {
            "reference": reference,
            "floor": {
                "size_km": 2.83,
                "in_plane_km": 8.5,
                "out_of_plane_km": 0.46,
                "along_track_km": 4.5,
            },
            "labels": ["环面点 dTheta=pi/2"],
            "accuracy": [
                {
                    "index": 1.0,
                    "valid": 10.0,
                    "d_r_rms_km": 1.0,
                    "a_p_rms_km": 2.0,
                    "a_v_rms_km": 0.1,
                    "d_s_rms_km": 3.0,
                }
            ],
        },
    }


@pytest.mark.orchestration
def test_report_contains_measured_record_and_relative_difference(tmp_path: Path) -> None:
    """报告给出六个阶段的表、研究记录与相对差。"""
    payload = _manifest_sections("S46m")
    (tmp_path / "a1_fourier.npz").write_bytes(b"placeholder")
    write_manifest(
        tmp_path / "manifest.json",
        tool="validation",
        sections=payload,
        files=[tmp_path / "a1_fourier.npz"],
        root=tmp_path,
    )
    text = build_report([tmp_path])
    assert "# 星历 DRO 模型的三组验证复现" in text
    for heading in ("## A1", "## A3", "## B2", "## B3", "## B4", "## C0a"):
        assert heading in text
    assert "0.9150" in text
    assert "研究记录" in text
    assert "680.0" in text
    assert "-0.8%" in text


@pytest.mark.orchestration
def test_legacy_manifest_without_tool_is_accepted(tmp_path: Path) -> None:
    """旧 manifest 没有 tool 字段时按 schema 推断生成工具并通过校验和核对。"""
    from scripts.research.validation import _manifest

    product = tmp_path / "legacy.npz"
    product.write_bytes(b"legacy")
    digest = hashlib.sha256(b"legacy").hexdigest()
    payload = {
        "schema": "e2m2e.long_term_b/1",
        "files": [{"name": "legacy.npz", "bytes": product.stat().st_size, "sha256": digest}],
    }
    path = tmp_path / "manifest.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    assert _manifest(path)["schema"] == "e2m2e.long_term_b/1"


@pytest.mark.orchestration
def test_c0a_cache_hit_requires_matching_inputs(tmp_path: Path) -> None:
    """缓存只在轨迹名、窗口与初始状态一致时命中，旧格式一律失配。"""
    from scripts.research.validation import _read_c0a_cache

    batch = np.arange(23 * 6, dtype=float).reshape(23, 6)
    states = np.ones((9, 23, 6))
    path = tmp_path / "c0a_states.npz"
    np.savez_compressed(path, states=states, reference="S46m", years=100.0, x0=batch)

    def read(tmp_cache: Path = path, **overrides):
        inputs = {"reference": "S46m", "years": 100.0, "batch": batch, "expected_rows": 9}
        inputs.update(overrides)
        return _read_c0a_cache(tmp_cache, **inputs)

    assert read() is not None
    assert read(reference="S46b") is None
    assert read(years=50.0) is None
    other = batch.copy()
    other[0, 0] += 1.0
    assert read(batch=other) is None
    assert read(expected_rows=8) is None
    legacy = tmp_path / "legacy.npz"
    np.savez_compressed(legacy, states=states)
    assert read(legacy) is None
    corrupt = tmp_path / "corrupt.npz"
    np.savez_compressed(corrupt, states=states)
    payload = corrupt.read_bytes()
    corrupt.write_bytes(payload[: len(payload) // 2])
    assert read(corrupt) is None
