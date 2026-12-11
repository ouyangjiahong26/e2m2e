"""差分光压与过程噪声的低阶定义级测试（#960）。

研究实现位于 ``scripts/research/differential_srp_noise.py``。批量传播留在
研究脚本，这里只验证不依赖 SPICE 的公式与语义：炮弹光压模型的差分加速度对面
质比和 Cr 的线性缩放，速度增量的梯形积分，连续白噪声 q 与每弧段脉冲 Q 的换算，
以及与现有 1e-10 m/s2 量级的对比判定。
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from e2m2e.data.constants import AU_KM, SOLAR_PRESSURE_1AU  # noqa: E402
from scripts.research.differential_srp_noise import (  # noqa: E402
    _build_specs,
    _level_rows,
    _parse_args,
    _recommendation,
    cannonball_differential_acceleration_si,
    dense_offsets,
    differential_coefficient,
    effective_coefficient,
    existing_noise_comparison,
    format_markdown,
    integrate_delta_v,
    process_noise_from_delta_v,
)

pytestmark = pytest.mark.orchestration


def _unit(vector: np.ndarray) -> np.ndarray:
    """返回单位向量。"""
    return np.asarray(vector, dtype=float) / float(np.linalg.norm(vector))


def test_effective_coefficient_is_linear_in_area_and_cr() -> None:
    """等效系数 Cr A/m 对面质比与 Cr 都是一次齐次。"""
    assert effective_coefficient(0.01, 1.5) == pytest.approx(0.015)
    assert effective_coefficient(0.02, 1.5) == pytest.approx(0.03)
    assert effective_coefficient(0.01, 2.0) == pytest.approx(0.02)
    assert differential_coefficient(0.01, 1.5, 0.02, 1.5) == pytest.approx(0.015)
    assert differential_coefficient(0.01, 1.5, 0.02, 1.8) == pytest.approx(0.021)
    assert differential_coefficient(0.01, 1.5, 0.01, 1.5) == pytest.approx(0.0)


def test_effective_coefficient_rejects_negative_inputs() -> None:
    """负面质比或负 Cr 报错。"""
    with pytest.raises(ValueError, match="area_to_mass"):
        effective_coefficient(-0.01, 1.5)
    with pytest.raises(ValueError, match="cr"):
        effective_coefficient(0.01, -1.0)


def test_differential_acceleration_matches_analytic_at_one_au() -> None:
    """1 AU 全光照差分加速度等于 P_ref 乘等效系数差，方向沿 D。"""
    direction = _unit(np.array([1.0, -2.0, 3.0]))
    acceleration = cannonball_differential_acceleration_si(
        direction,
        AU_KM,
        0.01,
        1.5,
        0.02,
        1.5,
    )
    expected = SOLAR_PRESSURE_1AU * 0.015
    assert_allclose(np.linalg.norm(acceleration), expected, rtol=1e-14)
    assert_allclose(acceleration, expected * direction, rtol=1e-14)


def test_differential_acceleration_scales_linearly_with_area_and_cr() -> None:
    """差分加速度对追踪器面质比与 Cr 差都是一次齐次。"""
    direction = _unit(np.array([0.3, 0.4, 0.5]))
    base = cannonball_differential_acceleration_si(
        direction,
        AU_KM,
        0.01,
        1.5,
        0.02,
        1.5,
    )
    doubled_area = cannonball_differential_acceleration_si(
        direction,
        AU_KM,
        0.01,
        1.5,
        0.04,
        1.5,
    )
    assert_allclose(doubled_area, 3.0 * base, rtol=1e-14)

    cr_half = cannonball_differential_acceleration_si(
        direction,
        AU_KM,
        0.01,
        1.5,
        0.02,
        2.0,
    )
    expected_ratio = (0.02 * 2.0 - 0.01 * 1.5) / (0.02 * 1.5 - 0.01 * 1.5)
    assert_allclose(cr_half, expected_ratio * base, rtol=1e-14)


def test_differential_acceleration_scales_with_shadow_flux() -> None:
    """差分加速度随光照份额线性缩放。"""
    direction = _unit(np.array([-1.0, 0.5, 0.2]))
    full = cannonball_differential_acceleration_si(
        direction,
        AU_KM,
        0.01,
        1.5,
        0.02,
        1.8,
        flux=1.0,
    )
    half = cannonball_differential_acceleration_si(
        direction,
        AU_KM,
        0.01,
        1.5,
        0.02,
        1.8,
        flux=0.5,
    )
    assert_allclose(half, 0.5 * full, rtol=1e-14)


def test_differential_acceleration_is_zero_for_matching_spacecraft() -> None:
    """面质比与 Cr 都相同时差分加速度为零。"""
    acceleration = cannonball_differential_acceleration_si(
        _unit(np.array([1.0, 0.0, 0.0])),
        AU_KM,
        0.01,
        1.5,
        0.01,
        1.5,
    )
    assert_allclose(acceleration, np.zeros(3), atol=1e-30)


def test_integrate_delta_v_constant_acceleration() -> None:
    """恒定加速度的矢量积分等于加速度乘时长，标量积分同值。"""
    times = np.array([0.0, 10.0, 20.0])
    accelerations = np.tile(np.array([1.0, -2.0, 0.5]), (3, 1))
    integral = integrate_delta_v(times, accelerations)
    assert_allclose(integral["vector_m_s"], [20.0, -40.0, 10.0], rtol=1e-15)
    assert integral["norm_m_s"] == pytest.approx(float(np.linalg.norm([20.0, -40.0, 10.0])))
    assert integral["scalar_m_s"] == pytest.approx(20.0 * float(np.linalg.norm([1.0, -2.0, 0.5])))
    assert integral["rms_m_s2"] == pytest.approx(float(np.linalg.norm([1.0, -2.0, 0.5])))
    assert integral["duration_s"] == pytest.approx(20.0)


def test_integrate_delta_v_handles_rotating_acceleration() -> None:
    """方向旋转的加速度矢量积分小于逐点模长积分。"""
    times = np.linspace(0.0, math.pi, 101)
    accelerations = np.column_stack((np.cos(times), np.sin(times), np.zeros_like(times)))
    integral = integrate_delta_v(times, accelerations)
    assert integral["norm_m_s"] == pytest.approx(2.0, rel=1e-4)
    assert integral["scalar_m_s"] == pytest.approx(math.pi, rel=1e-4)
    assert integral["norm_m_s"] < integral["scalar_m_s"]


def test_integrate_delta_v_rejects_bad_inputs() -> None:
    """采样数、形状与单调性不合法时报错。"""
    acceleration = np.zeros((2, 3))
    with pytest.raises(ValueError, match="至少需要两个采样点"):
        integrate_delta_v([0.0], acceleration[:1])
    with pytest.raises(ValueError, match="采样数不一致"):
        integrate_delta_v([0.0, 1.0, 2.0], acceleration)
    with pytest.raises(ValueError, match="形状"):
        integrate_delta_v([0.0, 1.0], np.zeros(3))
    with pytest.raises(ValueError, match="严格递增"):
        integrate_delta_v([0.0, 0.0], acceleration)


def test_process_noise_matches_velocity_variance() -> None:
    """q 与 Q 满足 q Delta t 等于每轴速度方差，Q 等于速度增量平方。"""
    delta_v = 1e-3
    duration = 100.0
    noise = process_noise_from_delta_v(delta_v, duration)
    assert noise["q_axis_m2_s3"] == pytest.approx(delta_v**2 / (3.0 * duration))
    assert noise["q_axis_m2_s3"] * duration == pytest.approx(delta_v**2 / 3.0)
    assert noise["sigma_a_axis_m_s2"] == pytest.approx(math.sqrt(noise["q_axis_m2_s3"]))
    assert noise["q_pulse_total_m2_s2"] == pytest.approx(delta_v**2)
    assert noise["q_pulse_axis_m2_s2"] == pytest.approx(delta_v**2 / 3.0)
    assert noise["q_single_axis_m2_s3"] == pytest.approx(delta_v**2 / duration)


def test_process_noise_rejects_bad_inputs() -> None:
    """负速度增量、非正时长与非法维数报错。"""
    with pytest.raises(ValueError, match="delta_v_m_s"):
        process_noise_from_delta_v(-1.0, 10.0)
    with pytest.raises(ValueError, match="duration_s"):
        process_noise_from_delta_v(1.0, 0.0)
    with pytest.raises(ValueError, match="dimensions"):
        process_noise_from_delta_v(1.0, 10.0, dimensions=0)


def test_existing_noise_comparison_flags_low_level() -> None:
    """1e-10 m/s2 按 sqrt PSD 与恒定加速度解释都不能覆盖较大的速度增量。"""
    comparison = existing_noise_comparison(1e-6, 100.0, existing_m_s2=1e-10)
    assert comparison["sqrt_psd_velocity_m_s"] == pytest.approx(1e-10 * math.sqrt(300.0))
    assert comparison["constant_acceleration_velocity_m_s"] == pytest.approx(1e-8)
    assert comparison["sqrt_psd_ratio"] > 1.0
    assert comparison["constant_acceleration_ratio"] > 1.0
    assert comparison["consistent_as_sqrt_psd"] is False
    assert comparison["consistent_as_constant_acceleration"] is False
    assert comparison["required_sqrt_psd_m_s2"] == pytest.approx(1e-6 / math.sqrt(300.0))
    assert comparison["required_constant_acceleration_m_s2"] == pytest.approx(1e-8)


def test_existing_noise_comparison_accepts_small_increment() -> None:
    """远小于现有量级的速度增量在各解释下都判为自洽。"""
    comparison = existing_noise_comparison(1e-12, 100.0, existing_m_s2=1e-10)
    assert comparison["consistent_as_sqrt_psd"] is True
    assert comparison["consistent_as_constant_acceleration"] is True
    assert comparison["consistent_as_q_direct"] is True


def test_existing_noise_q_direct_interpretation() -> None:
    """把现有量级直接当作 q 时按 sqrt(3 q T) 比较。"""
    comparison = existing_noise_comparison(1e-6, 100.0, existing_m_s2=1e-10)
    expected = math.sqrt(3.0 * 1e-10 * 100.0)
    assert comparison["q_direct_velocity_m_s"] == pytest.approx(expected)
    assert comparison["q_direct_ratio"] == pytest.approx(1e-6 / expected)
    assert comparison["consistent_as_q_direct"] is True
    assert comparison["consistent_as_sqrt_psd"] is False
    assert comparison["consistent_as_constant_acceleration"] is False

    large = existing_noise_comparison(1e-2, 100.0, existing_m_s2=1e-10)
    assert large["consistent_as_q_direct"] is False


def test_dense_offsets_cover_arc_and_period_endpoints() -> None:
    """密集采样包含 2 h 弧与整周期端点，且严格递增。"""
    offsets = dense_offsets(
        100.0,
        arc_s=10.0,
        arc_sample_s=2.0,
        period_sample_s=20.0,
    )
    assert offsets[0] == pytest.approx(0.0)
    assert offsets[-1] == pytest.approx(100.0)
    assert np.all(np.diff(offsets) > 0.0)
    for value in (0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 20.0, 40.0, 60.0, 80.0, 100.0):
        assert np.any(np.isclose(offsets, value))


def test_dense_offsets_clip_arc_to_period() -> None:
    """加密弧长于周期时只到周期终点。"""
    offsets = dense_offsets(
        5.0,
        arc_s=100.0,
        arc_sample_s=2.0,
        period_sample_s=10.0,
    )
    assert offsets[-1] == pytest.approx(5.0)
    assert np.all(offsets <= 5.0 + 1e-12)


def _noise_row(
    *,
    window: str = "2h",
    shadow: str = "on",
    delta_cr: float = 0.0,
    q_axis: float = 1e-11,
    delta_v: float = 5e-4,
    duration_s: float = 7200.0,
) -> dict[str, object]:
    """构造一条过程噪声结果行。"""
    existing = existing_noise_comparison(delta_v, duration_s, existing_m_s2=1e-10)
    return {
        "shadow": shadow,
        "shadow_bodies": ["EARTH", "MOON"] if shadow == "on" else [],
        "window": window,
        "delta_cr": float(delta_cr),
        "tracker_cr": 1.5 + float(delta_cr),
        "coefficient_difference": 0.015 + 0.02 * float(delta_cr),
        "target_coefficient": 0.015,
        "duration_s": float(duration_s),
        "delta_v_vector_m_s": [float(delta_v), 0.0, 0.0],
        "delta_v_norm_m_s": float(delta_v),
        "delta_v_scalar_m_s": float(delta_v),
        "acceleration_rms_m_s2": float(delta_v) / float(duration_s),
        "q_axis_m2_s3": float(q_axis),
        "sigma_a_axis_m_s2": math.sqrt(float(q_axis)),
        "q_single_axis_m2_s3": 3.0 * float(q_axis),
        "q_pulse_axis_m2_s2": float(delta_v) ** 2 / 3.0,
        "q_pulse_total_m2_s2": float(delta_v) ** 2,
        "existing": existing,
    }


def _t0_row(
    *,
    shadow: str = "on",
    delta_cr: float = 0.0,
    differential: float = 7e-8,
    absolute: float = 7e-8,
) -> dict[str, object]:
    """构造一条 t0 差分加速度结果行。"""
    return {
        "shadow": shadow,
        "shadow_bodies": ["EARTH", "MOON"] if shadow == "on" else [],
        "delta_cr": float(delta_cr),
        "tracker_cr": 1.5 + float(delta_cr),
        "coefficient_difference": 0.015 + 0.02 * float(delta_cr),
        "target_flux_t0": 1.0,
        "differential_acceleration_norm_m_s2": float(differential),
        "target_acceleration_norm_m_s2": float(absolute),
        "separation_spread_m_s2": 1e-14,
        "r_sun_km": AU_KM,
    }


def _level_row(
    *,
    separation_km: float = 1.0,
    delta_cr: float = 0.0,
    shadow: str = "on",
    relative_position_km: float = 58.0,
    relative_velocity_m_s: float = 0.14,
    srp_position_km: float = 59.0,
    srp_velocity_m_s: float = 0.16,
) -> dict[str, object]:
    """构造一条一周期或长弧相对漂移结果行。"""
    return {
        "level": "test",
        "periods": 10,
        "shadow": shadow,
        "shadow_bodies": ["EARTH", "MOON"] if shadow == "on" else [],
        "separation_km": float(separation_km),
        "delta_cr": float(delta_cr),
        "tracker_cr": 1.5 + float(delta_cr),
        "relative_position_km": float(relative_position_km),
        "relative_velocity_m_s": float(relative_velocity_m_s),
        "separation_change_km": float(relative_position_km) - float(separation_km),
        "control_relative_position_km": 1.0,
        "control_relative_velocity_m_s": 0.1,
        "srp_induced_position_km": float(srp_position_km),
        "srp_induced_velocity_m_s": float(srp_velocity_m_s),
    }


def _payload(
    *,
    config_overrides: dict[str, object] | None = None,
    t0_rows: list[dict[str, object]] | None = None,
    one_period_rows: list[dict[str, object]] | None = None,
    ten_period_rows: list[dict[str, object]] | None = None,
    noise_rows: list[dict[str, object]] | None = None,
) -> dict[str, object]:
    """构造报告生成需要的完整结果载荷。"""
    config: dict[str, object] = {
        "epoch": "2026-01-01T00:00:00",
        "period_s": 1160099.072,
        "period_days": 13.427,
        "target_area_to_mass": 0.01,
        "tracker_area_to_mass": 0.02,
        "target_cr": 1.5,
        "cr_deltas": [0.0, 0.3, 0.5],
        "separations_km": [0.1, 1.0, 10.0],
        "earth_degree": 10,
        "moon_degree": 360,
        "ten_earth_degree": 10,
        "ten_moon_degree": 10,
        "ten_periods": 10,
        "observation_arc_s": 7200.0,
        "rtol": 1e-12,
        "max_step": 1800.0,
        "jobs": 14,
        "wall_elapsed_s": 100.0,
        "au_km": AU_KM,
    }
    if config_overrides:
        config.update(config_overrides)
    cr_deltas = [float(value) for value in config["cr_deltas"]]  # type: ignore[union-attr]
    separations = [float(value) for value in config["separations_km"]]  # type: ignore[union-attr]
    nominal = min(separations, key=lambda value: abs(value - 1.0))
    if t0_rows is None:
        t0_rows = [
            _t0_row(shadow=shadow, delta_cr=delta_cr)
            for shadow in ("off", "on")
            for delta_cr in cr_deltas
        ]
    if one_period_rows is None:
        one_period_rows = [
            _level_row(separation_km=separation, delta_cr=0.0, shadow=shadow)
            for shadow in ("off", "on")
            for separation in separations
        ]
    if ten_period_rows is None:
        ten_period_rows = [
            _level_row(separation_km=nominal, delta_cr=0.0, shadow=shadow)
            for shadow in ("off", "on")
        ]
    if noise_rows is None:
        noise_rows = []
        for shadow in ("off", "on"):
            for delta_cr in cr_deltas:
                noise_rows.append(
                    _noise_row(
                        window="2h",
                        shadow=shadow,
                        delta_cr=delta_cr,
                        q_axis=1e-11 * (1.0 + delta_cr),
                        delta_v=5e-4 * (1.0 + delta_cr),
                    )
                )
                noise_rows.append(
                    _noise_row(
                        window="period",
                        shadow=shadow,
                        delta_cr=delta_cr,
                        q_axis=1e-9 * (1.0 + delta_cr),
                        delta_v=8e-2 * (1.0 + delta_cr),
                        duration_s=float(config["period_s"]),  # type: ignore[arg-type]
                    )
                )
    recommendation = _recommendation(
        noise_rows,
        float(config.get("existing_process_noise_m_s2", 1e-10)),  # type: ignore[arg-type]
    )
    return {
        "config": config,
        "t0": t0_rows,
        "one_period": one_period_rows,
        "ten_period": ten_period_rows,
        "noise": {"rows": noise_rows, "recommendation": recommendation},
    }


def test_parse_args_accepts_zero_target_cr() -> None:
    """目标 Cr 取 0 是合法的无光压对照配置。"""
    args = _parse_args(["--target-cr", "0"])
    assert args.target_cr == 0.0


def test_format_markdown_handles_zero_target_cr() -> None:
    """目标 Cr 为零时省略与绝对光压的比值，不产生零除。"""
    payload = _payload(
        config_overrides={"target_cr": 0.0, "cr_deltas": [0.0, 0.3]},
        t0_rows=[
            _t0_row(shadow="on", delta_cr=0.0, differential=0.0, absolute=0.0),
            _t0_row(shadow="on", delta_cr=0.3, differential=1e-7, absolute=0.0),
        ],
    )
    text = format_markdown(payload)
    assert "目标绝对光压为零，不计算与绝对光压的比值" in text
    assert "约为绝对光压" not in text


def test_recommendation_bounds_follow_scan_without_zero_delta() -> None:
    """扫描不含 Delta Cr 0 时，下界与上界取本次扫描取值的最小与最大。"""
    rows = [
        _noise_row(shadow="on", delta_cr=0.3, q_axis=1.0e-11),
        _noise_row(shadow="on", delta_cr=0.5, q_axis=3.0e-11),
        _noise_row(shadow="off", delta_cr=0.3, q_axis=2.0e-11),
        _noise_row(shadow="off", delta_cr=0.5, q_axis=4.0e-11),
    ]
    recommendation = _recommendation(rows, 1e-10)
    assert recommendation["lower"]["delta_cr"] == pytest.approx(0.3)
    assert recommendation["lower"]["shadow"] == "on"
    assert recommendation["lower"]["selection"] == "scan_min"
    assert recommendation["lower"]["q_axis_m2_s3"] == pytest.approx(0.49e-11)
    assert recommendation["upper"]["delta_cr"] == pytest.approx(0.5)
    assert recommendation["upper"]["shadow"] == "off"
    assert recommendation["upper"]["selection"] == "scan_max"
    assert recommendation["upper"]["q_axis_m2_s3"] == pytest.approx(4.0e-11 * 1.69)
    assert recommendation["nominal"]["delta_cr"] == pytest.approx(0.3)


def test_recommendation_upper_tracks_larger_delta_cr() -> None:
    """扫描含更大的 Delta Cr 时上界跟随该取值。"""
    rows = [
        _noise_row(shadow="on", delta_cr=0.3, q_axis=1.0e-11),
        _noise_row(shadow="on", delta_cr=0.8, q_axis=5.0e-11),
    ]
    recommendation = _recommendation(rows, 1e-10)
    assert recommendation["upper"]["delta_cr"] == pytest.approx(0.8)
    assert recommendation["upper"]["q_axis_m2_s3"] == pytest.approx(5.0e-11 * 1.69)


def test_format_markdown_uses_actual_max_delta_cr() -> None:
    """结论句取本次扫描的最大 Delta Cr，而不是固定 0.5。"""
    payload = _payload(config_overrides={"cr_deltas": [0.1, 0.2, 0.8]})
    text = format_markdown(payload)
    assert "Delta Cr 0.8 时 t0 差分加速度为" in text
    assert "Delta Cr 0.5" not in text


def test_format_markdown_uses_baseline_separation() -> None:
    """名义间隔跟随扫描，不硬编码 1 km。"""
    payload = _payload(config_overrides={"separations_km": [2.0, 3.0]})
    text = format_markdown(payload)
    assert "2 km 基准算例" in text
    assert "间隔 2 km" in text
    assert "1 km 基准算例" not in text


def test_format_markdown_uses_actual_period_label() -> None:
    """长弧标签跟随实际周期数。"""
    payload = _payload(config_overrides={"ten_periods": 3})
    text = format_markdown(payload)
    assert "## 3 周期相对漂移" in text
    assert "3 周期用地球" in text
    assert "3 周期相对位置" in text
    assert "十周期" not in text


def test_build_specs_uses_baseline_separation_and_periods() -> None:
    """十周期轨迹使用名义间隔与实际周期数。"""
    args = _parse_args(
        [
            "--separations-km",
            "2",
            "3",
            "--ten-periods",
            "3",
            "--cr-deltas",
            "0.1",
            "0.2",
        ]
    )
    specs = {spec.key: spec for spec in _build_specs(args, 10.0)}
    assert specs["control_1p_2_on"].separation_km == pytest.approx(2.0)
    assert specs["control_10p_2_on"].separation_km == pytest.approx(2.0)
    assert specs["control_10p_2_on"].periods == 3
    assert specs["tracker_10p_2_on_dcr0"].separation_km == pytest.approx(2.0)
    assert specs["tracker_10p_2_on_dcr0"].periods == 3
    assert specs["tracker_1p_2_on_dcr0p1"].separation_km == pytest.approx(2.0)


def test_level_rows_use_nominal_for_long_arc() -> None:
    """长弧汇总按名义间隔选取对照与失配轨迹。"""
    args = _parse_args(["--separations-km", "2", "3", "--ten-periods", "3"])
    target = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    results = {}
    for shadow in ("off", "on"):
        results[f"target_10p_{shadow}"] = {"terminal": target}
        results[f"control_10p_2_{shadow}"] = {"terminal": [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]}
        results[f"tracker_10p_2_{shadow}_dcr0"] = {"terminal": [3.0, 0.0, 0.0, 0.0, 0.0, 0.0]}
    rows = _level_rows(results, args, periods=3, level="ten_period")
    assert len(rows) == 2
    for row in rows:
        assert row["periods"] == 3
        assert row["separation_km"] == pytest.approx(2.0)
        assert row["relative_position_km"] == pytest.approx(3.0)
        assert row["control_relative_position_km"] == pytest.approx(1.0)
        assert row["srp_induced_position_km"] == pytest.approx(2.0)


def test_format_markdown_skips_missing_max_delta_row() -> None:
    """配置含最大 Delta Cr 但结果缺失时不把次大取值写成最大值。"""
    payload = _payload(
        config_overrides={"cr_deltas": [0.0, 0.3, 0.5]},
        t0_rows=[
            _t0_row(shadow="on", delta_cr=0.0),
            _t0_row(shadow="on", delta_cr=0.3, differential=9e-8),
        ],
    )
    text = format_markdown(payload)
    assert "Delta Cr 0.3 时 t0 差分加速度" not in text
    assert "Delta Cr 0.5 时 t0 差分加速度" not in text
