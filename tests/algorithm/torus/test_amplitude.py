"""拟 DRO 切片平均振幅的定义与梯度测试。

平均振幅按论文式 (4-25) 定义：`w_xy` 是固定 `theta2` 切片内面内位置
相对切片均值的平均距离，`w_z` 是固定 `theta1` 切片内法向坐标相对切片
均值的平均绝对偏离。测试用解析构造的平面圆、法向正弦与三维网格核对
数值定义，并用有限差分核对解析梯度行。
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from e2m2e.algorithm.torus.amplitude import (
    quasi_dro_curve_max,
    quasi_dro_curve_metric,
    slice_mean_amplitude_rows,
    slice_mean_amplitudes,
)

pytestmark = pytest.mark.orchestration


def _planar_curve(n: int = 17, radius: float = 0.08) -> np.ndarray:
    """以月心为圆心、半径为 radius 的平面圆曲线。"""
    mu = 0.012150585350562453
    theta = np.arange(n) * (2.0 * math.pi / n)
    curve = np.zeros((n, 6))
    curve[:, 0] = 1.0 - mu + radius * np.cos(theta)
    curve[:, 1] = radius * np.sin(theta)
    return curve


def _normal_curve(n: int = 15, amplitude: float = 0.09) -> np.ndarray:
    """以月心为原点、法向为正弦的曲线。"""
    mu = 0.012150585350562453
    theta = np.arange(n) * (2.0 * math.pi / n)
    curve = np.zeros((n, 6))
    curve[:, 0] = 1.0 - mu
    curve[:, 2] = amplitude * np.cos(theta)
    return curve


def _surface(n1: int = 7, n2: int = 9) -> np.ndarray:
    """带平移的面内椭圆加面外正弦三维曲面。"""
    mu = 0.012150585350562453
    p1 = np.arange(n1) * (2.0 * math.pi / n1)
    p2 = np.arange(n2) * (2.0 * math.pi / n2)
    surface = np.zeros((n1, n2, 6))
    surface[:, :, 0] = 1.0 - mu + 0.11 * np.cos(p1)[:, None]
    surface[:, :, 1] = 0.07 * np.sin(p1)[:, None]
    surface[:, :, 2] = 0.06 * np.cos(p2)[None, :] + 0.02 * np.cos(p1)[:, None]
    surface[:, :, 0] += 0.03
    surface[:, :, 1] -= 0.02
    surface[:, :, 2] += 0.01
    return surface


def test_planar_circle_matches_mean_radius() -> None:
    curve = _planar_curve(radius=0.08)
    surface = curve[:, None, :]
    means, maxima = slice_mean_amplitudes(surface)
    assert means[0] == pytest.approx(0.08, rel=1e-12)
    assert means[1] == 0.0
    assert maxima[0] == pytest.approx(0.08, rel=1e-12)
    assert maxima[1] == 0.0

    value, row = quasi_dro_curve_metric(curve, "planar")
    assert value == pytest.approx(0.08, rel=1e-12)
    assert row.shape == (6 * curve.shape[0],)
    assert quasi_dro_curve_max(curve, "planar") == pytest.approx(0.08, rel=1e-12)


def test_normal_sine_matches_mean_absolute_deviation() -> None:
    curve = _normal_curve(amplitude=0.09)
    surface = curve[None, :, :]
    means, maxima = slice_mean_amplitudes(surface)
    expected = float(np.mean(np.abs(curve[:, 2])))
    assert means[0] == 0.0
    assert means[1] == pytest.approx(expected, rel=1e-12)
    assert maxima[1] == pytest.approx(0.09, rel=1e-12)

    value, row = quasi_dro_curve_metric(curve, "normal")
    assert value == pytest.approx(expected, rel=1e-12)
    assert row.shape == (6 * curve.shape[0],)
    assert quasi_dro_curve_max(curve, "normal") == pytest.approx(0.09, rel=1e-12)


def test_three_dimensional_surface_matches_slice_definition() -> None:
    surface = _surface()
    n1, n2 = surface.shape[:2]
    x = surface[:, :, 0]
    y = surface[:, :, 1]
    z = surface[:, :, 2]
    dx = x - x.mean(axis=0, keepdims=True)
    dy = y - y.mean(axis=0, keepdims=True)
    radius = np.hypot(dx, dy)
    dz = z - z.mean(axis=1, keepdims=True)
    expected = (float(radius.mean()), float(np.abs(dz).mean()))

    means, maxima = slice_mean_amplitudes(surface)
    assert means[0] == pytest.approx(expected[0], rel=1e-12)
    assert means[1] == pytest.approx(expected[1], rel=1e-12)
    assert maxima[0] == pytest.approx(float(radius.max()), rel=1e-12)
    assert maxima[1] == pytest.approx(float(np.abs(dz).max()), rel=1e-12)

    values, rows = slice_mean_amplitude_rows(surface)
    assert values == pytest.approx(expected, rel=1e-12)
    assert rows[0].shape == (6 * n1 * n2,)
    assert rows[1].shape == (6 * n1 * n2,)


@pytest.mark.parametrize("branch", ["planar", "normal"])
def test_curve_metric_gradient_matches_finite_difference(branch: str) -> None:
    curve = _planar_curve() if branch == "planar" else _normal_curve()
    _, row = quasi_dro_curve_metric(curve, branch)
    rng = np.random.default_rng(42)
    delta = rng.normal(scale=1e-7, size=curve.shape)
    eps = 1e-7
    plus, _ = quasi_dro_curve_metric(curve + eps * delta, branch)
    minus, _ = quasi_dro_curve_metric(curve - eps * delta, branch)
    numeric = (plus - minus) / (2.0 * eps)
    assert float(row @ delta.ravel()) == pytest.approx(numeric, rel=2e-6, abs=2e-10)


def test_surface_amplitude_gradients_match_finite_difference() -> None:
    surface = _surface()
    _, rows = slice_mean_amplitude_rows(surface)
    rng = np.random.default_rng(7)
    delta = rng.normal(scale=1e-7, size=surface.shape)
    eps = 1e-7
    plus, _ = slice_mean_amplitudes(surface + eps * delta)
    minus, _ = slice_mean_amplitudes(surface - eps * delta)
    for index in range(2):
        numeric = (plus[index] - minus[index]) / (2.0 * eps)
        assert float(rows[index] @ delta.ravel()) == pytest.approx(numeric, rel=2e-5, abs=2e-10)


def test_constant_surface_returns_zero_and_zero_gradient() -> None:
    surface = np.ones((5, 7, 6))
    means, maxima = slice_mean_amplitudes(surface)
    assert means == (0.0, 0.0)
    assert maxima == (0.0, 0.0)
    values, rows = slice_mean_amplitude_rows(surface)
    assert values == (0.0, 0.0)
    assert not np.any(rows[0])
    assert not np.any(rows[1])
