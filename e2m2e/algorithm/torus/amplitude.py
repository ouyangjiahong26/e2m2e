"""拟 DRO 的切片平均振幅定义与解析梯度。

按论文式 (4-25) 在频闪截面 theta0=0 的不变环或二维不变曲面上定义：

- ``w_xy`` 是固定 ``theta2`` 切片内面内位置相对切片均值的平均距离。
- ``w_z`` 是固定 ``theta1`` 切片内法向坐标相对切片均值的平均绝对偏离。

二维平面分支把 ``theta2`` 方向取一个采样点，二维法向分支把 ``theta1``
方向取一个采样点。最大偏离按同一套切片均值计算，只作为诊断量。
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Literal

import numpy as np

__all__ = [
    "CurveAmplitudeMetric",
    "CurveMaxMetric",
    "SurfaceAmplitudeMetric",
    "SurfaceMaxMetric",
    "quasi_dro_curve_max",
    "quasi_dro_curve_metric",
    "slice_mean_amplitudes",
    "slice_mean_amplitude_rows",
    "slice_mean_max_deviations",
]

CurveAmplitudeMetric = Callable[[np.ndarray], tuple[float, np.ndarray]]
CurveMaxMetric = Callable[[np.ndarray], float]
SurfaceAmplitudeMetric = Callable[
    [np.ndarray], tuple[tuple[float, float], tuple[np.ndarray, np.ndarray]]
]
SurfaceMaxMetric = Callable[[np.ndarray], tuple[float, float]]


def _surface_positions(surface: np.ndarray) -> np.ndarray:
    """校验曲面形状并返回三维位置数组。"""
    array = np.asarray(surface, dtype=float)
    if array.ndim != 3 or array.shape[2] != 6:
        raise ValueError(f"曲面须为 (N1, N2, 6) 数组，当前形状 {array.shape}")
    return array[:, :, :3]


def _slice_radii_and_deviations(
    positions: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """返回面内切片半径、面内切片偏移和法向切片偏移。"""
    n1, n2 = positions.shape[0], positions.shape[1]
    if n1 == 0 or n2 == 0:
        raise ValueError("曲面两个方向都必须至少有一个采样点")
    x = positions[:, :, 0]
    y = positions[:, :, 1]
    z = positions[:, :, 2]
    dx = x - x.mean(axis=0, keepdims=True)
    dy = y - y.mean(axis=0, keepdims=True)
    radius = np.hypot(dx, dy)
    dz = z - z.mean(axis=1, keepdims=True)
    return radius, np.stack([dx, dy], axis=-1), dz


def slice_mean_amplitudes(surface: np.ndarray) -> tuple[tuple[float, float], tuple[float, float]]:
    """返回切片平均振幅 ``(w_xy, w_z)`` 与最大偏离 ``(max_xy, max_z)``。

    Args:
        surface: 频闪截面不变曲面采样，形状 ``(N1, N2, 6)``。二维分支
            缺失的相角方向取长度 1。

    Returns:
        ``((w_xy, w_z), (max_xy, max_z))``，单位与曲面位置相同。
    """
    positions = _surface_positions(surface)
    radius, _, dz = _slice_radii_and_deviations(positions)
    absolute_z = np.abs(dz)
    means = (float(np.mean(radius)), float(np.mean(absolute_z)))
    maxima = (float(np.max(radius)), float(np.max(absolute_z)))
    return means, maxima


def slice_mean_max_deviations(surface: np.ndarray) -> tuple[float, float]:
    """只返回最大偏离诊断值 ``(max_xy, max_z)``。"""
    return slice_mean_amplitudes(surface)[1]


def slice_mean_amplitude_rows(
    surface: np.ndarray,
) -> tuple[tuple[float, float], tuple[np.ndarray, np.ndarray]]:
    """返回两条切片平均振幅及其对曲面展平未知量的解析梯度行。

    Args:
        surface: 频闪截面不变曲面采样，形状 ``(N1, N2, 6)``。梯度行按
            ``surface.reshape(-1)`` 的 C 顺序排列，长度 ``6 * N1 * N2``。

    Returns:
        ``((w_xy, w_z), (grad_xy, grad_z))``。半径或法向偏离为零的格点
        取零次梯度，避免除零。
    """
    positions = _surface_positions(surface)
    n1, n2 = positions.shape[0], positions.shape[1]
    radius, planar, dz = _slice_radii_and_deviations(positions)
    count = float(n1 * n2)

    safe = np.where(radius > 1e-300, radius, 1.0)
    ux = np.where(radius > 1e-300, planar[:, :, 0] / safe, 0.0)
    uy = np.where(radius > 1e-300, planar[:, :, 1] / safe, 0.0)
    gx = (ux - ux.mean(axis=0, keepdims=True)) / count
    gy = (uy - uy.mean(axis=0, keepdims=True)) / count

    signs = np.sign(dz)
    gz = (signs - signs.mean(axis=1, keepdims=True)) / count

    grad_xy = np.zeros((n1, n2, 6))
    grad_xy[:, :, 0] = gx
    grad_xy[:, :, 1] = gy
    grad_z = np.zeros((n1, n2, 6))
    grad_z[:, :, 2] = gz
    values = (float(np.mean(radius)), float(np.mean(np.abs(dz))))
    return values, (grad_xy.ravel(), grad_z.ravel())


def quasi_dro_curve_metric(
    curve: np.ndarray, branch: Literal["planar", "normal"]
) -> tuple[float, np.ndarray]:
    """返回一维不变曲线在指定拟 DRO 分支下的平均振幅与梯度行。

    ``planar`` 把曲线视为 ``(N1, 1, 6)``，返回 ``w_xy``。``normal`` 把曲线
    视为 ``(1, N2, 6)``，返回 ``w_z``。
    """
    array = np.asarray(curve, dtype=float)
    if array.ndim != 2 or array.shape[1] != 6:
        raise ValueError(f"曲线须为 (N, 6) 数组，当前形状 {array.shape}")
    if branch == "planar":
        values, rows = slice_mean_amplitude_rows(array[:, None, :])
        return values[0], rows[0]
    if branch == "normal":
        values, rows = slice_mean_amplitude_rows(array[None, :, :])
        return values[1], rows[1]
    raise ValueError(f"branch 须为 planar 或 normal，当前 {branch!r}")


def quasi_dro_curve_max(curve: np.ndarray, branch: Literal["planar", "normal"]) -> float:
    """返回一维不变曲线在指定分支下的最大偏离诊断值。"""
    array = np.asarray(curve, dtype=float)
    if array.ndim != 2 or array.shape[1] != 6:
        raise ValueError(f"曲线须为 (N, 6) 数组，当前形状 {array.shape}")
    if branch == "planar":
        return slice_mean_amplitudes(array[:, None, :])[1][0]
    if branch == "normal":
        return slice_mean_amplitudes(array[None, :, :])[1][1]
    raise ValueError(f"branch 须为 planar 或 normal，当前 {branch!r}")
