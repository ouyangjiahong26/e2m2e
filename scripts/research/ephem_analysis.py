"""受迫格点分类（#995）。

研究包 ``dro_ephem_model_20261206`` 的 ``analysis/dm_lattice.m`` 按 Python 重写。
NAFF 复用 ``scripts.research.ephem_dro_reference`` 的实现（#991），本模块只提供
格点分类，两处不各自维护一套口径。

格点分类把每条线的频率与 ``m*omegaD + k.omegaE`` 的最近值比较，四个外频率由调用方
给出，起点基传入 ``ephem_dro_reference`` 的 ``OMEGA_E``，误差小于
``tol`` 算格点线。``refine_omega_d`` 打开时先按 |m| <= 4 的强格点线做
振幅平方加权的最小二乘修正 omegaD。
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

__all__ = [
    "LATTICE_MAX_K",
    "LATTICE_MAX_M",
    "LATTICE_TOL",
    "LatticeResult",
    "lattice",
]

#: 格点判定的频率容差，rad/TU。
LATTICE_TOL = 2e-5
#: 格点的 |m| 上界。
LATTICE_MAX_M = 8
#: 格点的 |k|_1 上界。
LATTICE_MAX_K = 5


@dataclass(frozen=True, eq=False)
class LatticeResult:
    """一次格点分类的结果。

    Attributes:
        omega_d: 格点基频，rad/TU，打开修正时是修正后的值。
        is_lattice: 各线是否落在格点上。
        error: 各线与最近格点值的差，rad/TU。
        m: 最近格点值的 m。
        k: 最近格点值的 k，形状 ``(n, 4)``，列序同 ``omega_e``。
        order: 最近格点值的阶数 ``|m| + |k|_1``。
        tol: 判定容差。
    """

    omega_d: float
    is_lattice: np.ndarray
    error: np.ndarray
    m: np.ndarray
    k: np.ndarray
    order: np.ndarray
    tol: float


def lattice(
    omega: np.ndarray,
    amplitude: np.ndarray,
    omega_d: float,
    omega_e: Sequence[float] | np.ndarray,
    *,
    max_m: int = LATTICE_MAX_M,
    max_k: int = LATTICE_MAX_K,
    tol: float = LATTICE_TOL,
    refine_omega_d: bool = True,
) -> LatticeResult:
    """把频率归类到受迫格点 ``m*omegaD + k.omegaE``。

    Args:
        omega: 各线的角频率，rad/TU。
        amplitude: 各线的振幅，只用于 omegaD 的加权修正。
        omega_d: 格点基频，rad/TU。
        omega_e: 四个外频率，rad/TU。
        max_m: |m| 的上界。
        max_k: |k|_1 的上界。
        tol: 判定容差，rad/TU。
        refine_omega_d: 是否按 |m| <= 4 的强格点线修正 omegaD。

    Returns:
        分类结果，含修正后的 omegaD。
    """
    omega = np.asarray(omega, dtype=float).reshape(-1)
    amplitude = np.asarray(amplitude, dtype=float).reshape(-1)
    if omega.size != amplitude.size:
        raise ValueError(f"频率有 {omega.size} 条，振幅有 {amplitude.size} 个，长度不一致。")
    omega_e = np.asarray(omega_e, dtype=float).reshape(-1)
    if omega_e.size != 4:
        raise ValueError(f"外频率有 {omega_e.size} 个，格点按四个 Delaunay 变率定义。")

    axis = np.arange(-max_k, max_k + 1)
    k_all = np.stack(np.meshgrid(axis, axis, axis, axis, indexing="ij"), axis=-1).reshape(-1, 4)
    k_all = k_all[np.abs(k_all).sum(axis=1) <= max_k]
    k_order = np.abs(k_all).sum(axis=1)
    base = k_all @ omega_e

    omega_d = float(omega_d)
    if refine_omega_d and omega.size:
        for _ in range(3):
            error, m, k_near, _ = _nearest(omega, omega_d, base, k_all, max_m, k_order)
            use = (
                (np.abs(m) >= 1)
                & (np.abs(m) <= 4)
                & (error < 10.0 * tol)
                & (amplitude > 1e-3 * amplitude.max())
            )
            if not use.any():
                break
            weight = amplitude[use] ** 2
            omega_d = float(
                np.sum(weight * m[use] * (omega[use] - k_near[use] @ omega_e))
                / np.sum(weight * m[use] ** 2)
            )
    error, m, k_near, order = _nearest(omega, omega_d, base, k_all, max_m, k_order)
    return LatticeResult(
        omega_d=omega_d,
        is_lattice=error < tol,
        error=error,
        m=m,
        k=k_near,
        order=np.abs(m) + order,
        tol=float(tol),
    )


def _nearest(
    omega: np.ndarray,
    omega_d: float,
    base: np.ndarray,
    k_all: np.ndarray,
    max_m: int,
    k_order: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """各线到最近格点值的差与该格点值的 m、k、阶数。"""
    axis = np.arange(-max_m, max_m + 1)
    values = (base[:, None] + axis[None, :] * omega_d).reshape(-1)
    m_all = np.broadcast_to(axis[None, :], (base.size, axis.size)).reshape(-1)
    k_index = np.broadcast_to(np.arange(base.size)[:, None], (base.size, axis.size)).reshape(-1)
    unique, first = np.unique(values, return_index=True)
    position = _nearest_index(unique, omega)
    near = k_index[first][position]
    return (
        np.abs(omega - unique[position]),
        m_all[first][position],
        k_all[near],
        k_order[near],
    )


def _nearest_index(sorted_values: np.ndarray, x: np.ndarray) -> np.ndarray:
    """``x`` 在升序数组里最近的下标：并列取较小下标，超出两端时钳位。"""
    right = np.clip(np.searchsorted(sorted_values, x, side="left"), 1, sorted_values.size - 1)
    left = right - 1
    nearer_right = np.abs(sorted_values[right] - x) < np.abs(x - sorted_values[left])
    position = np.where(nearer_right, right, left)
    return np.where(x > sorted_values[-1], sorted_values.size - 1, position)
