"""NAFF 频率分析（#1003）。

研究包 ``analysis/dm_naff`` 的 Python 重写。频率提取只在这里定义一份，研究脚本一律从
本模块导入。
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize_scalar

__all__ = [
    "NAFF_MIN_SEPARATION",
    "NAFF_TOLERANCE",
    "NAFF_WINDOW_POWER",
    "NaffResult",
    "naff",
    "uniform_step",
]

#: 窗函数 ``(1 + cos(2 pi tau / T))^p`` 的指数 p，2 即 Hann^2 窗。
NAFF_WINDOW_POWER = 2
#: 已提取谱线两侧按瑞利分辨率屏蔽的宽度。
NAFF_MIN_SEPARATION = 0.5
#: 峰值低于此值乘初始残差幅度时停止提取。
NAFF_TOLERANCE = 1e-14


@dataclass(frozen=True, eq=False)
class NaffResult:
    """NAFF 的拟合结果。

    Attributes:
        omega: 角频率，按幅度降序，rad/TU。
        coefficient: 各谱线的复系数，以窗口中心时刻为相位参考。
        amplitude: 各谱线的幅度。
        constant: 常数项。
        t_center: 窗口中心时刻，TU。
        span: 窗口长度，TU。
        rayleigh: 瑞利分辨率 ``2 pi / span``，rad/TU。
        residual_rms: 加权残差的均方根。
        signal_rms: 去掉常数项后信号的加权均方根。
        condition_gram: Gram 矩阵的条件数。
    """

    omega: np.ndarray
    coefficient: np.ndarray
    amplitude: np.ndarray
    constant: complex
    t_center: float
    span: float
    rayleigh: float
    residual_rms: float
    signal_rms: float
    condition_gram: float


def naff(
    t: np.ndarray,
    y: np.ndarray,
    n_terms: int,
    *,
    window_power: float = NAFF_WINDOW_POWER,
    min_separation: float = NAFF_MIN_SEPARATION,
    tolerance: float = NAFF_TOLERANCE,
) -> NaffResult:
    """Hann^p 窗的 NAFF 频率分析：``y(t) ~ c0 + sum_j a_j exp(i w_j (t - tc))``。

    每轮取加窗残差周期图的峰，在峰所在的网格步内最大化 ``|<w r, exp(i w tau)>|``
    精化频率，再对全部谱线做加权最小二乘，Gram 矩阵增量更新。系数以窗口中心
    ``tc`` 为相位参考。频率精度受峰顶平坦的限制，约为瑞利分辨率的 1e-8 倍。

    Args:
        t: 等间距递增的时间，TU，形状 ``(N,)``。
        y: 信号，形状 ``(N,)``。
        n_terms: 最多提取的谱线数。
        window_power: 窗函数的幂次，2 即 Hann^2 窗。
        min_separation: 已提取谱线两侧按瑞利分辨率屏蔽的宽度。
        tolerance: 峰值低于 ``tolerance`` 乘初始残差幅度时停止提取。

    Returns:
        各谱线的频率、系数与诊断量。
    """
    t = np.asarray(t, dtype=float).reshape(-1)
    y = np.asarray(y, dtype=complex).reshape(-1)
    dt = uniform_step(t, y)
    if n_terms < 0:
        raise ValueError("谱线数不能为负。")
    count = t.size
    t_center = 0.5 * (t[0] + t[-1])
    tau = t - t_center
    span = float(tau[-1] - tau[0])
    weights = (1.0 + np.cos(2.0 * np.pi * tau / span)) ** window_power
    weights = weights / weights.sum()
    nfft = 1 << int(np.ceil(np.log2(8 * count)))
    bins = np.arange(nfft)
    bins[bins >= nfft // 2] -= nfft
    grid = 2.0 * np.pi * bins / (nfft * dt)
    grid_step = 2.0 * np.pi / (nfft * dt)
    rayleigh = 2.0 * np.pi / span

    basis = np.ones((count, 1), dtype=complex)
    gram = np.array([[weights.sum()]], dtype=complex)
    rhs = np.array([np.sum(weights * y)], dtype=complex)
    coef = np.linalg.solve(gram, rhs)
    residual = y - basis @ coef
    scale = float(np.max(np.abs(residual)))
    omegas: list[float] = []
    for _ in range(n_terms):
        spectrum = np.abs(np.fft.fft(weights * residual, nfft))
        for omega in omegas:
            spectrum[np.abs(grid - omega) < min_separation * rayleigh] = 0.0
        index = int(np.argmax(spectrum))
        if scale == 0.0 or spectrum[index] < tolerance * scale:
            break
        refined = minimize_scalar(
            lambda x, r=residual: -float(np.abs(np.sum(weights * r * np.exp(-1j * x * tau)))),
            bounds=(grid[index] - grid_step, grid[index] + grid_step),
            method="bounded",
            options={"xatol": 1e-13},
        )
        omega = float(refined.x)
        column = np.exp(1j * omega * tau)
        weighted = weights * column
        cross = (basis.conj().T @ weighted).reshape(-1, 1)
        gram = np.block([[gram, cross], [cross.conj().T, np.array([[weights.sum()]])]])
        rhs = np.concatenate([rhs, [np.sum(weighted.conj() * y)]])
        basis = np.column_stack([basis, column])
        omegas.append(omega)
        coef = np.linalg.solve(gram, rhs)
        residual = y - basis @ coef

    amplitude = np.abs(coef[1:])
    order = np.argsort(-amplitude)
    return NaffResult(
        omega=np.asarray(omegas, dtype=float)[order],
        coefficient=coef[1:][order],
        amplitude=amplitude[order],
        constant=complex(coef[0]),
        t_center=float(t_center),
        span=span,
        rayleigh=float(rayleigh),
        residual_rms=float(np.sqrt(np.sum(weights * np.abs(residual) ** 2))),
        signal_rms=float(np.sqrt(np.sum(weights * np.abs(y - coef[0]) ** 2))),
        condition_gram=float(np.linalg.cond(gram)),
    )


def uniform_step(t: np.ndarray, *series: np.ndarray) -> float:
    """校验时间网格等间距递增、各序列与时间等长，返回步长。"""
    if t.size < 2 or any(item.size != t.size for item in series):
        raise ValueError("时间与信号长度须一致，且不少于 2 个样本。")
    dt = float(t[1] - t[0])
    if not dt > 0.0 or not np.allclose(np.diff(t), dt, rtol=0.0, atol=1e-9 * dt):
        raise ValueError("时间网格必须等间距且递增。")
    return dt
