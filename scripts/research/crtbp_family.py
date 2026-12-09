"""CRTBP DRO 族与低阶共振图（#1002）。

研究包 `dro_ephem_model_20261206` 的 `crtbp/dm_cr3bp_rhs`、`dm_cr3bp_dro_seed`、
`dm_family_crtbp` 与 `dm_family_map` 按 Python 重写。阶段 0 只在平面圆型限制三体
问题里工作，质量比取 `dm_constants` 的 `muMoonCRTBP`，与星历模型的 DE430 值不同。
族表给出每个截面半径的周期、格点基频、面内与面外频率以及初值，共振图用族表把低阶
组合 `m omega_D + k.(l, l', D, F)` 与 DRO 频率的交点定位在尺寸轴上，并给出没有低阶
交点的尺寸窗口。

坐标与单位与阶段 1 一致：地心旋转系，地球在原点，月球在 `(1, 0, 0)`，角速度为 1，
状态 `(q, p)` 用正则动量 `p = qdot + W q`。尺寸轴用平均月心距。

运行（仓库根目录，不需要内核）::

    .venv/bin/python scripts/research/crtbp_family.py --run --output scripts/research/output/crtbp

默认 pytest 只跑单条种子的半周期打靶、几条半径的族延拓与合成族表上的共振定位，
不跑 121 个成员的完整族表。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
from collections.abc import Callable
from dataclasses import dataclass, field, replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

__all__ = [
    "CLASS_ORDER_LIMITS",
    "DEFAULT_FAMILY_RADII",
    "EARTH_MOON_MU_CRTBP",
    "LU_KM",
    "OMEGA_E",
    "RESONANCE_CLASSES",
    "SYMPLECTIC_J",
    "DroSeed",
    "FamilyMap",
    "FamilyMember",
    "ResonanceCrossing",
    "cr3bp_hamiltonian",
    "cr3bp_jacobian",
    "cr3bp_rhs",
    "dro_seed",
    "family_crtbp",
    "family_map",
    "load_products",
    "main",
    "write_products",
]

#: 平面 CRTBP 的质量比，口径同研究包 `dm_constants().muMoonCRTBP`。
EARTH_MOON_MU_CRTBP = 0.012150585609624
#: 长度单位，km。
LU_KM = 384747.981
#: 辛矩阵，状态序为 `(q, p)`。
SYMPLECTIC_J = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])
#: 旋转系角速度矩阵 `W`。
_W = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
#: 阶段 0 的截面半径网格，LU。
DEFAULT_FAMILY_RADII = tuple(float(value) for value in np.linspace(0.04, 0.34, 121))
#: 共振图的类别名。
RESONANCE_CLASSES = ("P", "V", "T", "PP", "VV", "PV+", "PV-")
#: 每类参与无共振窗口判定的阶数上限，口径同研究包 `dm_family_map`。
CLASS_ORDER_LIMITS = {"P": 5, "V": 5, "T": 7, "PP": 4, "VV": 4, "PV+": 4, "PV-": 4}
#: 地球、太阳与月球轨道三个方向的角速度，rad/TU，IERS 2003 口径。
OMEGA_E = np.array([0.99154828857, 0.07480066375, 0.92519871658, 1.00402177967])
#: 尺寸轴上的横频修正系数，由研究包在 72,674 km 的轨道上标定。
IN_PLANE_SHIFT = 0.0322
VERTICAL_SHIFT = -0.0113
#: 面内与面外横频修正的绝对下限，rad/TU。
FREQUENCY_FLOOR = 0.002
#: 交点定位的尺寸不确定度，km。
SIZE_SIGMA_KM = 25.0
#: 共振条带的额外半宽，km。
RESONANCE_PAD_KM = 30.0


def _as_state(state: np.ndarray) -> np.ndarray:
    """把输入整理成有限的六维实数状态。"""
    z = np.asarray(state, dtype=float).reshape(6)
    if not np.isfinite(z).all():
        raise ValueError("状态必须是有限实数。")
    return z


def cr3bp_rhs(
    state: np.ndarray, mu_moon: float = EARTH_MOON_MU_CRTBP
) -> tuple[np.ndarray, np.ndarray]:
    """平面 CRTBP 的右端项与变分矩阵。

    地球在原点，月球在 `(1, 0, 0)`，角速度为 1，质量比 `mu_moon` 只给月球。
    月球间接项 `+mu_moon q(1)` 对应地心原点的加速度。

    Args:
        state: 正则状态 `(q, p)`，形状 `(6,)`。
        mu_moon: 月球质量比，须在 0 与 1 之间。

    Returns:
        右端项与变分矩阵 `A = [[-W, I], [-H, -W]]`。

    Raises:
        ValueError: 质量比越界、状态非有限，或与地球、月球碰撞。
    """
    if not 0.0 < mu_moon < 1.0:
        raise ValueError(f"质量比 {mu_moon} 不在 0 与 1 之间。")
    z = _as_state(state)
    q = z[:3]
    p = z[3:]
    relative = q - np.array([1.0, 0.0, 0.0])
    r = float(np.linalg.norm(q))
    rho = float(np.linalg.norm(relative))
    if min(r, rho) <= 1e-10:
        raise ValueError("状态与地球或月球碰撞。")
    mu_earth = 1.0 - mu_moon
    gradient = mu_earth * q / r**3 + mu_moon * relative / rho**3 + np.array([mu_moon, 0.0, 0.0])
    rhs = np.concatenate([p - _W @ q, -gradient - _W @ p])
    hessian = mu_earth * (np.eye(3) / r**3 - 3.0 * np.outer(q, q) / r**5) + mu_moon * (
        np.eye(3) / rho**3 - 3.0 * np.outer(relative, relative) / rho**5
    )
    return rhs, np.block([[-_W, np.eye(3)], [-hessian, -_W]])


def cr3bp_jacobian(state: np.ndarray, mu_moon: float = EARTH_MOON_MU_CRTBP) -> np.ndarray:
    """平面 CRTBP 的变分矩阵，等价于 :func:`cr3bp_rhs` 的第二个返回值。"""
    return cr3bp_rhs(state, mu_moon)[1]


def cr3bp_hamiltonian(state: np.ndarray, mu_moon: float = EARTH_MOON_MU_CRTBP) -> float:
    """正则坐标下的 Jacobi 常数。"""
    z = _as_state(state)
    q = z[:3]
    p = z[3:]
    relative = q - np.array([1.0, 0.0, 0.0])
    return float(
        0.5 * p @ p
        - p @ _W @ q
        - (1.0 - mu_moon) / np.linalg.norm(q)
        - mu_moon / np.linalg.norm(relative)
        + mu_moon * q[0]
    )


@dataclass(frozen=True)
class DroSeed:
    """一次平面 DRO 打靶的结果。

    Attributes:
        radius: 截面半径，月心 x 轴距离，LU。
        initial_state: 周期轨道的 ET 0 状态，正则坐标。
        corrected_vy: 修正后的初始 y 向速度，LU/TU。
        half_period: 半周期，TU。
        period: 周期，TU。
        omega_d: 格点基频 `2 pi / period`，rad/TU。
        monodromy: 单值矩阵，形状 `(6, 6)`。
        modifiers: 单值矩阵的特征值，形状 `(6,)`。
        closure: 整周期闭合残差的无穷范数。
        position_closure: 整周期闭合残差的位置部分，LU。
        momentum_closure: 整周期闭合残差的动量部分，LU/TU。
        symplectic_defect: 单值矩阵的辛缺陷，Frobenius 范数。
        hamiltonian_drift: 周期上的 Jacobi 常数漂移。
        winding: 月心角随时间的绕数，DRO 为 -1。
        min_angular_rate: 月心角速度的最小值，1/TU。
        max_angular_rate: 月心角速度的最大值，1/TU。
        shooting_residual: 半周期打靶残差，形状 `(2,)`。
        iterations: 半周期打靶的迭代次数。
    """

    radius: float
    initial_state: np.ndarray
    corrected_vy: float
    half_period: float
    period: float
    omega_d: float
    monodromy: np.ndarray
    modifiers: np.ndarray
    closure: float
    position_closure: float
    momentum_closure: float
    symplectic_defect: float
    hamiltonian_drift: float
    winding: float
    min_angular_rate: float
    max_angular_rate: float
    shooting_residual: np.ndarray
    iterations: int


@dataclass(frozen=True)
class FamilyMember:
    """族表的一个成员。

    Attributes:
        radius: 截面半径，LU。
        mean_radius_lu: 均匀相位平均的月心距，LU。
        mean_km: 均匀相位平均的月心距，km。
        action: 平均正则动量与相对速度的点积除以格点基频。
        period: 周期，TU。
        omega_d: 格点基频，rad/TU。
        vy: 修正后的截面 y 向速度，LU/TU。
        half_period: 半周期，TU。
        closure: 整周期闭合残差。
        symplectic_defect: 单值矩阵辛缺陷。
        nu_p: 面内频率，rad/TU。
        nu_v: 面外频率，rad/TU。
        type_p: 面内模态类型。
        type_v: 面外模态类型。
        growth_p: 面内增长率，1/TU。
        growth_v: 面外增长率，1/TU。
        x0: 初值，正则坐标。
    """

    radius: float
    mean_radius_lu: float
    mean_km: float
    action: float
    period: float
    omega_d: float
    vy: float
    half_period: float
    closure: float
    symplectic_defect: float
    nu_p: float = math.nan
    nu_v: float = math.nan
    type_p: str = ""
    type_v: str = ""
    growth_p: float = math.nan
    growth_v: float = math.nan
    x0: np.ndarray = field(default_factory=lambda: np.zeros(6))


def _initial_state(radius: float, vy: float) -> np.ndarray:
    """截面半径与 y 向速度给出的正则初值。"""
    q = np.array([1.0 + radius, 0.0, 0.0])
    qdot = np.array([0.0, vy, 0.0])
    return np.concatenate([q, qdot + np.array([-q[1], q[0], 0.0])])


def _variational_rhs(_t: float, augmented: np.ndarray, mu_moon: float) -> np.ndarray:
    """状态与状态转移矩阵的联合右端项。"""
    state = augmented[:6]
    phi = augmented[6:].reshape(6, 6)
    rhs, jacobian = cr3bp_rhs(state, mu_moon)
    return np.concatenate([rhs, (jacobian @ phi).reshape(36)])


def _propagate(
    state: np.ndarray,
    duration: float,
    mu_moon: float,
    *,
    rtol: float,
    atol: float,
    max_step: float,
) -> tuple[np.ndarray, np.ndarray, Any]:
    """带状态转移矩阵的传播，返回末状态、单值矩阵与解对象。"""
    augmented = np.concatenate([_as_state(state), np.eye(6).reshape(36)])
    solution = solve_ivp(
        _variational_rhs,
        (0.0, float(duration)),
        augmented,
        method="DOP853",
        rtol=rtol,
        atol=atol,
        max_step=max_step,
        args=(mu_moon,),
    )
    if not solution.success:
        raise RuntimeError(f"传播失败：{solution.message}")
    endpoint = solution.y[:, -1]
    return endpoint[:6], endpoint[6:].reshape(6, 6), solution


def _half_turn_residual(
    guess: np.ndarray,
    radius: float,
    mu_moon: float,
    *,
    rtol: float,
    atol: float,
    max_step: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """半周期截面的残差与雅可比，未知量为 y 向速度与半周期。"""
    state = _initial_state(radius, float(guess[0]))
    endpoint, monodromy, _solution = _propagate(
        state, float(guess[1]), mu_moon, rtol=rtol, atol=atol, max_step=max_step
    )
    rhs, _jacobian = cr3bp_rhs(endpoint, mu_moon)
    residual = np.array([endpoint[1], rhs[0]])
    jacobian = np.array(
        [
            [monodromy[1, 4], rhs[1]],
            [monodromy[3, 4] + monodromy[1, 4], rhs[3] + rhs[1]],
        ]
    )
    return residual, jacobian, endpoint


def dro_seed(
    radius: float,
    *,
    initial_vy: float = -0.43,
    half_period_guess: float | None = None,
    mu_moon: float = EARTH_MOON_MU_CRTBP,
    max_iterations: int = 15,
    shooting_tolerance: float = 2e-12,
    closure_tolerance: float = 2e-9,
    rtol: float = 2e-12,
    atol: float = 2e-14,
    max_step: float = 0.03,
    min_half_period: float = 0.25,
    max_half_period: float = 4.0,
    min_vy: float = -1.2,
    max_vy: float = -0.04,
) -> DroSeed:
    """半周期打靶并用整周期独立复核一条平面 DRO。

    打靶在月球外侧 x 轴截面 `x = 1 + radius` 上做，未知量为截面 y 向速度与半周期
    时间，目标是下半圈的对侧截面 `y = 0` 与 `xdot = 0`。收敛后再做一次整周期
    传播，检查闭合、绕数、月心角速度符号、单值矩阵辛性与 Jacobi 常数漂移。反射
    对称保证 CRTBP 的周期延拓，星历模型不具备这一性质，本函数不用于星历模型。

    Args:
        radius: 截面半径，月心 x 轴距离，LU。
        initial_vy: y 向速度初值，LU/TU。
        half_period_guess: 半周期初值，缺省按圆轨道估计。
        mu_moon: 月球质量比。
        max_iterations: 打靶迭代次数上限。
        shooting_tolerance: 半周期打靶残差的无穷范数判据。
        closure_tolerance: 整周期闭合残差的无穷范数判据。
        rtol: 积分相对容差。
        atol: 积分绝对容差。
        max_step: 积分步长上限，TU。
        min_half_period: 半周期的下界，TU。
        max_half_period: 半周期的上界，TU。
        min_vy: 截面 y 向速度的下界，LU/TU。
        max_vy: 截面 y 向速度的上界，LU/TU。

    Returns:
        周期轨道、单值矩阵与诊断量。

    Raises:
        ValueError: 半径或容差不合法。
        RuntimeError: 打靶不收敛或整周期复核不通过。
    """
    if not math.isfinite(radius) or radius <= 0.0:
        raise ValueError(f"截面半径 {radius} 不是正数。")
    guess_period = (
        math.pi * radius / abs(initial_vy) if half_period_guess is None else half_period_guess
    )
    bounds = np.array(
        [
            [min_vy, max_vy],
            [min_half_period, max_half_period],
        ],
        dtype=float,
    )
    guess = np.clip(np.array([initial_vy, guess_period]), bounds[:, 0], bounds[:, 1])
    residual = np.zeros(2)
    iterations = 0
    for iteration in range(max_iterations + 1):
        residual, jacobian, endpoint = _half_turn_residual(
            guess, radius, mu_moon, rtol=rtol, atol=atol, max_step=max_step
        )
        iterations = iteration
        if float(np.linalg.norm(residual, ord=np.inf)) < shooting_tolerance and endpoint[0] < 1.0:
            break
        if iteration == max_iterations:
            break
        if abs(float(np.linalg.det(jacobian))) < 1e-12:
            raise RuntimeError("半周期打靶的雅可比接近奇异，换一个初值。")
        step = np.linalg.solve(jacobian, -residual)
        step[0] = min(max(step[0], -0.15), 0.15)
        step[1] = min(max(step[1], -0.45), 0.45)
        accepted = False
        for line in range(11):
            trial = np.clip(guess + step * 2.0 ** (-line), bounds[:, 0], bounds[:, 1])
            trial_residual, _trial_jacobian, _endpoint = _half_turn_residual(
                trial, radius, mu_moon, rtol=rtol, atol=atol, max_step=max_step
            )
            if float(np.linalg.norm(trial_residual)) < float(np.linalg.norm(residual)):
                guess = trial
                accepted = True
                break
        if not accepted:
            break
    residual, _jacobian, _endpoint = _half_turn_residual(
        guess, radius, mu_moon, rtol=rtol, atol=atol, max_step=max_step
    )
    if float(np.linalg.norm(residual, ord=np.inf)) >= shooting_tolerance:
        raise RuntimeError(
            f"半周期打靶未收敛，残差 {float(np.linalg.norm(residual, ord=np.inf)):.3e}。"
        )
    state = _initial_state(radius, float(guess[0]))
    period = 2.0 * float(guess[1])
    endpoint, monodromy, _solution = _propagate(
        state, period, mu_moon, rtol=rtol, atol=atol, max_step=max_step
    )
    closure_vector = endpoint - state
    closure = float(np.linalg.norm(closure_vector, ord=np.inf))
    omega_d = 2.0 * math.pi / period
    sampled = _states_at_phases(state, period, omega_d, 129, mu_moon)
    angular_rates, drift = _angular_diagnostics(sampled, mu_moon)
    closed = np.vstack([sampled, endpoint])
    angle = np.unwrap(np.arctan2(closed[:, 1], closed[:, 0] - 1.0))
    winding = float((angle[-1] - angle[0]) / (2.0 * math.pi))
    if closure >= closure_tolerance:
        raise RuntimeError(f"整周期闭合残差 {closure:.3e} 超过 {closure_tolerance:g}。")
    if abs(winding + 1.0) >= 1e-6 or not np.all(angular_rates < 0.0):
        raise RuntimeError(f"绕数 {winding:.6f} 或月心角速度符号不符合 DRO。")
    return DroSeed(
        radius=radius,
        initial_state=state,
        corrected_vy=float(guess[0]),
        half_period=float(guess[1]),
        period=period,
        omega_d=omega_d,
        monodromy=monodromy,
        modifiers=np.linalg.eigvals(monodromy),
        closure=closure,
        position_closure=float(np.linalg.norm(closure_vector[:3])),
        momentum_closure=float(np.linalg.norm(closure_vector[3:])),
        symplectic_defect=float(
            np.linalg.norm(monodromy.T @ SYMPLECTIC_J @ monodromy - SYMPLECTIC_J)
        ),
        hamiltonian_drift=drift,
        winding=winding,
        min_angular_rate=float(np.min(angular_rates)),
        max_angular_rate=float(np.max(angular_rates)),
        shooting_residual=residual,
        iterations=iterations,
    )


def _states_at_phases(
    state: np.ndarray,
    period: float,
    omega_d: float,
    samples: int,
    mu_moon: float,
) -> np.ndarray:
    """周期轨道上均匀相位的状态，形状 `(N, 6)`。"""
    phase = np.arange(samples) * 2.0 * math.pi / samples
    solution = solve_ivp(
        _variational_rhs,
        (0.0, float(period)),
        np.concatenate([_as_state(state), np.eye(6).reshape(36)]),
        method="DOP853",
        rtol=2e-13,
        atol=2e-15,
        max_step=min(0.01, period / 200.0),
        t_eval=phase / omega_d,
        args=(mu_moon,),
    )
    if not solution.success:
        raise RuntimeError(f"周期轨道采样失败：{solution.message}")
    return solution.y[:6, :].T


def _angular_diagnostics(states: np.ndarray, mu_moon: float) -> tuple[np.ndarray, float]:
    """月心角速度与 Jacobi 常数漂移。"""
    angular = np.empty(states.shape[0])
    constants = np.empty(states.shape[0])
    for index, state in enumerate(states):
        rhs, _jacobian = cr3bp_rhs(state, mu_moon)
        relative = state[:3] - np.array([1.0, 0.0, 0.0])
        angular[index] = (relative[0] * rhs[1] - relative[1] * rhs[0]) / (
            relative[0] ** 2 + relative[1] ** 2
        )
        constants[index] = cr3bp_hamiltonian(state, mu_moon)
    return angular, float(np.max(np.abs(constants - constants[0])))


def _normal_series(seeds: list[DroSeed], mu_moon: float) -> tuple[np.ndarray, list[dict[str, Any]]]:
    """沿尺寸方向跟踪面内与面外模态频率。

    面内用固定能量 Poincare 截面上的二维单值矩阵，面外用 `(z, vz)` 块的二维单值
    矩阵。特征向量按与上一条轨道的重叠配对，相位沿增大的尺寸连续展开，频率取
    `phase / period`。

    Args:
        seeds: 按尺寸升序排列的种子。
        mu_moon: 月球质量比。

    Returns:
        形状 `(N, 2)` 的频率表与逐条诊断。
    """
    normal = np.full((len(seeds), 2), math.nan)
    records: list[dict[str, Any]] = []
    previous: list[np.ndarray | None] = [None, None]
    previous_phase = np.full(2, math.nan)
    previous_multiplier = np.full(2, np.nan, dtype=complex)
    for index, seed in enumerate(seeds):
        rhs, _jacobian = cr3bp_rhs(seed.initial_state, mu_moon)
        d_hamiltonian = -SYMPLECTIC_J @ rhs
        section = np.zeros((6, 2))
        section[0, 0] = 1.0
        section[3, 1] = 1.0
        section[4, :] = -d_hamiltonian[[0, 3]] / d_hamiltonian[4]
        planar = (seed.monodromy - np.outer(rhs, seed.monodromy[1, :] / rhs[1]))[
            [0, 3], :
        ] @ section
        vertical = seed.monodromy[np.ix_([2, 5], [2, 5])]
        matrices = (planar, vertical)
        embed_vertical = np.zeros((6, 2))
        embed_vertical[2, 0] = 1.0
        embed_vertical[5, 1] = 1.0
        embeds = (section, embed_vertical)
        record: dict[str, Any] = {
            "multipliers": np.zeros((2, 2), dtype=complex),
            "growth": np.zeros(2),
            "types": ["", ""],
            "phase": np.full(2, math.nan),
        }
        for block in range(2):
            values, vectors = np.linalg.eig(matrices[block])
            embedded = embeds[block] @ vectors
            embedded = embedded / np.linalg.norm(embedded, axis=0)
            record["multipliers"][:, block] = values
            record["growth"][block] = float(np.max(np.abs(np.log(np.abs(values)))) / seed.period)
            stable = bool(np.max(np.abs(np.abs(values) - 1.0)) < 2e-7)
            complex_pair = bool(np.max(np.abs(values.imag)) > 1e-7)
            if stable and complex_pair:
                record["types"][block] = "elliptic"
                pick = int(np.argmax(values.imag))
                phase = float(np.angle(values[pick]))
                if previous[block] is not None:
                    phase += (
                        2.0 * math.pi * round((previous_phase[block] - phase) / (2.0 * math.pi))
                    )
                previous[block] = embedded[:, pick]
                previous_multiplier[block] = values[pick]
                previous_phase[block] = phase
                record["phase"][block] = phase
                normal[index, block] = phase / seed.period
            else:
                record["types"][block] = "degenerate" if stable else "nonelliptic"
                previous[block] = None
                previous_phase[block] = math.nan
                previous_multiplier[block] = math.nan
        records.append(record)
    return normal, records


def family_crtbp(
    radii: np.ndarray | None = None,
    *,
    start: float = 0.11,
    mu_moon: float = EARTH_MOON_MU_CRTBP,
    samples: int = 1025,
    report: Callable[[str], None] | None = None,
) -> tuple[list[FamilyMember], list[float]]:
    """从起始半径向两侧延拓平面 CRTBP DRO 族。

    起始半径用研究包族表在 0.11 LU 处的初值，两侧都用前两个成功成员的 `(vy, T/2)`
    做割线预测。每条成员先用研究包容差求种子，再用更紧的容差复核，最后做均匀相位
    平均与模态跟踪。

    Args:
        radii: 截面半径序列，LU，缺省取 0.04 到 0.34 的 121 个点。
        start: 起始半径，LU。
        mu_moon: 月球质量比。
        samples: 均匀相位平均的点数。
        report: 进度回调，接收一行文本。

    Returns:
        按半径升序的成员表与失败的半径。
    """
    grid = np.sort(
        np.asarray(DEFAULT_FAMILY_RADII if radii is None else radii, dtype=float).reshape(-1)
    )
    log = report if report is not None else (lambda _message: None)
    index0 = int(np.argmin(np.abs(grid - start)))
    seeds: dict[int, DroSeed] = {}
    rows: dict[int, FamilyMember] = {}
    failed: list[float] = []
    orders = (range(index0, grid.size), range(index0 - 1, -1, -1))
    for direction, order in enumerate(orders):
        history: list[tuple[float, float, float]] = []
        if direction == 1 and index0 in seeds:
            history.append(
                (float(grid[index0]), seeds[index0].corrected_vy, seeds[index0].half_period)
            )
            if index0 + 1 in seeds:
                history.insert(
                    0,
                    (
                        float(grid[index0 + 1]),
                        seeds[index0 + 1].corrected_vy,
                        seeds[index0 + 1].half_period,
                    ),
                )
        for index in order:
            radius = float(grid[index])
            if not history:
                guess = (-0.4605, 0.8323)
            elif len(history) == 1:
                guess = history[-1][1:]
            else:
                last_radius, last_vy, last_half = history[-1]
                before_radius, before_vy, before_half = history[-2]
                weight = (radius - last_radius) / (last_radius - before_radius)
                guess = (
                    last_vy + (last_vy - before_vy) * weight,
                    last_half + (last_half - before_half) * weight,
                )
            try:
                seed = dro_seed(
                    radius,
                    initial_vy=guess[0],
                    half_period_guess=guess[1],
                    mu_moon=mu_moon,
                    max_iterations=25,
                )
                seed = dro_seed(
                    radius,
                    initial_vy=seed.corrected_vy,
                    half_period_guess=seed.half_period,
                    mu_moon=mu_moon,
                    rtol=2e-13,
                    atol=2e-15,
                    max_step=min(0.01, seed.period / 200.0),
                    shooting_tolerance=2e-13,
                )
                states = _states_at_phases(
                    seed.initial_state, seed.period, seed.omega_d, samples, mu_moon
                )
                mean_radius = float(
                    np.mean(np.linalg.norm(states[:, :3] - np.array([1.0, 0.0, 0.0]), axis=1))
                )
                qdot = states[:, 3:] - np.stack(
                    [-states[:, 1], states[:, 0], np.zeros_like(states[:, 0])], axis=1
                )
                action = float(np.mean(np.sum(states[:, 3:] * qdot, axis=1)) / seed.omega_d)
                rows[index] = FamilyMember(
                    radius=radius,
                    mean_radius_lu=mean_radius,
                    mean_km=mean_radius * LU_KM,
                    action=action,
                    period=seed.period,
                    omega_d=seed.omega_d,
                    vy=seed.corrected_vy,
                    half_period=seed.half_period,
                    closure=seed.closure,
                    symplectic_defect=seed.symplectic_defect,
                    x0=seed.initial_state,
                )
                seeds[index] = seed
                history.append((radius, seed.corrected_vy, seed.half_period))
                if len(history) > 2:
                    history = history[-2:]
                log(
                    f"半径 {radius:.4f} LU：平均月心距 {rows[index].mean_km:.0f} km，"
                    f"周期 {seed.period:.4f} TU"
                )
            except (RuntimeError, ValueError) as error:
                failed.append(radius)
                log(f"半径 {radius:.4f} LU 失败：{error}")
    index_sorted = sorted(rows)
    normal, records = _normal_series([seeds[index] for index in index_sorted], mu_moon)
    members = [
        replace(
            rows[index],
            nu_p=float(normal[position, 0]),
            nu_v=float(normal[position, 1]),
            type_p=str(record["types"][0]),
            type_v=str(record["types"][1]),
            growth_p=float(record["growth"][0]),
            growth_v=float(record["growth"][1]),
        )
        for position, (index, record) in enumerate(zip(index_sorted, records, strict=True))
    ]
    return members, failed


@dataclass(frozen=True)
class ResonanceCrossing:
    """一次低阶共振交点。

    Attributes:
        kind: 类别，取 `P`、`V`、`T`、`PP`、`VV`、`PV+`、`PV-`。
        size_km: 交点所在的平均月心距，km。
        half_width_km: 由频率与尺寸不确定度给出的条带半宽，km。
        order: 组合阶数。
        multiple: `omega_D` 的系数。
        vertical_index: 面外格点系数 `k_F`。
        vector: 五维格点向量 `(m, k_l, k_l', k_D, k_F)` 的文本。
        slope: 共振函数对尺寸的斜率，1/km。
        omega_d: 交点处的格点基频，rad/TU。
    """

    kind: str
    size_km: float
    half_width_km: float
    order: int
    multiple: int
    vertical_index: int
    vector: str
    slope: float
    omega_d: float


@dataclass(frozen=True)
class FamilyMap:
    """共振图与没有低阶交点的尺寸窗口。

    Attributes:
        sizes_km: 细网格的尺寸，km。
        omega_d: 细网格上的格点基频，rad/TU。
        nu_p: 细网格上的面内频率，rad/TU。
        nu_v: 细网格上的面外频率，rad/TU。
        sigma_p: 面内频率修正的不确定度。
        sigma_v: 面外频率修正的不确定度。
        crossings: 交点表。
        windows: 没有低阶交点的尺寸窗口，`(起点, 终点)`，km。
        blocked: 细网格上被共振条带覆盖的标记。
    """

    sizes_km: np.ndarray
    omega_d: np.ndarray
    nu_p: np.ndarray
    nu_v: np.ndarray
    sigma_p: np.ndarray
    sigma_v: np.ndarray
    crossings: list[ResonanceCrossing]
    windows: list[tuple[float, float]]
    blocked: np.ndarray


def _lattice(max_order: int) -> np.ndarray:
    """五维整数格点，`L1` 阶数不超过上限且非零。"""
    axis = np.arange(-max_order, max_order + 1)
    mesh = np.meshgrid(axis, axis, axis, axis, axis, indexing="ij")
    grid = np.stack(mesh, axis=-1).reshape(-1, 5)
    order = np.abs(grid).sum(axis=1)
    return grid[(order <= max_order) & (order > 0)]


def _primitive(lattice: np.ndarray) -> np.ndarray:
    """格点向量的非零分量最大公约数为 1 的标记。"""
    keep = np.ones(lattice.shape[0], dtype=bool)
    for index in range(lattice.shape[0]):
        nonzero = np.abs(lattice[index][lattice[index] != 0])
        divisor = int(nonzero[0])
        for value in nonzero[1:]:
            divisor = math.gcd(divisor, int(value))
        keep[index] = divisor == 1
    return keep


def family_map(
    members: list[FamilyMember],
    *,
    max_order: int = 8,
    grid_points: int = 40000,
    size_range_km: tuple[float, float] = (16000.0, 175000.0),
    pad_km: float = RESONANCE_PAD_KM,
    min_width_km: float = 300.0,
) -> FamilyMap:
    """由族表构造低阶共振图。

    尺寸轴用平均月心距，先在细网格上按族表插值格点基频与两个横频，再按研究包口径加上
    月偏心率与太阳造成的平均修正 `0.0322 (1 - nu_p)` 与 `-0.0113 (1 - nu_v)`。每个
    格点组合在相邻网格点上取共振函数的零点，半宽由频率不确定度与斜率给出。没有被
    任何低阶交点条带覆盖的尺寸区间即无共振窗口。

    Args:
        members: 族表成员，按尺寸升序。
        max_order: 格点阶数上限。
        grid_points: 细网格点数。
        size_range_km: 细网格的尺寸范围，km。
        pad_km: 交点条带在自身半宽之外再加的半宽，km。
        min_width_km: 窗口的最小宽度，km。

    Returns:
        细网格、交点表、窗口与覆盖标记。

    Raises:
        ValueError: 成员不足两个，或平均月心距不单调。
    """
    if len(members) < 2:
        raise ValueError("族表至少要有两个成员才能做共振图。")
    means = np.array([member.mean_km for member in members], dtype=float)
    omegas = np.array([member.omega_d for member in members], dtype=float)
    in_plane = np.array([member.nu_p for member in members], dtype=float)
    vertical = np.array([member.nu_v for member in members], dtype=float)
    order = np.argsort(means)
    means = means[order]
    omegas = omegas[order]
    in_plane = in_plane[order]
    vertical = vertical[order]
    if np.any(np.diff(means) <= 0.0):
        raise ValueError("平均月心距必须严格单调才能做插值。")
    sizes = np.linspace(size_range_km[0], size_range_km[1], grid_points)
    omega_d = np.interp(sizes, means, omegas)
    nu_p = np.interp(sizes, means, in_plane)
    nu_v = np.interp(sizes, means, vertical)
    shift_p = IN_PLANE_SHIFT * (1.0 - nu_p)
    shift_v = VERTICAL_SHIFT * (1.0 - nu_v)
    nu_p = nu_p + shift_p
    nu_v = nu_v + shift_v
    sigma_p = np.maximum(FREQUENCY_FLOOR, 0.5 * np.abs(shift_p))
    sigma_v = np.maximum(FREQUENCY_FLOOR, 0.5 * np.abs(shift_v))
    sigma_omega = SIZE_SIGMA_KM * np.abs(np.gradient(omega_d, sizes))

    lattice = _lattice(max_order)
    lattice_order = np.abs(lattice).sum(axis=1)
    multiple = lattice[:, 0]
    vertical_index = lattice[:, 4]
    wave = lattice[:, 1:5] @ OMEGA_E
    primitive = _primitive(lattice)
    crossings: list[ResonanceCrossing] = []
    for kind in RESONANCE_CLASSES:
        if kind == "P":
            selected = vertical_index % 2 == 0
            carrier: np.ndarray | float = nu_p
            sigma: np.ndarray = sigma_p
        elif kind == "V":
            selected = vertical_index % 2 != 0
            carrier = nu_v
            sigma = sigma_v
        elif kind == "T":
            selected = (vertical_index % 2 == 0) & (multiple >= 1) & primitive
            carrier = np.zeros_like(sizes)
            sigma = np.zeros_like(sizes)
        elif kind == "PP":
            selected = (vertical_index % 2 == 0) & (lattice_order <= 6)
            carrier = 2.0 * nu_p
            sigma = 2.0 * sigma_p
        elif kind == "VV":
            selected = (vertical_index % 2 == 0) & (lattice_order <= 6)
            carrier = 2.0 * nu_v
            sigma = 2.0 * sigma_v
        elif kind == "PV+":
            selected = (vertical_index % 2 != 0) & (lattice_order <= 6)
            carrier = nu_p + nu_v
            sigma = np.hypot(sigma_p, sigma_v)
        else:
            selected = (vertical_index % 2 != 0) & (lattice_order <= 6)
            carrier = nu_p - nu_v
            sigma = np.hypot(sigma_p, sigma_v)
        rows = np.flatnonzero(selected)
        for start in range(0, rows.size, 256):
            block = rows[start : start + 256]
            difference = carrier[None, :] - (
                multiple[block, None] * omega_d[None, :] + wave[block, None]
            )
            left = difference[:, :-1]
            right = difference[:, 1:]
            crossing = (left * right <= 0.0) & (left != right)
            for position, row in enumerate(block):
                indices = np.flatnonzero(crossing[position])
                if indices.size == 0:
                    continue
                width = sigma[indices] + np.abs(multiple[row]) * sigma_omega[indices]
                weight = left[position, indices] / (
                    left[position, indices] - right[position, indices]
                )
                locations = sizes[indices] + weight * (sizes[indices + 1] - sizes[indices])
                local_slope = (right[position, indices] - left[position, indices]) / (
                    sizes[indices + 1] - sizes[indices]
                )
                for offset, index in enumerate(indices):
                    if local_slope[offset] == 0.0:
                        continue
                    crossings.append(
                        ResonanceCrossing(
                            kind=kind,
                            size_km=float(locations[offset]),
                            half_width_km=float(width[offset] / abs(local_slope[offset])),
                            order=int(lattice_order[row]),
                            multiple=int(multiple[row]),
                            vertical_index=int(vertical_index[row]),
                            vector=str([int(value) for value in lattice[row]]),
                            slope=float(local_slope[offset]),
                            omega_d=float(omega_d[index]),
                        )
                    )
    blocked = np.zeros(sizes.size, dtype=bool)
    for crossing in crossings:
        if crossing.order <= CLASS_ORDER_LIMITS[crossing.kind]:
            blocked |= np.abs(sizes - crossing.size_km) <= crossing.half_width_km + pad_km
    edges = np.diff(np.concatenate([[0], (~blocked).astype(int), [0]]))
    starts = np.flatnonzero(edges == 1)
    ends = np.flatnonzero(edges == -1) - 1
    windows = [
        (float(sizes[start]), float(sizes[end]))
        for start, end in zip(starts, ends, strict=True)
        if sizes[end] - sizes[start] > min_width_km
    ]
    return FamilyMap(
        sizes_km=sizes,
        omega_d=omega_d,
        nu_p=nu_p,
        nu_v=nu_v,
        sigma_p=sigma_p,
        sigma_v=sigma_v,
        crossings=crossings,
        windows=windows,
        blocked=blocked,
    )


def _sha256(path: Path) -> str:
    """文件的 SHA-256。"""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _file_entry(path: Path) -> dict[str, object]:
    """文件记录的公共字段。"""
    return {"name": path.name, "bytes": path.stat().st_size, "sha256": _sha256(path)}


def _family_arrays(members: list[FamilyMember]) -> dict[str, np.ndarray]:
    """族表按列存成数组。"""
    return {
        "radius": np.array([member.radius for member in members]),
        "mean_radius_lu": np.array([member.mean_radius_lu for member in members]),
        "mean_km": np.array([member.mean_km for member in members]),
        "action": np.array([member.action for member in members]),
        "period": np.array([member.period for member in members]),
        "omega_d": np.array([member.omega_d for member in members]),
        "vy": np.array([member.vy for member in members]),
        "half_period": np.array([member.half_period for member in members]),
        "closure": np.array([member.closure for member in members]),
        "symplectic_defect": np.array([member.symplectic_defect for member in members]),
        "nu_p": np.array([member.nu_p for member in members]),
        "nu_v": np.array([member.nu_v for member in members]),
        "growth_p": np.array([member.growth_p for member in members]),
        "growth_v": np.array([member.growth_v for member in members]),
        "type_p": np.array([member.type_p for member in members]),
        "type_v": np.array([member.type_v for member in members]),
        "x0": np.array([member.x0 for member in members]),
    }


def _map_arrays(result: FamilyMap) -> dict[str, np.ndarray]:
    """共振图与交点表按列存成数组。"""
    crossing = result.crossings
    return {
        "size_km": np.array([entry.size_km for entry in crossing]),
        "crossing_half_width_km": np.array([entry.half_width_km for entry in crossing]),
        "crossing_order": np.array([entry.order for entry in crossing], dtype=int),
        "crossing_multiple": np.array([entry.multiple for entry in crossing], dtype=int),
        "crossing_vertical_index": np.array(
            [entry.vertical_index for entry in crossing], dtype=int
        ),
        "crossing_slope": np.array([entry.slope for entry in crossing]),
        "crossing_omega_d": np.array([entry.omega_d for entry in crossing]),
        "crossing_kind": np.array([entry.kind for entry in crossing]),
        "crossing_vector": np.array([entry.vector for entry in crossing]),
        "grid_size_km": result.sizes_km,
        "grid_omega_d": result.omega_d,
        "grid_nu_p": result.nu_p,
        "grid_nu_v": result.nu_v,
        "grid_sigma_p": result.sigma_p,
        "grid_sigma_v": result.sigma_v,
        "grid_blocked": result.blocked,
        "window_start_km": np.array([window[0] for window in result.windows]),
        "window_end_km": np.array([window[1] for window in result.windows]),
    }


def write_products(
    output: str | os.PathLike[str],
    members: list[FamilyMember],
    failed: list[float],
    result: FamilyMap,
    *,
    max_order: int = 8,
    command: list[str] | None = None,
) -> Path:
    """把族表、交点表与窗口写成 npz、两份 JSON 与带校验和的 manifest。

    Args:
        output: 产物目录，不存在时创建。
        members: 族表成员。
        failed: 失败的截面半径，LU。
        result: 共振图。
        max_order: 格点阶数上限，写进 manifest。
        command: 重跑命令，写进 manifest。

    Returns:
        manifest 路径。
    """
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    family_path = out / "family_crtbp.npz"
    map_path = out / "family_map.npz"
    np.savez_compressed(family_path, **_family_arrays(members))
    np.savez_compressed(map_path, **_map_arrays(result))
    stable_planar = sum(1 for member in members if member.type_p == "elliptic")
    stable_vertical = sum(1 for member in members if member.type_v == "elliptic")
    family_summary = {
        "schema": "e2m2e.crtbp_family/1",
        "member_count": len(members),
        "failed_radii_lu": [float(value) for value in failed],
        "radius_lu": [
            float(np.min([member.radius for member in members])),
            float(np.max([member.radius for member in members])),
        ],
        "mean_km": [
            float(np.min([member.mean_km for member in members])),
            float(np.max([member.mean_km for member in members])),
        ],
        "elliptic_planar": stable_planar,
        "elliptic_vertical": stable_vertical,
        "max_closure": float(np.max([member.closure for member in members])),
        "max_symplectic_defect": float(np.max([member.symplectic_defect for member in members])),
        "mu_moon_crtbp": EARTH_MOON_MU_CRTBP,
        "lu_km": LU_KM,
    }
    kind_counts: dict[str, int] = {}
    for entry in result.crossings:
        kind_counts[entry.kind] = kind_counts.get(entry.kind, 0) + 1
    map_summary = {
        "schema": "e2m2e.crtbp_family_map/1",
        "max_order": int(max_order),
        "class_order_limits": dict(CLASS_ORDER_LIMITS),
        "pad_km": RESONANCE_PAD_KM,
        "size_range_km": [
            float(result.sizes_km[0]),
            float(result.sizes_km[-1]),
        ],
        "grid_points": int(result.sizes_km.size),
        "crossing_count": len(result.crossings),
        "crossing_count_by_kind": kind_counts,
        "windows_km": [list(window) for window in result.windows],
        "omega_e_rad_per_tu": OMEGA_E.tolist(),
        "in_plane_shift": IN_PLANE_SHIFT,
        "vertical_shift": VERTICAL_SHIFT,
        "size_sigma_km": SIZE_SIGMA_KM,
    }
    (out / "family.json").write_text(
        json.dumps(family_summary, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    (out / "family_map.json").write_text(
        json.dumps(map_summary, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    products = sorted(
        path
        for path in out.iterdir()
        if path.is_file() and path.name not in {"SHA256SUMS", "manifest.json"}
    )
    sums = [f"{_sha256(path)}  {path.name}" for path in products]
    (out / "SHA256SUMS").write_text("\n".join(sums) + "\n", encoding="utf-8")
    manifest = {
        "schema": "e2m2e.crtbp_family/1",
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "command": list(command) if command is not None else [],
        "family": family_summary,
        "family_map": map_summary,
        "files": [_file_entry(path) for path in products],
        "sums": _file_entry(out / "SHA256SUMS"),
    }
    manifest_path = out / "manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return manifest_path


def load_products(
    manifest_path: str | os.PathLike[str],
) -> tuple[list[FamilyMember], FamilyMap]:
    """按 manifest 读回族表与共振图，先核对逐文件校验和。

    Args:
        manifest_path: manifest 路径，产物文件在同一目录。

    Returns:
        族表与共振图。

    Raises:
        ValueError: 产物文件缺失或校验和不符。
    """
    manifest_file = Path(manifest_path)
    manifest = json.loads(manifest_file.read_text(encoding="utf-8"))
    directory = manifest_file.parent
    for entry in manifest["files"]:
        path = directory / str(entry["name"])
        if not path.is_file() or _sha256(path) != entry["sha256"]:
            raise ValueError(f"产物文件 {path} 缺失或校验和不符。")
    with np.load(directory / "family_crtbp.npz") as data:
        members = [
            FamilyMember(
                radius=float(data["radius"][index]),
                mean_radius_lu=float(data["mean_radius_lu"][index]),
                mean_km=float(data["mean_km"][index]),
                action=float(data["action"][index]),
                period=float(data["period"][index]),
                omega_d=float(data["omega_d"][index]),
                vy=float(data["vy"][index]),
                half_period=float(data["half_period"][index]),
                closure=float(data["closure"][index]),
                symplectic_defect=float(data["symplectic_defect"][index]),
                nu_p=float(data["nu_p"][index]),
                nu_v=float(data["nu_v"][index]),
                type_p=str(data["type_p"][index]),
                type_v=str(data["type_v"][index]),
                growth_p=float(data["growth_p"][index]),
                growth_v=float(data["growth_v"][index]),
                x0=np.asarray(data["x0"][index], dtype=float),
            )
            for index in range(data["radius"].size)
        ]
    with np.load(directory / "family_map.npz") as data:
        crossings = [
            ResonanceCrossing(
                kind=str(data["crossing_kind"][index]),
                size_km=float(data["size_km"][index]),
                half_width_km=float(data["crossing_half_width_km"][index]),
                order=int(data["crossing_order"][index]),
                multiple=int(data["crossing_multiple"][index]),
                vertical_index=int(data["crossing_vertical_index"][index]),
                vector=str(data["crossing_vector"][index]),
                slope=float(data["crossing_slope"][index]),
                omega_d=float(data["crossing_omega_d"][index]),
            )
            for index in range(data["size_km"].size)
        ]
        result = FamilyMap(
            sizes_km=np.asarray(data["grid_size_km"], dtype=float),
            omega_d=np.asarray(data["grid_omega_d"], dtype=float),
            nu_p=np.asarray(data["grid_nu_p"], dtype=float),
            nu_v=np.asarray(data["grid_nu_v"], dtype=float),
            sigma_p=np.asarray(data["grid_sigma_p"], dtype=float),
            sigma_v=np.asarray(data["grid_sigma_v"], dtype=float),
            crossings=crossings,
            windows=[
                (float(start), float(end))
                for start, end in zip(data["window_start_km"], data["window_end_km"], strict=True)
            ],
            blocked=np.asarray(data["grid_blocked"], dtype=bool),
        )
    return members, result


def main(argv: list[str] | None = None) -> int:
    """命令行入口：构造族表与共振图并写产物。"""
    parser = argparse.ArgumentParser(description="CRTBP DRO 族与低阶共振图（#1002）。")
    parser.add_argument("--run", action="store_true", help="构造并写出产物")
    parser.add_argument(
        "--output",
        type=Path,
        default=_ROOT / "scripts" / "research" / "output" / "crtbp",
        help="产物目录",
    )
    parser.add_argument(
        "--radii",
        type=int,
        default=121,
        help="从 0.04 到 0.34 LU 的截面半径个数",
    )
    parser.add_argument("--grid-points", type=int, default=40000, help="共振图细网格点数")
    parser.add_argument("--max-order", type=int, default=8, help="格点阶数上限")
    args = parser.parse_args(argv)
    if not args.run:
        parser.error("当前只有 --run 一项功能。")
    radii = np.linspace(0.04, 0.34, args.radii)
    members, failed = family_crtbp(radii, report=print)
    if not members:
        raise SystemExit("族表没有任何成员，检查截面半径与积分设置。")
    result = family_map(members, max_order=args.max_order, grid_points=args.grid_points)
    manifest = write_products(
        args.output,
        members,
        failed,
        result,
        max_order=args.max_order,
        command=[sys.executable, *sys.argv],
    )
    print(
        f"{len(members)} 个成员，{len(failed)} 个失败，"
        f"{len(result.crossings)} 个交点，{len(result.windows)} 个无共振窗口"
    )
    print(f"产物已写入 {manifest.parent}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
