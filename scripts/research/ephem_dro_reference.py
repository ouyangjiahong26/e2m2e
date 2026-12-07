#!/usr/bin/env python
"""星历 DRO 短弧参考轨道与长窗口频谱（#991）。

研究包 ``dro_ephem_model_20261206`` 的 ``pipeline/dm_presets``、
``substitute/dm_ms_orbit``、``substitute/dm_lw_spectrum`` 与 ``analysis/dm_naff``
按 Python 重写，数值内核沿用 :mod:`scripts.research.ephem_dro_kernel`（#990）。

参考轨道
--------

节点每 2 天一个，ET = (2m - 0.5) 天。ET = -0.5 天的节点固定为初值后退 0.5 天的
状态，其余节点由连续性缺陷 ``d_j = F_j(x_j) - x_{j+1}`` 的牛顿迭代向外修正，即
锚定打靶。前向扫掠取 ``dX_{j+1} = Phi_j dX_j + d_j``，后向扫掠取
``dX_j = -J Phi_j^T J (dX_{j+1} - d_j)``。初值猜测由独立的变步长积分器（DOP853，
单一双精度历元）给出。各段用宏步 0.125 天、子步序列 2/4/6/8/10 的 GBS 积分。末一遍
保留各段 0.5、1、1.5、2 天处的状态与 STM，并换到月心旋转系 ``C = [e_x e_y e_z]``。

运行
----

默认窗口是 ±20 年，属于重计算，默认 pytest 不跑::

    SPICE_KERNEL_DIR=kernels \\
        .venv/bin/python scripts/research/ephem_dro_reference.py \\
        --output scripts/research/output/ephem_dro_s46m

在仓库根目录运行。``SPICE_KERNEL_DIR`` 指向含 ``de430.bsp`` 的目录，不设时取
``kernels/de430.bsp``。

产物
----

产物目录含三个文件：``reference_orbit.npz``（节点状态、0.5 天采样、旋转系、旋转系
STM、缺陷与辛缺陷）、``spectrum.json``（主线频率、六个频带的自由线与格点线、近共振
指数、频带定义说明）与 ``manifest.json``（窗口、节点数、常数口径、输入初值、收敛
诊断、频谱设置与文件校验和）。

频带的可分辨性由窗口长度决定。±20 年窗口的瑞利分辨率约 3.7e-3 rad/TU，研究包的
频带半宽是 3e-3，带内格点线多于窗口能分辨的自由度，最小二乘数值秩亏。此时
``resolved`` 为 false，自由线幅度与 I_P、I_V、I_T 不是物理幅度。研究包在 ±300 年
以上的窗口上做这一步。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from collections.abc import Callable, Mapping, Sequence
from dataclasses import asdict, dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.ephem_dro_kernel import (  # noqa: E402
    DAY_S,
    DE430_EXTERNAL_BODIES,
    EXTERNAL_MU,
    GM_EARTH_KM3_S2,
    LU,
    MU_EARTH,
    S46M_X0,
    TU,
    BatchIntegrator,
    De430Ephemeris,
    PointMassForceModel,
    default_de430_path,
)

__all__ = [
    "BAND_NOTES",
    "DEFAULT_TOLERANCE",
    "LINE_MERGE_TOLERANCE",
    "OMEGA_E",
    "S46M_PRESET",
    "SAMPLES_PER_SEGMENT",
    "SYMPLECTIC_J",
    "YEAR_DAYS",
    "BandFit",
    "LatticeLines",
    "LongWindowSpectrum",
    "NaffResult",
    "NewtonIteration",
    "ReferenceOrbit",
    "ReferenceOrbitPreset",
    "SpectrumBand",
    "build_reference_orbit",
    "danger_indices",
    "fit_band_lines",
    "lattice_lines",
    "main",
    "measure_spectrum",
    "naff",
    "write_products",
]

#: 一年的天数，研究包口径。
YEAR_DAYS = 365.25
#: 段内采样间隔，天。
SAMPLE_DAYS = 0.5
#: 每个 2 天节点段内的采样数。
SAMPLES_PER_SEGMENT = 4
#: 辛矩阵 J。
SYMPLECTIC_J = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])
#: 牛顿迭代的默认收敛判据：节点连续性缺陷的最大范数。
DEFAULT_TOLERANCE = 1e-14
#: 格点频率 m*omega_D + k.omega_E 的四个外频（l、l'、D、F 的平均变率），rad/TU。
#: 取自研究包 ``core/dm_constants.m``。
OMEGA_E = np.array([0.99154828857, 0.07480066375, 0.92519871658, 1.00402177967])
#: 偏移相差不超过此值的格点线合并为一条，rad/TU。
LINE_MERGE_TOLERANCE = 2e-6


# ---------------------------------------------------------------------------
# 预设
# ---------------------------------------------------------------------------


@dataclass(frozen=True, eq=False)
class ReferenceOrbitPreset:
    """参考轨道预设：ET 0 的地心 J2000 初值与研究包记录的核对值。

    Attributes:
        name: 预设名。
        x0: ET 0 的地心 J2000 状态，LU 与 LU/TU。
        nu_p: 面内自由模态频率猜测，rad/TU。
        nu_v: 面外自由模态频率猜测，rad/TU。
        mean_moon_distance_km: 研究给出的平均月心距，km。
        expect: 研究包 ``dm_presets`` 记录的核对值，属 ADR 0055 的结果性数值，只作
            人工对照，不进断言。
    """

    name: str
    x0: np.ndarray
    nu_p: float
    nu_v: float
    mean_moon_distance_km: float
    expect: Mapping[str, float | tuple[float, ...]]


#: S46m 预设（研究包 ``pipeline/dm_presets.m`` 的 ``S46m``）。
S46M_PRESET = ReferenceOrbitPreset(
    name="S46m",
    x0=S46M_X0,
    nu_p=0.9446989242308904,
    nu_v=0.7248694651392693,
    mean_moon_distance_km=46087.0,
    expect={
        "omega_d": 3.5880179676,
        "nu_p": 0.944697630,
        "nu_v": 0.724869461,
        "free_lines_km": (0.008, 0.002, 0.0002),
    },
)


# ---------------------------------------------------------------------------
# 参考轨道
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class NewtonIteration:
    """一次牛顿迭代的诊断量。

    Attributes:
        iteration: 迭代序号，从 1 起。
        max_position_defect_km: 节点位置缺陷的最大值，km。
        max_velocity_defect_m_s: 节点速度缺陷的最大值，m/s。
        max_defect: 节点缺陷范数的最大值，LU 与 LU/TU 混合口径。
        max_correction_km: 本次迭代施加的位置修正的最大值，km。收敛后不再修正，取 0。
        seconds: 本次迭代耗时，s。
    """

    iteration: int
    max_position_defect_km: float
    max_velocity_defect_m_s: float
    max_defect: float
    max_correction_km: float
    seconds: float


@dataclass(frozen=True, eq=False)
class ReferenceOrbit:
    """锚定多点打靶得到的参考轨道。

    Attributes:
        preset: 构造所用的预设。
        x0: ET 0 的地心 J2000 初值。
        node_et: 节点历元，s，形状 ``(M,)``。
        node_states: 节点状态，形状 ``(M, 6)``。
        anchor_index: 锚定节点（ET -0.5 天）的下标。
        defects: 末一遍的节点连续性缺陷 ``F_j(x_j) - x_{j+1}``，形状 ``(M-1, 6)``。
        history: 牛顿迭代历史。
        tolerance: 收敛判据，节点连续性缺陷的最大范数。
        converged: 末一遍的最大缺陷是否低于收敛判据。
        sample_et: 0.5 天采样的历元，s，形状 ``(4(M-1)+1,)``。
        sample_states: 采样状态，形状 ``(4(M-1)+1, 6)``。
        sample_axes: 采样时刻的旋转系 ``C = [e_x e_y e_z]``，形状 ``(4(M-1)+1, 3, 3)``。
        moon_relative_position: 月心旋转系位置 ``C^T (r - r_M)``，LU，形状 ``(4(M-1)+1, 3)``。
        moon_relative_velocity: 月心旋转系速度 ``C^T (v - v_M)``，LU/TU，形状 ``(4(M-1)+1, 3)``。
        stm_rotating: 段内 0.5、1、1.5、2 天处换到旋转系的 STM，形状 ``(M-1, 4, 6, 6)``。
        segment_symplectic_defect: 各段末 STM 的辛缺陷 ``||Phi^T J Phi - J||_F``，形状 ``(M-1,)``。
    """

    preset: ReferenceOrbitPreset
    x0: np.ndarray
    node_et: np.ndarray
    node_states: np.ndarray
    anchor_index: int
    defects: np.ndarray
    history: tuple[NewtonIteration, ...]
    tolerance: float
    converged: bool
    sample_et: np.ndarray
    sample_states: np.ndarray
    sample_axes: np.ndarray
    moon_relative_position: np.ndarray
    moon_relative_velocity: np.ndarray
    stm_rotating: np.ndarray
    segment_symplectic_defect: np.ndarray

    @property
    def node_count(self) -> int:
        """节点数。"""
        return int(self.node_et.size)


def build_reference_orbit(
    preset: ReferenceOrbitPreset,
    *,
    ephemeris: De430Ephemeris | None = None,
    years_back: float = 20.0,
    years_fwd: float = 20.0,
    max_iterations: int = 8,
    tolerance: float = DEFAULT_TOLERANCE,
    chunk: int = 4096,
    report: Callable[[str], None] | None = None,
) -> ReferenceOrbit:
    """在 ``-years_back`` 到 ``+years_fwd`` 年的窗口上构造参考轨道。

    Args:
        preset: 参考轨道预设，给出 ET 0 的初值。
        ephemeris: DE430 星历，缺省按 ``SPICE_KERNEL_DIR`` 打开。
        years_back: 窗口向过去延伸的年数。
        years_fwd: 窗口向未来延伸的年数。
        max_iterations: 牛顿迭代次数上限。
        tolerance: 收敛判据，节点连续性缺陷的最大范数低于此值即收敛。
        chunk: 每批向量化的段数，控制内存。
        report: 进度回调，接收一行文本。

    Returns:
        节点状态、0.5 天采样、旋转系 STM、缺陷历史与诊断量。
    """
    if years_back < 0.0 or years_fwd < 0.0:
        raise ValueError("窗口年数不能为负。")
    if max_iterations < 1 or chunk < 1 or not tolerance > 0.0:
        raise ValueError("迭代次数与分批段数须为正，收敛判据须为正。")
    ephemeris = De430Ephemeris.from_file(default_de430_path()) if ephemeris is None else ephemeris
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    log = report if report is not None else (lambda _message: None)
    x0 = np.asarray(preset.x0, dtype=float).reshape(6)
    node_index = np.arange(
        -math.floor(years_back * YEAR_DAYS / 2.0), math.floor(years_fwd * YEAR_DAYS / 2.0) + 2
    )
    node_et = (2 * node_index - 0.5) * DAY_S
    anchor = int(np.flatnonzero(node_index == 0)[0])
    log(
        f"{preset.name}：{node_et.size} 个节点，"
        f"{node_et[0] / DAY_S / YEAR_DAYS:.1f} 到 {node_et[-1] / DAY_S / YEAR_DAYS:.1f} 年"
    )

    started = time.perf_counter()
    anchor_state = integrator.integrate(x0, 0.0, -0.5 * DAY_S / TU)[0][0]
    states = _initial_guess(integrator, x0, node_et, anchor)
    states[anchor] = anchor_state
    log(f"初值猜测完成，{time.perf_counter() - started:.0f} s")

    history: list[NewtonIteration] = []
    for iteration in range(1, max_iterations + 1):
        started = time.perf_counter()
        end_states, stm, _samples, _sample_stm = _segment_pass(
            integrator, node_et[:-1], states[:-1], chunk=chunk
        )
        defects = end_states - states[1:]
        position_km, velocity_m_s, max_defect = _defect_summary(defects)
        converged = max_defect < tolerance
        correction_km = 0.0
        if not converged:
            delta = _anchored_correction(stm, defects, anchor)
            states = states + delta
            correction_km = float(np.max(np.linalg.norm(delta[:, :3], axis=1)) * LU)
        history.append(
            NewtonIteration(
                iteration=iteration,
                max_position_defect_km=position_km,
                max_velocity_defect_m_s=velocity_m_s,
                max_defect=max_defect,
                max_correction_km=correction_km,
                seconds=time.perf_counter() - started,
            )
        )
        log(
            f"迭代 {iteration}：最大缺陷 {history[-1].max_position_defect_km:.3e} km / "
            f"{history[-1].max_velocity_defect_m_s:.3e} m/s（|d| {max_defect:.2e}），"
            f"修正 {correction_km:.3e} km，{history[-1].seconds:.0f} s"
        )
        if converged:
            break

    started = time.perf_counter()
    keep = tuple(SAMPLES_PER_SEGMENT * (k + 1) for k in range(SAMPLES_PER_SEGMENT))
    end_states, end_stm, samples, sample_stm = _segment_pass(
        integrator, node_et[:-1], states[:-1], chunk=chunk, keep=keep
    )
    defects = end_states - states[1:]
    max_defect = float(np.max(np.linalg.norm(defects, axis=1)))
    assert samples is not None and sample_stm is not None
    segments = node_et.size - 1
    sample_node = np.concatenate([[node_et[0]], np.repeat(node_et[:-1], SAMPLES_PER_SEGMENT)])
    sample_offset = (
        np.concatenate(
            [[0.0], np.tile(np.arange(1, SAMPLES_PER_SEGMENT + 1) * SAMPLE_DAYS, segments)]
        )
        * DAY_S
    )
    sample_et = sample_node + sample_offset
    sample_states = np.concatenate([[states[0]], samples.transpose(1, 0, 2).reshape(-1, 6)])
    moon = ephemeris.evaluate_split(sample_node, sample_offset)
    axes = _rotating_axes(moon.positions[:, 0], moon.velocities[:, 0])
    segment_axes = axes[1:].reshape(segments, SAMPLES_PER_SEGMENT, 3, 3)
    node_axes = axes[::SAMPLES_PER_SEGMENT][:segments, None]
    stm_rotating = _to_rotating(sample_stm.transpose(1, 0, 2, 3), segment_axes, node_axes)
    segment_defect = _symplectic_defect(end_stm)
    log(
        f"末一遍完成，{time.perf_counter() - started:.0f} s：最大缺陷 |d| {max_defect:.2e}，"
        f"辛缺陷中位数 {float(np.median(segment_defect)):.1e}，"
        f"最大值 {float(np.max(segment_defect)):.1e}"
    )
    return ReferenceOrbit(
        preset=preset,
        x0=x0,
        node_et=node_et,
        node_states=states,
        anchor_index=anchor,
        defects=defects,
        history=tuple(history),
        tolerance=tolerance,
        converged=max_defect < tolerance,
        sample_et=sample_et,
        sample_states=sample_states,
        sample_axes=axes,
        moon_relative_position=np.einsum(
            "nji,nj->ni", axes, sample_states[:, :3] - moon.positions[:, 0]
        ),
        moon_relative_velocity=np.einsum(
            "nji,nj->ni", axes, sample_states[:, 3:] - moon.velocities[:, 0]
        ),
        stm_rotating=stm_rotating,
        segment_symplectic_defect=segment_defect,
    )


def _initial_guess(
    integrator: BatchIntegrator, x0: np.ndarray, node_et: np.ndarray, anchor: int
) -> np.ndarray:
    """独立变步长积分器从 ET 0 初值积分到各节点，给出牛顿迭代的起点。

    研究包用 ode113 给出猜测，这里用 DOP853，在单一双精度历元下求右端。
    """
    node_t = node_et / TU
    options: dict[str, Any] = {
        "method": "DOP853",
        "rtol": 2.3e-14,
        "atol": 1e-16,
        "max_step": 0.05,
    }

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        return integrator.rhs_at(t, y[None, :])[0]

    guess = np.empty((node_et.size, 6))
    guess[anchor] = x0
    for indices in (range(anchor + 1, node_et.size), range(anchor - 1, -1, -1)):
        if not len(indices):
            continue
        target = node_t[list(indices)]
        solution = solve_ivp(rhs, (0.0, float(target[-1])), x0, t_eval=target, **options)
        if not solution.success:
            raise RuntimeError(f"初值猜测的变步长积分未收敛：{solution.message}")
        guess[list(indices)] = solution.y.T
    return guess


def _segment_pass(
    integrator: BatchIntegrator,
    node_et: np.ndarray,
    states: np.ndarray,
    *,
    chunk: int,
    keep: Sequence[int] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray | None, np.ndarray | None]:
    """各段从自己的节点历元积分到段末，按 ``chunk`` 分批以限制内存。"""
    count = node_et.size
    end_states = np.empty((count, 6))
    end_stm = np.empty((count, 6, 6))
    samples = None if keep is None else np.empty((len(keep), count, 6))
    sample_stm = None if keep is None else np.empty((len(keep), count, 6, 6))
    for start in range(0, count, chunk):
        stop = min(start + chunk, count)
        result = integrator.integrate_segments(
            node_et[start:stop], states[start:stop], with_stm=True, keep=keep
        )
        assert result.stm is not None
        end_states[start:stop] = result.states
        end_stm[start:stop] = result.stm
        if samples is not None and sample_stm is not None:
            assert result.samples is not None and result.sample_stm is not None
            samples[:, start:stop] = result.samples
            sample_stm[:, start:stop] = result.sample_stm
    return end_states, end_stm, samples, sample_stm


def _defect_summary(defects: np.ndarray) -> tuple[float, float, float]:
    """节点连续性缺陷的最大值，依次是位置 km、速度 m/s 与混合范数。"""
    return (
        float(np.max(np.linalg.norm(defects[:, :3], axis=1)) * LU),
        float(np.max(np.linalg.norm(defects[:, 3:], axis=1)) * LU / TU * 1e3),
        float(np.max(np.linalg.norm(defects, axis=1))),
    )


def _anchored_correction(stm: np.ndarray, defects: np.ndarray, anchor: int) -> np.ndarray:
    """锚定节点的修正取零，其余节点由前向、后向扫掠解出线性化连续性方程。

    前向自锚定节点起取 ``dX_{j+1} = Phi_j dX_j + d_j``，后向自锚定节点起取
    ``dX_j = -J Phi_j^T J (dX_{j+1} - d_j)``，后者用 STM 的辛性代替求逆。
    """
    count = stm.shape[0] + 1
    delta = np.zeros((count, 6))
    for j in range(anchor, count - 1):
        delta[j + 1] = stm[j] @ delta[j] + defects[j]
    for j in range(anchor - 1, -1, -1):
        delta[j] = -SYMPLECTIC_J @ stm[j].T @ SYMPLECTIC_J @ (delta[j + 1] - defects[j])
    return delta


def _rotating_axes(position: np.ndarray, velocity: np.ndarray) -> np.ndarray:
    """月球地心状态给出的旋转系 ``C = [e_x e_y e_z]``，形状 ``(N, 3, 3)``。

    ``e_x`` 沿地月连线，``e_z`` 沿月球轨道面法向，``e_y`` 在轨道面内。
    """
    ex = position / np.linalg.norm(position, axis=1, keepdims=True)
    normal = np.cross(position, velocity)
    ez = normal / np.linalg.norm(normal, axis=1, keepdims=True)
    ey = np.cross(ez, ex)
    return np.stack([ex, ey, ez], axis=-1)


def _to_rotating(phi: np.ndarray, axes_end: np.ndarray, axes_start: np.ndarray) -> np.ndarray:
    """把惯性系 STM 换到两端的旋转系：``blkdiag(A, A) Phi blkdiag(B, B)``。

    ``A`` 是段末旋转系的转置，``B`` 是段初旋转系。
    """
    a = np.swapaxes(axes_end, -1, -2)
    rotated = np.empty_like(phi)
    for i in range(2):
        for j in range(2):
            rows = slice(3 * i, 3 * i + 3)
            cols = slice(3 * j, 3 * j + 3)
            rotated[..., rows, cols] = a @ phi[..., rows, cols] @ axes_start
    return rotated


def _symplectic_defect(phi: np.ndarray) -> np.ndarray:
    """辛缺陷 ``||Phi^T J Phi - J||_F``，按末两维逐个计算。"""
    defect = np.einsum("...ji,jk,...kl->...il", phi, SYMPLECTIC_J, phi) - SYMPLECTIC_J
    return np.linalg.norm(defect, axis=(-2, -1))


# ---------------------------------------------------------------------------
# 频率分析
# ---------------------------------------------------------------------------


def _uniform_step(t: np.ndarray, *series: np.ndarray) -> float:
    """校验时间网格等间距递增、各序列与时间等长，返回步长。"""
    if t.size < 2 or any(item.size != t.size for item in series):
        raise ValueError("时间与信号长度须一致，且不少于 2 个样本。")
    dt = float(t[1] - t[0])
    if not dt > 0.0 or not np.allclose(np.diff(t), dt, rtol=0.0, atol=1e-9 * dt):
        raise ValueError("时间网格必须等间距且递增。")
    return dt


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
    window_power: float = 2.0,
    min_separation: float = 0.5,
    tolerance: float = 1e-14,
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
    dt = _uniform_step(t, y)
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


@dataclass(frozen=True, eq=False)
class BandFit:
    """一个频带的最小二乘结果。

    Attributes:
        free_line: 载频处的常数项，即自由线的复系数，以 t = 0 为相位参考。
        offsets: 各线相对载频的偏移，rad/TU。
        coefficient: 各线的复系数，已除以低通衰减。
        amplitude: 各线的幅度。
        attenuation: 低通核在各偏移处的幅频响应。
        condition: 加权设计矩阵的条件数。
        sample_count: 抽样后参与拟合的样本数。
        span: 抽样后拟合窗口的长度，TU。
    """

    free_line: complex
    offsets: np.ndarray
    coefficient: np.ndarray
    amplitude: np.ndarray
    attenuation: np.ndarray
    condition: float
    sample_count: int
    span: float


def fit_band_lines(
    t: np.ndarray,
    signal: np.ndarray,
    carrier: float,
    offsets: np.ndarray,
    *,
    lowpass_years: float = 10.0,
    decimation_days: float = 30.0,
) -> BandFit:
    """解调、Hann^2 低通、抽样后对给定偏移做加权最小二乘。

    信号先乘 ``exp(-i carrier t)`` 解调，与长度 ``lowpass_years`` 的 Hann^2 核卷积，
    只保留核完整落在数据内的样本并按 ``decimation_days`` 抽样，再对常数项与
    ``exp(i f t)``（``f`` 取 ``offsets``）做 Hann^2 加权最小二乘。常数项是载频处的
    自由线，各线系数除以低通核在该偏移处的幅频响应。

    Args:
        t: 等间距递增的时间，TU，形状 ``(N,)``。
        signal: 复信号，形状 ``(N,)``。
        carrier: 载频，rad/TU。
        offsets: 各线相对载频的偏移，rad/TU，形状 ``(L,)``。
        lowpass_years: 低通核长度，年。
        decimation_days: 抽样间隔，天。

    Returns:
        载频处的自由线与各线的系数、幅度和条件数。
    """
    t = np.asarray(t, dtype=float).reshape(-1)
    signal = np.asarray(signal, dtype=complex).reshape(-1)
    offsets = np.asarray(offsets, dtype=float).reshape(-1)
    dt = _uniform_step(t, signal)
    if lowpass_years <= 0.0 or decimation_days <= 0.0:
        raise ValueError("低通核长度与抽样间隔须为正。")
    taps = _round_half_up(lowpass_years * YEAR_DAYS * DAY_S / TU / dt)
    step = _round_half_up(decimation_days * DAY_S / TU / dt)
    selected = np.arange(taps - 1, t.size - taps, step) if taps >= 1 and step >= 1 else np.zeros(0)
    if selected.size < 2:
        raise ValueError("窗口容不下低通核与抽样。")
    index = np.arange(1, taps + 1)
    kernel = (1.0 + np.cos(2.0 * np.pi * (index - (taps + 1) / 2.0) / (taps + 1.0))) ** 2
    kernel = kernel / kernel.sum()
    demodulated = signal * np.exp(-1j * carrier * t)
    filtered = np.convolve(demodulated, kernel, mode="full")[taps // 2 : taps // 2 + t.size]
    te = t[selected]
    observed = filtered[selected]
    span = te[-1] - te[0]
    weight_root = 1.0 + np.cos(2.0 * np.pi * (te - te.mean()) / span)
    design = np.column_stack([np.ones(te.size), np.exp(1j * te[:, None] * offsets[None, :])])
    weighted_design = weight_root[:, None] * design
    coef, *_ = np.linalg.lstsq(weighted_design, weight_root * observed, rcond=None)
    lag = (index - (taps + 1) / 2.0) * dt
    attenuation = np.abs(np.exp(-1j * offsets[:, None] * lag[None, :]) @ kernel)
    coefficient = coef[1:] / attenuation
    return BandFit(
        free_line=complex(coef[0]),
        offsets=offsets,
        coefficient=coefficient,
        amplitude=np.abs(coefficient),
        attenuation=attenuation,
        condition=float(np.linalg.cond(weighted_design)),
        sample_count=int(te.size),
        span=float(span),
    )


def _round_half_up(value: float) -> int:
    """四舍五入到整数，恰好一半时进位，与研究包的 MATLAB ``round`` 一致。"""
    return int(math.floor(value + 0.5))


# ---------------------------------------------------------------------------
# 长窗口频谱
# ---------------------------------------------------------------------------


@dataclass(frozen=True, eq=False)
class LatticeLines:
    """载频附近的格点线 ``m*omega_D + k.omega_E``。

    Attributes:
        offsets: 相对载频的偏移，按升序，rad/TU。
        m: 主线倍数。
        order: 阶数 ``|m| + |k|_1``。
        k: 外频系数，列序 (l, l', D, F)，形状 ``(L, 4)``。
    """

    offsets: np.ndarray
    m: np.ndarray
    order: np.ndarray
    k: np.ndarray


@lru_cache(maxsize=1)
def _lattice_vectors() -> np.ndarray:
    """全部 ``|k|_1 <= 16`` 的四元整系数，形状 ``(50049, 4)``。"""
    grid = np.arange(-12, 13)
    vectors = np.stack(np.meshgrid(grid, grid, grid, grid, indexing="ij"), axis=-1).reshape(-1, 4)
    return vectors[np.abs(vectors).sum(axis=1) <= 16]


def lattice_lines(
    carrier: float,
    omega_d: float,
    parity: int,
    *,
    half_width: float = 3e-3,
    max_order: int = 14,
    omega_e: np.ndarray = OMEGA_E,
) -> LatticeLines:
    """载频两侧 ``half_width`` 内、阶数不超过 ``max_order`` 的格点线。

    Args:
        carrier: 载频，rad/TU。
        omega_d: 主线频率，rad/TU。
        parity: 外频系数 k_F 的宇称，0 为面内频带，1 为面外频带。
        half_width: 频带半宽，rad/TU。
        max_order: 阶数上限 ``|m| + |k|_1``。
        omega_e: 四个外频，rad/TU。

    Returns:
        偏移、主线倍数、阶数与外频系数。偏移相差不超过 2e-6 的线合并为一条，
        保留阶数最低的标签。
    """
    vectors = _lattice_vectors()
    selected = vectors[(vectors[:, 3] % 2 == parity) & (np.abs(vectors).sum(axis=1) <= max_order)]
    l1 = np.abs(selected).sum(axis=1)
    base = selected @ np.asarray(omega_e, dtype=float) - carrier
    offsets: list[np.ndarray] = []
    multiples: list[np.ndarray] = []
    orders: list[np.ndarray] = []
    coefficients: list[np.ndarray] = []
    for m in range(-6, 7):
        offset = m * omega_d + base
        order = abs(m) + l1
        mask = (np.abs(offset) < half_width) & (np.abs(offset) > 1e-7) & (order <= max_order)
        offsets.append(offset[mask])
        multiples.append(np.full(int(mask.sum()), m))
        orders.append(order[mask])
        coefficients.append(selected[mask])
    all_offsets = np.concatenate(offsets)
    all_multiples = np.concatenate(multiples)
    all_orders = np.concatenate(orders)
    all_coefficients = np.concatenate(coefficients)
    keep: list[int] = []
    for index in np.lexsort((np.arange(all_offsets.size), all_orders)):
        if keep and np.min(np.abs(all_offsets[keep] - all_offsets[index])) <= LINE_MERGE_TOLERANCE:
            continue
        keep.append(int(index))
    kept = np.array(sorted(keep, key=lambda index: all_offsets[index]), dtype=int)
    return LatticeLines(
        offsets=all_offsets[kept],
        m=all_multiples[kept],
        order=all_orders[kept],
        k=all_coefficients[kept],
    )


@dataclass(frozen=True, eq=False)
class SpectrumBand:
    """一个频带的测量结果。

    Attributes:
        name: 频带名，与研究包 ``dm_lw_spectrum`` 的命名一致。
        signal: 信号，``in-plane`` 取 ``rho_x + i rho_y``，``vertical`` 取 ``rho_z``。
        carrier: 载频，rad/TU。
        parity: 格点线 k_F 的宇称。
        free_line_km: 载频处的自由线幅度，km。扭转频带的常数项是主线本身，按代码置 0。
        condition: 最小二乘设计矩阵的条件数。
        degrees_of_freedom: 窗口在频带内能分辨的复指数个数 ``half_width * span / pi + 1``。
        resolved: 未知数（格点线加常数项）不超过 ``degrees_of_freedom``。未分辨时最小二乘
            数值秩亏，自由线幅度与格点线幅度不是物理幅度。
        sample_count: 参与拟合的样本数。
        offsets: 各格点线相对载频的偏移，rad/TU。
        m: 各格点线的主线倍数。
        order: 各格点线的阶数。
        k: 各格点线的外频系数，形状 ``(L, 4)``。
        amplitude_km: 各格点线的幅度，km。
        coefficient: 各格点线的复系数，LU。
    """

    name: str
    signal: str
    carrier: float
    parity: int
    free_line_km: float
    condition: float
    degrees_of_freedom: float
    resolved: bool
    sample_count: int
    offsets: np.ndarray
    m: np.ndarray
    order: np.ndarray
    k: np.ndarray
    amplitude_km: np.ndarray
    coefficient: np.ndarray


@dataclass(frozen=True, eq=False)
class LongWindowSpectrum:
    """长窗口频谱的测量结果。

    Attributes:
        omega_d: 主线频率，rad/TU。
        nu_p: 面内自由模态频率（载频输入），rad/TU。
        nu_v: 面外自由模态频率（载频输入），rad/TU。
        main_line_km: 主线幅度，km。
        rayleigh: 拟合窗口的瑞利分辨率 ``2 pi / span``，rad/TU。
        span_tu: 拟合窗口长度，TU。
        sample_count: 参与拟合的样本数。
        bands: 六个频带，顺序同研究包。
        i_p: 面内近共振指数。
        i_v: 面外近共振指数。
        i_t: 扭转指数。
        settings: 频谱设置。
    """

    omega_d: float
    nu_p: float
    nu_v: float
    main_line_km: float
    rayleigh: float
    span_tu: float
    sample_count: int
    bands: tuple[SpectrumBand, ...]
    i_p: float
    i_v: float
    i_t: float
    settings: Mapping[str, float | int]


def measure_spectrum(
    orbit: ReferenceOrbit,
    *,
    omega_d: float | None = None,
    nu_p: float | None = None,
    nu_v: float | None = None,
    half_width: float = 3e-3,
    max_order: int = 14,
    lowpass_years: float = 10.0,
    decimation_days: float = 30.0,
    sample_stride: int = 2,
) -> LongWindowSpectrum:
    """在参考轨道的月心旋转系位置上测长窗口频谱。

    采样按 ``sample_stride`` 抽稀，缺省步长 2 即 1 天间隔。面内取
    ``rho_x + i rho_y``，面外取 ``rho_z``。主线频率缺省由 NAFF 取面内信号最强的谱线。
    六个频带依次是面内 ``-nu_p``、面内 ``+nu_p``、面外 ``nu_v``、面外
    ``omega_D - nu_v``、面外 ``omega_D + nu_v`` 与扭转（主线 ``-omega_D`` 两侧的慢
    边带）。每个频带解调、低通、抽样后对带内全部格点线与常数项做最小二乘，常数项是
    载频处的自由线。扭转频带的常数项是主线本身，自由线按研究包的口径置 0。

    Args:
        orbit: 参考轨道，须带 ``preset``、``sample_et`` 与 ``moon_relative_position``。
        omega_d: 主线频率，缺省由 NAFF 给出。
        nu_p: 面内自由模态频率，缺省取预设值。
        nu_v: 面外自由模态频率，缺省取预设值。
        half_width: 频带半宽，rad/TU。
        max_order: 格点线阶数上限。
        lowpass_years: 低通核长度，年。
        decimation_days: 抽样间隔，天。
        sample_stride: 0.5 天采样的抽稀步长，2 即 1 天间隔。

    Returns:
        主线频率、六个频带的自由线与格点线、近共振指数。
    """
    if sample_stride < 1:
        raise ValueError("采样抽稀步长须为正。")
    t = np.asarray(orbit.sample_et, dtype=float)[::sample_stride] / TU
    rho = np.asarray(orbit.moon_relative_position, dtype=float)[::sample_stride]
    in_plane = rho[:, 0] + 1j * rho[:, 1]
    vertical = rho[:, 2].astype(complex)
    nu_p = orbit.preset.nu_p if nu_p is None else nu_p
    nu_v = orbit.preset.nu_v if nu_v is None else nu_v
    if omega_d is None:
        lines = naff(t, in_plane, 3)
        omega_d = float(-lines.omega[int(np.argmax(lines.amplitude))])
    main = fit_band_lines(
        t,
        in_plane,
        -omega_d,
        lattice_lines(-omega_d, omega_d, 0, half_width=1e-4, max_order=6).offsets,
        lowpass_years=lowpass_years,
        decimation_days=decimation_days,
    )
    main_line_km = abs(main.free_line) * LU
    definitions = (
        ("in-plane -nuP", "in-plane", -nu_p, 0, True),
        ("in-plane +nuP", "in-plane", nu_p, 0, True),
        ("vertical nuV", "vertical", nu_v, 1, True),
        ("vertical wD-nuV", "vertical", omega_d - nu_v, 1, True),
        ("vertical wD+nuV", "vertical", omega_d + nu_v, 1, True),
        ("twist (main line)", "in-plane", -omega_d, 0, False),
    )
    bands: list[SpectrumBand] = []
    degrees_of_freedom = half_width * main.span / np.pi + 1.0
    for name, signal_name, carrier, parity, has_free_line in definitions:
        signal = in_plane if signal_name == "in-plane" else vertical
        lines = lattice_lines(carrier, omega_d, parity, half_width=half_width, max_order=max_order)
        fit = fit_band_lines(
            t,
            signal,
            carrier,
            lines.offsets,
            lowpass_years=lowpass_years,
            decimation_days=decimation_days,
        )
        bands.append(
            SpectrumBand(
                name=name,
                signal=signal_name,
                carrier=carrier,
                parity=parity,
                free_line_km=abs(fit.free_line) * LU if has_free_line else 0.0,
                condition=fit.condition,
                degrees_of_freedom=degrees_of_freedom,
                resolved=lines.offsets.size + 1 <= degrees_of_freedom,
                sample_count=fit.sample_count,
                offsets=lines.offsets,
                m=lines.m,
                order=lines.order,
                k=lines.k,
                amplitude_km=fit.amplitude * LU,
                coefficient=fit.coefficient,
            )
        )
    i_p, i_v, i_t = danger_indices(bands, main_line_km)
    return LongWindowSpectrum(
        omega_d=omega_d,
        nu_p=nu_p,
        nu_v=nu_v,
        main_line_km=main_line_km,
        rayleigh=2.0 * np.pi / main.span,
        span_tu=main.span,
        sample_count=main.sample_count,
        bands=tuple(bands),
        i_p=i_p,
        i_v=i_v,
        i_t=i_t,
        settings={
            "half_width": half_width,
            "max_order": max_order,
            "lowpass_years": lowpass_years,
            "decimation_days": decimation_days,
            "sample_stride": sample_stride,
        },
    )


def danger_indices(
    bands: Sequence[SpectrumBand], main_line_km: float
) -> tuple[float, float, float]:
    """近共振指数 I_P、I_V、I_T，口径同研究包 ``dm_lw_spectrum``。

    ``bands`` 按 :func:`measure_spectrum` 的固定顺序给出。面内只累加 ``-nu_p``
    频带，``+nu_p`` 频带乘 0。面外累加三个频带。扭转取主线两侧边带的
    ``(A / A_main) / |f|``，``|f| < 2e-5`` 的边带置零。格点线按主线倍数加权，
    ``m`` 不为 0 取 1.85 /km，为 0 取 0.10 /km。

    Args:
        bands: 六个频带的测量结果。
        main_line_km: 主线幅度，km。

    Returns:
        I_P、I_V、I_T。
    """

    def weighted(band: SpectrumBand) -> np.ndarray:
        return band.amplitude_km * np.where(band.m == 0, 0.10, 1.85)

    in_plane = weighted(bands[0])
    vertical = np.concatenate([weighted(band) for band in bands[2:5]])
    offsets = np.abs(bands[5].offsets)
    twist = np.where(offsets < 2e-5, 0.0, bands[5].amplitude_km / main_line_km / offsets)
    return (
        float(np.sqrt(np.sum(in_plane**2))),
        float(np.sqrt(np.sum(vertical**2))),
        float(np.sqrt(np.sum(twist**2))),
    )


# ---------------------------------------------------------------------------
# 数据产物与命令行
# ---------------------------------------------------------------------------

#: 六个频带的定义与文档三个自由线的对应关系，写进产物说明。
BAND_NOTES: tuple[str, ...] = (
    "面内 -nu_p：信号 rho_x + i rho_y，载频 -nu_p，格点线取 k_F 为偶数。常数项是面内"
    "自由模态在 -nu_p 处的自由线。研究包注释说明该频带承载面内模态的主极化，I_P 只"
    "累加这个频带。",
    "面内 +nu_p：信号 rho_x + i rho_y，载频 +nu_p，格点线取 k_F 为偶数。常数项是"
    "+nu_p 处的自由线，I_P 中该频带乘 0。",
    "面外 nu_v：信号 rho_z，载频 nu_v，格点线取 k_F 为奇数。常数项是面外自由模态在"
    "nu_v 处的自由线，I_V 累加本频带。",
    "面外 omega_D - nu_v：信号 rho_z，载频 omega_D - nu_v，格点线取 k_F 为奇数。常数项"
    "是该载频处的自由线，I_V 累加本频带。",
    "面外 omega_D + nu_v：信号 rho_z，载频 omega_D + nu_v，格点线取 k_F 为奇数。常数项"
    "是该载频处的自由线，I_V 累加本频带。",
    "扭转（主线）：信号 rho_x + i rho_y，载频 -omega_D，格点线取 k_F 为偶数。常数项是"
    "主线本身，代码把自由线置 0。I_T 取边带的 (A / A_main) / |f|，并把 |f| < 2e-5 的"
    "边带置零。",
    "文档对应关系：研究包文档只给三个自由线值（S46m 为 0.008、0.002、0.0002 km），没有"
    "标注频带。代码的六个频带里，扭转频带的自由线恒为 0，面内有两个频带，面外有三个"
    "频带。文档的三个值是这五个频带中的三个，研究包没有记录具体是哪三个，重算时按六个"
    "频带逐一给出幅度供对照。",
)


def write_products(
    directory: str | os.PathLike[str],
    orbit: ReferenceOrbit,
    spectrum: LongWindowSpectrum,
    *,
    kernel_path: str | os.PathLike[str] | None = None,
) -> Path:
    """把参考轨道、频谱与 manifest 写入产物目录。

    Args:
        directory: 产物目录，不存在时创建。
        orbit: 参考轨道。
        spectrum: 长窗口频谱。
        kernel_path: DE430 内核路径，给出时在 manifest 里记录文件名、字节数与校验和。

    Returns:
        manifest 文件的路径。
    """
    output = Path(directory)
    output.mkdir(parents=True, exist_ok=True)
    orbit_file = output / "reference_orbit.npz"
    np.savez_compressed(
        orbit_file,
        node_et=orbit.node_et,
        node_states=orbit.node_states,
        defects=orbit.defects,
        sample_et=orbit.sample_et,
        sample_states=orbit.sample_states,
        sample_axes=orbit.sample_axes,
        moon_relative_position=orbit.moon_relative_position,
        moon_relative_velocity=orbit.moon_relative_velocity,
        stm_rotating=orbit.stm_rotating,
        segment_symplectic_defect=orbit.segment_symplectic_defect,
    )
    spectrum_file = output / "spectrum.json"
    spectrum_file.write_text(
        json.dumps(_spectrum_payload(spectrum), ensure_ascii=False, indent=2, allow_nan=False)
        + "\n",
        encoding="utf-8",
    )
    preset = orbit.preset
    expected = float(preset.expect["omega_d"])
    distance = np.linalg.norm(orbit.moon_relative_position, axis=1) * LU
    position_km, velocity_m_s, max_defect = _defect_summary(orbit.defects)
    manifest: dict[str, Any] = {
        "schema": "e2m2e.ephem_dro_reference/1",
        "reference_orbit": preset.name,
        "window": {
            "node_et_start_s": float(orbit.node_et[0]),
            "node_et_end_s": float(orbit.node_et[-1]),
            "node_count": orbit.node_count,
            "segment_count": orbit.node_count - 1,
            "sample_interval_s": SAMPLE_DAYS * DAY_S,
            "sample_count": int(orbit.sample_et.size),
        },
        "constants": {
            "LU_km": LU,
            "TU_s": TU,
            "GM_earth_km3_s2": GM_EARTH_KM3_S2,
            "external_bodies": [
                {"name": body.name, "target": body.target, "gm_km3_s2": body.gm_km3_s2}
                for body in DE430_EXTERNAL_BODIES
            ],
            "omega_e_rad_per_tu": OMEGA_E.tolist(),
        },
        "input": {
            "x0": orbit.x0.tolist(),
            "nu_p": preset.nu_p,
            "nu_v": preset.nu_v,
            "mean_moon_distance_km": preset.mean_moon_distance_km,
        },
        "convergence": {
            "converged": orbit.converged,
            "tolerance": orbit.tolerance,
            "iterations": [asdict(entry) for entry in orbit.history],
            "max_defect": max_defect,
            "max_position_defect_km": position_km,
            "max_velocity_defect_m_s": velocity_m_s,
            "symplectic_defect": {
                "median": float(np.median(orbit.segment_symplectic_defect)),
                "max": float(np.max(orbit.segment_symplectic_defect)),
            },
            "moon_distance_km": {
                "min": float(distance.min()),
                "max": float(distance.max()),
                "mean": float(distance.mean()),
            },
        },
        "spectrum": {
            "omega_d": spectrum.omega_d,
            "expected_omega_d": expected,
            "omega_d_relative_difference": (spectrum.omega_d - expected) / expected,
            "rayleigh_rad_per_tu": spectrum.rayleigh,
            "span_tu": spectrum.span_tu,
            "sample_count": spectrum.sample_count,
            "main_line_km": spectrum.main_line_km,
            "free_lines_km": {band.name: band.free_line_km for band in spectrum.bands},
            "all_bands_resolved": all(band.resolved for band in spectrum.bands),
            "indices": {"I_P": spectrum.i_p, "I_V": spectrum.i_v, "I_T": spectrum.i_t},
            "settings": dict(spectrum.settings),
            "band_notes": list(BAND_NOTES),
        },
        "files": [_file_entry(orbit_file), _file_entry(spectrum_file)],
    }
    if kernel_path is not None:
        manifest["input"]["kernel"] = _file_entry(Path(kernel_path))
    manifest_file = output / "manifest.json"
    manifest_file.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return manifest_file


def _spectrum_payload(spectrum: LongWindowSpectrum) -> dict[str, Any]:
    """频谱产物的 JSON 内容。"""
    return {
        "omega_d": spectrum.omega_d,
        "nu_p": spectrum.nu_p,
        "nu_v": spectrum.nu_v,
        "main_line_km": spectrum.main_line_km,
        "rayleigh_rad_per_tu": spectrum.rayleigh,
        "span_tu": spectrum.span_tu,
        "sample_count": spectrum.sample_count,
        "indices": {"I_P": spectrum.i_p, "I_V": spectrum.i_v, "I_T": spectrum.i_t},
        "settings": dict(spectrum.settings),
        "band_notes": list(BAND_NOTES),
        "bands": [
            {
                "name": band.name,
                "signal": band.signal,
                "carrier": band.carrier,
                "parity": band.parity,
                "free_line_km": _finite(band.free_line_km),
                "condition": _finite(band.condition),
                "degrees_of_freedom": band.degrees_of_freedom,
                "resolved": band.resolved,
                "sample_count": band.sample_count,
                "lines": [
                    {
                        "offset": _finite(band.offsets[i]),
                        "m": int(band.m[i]),
                        "order": int(band.order[i]),
                        "k": band.k[i].tolist(),
                        "amplitude_km": _finite(band.amplitude_km[i]),
                        "coefficient_real": _finite(band.coefficient[i].real),
                        "coefficient_imag": _finite(band.coefficient[i].imag),
                    }
                    for i in range(band.offsets.size)
                ],
            }
            for band in spectrum.bands
        ],
    }


def _finite(value: float | np.floating[Any]) -> float | None:
    """转成 JSON 可写的浮点数，非有限值写成 null。"""
    number = float(value)
    return number if math.isfinite(number) else None


def _file_entry(path: Path) -> dict[str, Any]:
    """文件的名称、字节数与 SHA-256。"""
    digest = hashlib.sha256()
    size = 0
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
            size += len(block)
    return {"name": path.name, "bytes": size, "sha256": digest.hexdigest()}


def _print_spectrum(name: str, spectrum: LongWindowSpectrum) -> None:
    """按研究包的格式打印主线频率、六个频带与近共振指数。"""
    expected = float(S46M_PRESET.expect["omega_d"])
    print(
        f"{name}: omegaD {spectrum.omega_d:.10f}（预设 {expected:.10f}，"
        f"相对差 {(spectrum.omega_d - expected) / expected:.3e}），"
        f"nu_p {spectrum.nu_p:.7f}，nu_v {spectrum.nu_v:.7f}，"
        f"主线 {spectrum.main_line_km:.1f} km"
    )
    print(
        f"  拟合窗口 {spectrum.span_tu:.1f} TU，{spectrum.sample_count} 个样本，"
        f"瑞利分辨率 {spectrum.rayleigh:.3e} rad/TU"
    )
    for band in spectrum.bands:
        state = "" if band.resolved else "，未分辨，数值不可用"
        print(
            f"  {band.name:<18} 自由线 {band.free_line_km:.4g} km，条件数 {band.condition:.3g}，"
            f"{band.offsets.size} 条格点线{state}"
        )
    print(
        f"  指数：I_P {spectrum.i_p:.3f}，I_V {spectrum.i_v:.3f}，I_T {spectrum.i_t:.1f}"
        + ("" if all(band.resolved for band in spectrum.bands) else "（频带未分辨，指数不可用）")
    )


def main(argv: Sequence[str] | None = None) -> int:
    """命令行入口：构造参考轨道、测频谱、写产物，收敛且产物落盘返回 0。"""
    parser = argparse.ArgumentParser(description="星历 DRO 短弧参考轨道与长窗口频谱（#991）。")
    parser.add_argument(
        "--output",
        type=Path,
        default=_ROOT / "scripts" / "research" / "output" / "ephem_dro_s46m",
        help="产物目录",
    )
    parser.add_argument(
        "--kernel", default=None, help="DE430 内核路径，缺省取 SPICE_KERNEL_DIR 下的 de430.bsp"
    )
    parser.add_argument("--years-back", type=float, default=20.0, help="窗口向过去延伸的年数")
    parser.add_argument("--years-fwd", type=float, default=20.0, help="窗口向未来延伸的年数")
    parser.add_argument("--max-iterations", type=int, default=8, help="牛顿迭代次数上限")
    parser.add_argument(
        "--tolerance", type=float, default=DEFAULT_TOLERANCE, help="节点连续性缺陷的收敛判据"
    )
    parser.add_argument("--chunk", type=int, default=4096, help="每批向量化的段数")
    parser.add_argument("--lowpass-years", type=float, default=10.0, help="低通核长度，年")
    parser.add_argument("--decimation-days", type=float, default=30.0, help="抽样间隔，天")
    parser.add_argument("--half-width", type=float, default=3e-3, help="频带半宽，rad/TU")
    parser.add_argument("--max-order", type=int, default=14, help="格点线阶数上限")
    args = parser.parse_args(argv)

    kernel = Path(args.kernel) if args.kernel is not None else default_de430_path()
    ephemeris = De430Ephemeris.from_file(kernel)
    orbit = build_reference_orbit(
        S46M_PRESET,
        ephemeris=ephemeris,
        years_back=args.years_back,
        years_fwd=args.years_fwd,
        max_iterations=args.max_iterations,
        tolerance=args.tolerance,
        chunk=args.chunk,
        report=print,
    )
    spectrum = measure_spectrum(
        orbit,
        half_width=args.half_width,
        max_order=args.max_order,
        lowpass_years=args.lowpass_years,
        decimation_days=args.decimation_days,
    )
    _print_spectrum(orbit.preset.name, spectrum)
    manifest = write_products(args.output, orbit, spectrum, kernel_path=kernel)
    print(f"产物已写入 {manifest.parent}")
    return 0 if orbit.converged else 1


if __name__ == "__main__":
    raise SystemExit(main())
