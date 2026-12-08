#!/usr/bin/env python
"""星历 DRO 参考轨道与长窗口频谱（#991，#996）。

研究包 ``dro_ephem_model_20261206`` 的 ``pipeline/dm_presets``、
``substitute/dm_ms_orbit``、``substitute/dm_ms_extend``、``substitute/dm_lw_spectrum``
与 ``analysis/dm_naff`` 按 Python 重写，数值内核沿用
:mod:`scripts.research.ephem_dro_kernel`（#990）。

参考轨道
--------

节点每 2 天一个，ET = (2m - 0.5) 天。ET = -0.5 天的节点固定为初值后退 0.5 天的
状态，其余节点由连续性缺陷 ``d_j = F_j(x_j) - x_{j+1}`` 的牛顿迭代向外修正，即
锚定打靶。前向扫掠取 ``dX_{j+1} = Phi_j dX_j + d_j``，后向扫掠取
``dX_j = -J Phi_j^T J (dX_{j+1} - d_j)``。初值猜测由独立的变步长积分器（DOP853，
单一双精度历元）给出。各段用宏步 0.125 天、子步序列 2/4/6/8/10 的 GBS 积分。末一遍
保留各段 0.5、1、1.5、2 天处的状态与 STM，并换到月心旋转系 ``C = [e_x e_y e_z]``。

研究包 ``dm_ms_extend`` 的注释记录，窗口超过约 ±300 年时一次性锚定打靶不再收敛：
变步长积分器的猜测沿迹漂移上千公里，线性化修正发散。:func:`extend_reference_orbit`
按它的做法分块推进，每块 10 年，以已有解的一端为锚定节点，块内猜测、批量积分、牛顿
修正到舍入水平，两个方向都推进完后在整个窗口上再做一次锚定打靶。

运行
----

默认窗口是 ±20 年，属于重计算，默认 pytest 不跑::

    SPICE_KERNEL_DIR=kernels \\
        .venv/bin/python scripts/research/ephem_dro_reference.py \\
        --output scripts/research/output/ephem_dro_s46m

扩展到 ±140 年并重测频谱（#996）::

    SPICE_KERNEL_DIR=kernels \\
        .venv/bin/python scripts/research/ephem_dro_reference.py \\
        --extend-back 140 --extend-fwd 140 --guess fast --max-order 13 \\
        --output scripts/research/output/ephem_dro_s46m_140y

扩展到 -449 到 +600 年的全时段窗口（#998）::

    SPICE_KERNEL_DIR=kernels \\
        .venv/bin/python scripts/research/ephem_dro_reference.py \\
        --extend-back 449 --extend-fwd 600 --guess fast --max-order 14 \\
        --output scripts/research/output/ephem_dro_s46m_full

全时段窗口的瑞利分辨率比 ±140 年细约 4 倍，14 阶那一对线离主线 0.55 个瑞利分辨率，
条件数 17，±140 年上取 13 阶的理由不再成立，这里按研究包 ``dm_lw_spectrum`` 的缺省取 14。

在仓库根目录运行。``SPICE_KERNEL_DIR`` 指向含 ``de430.bsp`` 的目录，不设时取
``kernels/de430.bsp``。批量积分与初值猜测缺省用 ``min(核数, 64)`` 个进程，
``--serial`` 退回单进程，``--guess`` 选 ``strict`` 或 ``fast``。

并行与猜测设置
--------------

各段的批量积分彼此独立，初值猜测是两个方向各一条轨迹，所以 ``workers`` 大于 1 时
批量积分与猜测交给 spawn 进程池，两个方向的推进各占一个线程同时进行。并行与就地
计算按同一批划分做同样的运算，给出逐位相同的节点状态。末批只剩 1 段时并入前一批，
各段的结果不随批大小变化。块内猜测必须从上一块已收敛的末节点出发，这条链在每个
方向上仍是顺序的。

``guess`` 给出猜测的变步长积分设置。``GUESS_STRICT`` 取研究包的容差，10 年块的猜测
约 100 到 230 秒。``GUESS_FAST`` 把相对容差放宽到 1e-9，10 年块的猜测在末端偏约
75 km，约 35 秒，块内牛顿 5 遍收敛。两者收敛到同一条轨道：锚定节点逐位相同，各段
连续性都在 3e-15 以下。±140 年窗口上节点位置相差最大约 8.7e-10 LU，即 0.34 m，节点
速度相差最大约 2.3e-9 LU/TU。这是长窗口上多点打靶的固有条件数，不是某一种设置的
误差。

产物
----

产物目录含三个文件：``reference_orbit.npz``（节点状态、0.5 天采样、旋转系、旋转系
STM、缺陷与辛缺陷）、``spectrum.json``（主线频率、六个频带的自由线与格点线、近共振
指数、频带定义说明）与 ``manifest.json``（窗口、节点数、常数口径、输入初值、收敛
诊断、频谱设置与文件校验和）。分块推进的轨道在 manifest 里另记逐块推进历史、猜测
设置与进程数。

频带的可分辨性由窗口长度决定。±20 年窗口的瑞利分辨率约 3.7e-3 rad/TU，研究包的
频带半宽是 3e-3，带内格点线多于窗口能分辨的自由度，最小二乘数值秩亏。此时
``resolved`` 为 false，自由线幅度与 I_P、I_V、I_T 不是物理幅度。

±140 年窗口的拟合跨度约 2.18e4 TU，瑞利分辨率 2.9e-4 rad/TU，六个频带按自由度判据
全部 resolved。阶数上限取研究包的 14 时，扭转频带有一对 14 阶线离主线只有 4.0e-5
rad/TU，是瑞利分辨率的 0.14 倍，最小二乘给它们各约 30 km 的幅度，I_T 被这一对线
支配。阶数上限取 13 时这一对线不在模型里，条件数从 95 到 5.4e3 降到 38 到 83，
I_P、I_V、I_T 与研究值同量级。±140 年的产物用 ``--max-order 13``。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import multiprocessing
import os
import sys
import time
from collections.abc import Callable, Iterator, Mapping, Sequence
from concurrent.futures import Future, ProcessPoolExecutor, ThreadPoolExecutor, wait
from contextlib import contextmanager
from dataclasses import asdict, dataclass, replace
from functools import lru_cache
from pathlib import Path
from threading import Event, Lock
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
    "BLOCK_TOLERANCE",
    "DEFAULT_TOLERANCE",
    "GUESS_FAST",
    "GUESS_STRICT",
    "LINE_MERGE_TOLERANCE",
    "OMEGA_E",
    "S46M_PRESET",
    "SAMPLES_PER_SEGMENT",
    "SYMPLECTIC_J",
    "YEAR_DAYS",
    "BandFit",
    "BlockExtension",
    "ExtensionHistory",
    "GuessSettings",
    "LatticeLines",
    "LongWindowSpectrum",
    "NaffResult",
    "NewtonIteration",
    "ReferenceOrbit",
    "ReferenceOrbitPreset",
    "SpectrumBand",
    "build_reference_orbit",
    "danger_indices",
    "extend_reference_orbit",
    "fit_band_lines",
    "lattice_lines",
    "main",
    "measure_spectrum",
    "naff",
    "rotating_axes",
    "to_rotating",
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
#: 分块推进的块内收敛判据，研究包 ``substitute/dm_ms_extend.m`` 的取值。
BLOCK_TOLERANCE = 3e-15
#: 格点频率 m*omega_D + k.omega_E 的四个外频（l、l'、D、F 的平均变率），rad/TU。
#: 取自研究包 ``core/dm_constants.m``。
OMEGA_E = np.array([0.99154828857, 0.07480066375, 0.92519871658, 1.00402177967])
#: 偏移相差不超过此值的格点线合并为一条，rad/TU。
LINE_MERGE_TOLERANCE = 2e-6
#: 命令行缺省的进程数上限。批量积分的任务数决定并行度，再多的进程只会增加启动开销。
MAX_WORKERS = 64


@dataclass(frozen=True)
class GuessSettings:
    """变步长初值猜测的设置。

    Attributes:
        rtol: 相对容差。
        atol: 绝对容差。
        max_step: 最大步长，TU。
    """

    rtol: float
    atol: float
    max_step: float


#: 研究包 ``substitute/dm_ms_extend.m`` 的猜测设置：10 年块的猜测在末端偏约 0.03 km，
#: 单块约 100 到 230 秒。
GUESS_STRICT = GuessSettings(rtol=2.3e-14, atol=1e-16, max_step=0.05)
#: 放宽容差后的猜测设置：10 年块的猜测在末端偏约 75 km，单块约 35 秒，块内牛顿 5 遍
#: 收敛到 3e-15 以下。收敛后的轨道在 ±140 年窗口上与严格设置的节点位置相差最大约
#: 8.7e-10 LU，节点速度相差最大约 2.3e-9 LU/TU。
GUESS_FAST = GuessSettings(rtol=1e-9, atol=1e-13, max_step=0.5)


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


@dataclass(frozen=True)
class BlockExtension:
    """分块推进中一块的诊断量。

    Attributes:
        direction: 推进方向，1 向未来，-1 向过去。
        block: 该方向上的块序号，从 1 起，链式推进时接着已有块编号。
        start_index: 块内锚定节点（已有解的一端）在目标网格上的下标。
        end_index: 本块推进到的节点下标。
        end_et_s: 本块末节点的历元，s。
        iterations: 牛顿迭代的遍数。每遍先复核缺陷，未达标且未到上限时施加一次修正。
        max_defect: 末一遍的块内节点连续性缺陷的最大值。
        tolerance: 块内节点连续性缺陷的收敛判据。
        converged: 末一遍的最大缺陷是否低于块内判据。
        guess: 块内初值猜测的变步长积分设置。
        workers: 本块使用的进程数，1 表示不建进程池。
        seconds: 本块耗时，s。
    """

    direction: int
    block: int
    start_index: int
    end_index: int
    end_et_s: float
    iterations: int
    max_defect: float
    tolerance: float
    converged: bool
    guess: GuessSettings
    workers: int
    seconds: float


@dataclass(frozen=True)
class ExtensionHistory:
    """分块推进的设置与逐块诊断。

    Attributes:
        years_back: 目标窗口向过去延伸的年数。
        years_fwd: 目标窗口向未来延伸的年数。
        block_years: 末一次调用的每块年数。
        blocks: 逐块诊断，先向未来推进，后向过去推进。链式推进时保留此前的块。
    """

    years_back: float
    years_fwd: float
    block_years: float
    blocks: tuple[BlockExtension, ...]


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
        extension: 分块推进的设置与逐块诊断。一次性构造的轨道为 None。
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
    extension: ExtensionHistory | None = None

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
    workers: int = 1,
    guess: GuessSettings = GUESS_STRICT,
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
        chunk: 每批向量化的段数，控制内存，须不小于 2。
        workers: 批量积分与初值猜测使用的进程数，1 表示不建进程池。
        guess: 初值猜测的变步长积分设置。
        report: 进度回调，接收一行文本。

    Returns:
        节点状态、0.5 天采样、旋转系 STM、缺陷历史与诊断量。
    """
    if years_back < 0.0 or years_fwd < 0.0:
        raise ValueError("窗口年数不能为负。")
    if max_iterations < 1 or chunk < 2 or workers < 1 or not tolerance > 0.0:
        raise ValueError("迭代次数与进程数须为正，分批段数须不小于 2，收敛判据须为正。")
    ephemeris = De430Ephemeris.from_file(default_de430_path()) if ephemeris is None else ephemeris
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    log = report if report is not None else (lambda _message: None)
    x0 = np.asarray(preset.x0, dtype=float).reshape(6)
    node_index = _node_index(years_back, years_fwd)
    node_et = _node_et(node_index)
    anchor = int(np.flatnonzero(node_index == 0)[0])
    log(
        f"{preset.name}：{node_et.size} 个节点，"
        f"{node_et[0] / DAY_S / YEAR_DAYS:.1f} 到 {node_et[-1] / DAY_S / YEAR_DAYS:.1f} 年"
    )

    with _segment_pool(ephemeris, workers) as pool:
        started = time.perf_counter()
        anchor_state = integrator.integrate(x0, 0.0, -0.5 * DAY_S / TU)[0][0]
        states = _initial_guess(integrator, x0, node_et, anchor, guess=guess, log=log, pool=pool)
        states[anchor] = anchor_state
        log(f"初值猜测完成，{time.perf_counter() - started:.0f} s")

        states, history = _anchored_newton(
            integrator,
            node_et,
            states,
            anchor,
            max_iterations=max_iterations,
            tolerance=tolerance,
            chunk=chunk,
            log=log,
            pool=pool,
        )
        return _finalize(
            integrator,
            ephemeris,
            preset,
            x0,
            node_et,
            states,
            anchor,
            history,
            tolerance,
            chunk,
            log,
            pool=pool,
        )


def extend_reference_orbit(
    orbit: ReferenceOrbit,
    *,
    ephemeris: De430Ephemeris | None = None,
    years_back: float = 140.0,
    years_fwd: float = 140.0,
    block_years: float = 10.0,
    max_iterations: int = 8,
    block_tolerance: float = BLOCK_TOLERANCE,
    tolerance: float = DEFAULT_TOLERANCE,
    chunk: int = 4096,
    workers: int = 1,
    guess: GuessSettings = GUESS_STRICT,
    report: Callable[[str], None] | None = None,
) -> ReferenceOrbit:
    """把已有参考轨道按块向外推进到 ``-years_back`` 到 ``+years_fwd`` 年的窗口。

    研究包 ``substitute/dm_ms_extend`` 的做法：每块 ``block_years`` 年，以已有解的
    一端为锚定节点，由变步长积分器给出块内其余节点的猜测，再用批量 GBS 积分与牛顿
    修正把块内节点连续性压到 ``block_tolerance``。先向未来推进，再向过去推进。两个
    方向都推进完后，在整个窗口上做一次锚定打靶，把节点连续性压到 ``tolerance``。

    给出 ``workers`` 大于 1 时，批量积分与猜测交给进程池，两个方向的推进各占一个
    线程同时进行。两种调度给出同一组节点状态。

    Args:
        orbit: 已有参考轨道，节点须连续且落在 2 天节点网格上。
        ephemeris: DE430 星历，缺省按 ``SPICE_KERNEL_DIR`` 打开。
        years_back: 目标窗口向过去延伸的年数，须不小于已有轨道的窗口。
        years_fwd: 目标窗口向未来延伸的年数，须不小于已有轨道的窗口。
        block_years: 每块的年数。
        max_iterations: 块内与全时段牛顿迭代的次数上限。
        block_tolerance: 块内节点连续性缺陷的收敛判据。
        tolerance: 全时段节点连续性缺陷的收敛判据。
        chunk: 每批向量化的段数，控制内存，须不小于 2。
        workers: 批量积分与初值猜测使用的进程数，1 表示不建进程池。
        guess: 块内初值猜测的变步长积分设置。
        report: 进度回调，接收一行文本。

    Returns:
        扩展后的参考轨道，``extension`` 记录逐块推进的诊断量。输入轨道没有推进历史且
        窗口没有变化时为 None。
    """
    if years_back < 0.0 or years_fwd < 0.0 or not block_years > 0.0:
        raise ValueError("窗口年数不能为负，分块年数须为正。")
    if (
        max_iterations < 1
        or chunk < 2
        or workers < 1
        or not block_tolerance > 0.0
        or not tolerance > 0.0
    ):
        raise ValueError("迭代次数与进程数须为正，分批段数须不小于 2，收敛判据须为正。")
    ephemeris = De430Ephemeris.from_file(default_de430_path()) if ephemeris is None else ephemeris
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    log = report if report is not None else (lambda _message: None)

    node_et = _node_et(_node_index(years_back, years_fwd))
    known = np.searchsorted(node_et, orbit.node_et)
    if (
        known.size == 0
        or known[-1] >= node_et.size
        or not np.array_equal(node_et[known], orbit.node_et)
    ):
        raise ValueError("已有轨道的节点须落在 2 天节点网格上，且不超出目标窗口。")
    if np.any(np.diff(known) != 1):
        raise ValueError("已有轨道的节点须连续。")
    anchor = int(known[orbit.anchor_index])
    states = np.zeros((node_et.size, 6))
    states[known] = orbit.node_states
    log(
        f"{orbit.preset.name}：{orbit.node_count} 个已有节点推进到 {node_et.size} 个节点，"
        f"{node_et[0] / DAY_S / YEAR_DAYS:.1f} 到 {node_et[-1] / DAY_S / YEAR_DAYS:.1f} 年"
    )

    block_nodes = max(1, _round_half_up(block_years * YEAR_DAYS / 2.0))
    earlier = orbit.extension.blocks if orbit.extension is not None else ()
    shift = int(known[0])
    with _segment_pool(ephemeris, workers) as pool:
        blocks = _march_blocks(
            integrator,
            node_et,
            states,
            first_indices=(int(known[-1]), int(known[0])),
            first_blocks=(
                sum(1 for block in earlier if block.direction == 1),
                sum(1 for block in earlier if block.direction == -1),
            ),
            block_nodes=block_nodes,
            max_iterations=max_iterations,
            block_tolerance=block_tolerance,
            chunk=chunk,
            guess=guess,
            workers=workers,
            log=log,
            pool=pool,
        )

        states, history = _anchored_newton(
            integrator,
            node_et,
            states,
            anchor,
            max_iterations=max_iterations,
            tolerance=tolerance,
            chunk=chunk,
            log=log,
            pool=pool,
        )
        extension = (
            ExtensionHistory(
                years_back=years_back,
                years_fwd=years_fwd,
                block_years=block_years,
                blocks=(
                    *(
                        replace(
                            block,
                            start_index=block.start_index + shift,
                            end_index=block.end_index + shift,
                        )
                        for block in earlier
                    ),
                    *blocks,
                ),
            )
            if blocks or earlier
            else None
        )
        return _finalize(
            integrator,
            ephemeris,
            orbit.preset,
            orbit.x0,
            node_et,
            states,
            anchor,
            history,
            tolerance,
            chunk,
            log,
            pool=pool,
            extension=extension,
        )


def _march_blocks(
    integrator: BatchIntegrator,
    node_et: np.ndarray,
    states: np.ndarray,
    *,
    first_indices: tuple[int, int],
    first_blocks: tuple[int, int],
    block_nodes: int,
    max_iterations: int,
    block_tolerance: float,
    chunk: int,
    guess: GuessSettings,
    workers: int,
    log: Callable[[str], None],
    pool: _SegmentPool | None,
) -> list[BlockExtension]:
    """两个方向的分块推进，先向未来后向过去。有进程池时两个方向各占一个线程同时进行。

    一个方向失败时置位停止标志，另一个方向在下一块开始前停下，不再把剩余的块算完。
    两个方向都失败时两个异常都记进日志，先抛出的那个向上传播。
    """
    guard = Lock()
    stop = Event()

    def serial_log(message: str) -> None:
        """两个方向的进度行不交错。"""
        with guard:
            log(message)

    def march(direction: int, first_index: int, first_block: int) -> list[BlockExtension]:
        try:
            return _march_direction(
                direction,
                first_index,
                first_block,
                integrator,
                node_et,
                states,
                block_nodes,
                max_iterations,
                block_tolerance,
                chunk,
                guess,
                workers,
                serial_log,
                pool,
                stop,
            )
        except BaseException:
            stop.set()
            raise

    directions = (
        (1, first_indices[0], first_blocks[0]),
        (-1, first_indices[1], first_blocks[1]),
    )
    if pool is None:
        return [
            block
            for direction, first_index, first_block in directions
            for block in march(direction, first_index, first_block)
        ]
    with ThreadPoolExecutor(max_workers=len(directions)) as threads:
        futures = [
            threads.submit(march, direction, first_index, first_block)
            for direction, first_index, first_block in directions
        ]
        try:
            return [block for blocks in _gather(futures, log) for block in blocks]
        except BaseException:
            stop.set()
            raise


def _gather(futures: Sequence[Future[Any]], log: Callable[[str], None]) -> list[Any]:
    """等全部未来对象结束并取回结果。多个失败时都记进日志，抛出先抛出的那个。"""
    wait(futures)
    results: list[Any] = []
    failure: BaseException | None = None
    for future in futures:
        try:
            results.append(future.result())
        except BaseException as error:
            if failure is None:
                failure = error
            else:
                log(f"另一个任务也失败：{error!r}")
    if failure is not None:
        raise failure
    return results


def _march_direction(
    direction: int,
    first_index: int,
    first_block: int,
    integrator: BatchIntegrator,
    node_et: np.ndarray,
    states: np.ndarray,
    block_nodes: int,
    max_iterations: int,
    block_tolerance: float,
    chunk: int,
    guess: GuessSettings,
    workers: int,
    log: Callable[[str], None],
    pool: _SegmentPool | None,
    stop: Event,
) -> list[BlockExtension]:
    """一个方向的分块推进：逐块给猜测、批量积分、牛顿修正到块内判据。

    块内锚定节点是上一块已收敛的末节点，块内其余节点由变步长积分器给猜测。两个
    方向写的节点区间互不重叠，可以同时进行。``stop`` 置位后不再开始新的块。

    Args:
        direction: 推进方向，1 向未来，-1 向过去。
        first_index: 已有解一端的节点下标，第一块的锚定节点。
        first_block: 第一块的序号，链式推进时接着已有块编号。
        integrator: 批量积分器，就地计算时使用。
        node_et: 目标网格的节点历元，s。
        states: 节点状态，就地更新本方向的节点。
        block_nodes: 每块的节点数。
        max_iterations: 块内牛顿迭代的次数上限。
        block_tolerance: 块内节点连续性缺陷的收敛判据。
        chunk: 每批向量化的段数，控制内存，须不小于 2。
        guess: 块内初值猜测的变步长积分设置。
        workers: 本方向各块使用的进程数，记入诊断量。
        log: 进度回调，接收一行文本。
        pool: 进程池，None 时就地计算。
        stop: 停止标志，另一方向失败或主线程被中断时置位。

    Returns:
        本方向各块的诊断量。
    """
    node_t = node_et / TU
    last_index = node_et.size - 1 if direction > 0 else 0
    j = first_index
    block = first_block
    blocks: list[BlockExtension] = []
    while j != last_index and not stop.is_set():
        block += 1
        started = time.perf_counter()
        last = (
            min(last_index, j + block_nodes) if direction > 0 else max(last_index, j - block_nodes)
        )
        index = np.arange(j, last + 1) if direction > 0 else np.arange(j, last - 1, -1)
        order = np.sort(index)
        states[index[1:]] = _submit_guess(
            integrator, node_t[j], states[j], node_t[index[1:]], guess=guess, pool=pool
        ).result()
        iterations = 0
        while True:
            iterations += 1
            end_states, stm, _samples, _sample_stm = _segment_pass(
                integrator, node_et[order[:-1]], states[order[:-1]], chunk=chunk, pool=pool
            )
            defects = end_states - states[order[1:]]
            max_defect = float(np.max(np.linalg.norm(defects, axis=1)))
            if max_defect < block_tolerance or iterations == max_iterations:
                break
            states[order] += _anchored_correction(
                stm, defects, 0 if direction > 0 else order.size - 1
            )
        blocks.append(
            BlockExtension(
                direction=direction,
                block=block,
                start_index=j,
                end_index=last,
                end_et_s=float(node_et[last]),
                iterations=iterations,
                max_defect=max_defect,
                tolerance=block_tolerance,
                converged=max_defect < block_tolerance,
                guess=guess,
                workers=workers,
                seconds=time.perf_counter() - started,
            )
        )
        log(
            f"方向 {direction:+d} 第 {block} 块：节点到 "
            f"{node_et[last] / DAY_S / YEAR_DAYS:+.1f} 年，{iterations} 遍牛顿，"
            f"最大缺陷 {max_defect:.2e}，{blocks[-1].seconds:.0f} s"
        )
        j = last
    return blocks


def _node_index(years_back: float, years_fwd: float) -> np.ndarray:
    """窗口内的节点序号 m，ET = (2m - 0.5) 天，序号 0 是锚定节点。"""
    return np.arange(
        -math.floor(years_back * YEAR_DAYS / 2.0), math.floor(years_fwd * YEAR_DAYS / 2.0) + 2
    )


def _node_et(node_index: np.ndarray) -> np.ndarray:
    """节点序号对应的历元，s。分块推进按历元逐位匹配已有节点，两处须用同一公式。"""
    return (2 * node_index - 0.5) * DAY_S


#: 进程池里每个进程的批量积分器，由初始化函数按内核路径建立。
_WORKER_INTEGRATOR: BatchIntegrator | None = None


def _init_worker(kernel_path: str) -> None:
    """进程池初始化：按内核路径建立本进程的批量积分器。"""
    global _WORKER_INTEGRATOR
    ephemeris = De430Ephemeris.from_file(kernel_path)
    _WORKER_INTEGRATOR = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)


def _worker_segments(
    task: tuple[np.ndarray, np.ndarray, Sequence[int] | None],
) -> tuple[np.ndarray, np.ndarray, np.ndarray | None, np.ndarray | None]:
    """进程池任务：一批节点段的批量积分，带 STM。"""
    node_et, states, keep = task
    assert _WORKER_INTEGRATOR is not None
    return _integrate_batch(_WORKER_INTEGRATOR, node_et, states, keep)


def _worker_guess(task: tuple[float, np.ndarray, np.ndarray, GuessSettings]) -> np.ndarray:
    """进程池任务：变步长积分器给出一段节点的状态猜测。"""
    t0, x0, target, guess = task
    assert _WORKER_INTEGRATOR is not None
    return _variable_step_guess(_WORKER_INTEGRATOR, t0, x0, target, guess=guess)


class _SegmentPool:
    """按段批量积分与变步长猜测的进程池。

    子进程用 spawn 启动，各自从内核路径打开星历，只做纯计算。父进程负责扫掠修正与
    拼装，所以两个方向的推进线程可以同时往池里提交任务。
    """

    def __init__(self, ephemeris: De430Ephemeris, workers: int) -> None:
        self._executor = ProcessPoolExecutor(
            max_workers=workers,
            mp_context=multiprocessing.get_context("spawn"),
            initializer=_init_worker,
            initargs=(str(ephemeris.path),),
        )

    def integrate_segments(
        self,
        node_et: np.ndarray,
        states: np.ndarray,
        bounds: Sequence[tuple[int, int]],
        keep: Sequence[int] | None,
    ) -> list[tuple[np.ndarray, np.ndarray, np.ndarray | None, np.ndarray | None]]:
        """按 ``bounds`` 给出的段区间分批积分，按原顺序返回各批结果。"""
        tasks = [(node_et[start:stop], states[start:stop], keep) for start, stop in bounds]
        return list(self._executor.map(_worker_segments, tasks))

    def submit_guess(
        self, t0: float, x0: np.ndarray, target: np.ndarray, guess: GuessSettings
    ) -> Future[np.ndarray]:
        """提交一次变步长猜测。"""
        return self._executor.submit(_worker_guess, (t0, x0, target, guess))

    def close(self) -> None:
        """关闭进程池，丢弃还没开始的排队任务。"""
        self._executor.shutdown(wait=True, cancel_futures=True)


@contextmanager
def _segment_pool(ephemeris: De430Ephemeris, workers: int) -> Iterator[_SegmentPool | None]:
    """按段批量积分与猜测的进程池。``workers`` 不超过 1 时不建池，调用方就地计算。"""
    if workers <= 1:
        yield None
        return
    pool = _SegmentPool(ephemeris, workers)
    try:
        yield pool
    finally:
        pool.close()


def _anchored_newton(
    integrator: BatchIntegrator,
    node_et: np.ndarray,
    states: np.ndarray,
    anchor: int,
    *,
    max_iterations: int,
    tolerance: float,
    chunk: int,
    log: Callable[[str], None],
    pool: _SegmentPool | None = None,
) -> tuple[np.ndarray, list[NewtonIteration]]:
    """锚定节点不动的牛顿迭代，把全窗口的节点连续性缺陷压到判据以下。

    每遍对全部节点段做一次批量积分，由缺陷与 STM 解出各节点的修正。缺陷已低于
    判据时不再修正，节点状态逐位保持。
    """
    history: list[NewtonIteration] = []
    for iteration in range(1, max_iterations + 1):
        started = time.perf_counter()
        end_states, stm, _samples, _sample_stm = _segment_pass(
            integrator, node_et[:-1], states[:-1], chunk=chunk, pool=pool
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
    return states, history


def _finalize(
    integrator: BatchIntegrator,
    ephemeris: De430Ephemeris,
    preset: ReferenceOrbitPreset,
    x0: np.ndarray,
    node_et: np.ndarray,
    states: np.ndarray,
    anchor: int,
    history: list[NewtonIteration],
    tolerance: float,
    chunk: int,
    log: Callable[[str], None],
    pool: _SegmentPool | None = None,
    extension: ExtensionHistory | None = None,
) -> ReferenceOrbit:
    """末一遍保留段内采样与旋转系 STM，组装参考轨道。"""
    started = time.perf_counter()
    keep = tuple(SAMPLES_PER_SEGMENT * (k + 1) for k in range(SAMPLES_PER_SEGMENT))
    end_states, end_stm, samples, sample_stm = _segment_pass(
        integrator, node_et[:-1], states[:-1], chunk=chunk, keep=keep, pool=pool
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
    axes = rotating_axes(moon.positions[:, 0], moon.velocities[:, 0])
    segment_axes = axes[1:].reshape(segments, SAMPLES_PER_SEGMENT, 3, 3)
    node_axes = axes[::SAMPLES_PER_SEGMENT][:segments, None]
    stm_rotating = to_rotating(sample_stm.transpose(1, 0, 2, 3), segment_axes, node_axes)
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
        extension=extension,
    )


def _initial_guess(
    integrator: BatchIntegrator,
    x0: np.ndarray,
    node_et: np.ndarray,
    anchor: int,
    *,
    guess: GuessSettings,
    log: Callable[[str], None],
    pool: _SegmentPool | None,
) -> np.ndarray:
    """独立变步长积分器从 ET 0 初值积分到各节点，给出牛顿迭代的起点。

    锚定节点两侧各一条轨迹。有进程池时两条同时积分。
    """
    node_t = node_et / TU
    states = np.empty((node_et.size, 6))
    states[anchor] = x0
    halves = [
        list(indices)
        for indices in (range(anchor + 1, node_et.size), range(anchor - 1, -1, -1))
        if len(indices)
    ]
    futures = [
        _submit_guess(integrator, 0.0, x0, node_t[indices], guess=guess, pool=pool)
        for indices in halves
    ]
    for indices, result in zip(halves, _gather(futures, log), strict=True):
        states[indices] = result
    return states


def _submit_guess(
    integrator: BatchIntegrator,
    t0: float,
    x0: np.ndarray,
    target: np.ndarray,
    *,
    guess: GuessSettings,
    pool: _SegmentPool | None,
) -> Future[np.ndarray]:
    """提交一次变步长猜测：给出进程池时在池里算，否则就地算完。"""
    if pool is not None:
        return pool.submit_guess(t0, x0, target, guess)
    future: Future[np.ndarray] = Future()
    future.set_result(_variable_step_guess(integrator, t0, x0, target, guess=guess))
    return future


def _variable_step_guess(
    integrator: BatchIntegrator,
    t0: float,
    x0: np.ndarray,
    target: np.ndarray,
    *,
    guess: GuessSettings,
) -> np.ndarray:
    """独立变步长积分器从 ``t0`` 的状态积分到 ``target`` 的各时刻。

    研究包用 ode113 给出猜测，这里用 DOP853，在单一双精度历元下求右端。``target``
    须单调且与 ``t0`` 同向。

    Args:
        integrator: 提供单一双精度历元右端的批量积分器。
        t0: 起始时刻，TU。
        x0: 起始状态，形状 ``(6,)``。
        target: 目标时刻，TU，形状 ``(K,)``。
        guess: 相对容差、绝对容差与最大步长。

    Returns:
        各目标时刻的状态，形状 ``(K, 6)``。
    """
    options: dict[str, Any] = {
        "method": "DOP853",
        "rtol": guess.rtol,
        "atol": guess.atol,
        "max_step": guess.max_step,
    }

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        return integrator.rhs_at(t, y[None, :])[0]

    solution = solve_ivp(rhs, (t0, float(target[-1])), x0, t_eval=target, **options)
    if not solution.success:
        raise RuntimeError(f"初值猜测的变步长积分未收敛：{solution.message}")
    return solution.y.T


def _segment_pass(
    integrator: BatchIntegrator,
    node_et: np.ndarray,
    states: np.ndarray,
    *,
    chunk: int,
    keep: Sequence[int] | None = None,
    pool: _SegmentPool | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray | None, np.ndarray | None]:
    """各段从自己的节点历元积分到段末，按 ``chunk`` 分批以限制内存。

    给出进程池时各批分给进程并行。两条路径的批划分相同，各批在子进程里做的是与
    就地计算相同的运算，所以并行与就地计算给出逐位相同的数组。
    """
    count = node_et.size
    bounds = _batch_bounds(count, chunk)
    if pool is None:
        results = [
            _integrate_batch(integrator, node_et[start:stop], states[start:stop], keep)
            for start, stop in bounds
        ]
    else:
        results = pool.integrate_segments(node_et, states, bounds, keep)
    end_states = np.empty((count, 6))
    end_stm = np.empty((count, 6, 6))
    samples = None if keep is None else np.empty((len(keep), count, 6))
    sample_stm = None if keep is None else np.empty((len(keep), count, 6, 6))
    for (start, stop), (batch_states, batch_stm, batch_samples, batch_sample_stm) in zip(
        bounds, results, strict=True
    ):
        end_states[start:stop] = batch_states
        end_stm[start:stop] = batch_stm
        if samples is not None and sample_stm is not None:
            samples[:, start:stop] = batch_samples
            sample_stm[:, start:stop] = batch_sample_stm
    return end_states, end_stm, samples, sample_stm


def _integrate_batch(
    integrator: BatchIntegrator,
    node_et: np.ndarray,
    states: np.ndarray,
    keep: Sequence[int] | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray | None, np.ndarray | None]:
    """一批节点段的批量积分，带 STM。"""
    result = integrator.integrate_segments(node_et, states, with_stm=True, keep=keep)
    assert result.stm is not None
    return result.states, result.stm, result.samples, result.sample_stm


def _batch_bounds(count: int, chunk: int) -> list[tuple[int, int]]:
    """按 ``chunk`` 段分批的区间。末批只剩 1 段时并入前一批。

    单段批的势能 Hessian 沿天体轴求和时走另一条归约路径，STM 与多段批相差一个 ulp
    量级，并入前一批后各段的结果不再随批大小变化。
    """
    bounds = [(start, min(start + chunk, count)) for start in range(0, count, chunk)]
    if len(bounds) > 1 and bounds[-1][1] - bounds[-1][0] == 1:
        bounds[-2] = (bounds[-2][0], bounds[-1][1])
        bounds.pop()
    return bounds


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


def rotating_axes(position: np.ndarray, velocity: np.ndarray) -> np.ndarray:
    """月球地心状态给出的旋转系 ``C = [e_x e_y e_z]``，形状 ``(N, 3, 3)``。

    ``e_x`` 沿地月连线，``e_z`` 沿月球轨道面法向，``e_y`` 在轨道面内。
    """
    ex = position / np.linalg.norm(position, axis=1, keepdims=True)
    normal = np.cross(position, velocity)
    ez = normal / np.linalg.norm(normal, axis=1, keepdims=True)
    ey = np.cross(ez, ex)
    return np.stack([ex, ey, ez], axis=-1)


def to_rotating(phi: np.ndarray, axes_end: np.ndarray, axes_start: np.ndarray) -> np.ndarray:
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
        rayleigh: 频带拟合窗口的瑞利分辨率 ``2 pi / span``，rad/TU。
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
    rayleigh: float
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
                rayleigh=2.0 * np.pi / fit.span,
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
        "schema": "e2m2e.ephem_dro_reference/3",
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
            "bands": [
                {
                    "name": band.name,
                    "free_line_km": band.free_line_km,
                    "rayleigh_rad_per_tu": band.rayleigh,
                    "condition": band.condition,
                    "resolved": band.resolved,
                }
                for band in spectrum.bands
            ],
            "all_bands_resolved": all(band.resolved for band in spectrum.bands),
            "indices": {"I_P": spectrum.i_p, "I_V": spectrum.i_v, "I_T": spectrum.i_t},
            "settings": dict(spectrum.settings),
            "band_notes": list(BAND_NOTES),
        },
        "files": [_file_entry(orbit_file), _file_entry(spectrum_file)],
    }
    if orbit.extension is not None:
        blocks = orbit.extension.blocks
        manifest["extension"] = {
            "years_back": orbit.extension.years_back,
            "years_fwd": orbit.extension.years_fwd,
            "block_years": orbit.extension.block_years,
            "block_count": len(blocks),
            "all_blocks_converged": all(block.converged for block in blocks),
            "blocks": [asdict(block) for block in blocks],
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
                "rayleigh_rad_per_tu": _finite(band.rayleigh),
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
        if band.offsets.size and float(np.min(np.abs(band.offsets))) < band.rayleigh:
            closest = float(np.min(np.abs(band.offsets)))
            state += f"，最近格点线离载频 {closest / band.rayleigh:.2f} 个瑞利分辨率"
        print(
            f"  {band.name:<18} 自由线 {band.free_line_km:.4g} km，条件数 {band.condition:.3g}，"
            f"{band.offsets.size} 条格点线{state}"
        )
    print(
        f"  指数：I_P {spectrum.i_p:.3f}，I_V {spectrum.i_v:.3f}，I_T {spectrum.i_t:.1f}"
        + ("" if all(band.resolved for band in spectrum.bands) else "（频带未分辨，指数不可用）")
    )


def main(argv: Sequence[str] | None = None) -> int:
    """命令行入口：构造参考轨道、按需分块推进、测频谱、写产物，收敛且产物落盘返回 0。"""
    parser = argparse.ArgumentParser(description="星历 DRO 参考轨道与长窗口频谱（#991，#996）。")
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
    parser.add_argument(
        "--extend-back",
        type=float,
        default=None,
        help="按块推进到的窗口向过去延伸的年数，须与 --extend-fwd 同时给出，缺省不推进",
    )
    parser.add_argument(
        "--extend-fwd",
        type=float,
        default=None,
        help="按块推进到的窗口向未来延伸的年数，须与 --extend-back 同时给出，缺省不推进",
    )
    parser.add_argument("--block-years", type=float, default=10.0, help="分块推进的每块年数")
    parser.add_argument("--max-iterations", type=int, default=8, help="牛顿迭代次数上限")
    parser.add_argument(
        "--tolerance", type=float, default=DEFAULT_TOLERANCE, help="节点连续性缺陷的收敛判据"
    )
    parser.add_argument(
        "--chunk", type=int, default=512, help="每批向量化的段数，也是进程池并行的任务粒度"
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=min(os.cpu_count() or 1, MAX_WORKERS),
        help="批量积分与初值猜测使用的进程数，须为正",
    )
    parser.add_argument("--serial", action="store_true", help="不建进程池，等价于 --workers 1")
    parser.add_argument(
        "--guess",
        choices=("strict", "fast"),
        default="strict",
        help="初值猜测的变步长积分设置：strict 取研究包容差，fast 放宽到 1e-9",
    )
    parser.add_argument("--lowpass-years", type=float, default=10.0, help="低通核长度，年")
    parser.add_argument("--decimation-days", type=float, default=30.0, help="抽样间隔，天")
    parser.add_argument("--half-width", type=float, default=3e-3, help="频带半宽，rad/TU")
    parser.add_argument(
        "--max-order",
        type=int,
        default=None,
        help="格点线阶数上限，缺省 14，分块推进时缺省 13。±140 年窗口上 14 阶的一对线离主线过近",
    )
    args = parser.parse_args(argv)
    if (args.extend_back is None) != (args.extend_fwd is None):
        parser.error("--extend-back 与 --extend-fwd 须同时给出。")

    kernel = Path(args.kernel) if args.kernel is not None else default_de430_path()
    ephemeris = De430Ephemeris.from_file(kernel)
    workers = 1 if args.serial else args.workers
    guess = GUESS_STRICT if args.guess == "strict" else GUESS_FAST
    orbit = build_reference_orbit(
        S46M_PRESET,
        ephemeris=ephemeris,
        years_back=args.years_back,
        years_fwd=args.years_fwd,
        max_iterations=args.max_iterations,
        tolerance=args.tolerance,
        chunk=args.chunk,
        workers=workers,
        guess=guess,
        report=print,
    )
    extending = args.extend_back is not None
    if extending:
        orbit = extend_reference_orbit(
            orbit,
            ephemeris=ephemeris,
            years_back=args.extend_back,
            years_fwd=args.extend_fwd,
            block_years=args.block_years,
            max_iterations=args.max_iterations,
            tolerance=args.tolerance,
            chunk=args.chunk,
            workers=workers,
            guess=guess,
            report=print,
        )
    max_order = args.max_order
    if max_order is None:
        max_order = 13 if extending else 14
    spectrum = measure_spectrum(
        orbit,
        half_width=args.half_width,
        max_order=max_order,
        lowpass_years=args.lowpass_years,
        decimation_days=args.decimation_days,
    )
    _print_spectrum(orbit.preset.name, spectrum)
    manifest = write_products(args.output, orbit, spectrum, kernel_path=kernel)
    print(f"产物已写入 {manifest.parent}")
    return 0 if orbit.converged else 1


if __name__ == "__main__":
    raise SystemExit(main())
