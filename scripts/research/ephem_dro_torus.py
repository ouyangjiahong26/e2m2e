#!/usr/bin/env python
"""星历 DRO 参考轨道的准周期环面表示（#997）。

研究包 ``dro_ephem_model_20261206`` 的 ``param/dm_pc_qpfit``、
``param/dm_pc_qpeval``、``param/dm_pc_torus`` 与 ``param/dm_pc_torus_eval`` 按 Python
重写，NAFF 复用 :mod:`scripts.research.ephem_dro_reference` 的实现（#991）。

环面
----

环面把参考轨道的月心旋转坐标写成两个角度的准周期函数。每个窗口在格点线
``m*wD + k.we`` 上做联合最小二乘::

    Y(tau) ~ c0 + sum_j [C_j cos(psi_j) + S_j sin(psi_j)] + 主线的 Poisson 项
    psi_j = m_j*theta(tau) + k_j.phiE(tau)
    theta(tau) = wD*tau + sum_p a_p (tau/tm)^(p+1)
    phiE(tau)  = we*tau + betaE*((tc + tau)^2 - tc^2)

``tau = t - tc`` 是相对窗口中心的时刻。``wD``、内相位多项式系数 ``a_p`` 与四个外频
``we`` 由高斯牛顿精修，主线另带 ``(tau/tm)^p cos/sin(theta)`` 的慢变幅项。面内拟合取
``k_F`` 为偶数的线，拟合 ``x y vx vy`` 并精修 ``l`` 与 ``D`` 的变率。面外拟合取 ``k_F``
为奇数的线，拟合 ``z vz``，内相位沿用面内结果，只精修 ``F`` 的变率。

选线与精修
----------

每批取加窗残差谱的峰，精化频率后识别为阶数最低的格点候选线，再对全部线做联合最小
二乘。第一阶段每批之后做高斯牛顿，第二阶段冻结相位并增量更新法方程，末一遍对全部线
做高斯牛顿并精修外频与内相位多项式。

高斯牛顿的雅可比按冻结系数计算（研究包的做法），不是完整的变量投影。相位参数的导数
大部分落在设计矩阵的列空间里，步长因此偏小，收敛是线性的。主线带 Poisson 项时，
``wD`` 的导数 ``tau * dY/dtheta`` 与 ``s*cos(theta)``、``s*sin(theta)`` 两列共线，
``wD`` 只由其余线定出，各窗口的 ``wD`` 因此停在 NAFF 初值附近。

运行
----

拟合是重计算，默认 pytest 不跑::

    .venv/bin/python scripts/research/ephem_dro_torus.py \\
        --input ~/codes/e2m2e-research/artifacts/issue996/ephem_dro_s46m_140y \\
        --output scripts/research/output/ephem_dro_torus_s46m

``--input`` 指向含 ``reference_orbit.npz`` 与 ``spectrum.json`` 的目录。脚本只依赖
numpy 与 scipy，不读 SPICE 内核，也不导入 ``e2m2e`` 包，可以在没有 Rust 扩展的机器
上独立运行。两个窗口各用一个进程同时拟合，384 核机器上约 17 分钟。

产物
----

产物目录含 ``torus.npz``（各窗口的线、系数、频率与诊断量）与 ``manifest.json``
（窗口、拟合选项、常数口径、线数、残差、输入文件与产物文件的校验和）。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy.linalg import LinAlgError, cho_factor, cho_solve
from scipy.optimize import minimize_scalar

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.ephem_dro_kernel import DAY_S, LU, TU  # noqa: E402
from scripts.research.ephem_dro_reference import OMEGA_E, YEAR_DAYS, naff  # noqa: E402
from scripts.research.ephem_parallel import parallel_map  # noqa: E402

__all__ = [
    "BETA_E",
    "CENTURY_TU",
    "OMEGA_E",
    "QPFIT_DEFAULTS",
    "TORUS_DEFAULTS",
    "WE_IERS",
    "YEAR_DAYS",
    "QpfitOptions",
    "QpfitResult",
    "ReferenceSamples",
    "SpectrumSummary",
    "TorusOptions",
    "TorusRepresentation",
    "TorusWindow",
    "component_options",
    "evaluate_fit",
    "evaluate_torus",
    "fit_torus",
    "lattice_candidates",
    "load_inputs",
    "load_products",
    "main",
    "quasi_periodic_fit",
    "write_products",
]

#: 一世纪对应的 TU 数，研究包口径。
CENTURY_TU = 36525.0 * DAY_S / TU
#: 外频的拟合初值：IERS 2003 的 Delaunay 变率（l、l'、D、F），角秒每世纪转 rad/TU。
#: 研究包 ``param/dm_pc_torus`` 用它作初值，各窗口再由数据精修。
WE_IERS = np.array([1717915923.2178, 129596581.0481, 1602961601.2090, 1739527262.8478]) * (
    math.pi / 648000.0 / CENTURY_TU
)
#: Delaunay 变率的二次项（IERS 2003 / Simon et al. 1994），角秒每世纪平方转 rad/TU^2。
#: 拟合中固定，不参与精修。
BETA_E = np.array([31.8792, -0.5532, -6.3706, -12.7512]) * (math.pi / 648000.0 / CENTURY_TU**2)


def lattice_candidates(
    w_d: float,
    we: np.ndarray,
    ray: float,
    *,
    m_max: int = 9,
    k_max: int = 10,
    klp_max: int = 3,
    parity_f: int | None = None,
) -> np.ndarray:
    """格点候选线。

    候选满足 ``0 <= m <= m_max``、``|k|_1 <= k_max``、``|k_l'| <= klp_max``。``parity_f``
    给出时只保留 ``k_F`` 奇偶性与它相同的线，面内取 0，面外取 1。``m = 0`` 时一条线
    与它的共轭同频，只保留首个非零 ``k`` 为正的那一条。格点频率绝对值不超过四分之一
    瑞利分辨率的候选被剔除。

    Args:
        w_d: 主线频率，rad/TU。
        we: 四个外频，rad/TU。
        ray: 窗口的瑞利分辨率 ``2 pi / span``，rad/TU。
        m_max: ``m`` 的上界。
        k_max: ``|k|_1`` 的上界。
        klp_max: ``|k_l'|`` 的上界。
        parity_f: ``k_F`` 的奇偶性，None 表示不限制。

    Returns:
        形状 ``(n, 5)`` 的整型数组，列依次为 ``m`` 与四个 ``k``。
    """
    we = np.asarray(we, dtype=float).reshape(4)
    axis = np.arange(-k_max, k_max + 1)
    grid = np.stack(np.meshgrid(axis, axis, axis, axis, indexing="ij"), axis=-1).reshape(-1, 4)
    keep = (np.abs(grid).sum(axis=1) <= k_max) & (np.abs(grid[:, 1]) <= klp_max)
    if parity_f is not None:
        keep &= grid[:, 3] % 2 == parity_f
    keys = grid[keep]

    blocks = []
    for m in range(m_max + 1):
        block_keys = keys
        if m == 0:
            nonzero = keys != 0
            first = np.argmax(nonzero, axis=1)
            block_keys = keys[nonzero.any(axis=1) & (keys[np.arange(keys.shape[0]), first] > 0)]
        block = np.empty((block_keys.shape[0], 5), dtype=np.int64)
        block[:, 0] = m
        block[:, 1:5] = block_keys
        blocks.append(block)
    candidates = np.vstack(blocks)

    frequency = candidates[:, 0] * w_d + candidates[:, 1:5] @ we
    return candidates[np.abs(frequency) > 0.25 * ray]


# ---------------------------------------------------------------------------
# 准周期拟合
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class QpfitOptions:
    """准周期最小二乘拟合的选项。

    Attributes:
        m_max: 候选线的 ``m`` 上界。
        k_max: 候选线的 ``|k|_1`` 上界。
        klp_max: 候选线的 ``|k_l'|`` 上界。
        n_max: 入选线数上限，含主线。每批新增的线数不超过批大小与剩余额度中较小的一个，
            每批尝试的峰数按批大小计。
        n_stage1: 第一阶段的线数上限，达到后转入冻结相位的第二阶段。
        batch: 第二阶段每批新增的线数。
        batch1: 第一阶段每批新增的线数。
        min_add: 第二阶段每批新增的线数低于此值时停止。
        tol_rel: 各列相对残差的最大值低于此值时停止，0 表示不提前停止。
        sep_ray: 新线与已选线的间隔下限，瑞利分辨率的倍数。
        excl: 同一批内两峰之间的间隔下限，瑞利分辨率的倍数。
        tol_wide: 强峰找不到候选时的放宽半径，瑞利分辨率的倍数，0 表示不放宽。
        tol_id_ray: 峰与候选线的识别容差，瑞利分辨率的倍数。
        phase_deg: 内相位多项式的次数，``theta = wD*tau + sum_p a_p s^(p+1)``。
        pois_deg: 主线 Poisson 项的次数，``s^p cos/sin(theta)``，``p = 1..pois_deg``。
        parity_f: 只取 ``k_F`` 奇偶性与之相同的线，None 表示不限制。
        main_line: 是否把主线 ``m = 1, k = 0`` 放进模型。
        fit_internal: 是否精修 ``wD`` 与内相位多项式。
        fit_we: 是否精修外频。
        we_mask: 参与精修的外频，依次为 l、l'、D、F。
        wcol: 各列的权重，缺省全为 1。
        a_p0: 内相位多项式系数的初值，缺省全为 0。
        fast_refine: 峰的频率用对数功率的抛物线插值精化，否则在网格步内最大化加窗功率。
        final_iterations: 末一遍高斯牛顿的迭代次数。
        verbose: 是否打印逐批进度。
    """

    m_max: int = 9
    k_max: int = 10
    klp_max: int = 3
    n_max: int = 3000
    n_stage1: int = 400
    batch: int = 250
    batch1: int = 50
    min_add: int = 5
    tol_rel: float = 0.0
    sep_ray: float = 0.5
    excl: float = 3.0
    tol_wide: float = 0.0
    tol_id_ray: float = 0.05
    phase_deg: int = 6
    pois_deg: int = 3
    parity_f: int | None = None
    main_line: bool = True
    fit_internal: bool = True
    fit_we: bool = True
    we_mask: tuple[bool, bool, bool, bool] = (True, True, True, True)
    wcol: Sequence[float] | None = None
    a_p0: Sequence[float] | None = None
    fast_refine: bool = False
    final_iterations: int = 4
    verbose: bool = True


#: 拟合选项的缺省值。研究包 ``param/dm_pc_torus`` 的设置：内相位 6 次、主线 3 个
#: Poisson 项、每批 250 条线，其余取 ``param/dm_pc_qpfit`` 的缺省值。
QPFIT_DEFAULTS = QpfitOptions()


@dataclass(frozen=True, eq=False)
class QpfitResult:
    """一个窗口、一个分量的准周期拟合结果。

    Attributes:
        m: 各线的 ``m``，形状 ``(n,)``。
        k: 各线的四个 ``k``，形状 ``(n, 4)``。
        omega: 各线的频率 ``m*wD + k.we``，rad/TU，形状 ``(n,)``。
        order: 各线的阶数 ``m + |k|_1``，形状 ``(n,)``。
        w_d: 精修后的主线频率，rad/TU。
        a_phase: 精修后的内相位多项式系数 ``a_p``，形状 ``(phase_deg - 1,)``。
        tm: 窗口半宽 ``max |tau|``，TU。
        pois_deg: 主线 Poisson 项的次数。
        we: 精修后的四个外频，rad/TU。
        beta_e: 固定的二次项系数，rad/TU^2。
        tc: 窗口中心时刻，TU。
        c0: 常数项，形状 ``(nc,)``。
        cos_coef: 各线的余弦系数 ``C``，形状 ``(n, nc)``。
        sin_coef: 各线的正弦系数 ``S``，形状 ``(n, nc)``。
        poisson: 主线 Poisson 项系数，形状 ``(2*pois_deg, nc)``。
        history: 逐批历史，列为线数、最大相对残差与累计秒数。
        rms: 各列残差的均方根，形状 ``(nc,)``。
        sig: 各列去掉均值后的均方根，形状 ``(nc,)``。
        ray: 窗口的瑞利分辨率，rad/TU。
        n_skip: 找不到格点候选的峰数。
        resid: 各列残差，形状 ``(N, nc)``。从产物读回时为 None。
    """

    m: np.ndarray
    k: np.ndarray
    omega: np.ndarray
    order: np.ndarray
    w_d: float
    a_phase: np.ndarray
    tm: float
    pois_deg: int
    we: np.ndarray
    beta_e: np.ndarray
    tc: float
    c0: np.ndarray
    cos_coef: np.ndarray
    sin_coef: np.ndarray
    poisson: np.ndarray
    history: np.ndarray
    rms: np.ndarray
    sig: np.ndarray
    ray: float
    n_skip: int
    resid: np.ndarray | None = None


def quasi_periodic_fit(
    tau: np.ndarray,
    y: np.ndarray,
    w_d: float,
    we: np.ndarray,
    *,
    tc: float = 0.0,
    options: QpfitOptions = QPFIT_DEFAULTS,
) -> QpfitResult:
    """在一个窗口的格点线上做准周期最小二乘拟合。

    每批取加窗残差谱的峰，精化频率后识别为阶数最低的格点候选线，再对全部线做联合
    最小二乘。第一阶段每批之后做高斯牛顿，第二阶段冻结相位并增量更新法方程，末一遍
    对全部线做高斯牛顿并精修外频与内相位多项式。

    Args:
        tau: 相对窗口中心的时刻 ``t - tc``，TU，等间距递增，形状 ``(N,)``。
        y: 拟合的各列信号，形状 ``(N, nc)``，共用同一组线。
        w_d: 主线频率的初值，rad/TU。
        we: 四个外频的初值，rad/TU。
        tc: 窗口中心时刻，TU。
        options: 拟合选项。

    Returns:
        入选的线、系数、精修后的频率与残差。
    """
    return _Fit(tau, y, w_d, we, tc, options).run()


class _Fit:
    """一次准周期拟合的状态与各步计算。"""

    def __init__(
        self,
        tau: np.ndarray,
        y: np.ndarray,
        w_d: float,
        we: np.ndarray,
        tc: float,
        options: QpfitOptions,
    ) -> None:
        tau = np.asarray(tau, dtype=float).reshape(-1)
        y = np.asarray(y, dtype=float)
        if y.ndim == 1:
            y = y[:, None]
        if y.shape[0] != tau.size:
            raise ValueError(f"信号有 {y.shape[0]} 行，采样有 {tau.size} 个，行数不一致。")
        if tau.size < 8:
            raise ValueError("采样数太少，无法拟合。")
        steps = np.diff(tau)
        if not np.allclose(steps, steps[0], rtol=1e-9, atol=1e-12):
            raise ValueError("采样须等间距。")
        if options.m_max < 0 or options.k_max < 0 or options.klp_max < 0:
            raise ValueError("候选线的阶数上限不能为负。")
        if options.n_max < 1 or options.batch < 1 or options.batch1 < 1:
            raise ValueError("线数上限与每批线数须为正。")
        if options.phase_deg < 1 or options.pois_deg < 0:
            raise ValueError("内相位次数须为正，Poisson 次数不能为负。")
        self.options = options
        self.tau = tau
        self.y = y
        self.count, self.columns = y.shape
        self.tm = float(np.max(np.abs(tau)))
        self.s = tau / self.tm
        self.tc = float(tc)
        self.we = np.asarray(we, dtype=float).reshape(4).copy()
        self._we_initial = self.we.copy()
        self.w_d = float(w_d)
        self.a_phase = self._initial_phase(options)
        self.pois_deg = options.pois_deg if options.main_line else 0
        self._s_phase = self.s[:, None] ** np.arange(2, options.phase_deg + 1)
        self._s_poisson = [self.s**p for p in range(1, self.pois_deg + 1)]
        self._q2_beta = np.outer((self.tc + tau) ** 2 - self.tc**2, BETA_E)

        dt = float(steps[0])
        self.w_nyq = math.pi / dt
        self.ray = 2.0 * math.pi / float(tau[-1] - tau[0])
        self.tol_id = options.tol_id_ray * self.ray
        self.candidates = lattice_candidates(
            self.w_d,
            self.we,
            self.ray,
            m_max=options.m_max,
            k_max=options.k_max,
            klp_max=options.klp_max,
            parity_f=options.parity_f,
        )
        self._m = self.candidates[:, 0].astype(float)
        self._k = self.candidates[:, 1:5].astype(float)
        self.order = self._m + np.abs(self._k).sum(axis=1)

        weights = np.ones(self.columns) if options.wcol is None else np.asarray(options.wcol, float)
        if weights.size != self.columns:
            raise ValueError(f"权重有 {weights.size} 个，信号有 {self.columns} 列，个数不一致。")
        self.wcol = weights
        self.sig = np.sqrt(np.mean((y - y.mean(axis=0)) ** 2, axis=0))
        window = (1.0 + np.cos(math.pi * self.s)) ** 2
        self.wwin = window / window.sum()
        pad = 8 + 8 * int(options.fast_refine)
        self.nfft = 1 << int(math.ceil(math.log2(pad * self.count)))
        self.fgrid = 2.0 * math.pi * np.arange(self.nfft // 2 + 1) / (self.nfft * dt)
        self.hgrid = float(self.fgrid[1] - self.fgrid[0])

        main = np.flatnonzero(
            (self.candidates[:, 0] == 1) & (self.candidates[:, 1:5] == 0).all(axis=1)
        )
        self.sel = [int(index) for index in main] if options.main_line else []
        mask = (
            np.asarray(options.we_mask, dtype=bool).reshape(4)
            if options.fit_we
            else np.zeros(4, bool)
        )
        self._we_mask_final = mask.copy()
        self.we_mask = np.zeros(4, dtype=bool)
        self.poly_free = False

    @staticmethod
    def _initial_phase(options: QpfitOptions) -> np.ndarray:
        """内相位多项式系数的初值。"""
        if options.a_p0 is None:
            return np.zeros(options.phase_deg - 1)
        a_phase = np.asarray(options.a_p0, dtype=float).reshape(-1)
        if a_phase.size != options.phase_deg - 1:
            raise ValueError(
                f"内相位系数有 {a_phase.size} 个，"
                f"次数 {options.phase_deg} 需要 {options.phase_deg - 1} 个。"
            )
        return a_phase.copy()

    # -- 模型 ---------------------------------------------------------------

    def _theta(self, w_d: float, a_phase: np.ndarray) -> np.ndarray:
        """内相位 ``theta(tau)``。"""
        return w_d * self.tau + self._s_phase @ a_phase

    def _phases(self, theta: np.ndarray, we: np.ndarray, index: Sequence[int]) -> np.ndarray:
        """各线的相位 ``m*theta + k.phiE``，形状 ``(N, len(index))``。"""
        keys = self._k[index]
        phases = self._q2_beta @ keys.T
        phases += np.outer(self.tau, keys @ we)
        phases += np.outer(theta, self._m[index])
        return phases

    def _build(
        self, sel: Sequence[int], w_d: float, a_phase: np.ndarray, we: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """按给定的线与相位参数构建设计矩阵并解出系数。"""
        theta = self._theta(w_d, a_phase)
        phases = self._phases(theta, we, sel)
        blocks = [np.ones((self.count, 1)), np.cos(phases), np.sin(phases)]
        for power in self._s_poisson:
            blocks.append((power * np.cos(theta))[:, None])
            blocks.append((power * np.sin(theta))[:, None])
        design = np.hstack(blocks)
        coef = _solve(design.T @ design, design.T @ self.y)
        return design, coef, self.y - design @ coef, theta, phases

    def _gauss_newton(
        self, sel: Sequence[int], w_d: float, a_phase: np.ndarray, we: np.ndarray, iterations: int
    ) -> tuple[float, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """变量投影的高斯牛顿：精修 ``wD``、内相位系数与被掩码选中的外频。"""
        design, coef, resid, theta, phases = self._build(sel, w_d, a_phase, we)
        count = len(sel)
        m = self._m[sel]
        k = self._k[sel]
        for _ in range(iterations):
            cos_coef = coef[1 : count + 1]
            sin_coef = coef[count + 1 : 2 * count + 1]
            poisson = coef[2 * count + 1 : 2 * count + 1 + 2 * self.pois_deg]
            sine = np.sin(phases)
            cosine = np.cos(phases)
            slope = (-sine * m[None, :]) @ cos_coef + (cosine * m[None, :]) @ sin_coef
            sine_theta = np.sin(theta)
            cosine_theta = np.cos(theta)
            for p, power in enumerate(self._s_poisson):
                slope += power[:, None] * (
                    -np.outer(sine_theta, poisson[2 * p])
                    + np.outer(cosine_theta, poisson[2 * p + 1])
                )
            if not self.options.fit_internal:
                basis = np.zeros((self.count, 0))
            elif self.poly_free:
                basis = np.column_stack([self.tau, self._s_phase])
            else:
                basis = self.tau[:, None]
            n_basis = basis.shape[1]
            outer = np.flatnonzero(self.we_mask)
            n_outer = outer.size
            normal = np.zeros((n_basis + n_outer, n_basis + n_outer))
            rhs = np.zeros(n_basis + n_outer)
            for q in range(self.columns):
                jacobian = basis * slope[:, q : q + 1]
                if n_outer:
                    extra = np.empty((self.count, n_outer))
                    for e, index in enumerate(outer):
                        extra[:, e] = self.tau * (
                            (-sine * k[:, index][None, :]) @ cos_coef[:, q]
                            + (cosine * k[:, index][None, :]) @ sin_coef[:, q]
                        )
                    jacobian = np.hstack([jacobian, extra])
                normal += self.wcol[q] ** 2 * (jacobian.T @ jacobian)
                rhs += self.wcol[q] ** 2 * (jacobian.T @ resid[:, q])
            if normal.size == 0:
                break
            scale = np.sqrt(np.diag(normal))
            scale[scale == 0.0] = 1.0
            scaled = normal / np.outer(scale, scale)
            scaled[np.diag_indices_from(scaled)] += 1e-10
            step = np.linalg.solve(scaled, rhs / scale) / scale
            frequency_like = list(range(min(1, n_basis))) + list(range(n_basis, n_basis + n_outer))
            if frequency_like:
                largest = float(np.max(np.abs(step[frequency_like])))
                if largest > 0.0:
                    step = step * min(1.0, 0.05 * self.ray / largest)
            cost = float(np.sum(self.wcol**2 * np.sum(resid**2, axis=0)))
            accepted = False
            fraction = 1.0
            for _ in range(6):
                w_d_next, a_phase_next, we_next = w_d, a_phase, we.copy()
                if self.options.fit_internal:
                    w_d_next = w_d + fraction * step[0]
                    if n_basis > 1:
                        a_phase_next = a_phase + fraction * step[1:n_basis]
                if n_outer:
                    we_next[outer] = we[outer] + fraction * step[n_basis : n_basis + n_outer]
                built = self._build(sel, w_d_next, a_phase_next, we_next)
                if float(np.sum(self.wcol**2 * np.sum(built[2] ** 2, axis=0))) < cost:
                    accepted = True
                    break
                fraction /= 2.0
            if not accepted:
                break
            w_d, a_phase, we = w_d_next, a_phase_next, we_next
            design, coef, resid, theta, phases = built
            if float(np.max(np.abs(fraction * step))) < 1e-14:
                break
        return w_d, a_phase, we, design, coef, resid

    # -- 选线 ---------------------------------------------------------------

    def _alias(self, frequency: np.ndarray) -> np.ndarray:
        """把频率按采样率折叠到 ``[0, wNyq]``。"""
        return np.abs(np.mod(frequency + self.w_nyq, 2.0 * self.w_nyq) - self.w_nyq)

    def _negative_power(self, frequency: float, resid: np.ndarray) -> float:
        """各列加窗残差在给定频率处的加权功率，取负值供最小化。"""
        basis = np.exp(-1j * frequency * self.tau)
        return -float(
            sum(
                self.wcol[q] ** 2 * abs(np.dot(self.wwin * resid[:, q], basis)) ** 2
                for q in range(self.columns)
            )
        )

    def _refine_peak(self, frequency: float, resid: np.ndarray) -> float:
        """在网格步内最大化加窗功率，精化峰的频率。"""
        refined = minimize_scalar(
            lambda x: self._negative_power(float(x), resid),
            bounds=(frequency - self.hgrid, frequency + self.hgrid),
            method="bounded",
            options={"xatol": 1e-12},
        )
        return float(refined.x)

    def _select(
        self,
        resid: np.ndarray,
        aliased: np.ndarray,
        taken: list[float],
        limit: int,
        cap: int,
    ) -> tuple[list[int], int]:
        """从残差谱里挑出本批新增的线，返回候选下标与找不到候选的峰数。

        每批最多试 ``4 * limit`` 个峰，最多新增 ``min(limit, cap)`` 条线。
        """
        options = self.options
        power = np.zeros(self.nfft // 2 + 1)
        for q in range(self.columns):
            spectrum = np.fft.rfft(self.wwin * resid[:, q], self.nfft)
            power += self.wcol[q] ** 2 * (spectrum.real**2 + spectrum.imag**2)
        peaks = np.flatnonzero((power[1:-1] > power[:-2]) & (power[1:-1] >= power[2:])) + 1
        peaks = peaks[np.argsort(-power[peaks], kind="stable")]

        chosen: list[int] = []
        chosen_set: set[int] = set()
        used: list[float] = []
        skipped = 0
        for peak in peaks:
            if len(chosen) >= min(limit, cap) or len(used) >= 4 * limit:
                break
            frequency = float(self.fgrid[peak])
            if used and np.any(np.abs(frequency - np.asarray(used)) < options.excl * self.ray):
                continue
            used.append(frequency)
            if options.fast_refine:
                log_power = np.log(power[peak - 1 : peak + 2])
                curvature = log_power[0] - 2.0 * log_power[1] + log_power[2]
                shift = 0.5 * (log_power[0] - log_power[2]) / curvature if curvature < 0.0 else 0.0
                detected = frequency + shift * self.hgrid
            else:
                detected = self._refine_peak(frequency, resid)
            near = np.flatnonzero(np.abs(aliased - detected) < self.tol_id)
            if near.size == 0 and options.tol_wide > 0.0 and power[peak] > 0.05 * power[peaks[0]]:
                near = np.flatnonzero(np.abs(aliased - detected) < options.tol_wide * self.ray)
            if near.size == 0:
                skipped += 1
                continue
            best = int(
                near[
                    np.argmin(
                        self.order[near] + np.abs(aliased[near] - detected) / self.tol_id * 0.5
                    )
                ]
            )
            if best in self.sel or best in chosen_set:
                continue
            if np.any(np.abs(aliased[best] - np.asarray(taken)) < options.sep_ray * self.ray):
                continue
            chosen.append(best)
            chosen_set.add(best)
            taken.append(float(aliased[best]))
        return chosen, skipped

    def run(self) -> QpfitResult:
        """执行选线与精修，返回拟合结果。"""
        options = self.options
        started = time.perf_counter()
        w_d, a_phase, we = self.w_d, self.a_phase, self.we
        if options.fit_internal:
            w_d, a_phase, we, design, coef, resid = self._gauss_newton(
                self.sel, w_d, a_phase, we, 4
            )
        else:
            design, coef, resid, _, _ = self._build(self.sel, w_d, a_phase, we)
        stage = 1
        gram: np.ndarray | None = None
        normal_rhs: np.ndarray | None = None
        skipped = 0
        history: list[list[float]] = []
        while len(self.sel) < options.n_max:
            limit = options.batch1 if stage == 1 else options.batch
            aliased = self._alias(self.candidates[:, 0] * w_d + self.candidates[:, 1:5] @ we)
            added, misses = self._select(
                resid,
                aliased,
                [float(value) for value in aliased[self.sel]],
                limit,
                options.n_max - len(self.sel),
            )
            skipped += misses
            if not added or (stage == 2 and len(added) < options.min_add):
                break
            self.sel.extend(added)
            if stage == 1 and not options.fit_internal:
                design, coef, resid, _, _ = self._build(self.sel, w_d, a_phase, we)
                if len(self.sel) >= options.n_stage1:
                    stage = 2
                    gram, normal_rhs = design.T @ design, design.T @ self.y
            elif stage == 1:
                w_d, a_phase, we, design, coef, resid = self._gauss_newton(
                    self.sel, w_d, a_phase, we, 3
                )
                if len(self.sel) >= options.n_stage1:
                    stage = 2
                    gram, normal_rhs = design.T @ design, design.T @ self.y
            else:
                assert gram is not None and normal_rhs is not None
                theta = self._theta(w_d, a_phase)
                phases = self._phases(theta, we, added)
                block = np.hstack([np.cos(phases), np.sin(phases)])
                cross = design.T @ block
                gram = np.block([[gram, cross], [cross.T, block.T @ block]])
                normal_rhs = np.vstack([normal_rhs, block.T @ self.y])
                design = np.hstack([design, block])
                coef = _solve(gram, normal_rhs)
                resid = self.y - design @ coef
            relative = _relative_residual(resid, self.sig)
            history.append([float(len(self.sel)), relative, time.perf_counter() - started])
            if options.verbose:
                print(
                    f"    {len(self.sel):4d} 条线：最大相对残差 {relative:.3e}，"
                    f"wD {w_d:.12f}，{history[-1][2]:.0f} s"
                )
            if relative < options.tol_rel:
                break

        self.we_mask = self._we_mask_final
        self.poly_free = True
        w_d, a_phase, we, _, coef, resid = self._gauss_newton(
            self.sel, w_d, a_phase, we, options.final_iterations
        )
        self.w_d, self.a_phase, self.we = w_d, a_phase, we
        relative = _relative_residual(resid, self.sig)
        if options.verbose:
            print(
                f"    末遍：最大相对残差 {relative:.3e}，wD {w_d:.12f}，"
                f"we - we0 = {np.round((we - self._we_initial) * 1e9, 1).tolist()} (1e-9)，"
                f"无格点候选的峰 {skipped} 个"
            )

        count = len(self.sel)
        index = np.asarray(self.sel, dtype=np.int64)
        return QpfitResult(
            m=self.candidates[index, 0].copy(),
            k=self.candidates[index, 1:5].copy(),
            omega=self.candidates[index, 0] * w_d + self.candidates[index, 1:5] @ we,
            order=self.order[index].copy(),
            w_d=float(w_d),
            a_phase=a_phase.copy(),
            tm=self.tm,
            pois_deg=self.pois_deg,
            we=we.copy(),
            beta_e=BETA_E.copy(),
            tc=self.tc,
            c0=coef[0].copy(),
            cos_coef=coef[1 : count + 1].copy(),
            sin_coef=coef[count + 1 : 2 * count + 1].copy(),
            poisson=coef[2 * count + 1 : 2 * count + 1 + 2 * self.pois_deg].copy(),
            history=np.asarray(history, dtype=float).reshape(-1, 3),
            rms=np.sqrt(np.mean(resid**2, axis=0)),
            sig=self.sig,
            ray=self.ray,
            n_skip=skipped,
            resid=resid,
        )


def _relative_residual(resid: np.ndarray, sig: np.ndarray) -> float:
    """各列残差均方根相对信号均方根的最大值，信号为常数时取 0。"""
    rms = np.sqrt(np.mean(resid**2, axis=0))
    ratio = np.divide(rms, sig, out=np.zeros_like(rms), where=sig > 0.0)
    return float(np.max(ratio))


def _solve(gram: np.ndarray, rhs: np.ndarray) -> np.ndarray:
    """对角缩放后的法方程求解，Cholesky 分解失败时退回伪逆。"""
    scale = np.sqrt(np.diag(gram))
    scale[scale == 0.0] = 1.0
    scaled = gram / np.outer(scale, scale)
    scaled[np.diag_indices_from(scaled)] += 1e-12
    column = scale[:, None] if rhs.ndim == 2 else scale
    try:
        factor = cho_factor(scaled, lower=True, check_finite=False)
        solution = cho_solve(factor, rhs / column, check_finite=False)
    except LinAlgError:
        solution = np.linalg.pinv(scaled) @ (rhs / column)
    return solution / column


def evaluate_fit(
    fit: QpfitResult, tau: np.ndarray, d_theta: float | np.ndarray = 0.0
) -> tuple[np.ndarray, np.ndarray]:
    """在 ``tau = t - tc`` 处求准周期拟合的值与对内相位的导数。

    各线的相位取 ``m_j (theta(tau) + dTheta) + k_j.phiE(tau)``。

    Args:
        fit: 准周期拟合结果。
        tau: 相对窗口中心的时刻，TU，形状 ``(nt,)``。
        d_theta: 内相位偏移，标量或每个时刻一个。

    Returns:
        ``(Y, dY)``，形状均为 ``(nt, nc)``，``dY`` 是对内相位的导数。
    """
    tau = np.asarray(tau, dtype=float).reshape(-1)
    shift = np.broadcast_to(np.asarray(d_theta, dtype=float), tau.shape)
    count = tau.size
    columns = fit.c0.size
    values = np.zeros((count, columns))
    derivative = np.zeros((count, columns))
    m = fit.m.astype(float)
    powers = np.arange(2, fit.a_phase.size + 2)
    for start in range(0, count, 4000):
        rows = slice(start, min(count, start + 4000))
        local = tau[rows]
        s = local / fit.tm
        theta = fit.w_d * local + (s[:, None] ** powers) @ fit.a_phase + shift[rows]
        phi_e = (
            np.outer(local, fit.we)
            + ((fit.tc + local) ** 2 - fit.tc**2)[:, None] * fit.beta_e[None, :]
        )
        phases = np.outer(theta, m) + phi_e @ fit.k.astype(float).T
        cosine = np.cos(phases)
        sine = np.sin(phases)
        values[rows] = fit.c0 + cosine @ fit.cos_coef + sine @ fit.sin_coef
        derivative[rows] = (-sine * m[None, :]) @ fit.cos_coef + (
            cosine * m[None, :]
        ) @ fit.sin_coef
        cosine_theta = np.cos(theta)[:, None]
        sine_theta = np.sin(theta)[:, None]
        for p in range(1, fit.pois_deg + 1):
            weight = (s**p)[:, None]
            values[rows] += weight * (
                cosine_theta * fit.poisson[2 * p - 2] + sine_theta * fit.poisson[2 * p - 1]
            )
            derivative[rows] += weight * (
                -sine_theta * fit.poisson[2 * p - 2] + cosine_theta * fit.poisson[2 * p - 1]
            )
    return values, derivative


# ---------------------------------------------------------------------------
# 环面
# ---------------------------------------------------------------------------

#: 窗口内至少需要的采样数。
MIN_WINDOW_SAMPLES = 64
#: 产物文件名。
PRODUCT_NAME = "torus.npz"
#: manifest 文件名。
MANIFEST_NAME = "manifest.json"
#: manifest 的 schema。
MANIFEST_SCHEMA = "e2m2e.ephem_dro_torus/1"

#: 残差口径说明。研究包文档把 S46m 的结果写成 “position residual 7.4 / 5.9 km rms”，
#: 没有标明两个数各对应哪个量，这里按代码口径逐窗口给出。
RESIDUAL_NOTES: tuple[str, ...] = (
    "rms_km 是三维位置残差的均方根 sqrt(mean(rx^2 + ry^2 + rz^2))，rx 与 ry 取面内拟合"
    "的 x、y 残差，rz 取面外拟合的 z 残差，单位 km。",
    "rms_km_z 是 z 向位置残差的均方根 sqrt(mean(rz^2))，单位 km。",
    "max_km 是三维位置残差的最大值，max_km_inner 是去掉窗口两端各 2.5 年后的最大值。",
    "研究包 param/dm_pc_torus 的注释把 S46m 的结果写成“position residual 7.4 / 5.9 km "
    "rms”，没有标明两个数各对应哪个量。代码同一次打印的两个量是 rmsKm（三维）与 "
    "rmsKmZ（z 向），文档的两个数不是这一对。按缺省设置重跑时，两个窗口的三维 rms "
    "与文档的两个数相符，z 向 rms 另在 rms_km_z 里给出。",
)


@dataclass(frozen=True, eq=False)
class ReferenceSamples:
    """环面拟合要用的参考轨道采样。

    Attributes:
        sample_et: 采样历元，s，形状 ``(N,)``。
        moon_relative_position: 月心旋转系位置 ``C^T (r - r_M)``，LU，形状 ``(N, 3)``。
        moon_relative_velocity: 月心旋转系速度 ``C^T (v - v_M)``，LU/TU，形状 ``(N, 3)``。
    """

    sample_et: np.ndarray
    moon_relative_position: np.ndarray
    moon_relative_velocity: np.ndarray


@dataclass(frozen=True, eq=False)
class SpectrumSummary:
    """长窗口频谱里环面拟合要用的量。

    Attributes:
        omega_d: 长窗口主线频率，rad/TU，只用于各列的权重。
    """

    omega_d: float


@dataclass(frozen=True)
class TorusOptions:
    """环面拟合的选项。

    Attributes:
        centers: 各窗口中心的年数。
        half_years: 窗口半宽，年。
        n_max_v: 面外拟合的线数上限。
        qpfit: 准周期拟合的选项。面内与面外各自覆盖奇偶性、权重与精修范围。
    """

    centers: tuple[float, ...] = (0.0, 80.0)
    half_years: float = 60.0
    n_max_v: int = 1500
    qpfit: QpfitOptions = QPFIT_DEFAULTS


#: 环面拟合选项的缺省值：两个 ±60 年窗口，中心 0 与 80 年。
TORUS_DEFAULTS = TorusOptions()


@dataclass(frozen=True, eq=False)
class TorusWindow:
    """环面在一个窗口上的拟合结果。

    Attributes:
        tc: 窗口中心时刻，TU。
        center_years: 窗口中心，年。
        in_plane: 面内拟合，列为 x、y、vx、vy。
        vertical: 面外拟合，列为 z、vz。
        sample_count: 窗口内的采样数。
        year_start: 窗口内最早的采样年数。
        year_end: 窗口内最晚的采样年数。
        rms_km: 三维位置残差的均方根，km。
        max_km: 三维位置残差的最大值，km。
        max_km_inner: 去掉窗口两端各 2.5 年后的三维位置残差最大值，km。
        rms_km_z: z 向位置残差的均方根，km。
    """

    tc: float
    center_years: float
    in_plane: QpfitResult
    vertical: QpfitResult
    sample_count: int
    year_start: float
    year_end: float
    rms_km: float
    max_km: float
    max_km_inner: float
    rms_km_z: float

    @property
    def in_plane_lines(self) -> int:
        """面内拟合的线数。"""
        return int(self.in_plane.m.size)

    @property
    def vertical_lines(self) -> int:
        """面外拟合的线数。"""
        return int(self.vertical.m.size)


@dataclass(frozen=True, eq=False)
class TorusRepresentation:
    """参考轨道的准周期环面表示。

    Attributes:
        tag: 参考轨道名。
        we: 研究包记录的四个外频（``core/dm_constants``），rad/TU。各窗口的拟合从
            IERS 2003 的变率出发精修，结果在各自的拟合结果里。
        lu: 长度单位，km。
        tu: 时间单位，s。
        half_years: 窗口半宽，年。
        omega_d: 长窗口主线频率，rad/TU。
        windows: 各窗口的拟合结果，按给定顺序。
    """

    tag: str
    we: np.ndarray
    lu: float
    tu: float
    half_years: float
    omega_d: float
    windows: tuple[TorusWindow, ...]

    @property
    def centers(self) -> tuple[float, ...]:
        """各窗口中心的年数。"""
        return tuple(window.center_years for window in self.windows)

    def window_index(self, t: np.ndarray | float) -> np.ndarray:
        """时刻 ``t`` 所用的窗口下标。

        取中心最近的一个窗口，两个中心等距时取靠前的窗口。

        Args:
            t: 时刻，TU，自 J2000 起。

        Returns:
            形状 ``(nt,)`` 的整型数组。
        """
        t = np.asarray(t, dtype=float).reshape(-1)
        centers = np.array([window.tc for window in self.windows])
        return np.argmin(np.abs(t[:, None] - centers[None, :]), axis=1)


def fit_torus(
    reference: Any,
    spectrum: Any,
    *,
    options: TorusOptions = TORUS_DEFAULTS,
    tag: str = "S46m",
    workers: int = 1,
    report: Callable[[str], None] | None = None,
) -> TorusRepresentation:
    """在参考轨道的各窗口上拟合准周期环面。

    每个窗口先由 NAFF 定出主线频率，再做面内与面外两次拟合。面内拟合取 ``k_F`` 为偶数
    的格点线并精修 ``l`` 与 ``D`` 的变率，面外拟合取 ``k_F`` 为奇数的格点线，沿用面内
    的主线频率与内相位多项式，只精修 ``F`` 的变率。

    Args:
        reference: 参考轨道采样，提供 ``sample_et``、``moon_relative_position`` 与
            ``moon_relative_velocity``。
        spectrum: 长窗口频谱，提供 ``omega_d``。
        options: 环面拟合选项。
        tag: 参考轨道名，写进产物。
        workers: 同时拟合的窗口数，1 表示不建进程池。
        report: 进度回调，接收一行文本。

    Returns:
        各窗口的系数、频率、残差与窗口选择规则。

    Raises:
        ValueError: 窗口半宽、中心、进程数不合法，或某个窗口的采样太少。
    """
    if options.half_years <= 0.0:
        raise ValueError("窗口半宽须为正。")
    if not options.centers:
        raise ValueError("至少要有一个窗口中心。")
    if workers < 1:
        raise ValueError("进程数须为正。")
    log = report if report is not None else (lambda _message: None)

    et = np.asarray(reference.sample_et, dtype=float).reshape(-1)
    rho = np.asarray(reference.moon_relative_position, dtype=float)
    prel = np.asarray(reference.moon_relative_velocity, dtype=float)
    if rho.shape != (et.size, 3) or prel.shape != (et.size, 3):
        raise ValueError("参考轨道的位置与速度须是 (N, 3) 数组，行数与采样历元一致。")
    years = et / DAY_S / YEAR_DAYS
    y = np.hstack([rho, prel])

    tasks = []
    for center in options.centers:
        mask = np.abs(years - center) <= options.half_years
        count = int(np.count_nonzero(mask))
        if count < MIN_WINDOW_SAMPLES:
            raise ValueError(
                f"中心 {center} 年的窗口只有 {count} 个采样，至少需要 {MIN_WINDOW_SAMPLES} 个。"
            )
        tc = center * YEAR_DAYS * DAY_S / TU
        tasks.append(
            (
                et[mask] / TU - tc,
                y[mask],
                years[mask],
                float(center),
                tc,
                float(spectrum.omega_d),
                options,
            )
        )

    started = time.perf_counter()
    windows = parallel_map(_fit_window, tasks, workers)
    for window in windows:
        log(
            f"{tag} 窗口 {window.center_years:g} ± {options.half_years:g} 年："
            f"{window.sample_count} 个采样，面内 {window.in_plane_lines} 条线，"
            f"面外 {window.vertical_lines} 条线，位置残差 rms {window.rms_km:.4f} km"
            f"（z {window.rms_km_z:.4f}），最大 {window.max_km:.4f} km"
            f"（内侧 {window.max_km_inner:.4f}）"
        )
    log(f"全部窗口完成，{time.perf_counter() - started:.0f} s")
    return TorusRepresentation(
        tag=tag,
        we=OMEGA_E.copy(),
        lu=LU,
        tu=TU,
        half_years=options.half_years,
        omega_d=float(spectrum.omega_d),
        windows=tuple(windows),
    )


def component_options(
    options: TorusOptions, w_d0: float, in_plane: QpfitResult | None = None
) -> tuple[QpfitOptions, QpfitOptions]:
    """面内与面外拟合实际生效的选项。

    面内取 ``k_F`` 为偶数的线，权重按长窗口主线频率把速度列折算到位置量级，精修 ``l``
    与 ``D`` 的变率。面外取 ``k_F`` 为奇数的线，不带主线与 Poisson 项，内相位沿用面内
    结果，只精修 ``F`` 的变率。

    Args:
        options: 环面拟合选项。
        w_d0: 长窗口主线频率，rad/TU，只用于各列的权重。
        in_plane: 面内拟合结果，给出时面外的内相位初值取它的系数。

    Returns:
        ``(面内选项, 面外选项)``。
    """
    in_plane_options = replace(
        options.qpfit,
        parity_f=0,
        wcol=(1.0, 1.0, 1.0 / w_d0, 1.0 / w_d0),
        we_mask=(True, False, True, False),
    )
    vertical_options = replace(
        options.qpfit,
        parity_f=1,
        wcol=(1.0, 1.0 / w_d0),
        main_line=False,
        fit_internal=False,
        we_mask=(False, False, False, True),
        a_p0=None if in_plane is None else tuple(float(value) for value in in_plane.a_phase),
        n_max=options.n_max_v,
    )
    return in_plane_options, vertical_options


def _fit_window(task: tuple[Any, ...]) -> TorusWindow:
    """拟合一个窗口的面内与面外分量。"""
    tau, y, years, center_years, tc, w_d0, options = task
    analysis = naff(tau, y[:, 0] + 1j * y[:, 1], 4)
    w_d = -float(analysis.omega[int(np.argmax(np.abs(analysis.coefficient)))])
    in_plane_options, _ = component_options(options, w_d0)
    in_plane = quasi_periodic_fit(
        tau, y[:, [0, 1, 3, 4]], w_d, WE_IERS, tc=tc, options=in_plane_options
    )
    _, vertical_options = component_options(options, w_d0, in_plane)
    vertical = quasi_periodic_fit(
        tau, y[:, [2, 5]], in_plane.w_d, in_plane.we, tc=tc, options=vertical_options
    )
    if in_plane.resid is None or vertical.resid is None:
        raise RuntimeError("拟合没有返回残差。")
    resid = np.column_stack([in_plane.resid[:, 0], in_plane.resid[:, 1], vertical.resid[:, 0]])
    distance = np.linalg.norm(resid, axis=1) * LU
    inner = np.abs(years - center_years) <= options.half_years - 2.5
    return TorusWindow(
        tc=tc,
        center_years=center_years,
        in_plane=in_plane,
        vertical=vertical,
        sample_count=int(tau.size),
        year_start=float(years[0]),
        year_end=float(years[-1]),
        rms_km=float(np.sqrt(np.mean(distance**2))),
        max_km=float(np.max(distance)),
        max_km_inner=float(np.max(distance[inner])) if inner.any() else float(np.max(distance)),
        rms_km_z=float(np.sqrt(np.mean((vertical.resid[:, 0] * LU) ** 2))),
    )


def evaluate_torus(
    torus: TorusRepresentation, t: np.ndarray | float, d_theta: float | np.ndarray = 0.0
) -> tuple[np.ndarray, np.ndarray]:
    """环面在给定时刻与相位偏移处的位置、速度与对内相位的导数。

    每个时刻用中心最近的窗口。位置与速度是月心旋转系坐标，列序为 x、y、z、vx、vy、vz。

    Args:
        torus: 环面表示。
        t: 时刻，TU，自 J2000 起。
        d_theta: 内相位偏移，标量或每个时刻一个。

    Returns:
        ``(Y, dY)``，形状均为 ``(nt, 6)``，``dY`` 是对内相位的导数。
    """
    t = np.asarray(t, dtype=float).reshape(-1)
    shift = np.broadcast_to(np.asarray(d_theta, dtype=float), t.shape)
    index = torus.window_index(t)
    values = np.zeros((t.size, 6))
    derivative = np.zeros((t.size, 6))
    for w in np.unique(index):
        rows = np.flatnonzero(index == w)
        window = torus.windows[int(w)]
        tau = t[rows] - window.tc
        in_plane, in_plane_derivative = evaluate_fit(window.in_plane, tau, shift[rows])
        vertical, vertical_derivative = evaluate_fit(window.vertical, tau, shift[rows])
        values[np.ix_(rows, [0, 1, 3, 4])] = in_plane
        values[np.ix_(rows, [2, 5])] = vertical
        derivative[np.ix_(rows, [0, 1, 3, 4])] = in_plane_derivative
        derivative[np.ix_(rows, [2, 5])] = vertical_derivative
    return values, derivative


# ---------------------------------------------------------------------------
# 产物与命令行
# ---------------------------------------------------------------------------

#: 窗口内各分量在 npz 里的前缀。
_COMPONENT_PREFIX = (("ip", "in_plane"), ("vt", "vertical"))


def _fit_arrays(fit: QpfitResult, prefix: str) -> dict[str, np.ndarray]:
    """一个分量拟合结果的 npz 数组。"""
    return {
        f"{prefix}_m": fit.m,
        f"{prefix}_k": fit.k,
        f"{prefix}_omega": fit.omega,
        f"{prefix}_order": fit.order,
        f"{prefix}_w_d": np.asarray(fit.w_d),
        f"{prefix}_a_phase": fit.a_phase,
        f"{prefix}_tm": np.asarray(fit.tm),
        f"{prefix}_pois_deg": np.asarray(fit.pois_deg),
        f"{prefix}_we": fit.we,
        f"{prefix}_beta_e": fit.beta_e,
        f"{prefix}_c0": fit.c0,
        f"{prefix}_cos_coef": fit.cos_coef,
        f"{prefix}_sin_coef": fit.sin_coef,
        f"{prefix}_poisson": fit.poisson,
        f"{prefix}_history": fit.history,
        f"{prefix}_rms": fit.rms,
        f"{prefix}_sig": fit.sig,
        f"{prefix}_ray": np.asarray(fit.ray),
        f"{prefix}_n_skip": np.asarray(fit.n_skip),
    }


def _fit_from_arrays(data: Any, window_prefix: str, prefix: str) -> QpfitResult:
    """按 npz 数组读回一个分量的拟合结果，不含残差。"""
    key = f"{window_prefix}{prefix}"
    return QpfitResult(
        m=data[f"{key}_m"],
        k=data[f"{key}_k"],
        omega=data[f"{key}_omega"],
        order=data[f"{key}_order"],
        w_d=float(data[f"{key}_w_d"]),
        a_phase=data[f"{key}_a_phase"],
        tm=float(data[f"{key}_tm"]),
        pois_deg=int(data[f"{key}_pois_deg"]),
        we=data[f"{key}_we"],
        beta_e=data[f"{key}_beta_e"],
        tc=float(data[f"{window_prefix}tc"]),
        c0=data[f"{key}_c0"],
        cos_coef=data[f"{key}_cos_coef"],
        sin_coef=data[f"{key}_sin_coef"],
        poisson=data[f"{key}_poisson"],
        history=data[f"{key}_history"],
        rms=data[f"{key}_rms"],
        sig=data[f"{key}_sig"],
        ray=float(data[f"{key}_ray"]),
        n_skip=int(data[f"{key}_n_skip"]),
    )


def _sha256(path: Path) -> str:
    """文件的 SHA-256 校验和。"""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _file_entry(path: Path) -> dict[str, Any]:
    """文件的名称、字节数与 SHA-256。"""
    return {"name": path.name, "bytes": path.stat().st_size, "sha256": _sha256(path)}


def write_products(
    directory: str | os.PathLike[str],
    torus: TorusRepresentation,
    *,
    options: TorusOptions,
    inputs: Sequence[str | os.PathLike[str]] = (),
    command: Sequence[str] = (),
) -> Path:
    """把环面写成 npz 与 manifest，返回 manifest 路径。

    manifest 记录窗口、拟合选项、常数口径、线数、残差、输入文件与产物文件的校验和。
    各窗口另记面内与面外实际生效的拟合选项。

    Args:
        directory: 产物目录，不存在时创建。
        torus: 环面表示。
        options: 拟合所用的选项。
        inputs: 输入文件路径，写进 manifest 供追溯。
        command: 重跑所用的命令行参数。

    Returns:
        manifest 路径。
    """
    out = Path(directory)
    out.mkdir(parents=True, exist_ok=True)
    arrays: dict[str, np.ndarray] = {
        "tag": np.asarray(torus.tag),
        "we": torus.we,
        "lu": np.asarray(torus.lu),
        "tu": np.asarray(torus.tu),
        "half_years": np.asarray(torus.half_years),
        "omega_d": np.asarray(torus.omega_d),
    }
    for index, window in enumerate(torus.windows):
        prefix = f"w{index}_"
        arrays.update(
            {
                prefix + "tc": np.asarray(window.tc),
                prefix + "center_years": np.asarray(window.center_years),
                prefix + "sample_count": np.asarray(window.sample_count),
                prefix + "year_start": np.asarray(window.year_start),
                prefix + "year_end": np.asarray(window.year_end),
                prefix + "rms_km": np.asarray(window.rms_km),
                prefix + "max_km": np.asarray(window.max_km),
                prefix + "max_km_inner": np.asarray(window.max_km_inner),
                prefix + "rms_km_z": np.asarray(window.rms_km_z),
            }
        )
        for short, attribute in _COMPONENT_PREFIX:
            fit = getattr(window, attribute)
            arrays.update({prefix + name: value for name, value in _fit_arrays(fit, short).items()})
    product = out / PRODUCT_NAME
    np.savez_compressed(product, **arrays)

    manifest: dict[str, Any] = {
        "schema": MANIFEST_SCHEMA,
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "reference_orbit": torus.tag,
        "constants": {
            "LU_km": torus.lu,
            "TU_s": torus.tu,
            "century_tu": CENTURY_TU,
            "omega_e_rad_per_tu": torus.we.tolist(),
            "we_iers_rad_per_tu": WE_IERS.tolist(),
            "beta_e_rad_per_tu2": BETA_E.tolist(),
        },
        "options": {
            "centers": list(options.centers),
            "half_years": options.half_years,
            "n_max_v": options.n_max_v,
            "qpfit": asdict(options.qpfit),
        },
        "spectrum": {"omega_d": torus.omega_d},
        "coverage": {
            "window_count": len(torus.windows),
            "year_start": min(window.year_start for window in torus.windows),
            "year_end": max(window.year_end for window in torus.windows),
        },
        "windows": [
            {
                "center_years": window.center_years,
                "tc_tu": window.tc,
                "year_start": window.year_start,
                "year_end": window.year_end,
                "sample_count": window.sample_count,
                "rayleigh_rad_per_tu": window.in_plane.ray,
                "in_plane_lines": window.in_plane_lines,
                "vertical_lines": window.vertical_lines,
                "rms_km": window.rms_km,
                "rms_km_z": window.rms_km_z,
                "max_km": window.max_km,
                "max_km_inner": window.max_km_inner,
                "w_d": window.in_plane.w_d,
                "w_d_minus_long_window": window.in_plane.w_d - torus.omega_d,
                "a_phase": window.in_plane.a_phase.tolist(),
                "we": window.in_plane.we.tolist(),
                "we_minus_iers_1e-9": ((window.in_plane.we - WE_IERS) * 1e9).tolist(),
                "in_plane_rms": window.in_plane.rms.tolist(),
                "vertical_rms": window.vertical.rms.tolist(),
                "peaks_without_candidate": {
                    "in_plane": window.in_plane.n_skip,
                    "vertical": window.vertical.n_skip,
                },
                **{
                    f"{name}_options": asdict(value)
                    for name, value in zip(
                        ("in_plane", "vertical"),
                        component_options(options, torus.omega_d, window.in_plane),
                        strict=True,
                    )
                },
            }
            for window in torus.windows
        ],
        "residual_notes": list(RESIDUAL_NOTES),
        "inputs": [_file_entry(Path(path)) for path in inputs],
        "files": [_file_entry(product)],
    }
    if command:
        manifest["command"] = list(command)
    manifest_path = out / MANIFEST_NAME
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return manifest_path


def load_products(manifest_path: str | os.PathLike[str]) -> TorusRepresentation:
    """按 manifest 读回环面，先核对产物文件的校验和。

    Args:
        manifest_path: manifest 路径，产物文件在同一目录。

    Returns:
        环面表示，各分量的残差为 None。

    Raises:
        ValueError: manifest 的 schema 不是本版本，或产物文件缺失、校验和不符。
    """
    manifest_path = Path(manifest_path)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("schema") != MANIFEST_SCHEMA:
        raise ValueError(
            f"manifest 的 schema 是 {manifest.get('schema')}，本版本只读 {MANIFEST_SCHEMA}。"
        )
    for entry in manifest["files"]:
        path = manifest_path.parent / entry["name"]
        if not path.is_file() or _sha256(path) != entry["sha256"]:
            raise ValueError(f"{entry['name']} 的校验和与 manifest 不符。")

    with np.load(manifest_path.parent / PRODUCT_NAME) as data:
        windows = []
        for index in range(int(manifest["coverage"]["window_count"])):
            prefix = f"w{index}_"
            windows.append(
                TorusWindow(
                    tc=float(data[prefix + "tc"]),
                    center_years=float(data[prefix + "center_years"]),
                    in_plane=_fit_from_arrays(data, prefix, "ip"),
                    vertical=_fit_from_arrays(data, prefix, "vt"),
                    sample_count=int(data[prefix + "sample_count"]),
                    year_start=float(data[prefix + "year_start"]),
                    year_end=float(data[prefix + "year_end"]),
                    rms_km=float(data[prefix + "rms_km"]),
                    max_km=float(data[prefix + "max_km"]),
                    max_km_inner=float(data[prefix + "max_km_inner"]),
                    rms_km_z=float(data[prefix + "rms_km_z"]),
                )
            )
        return TorusRepresentation(
            tag=str(data["tag"].item()),
            we=data["we"],
            lu=float(data["lu"]),
            tu=float(data["tu"]),
            half_years=float(data["half_years"]),
            omega_d=float(data["omega_d"]),
            windows=tuple(windows),
        )


def load_inputs(directory: str | os.PathLike[str]) -> tuple[ReferenceSamples, SpectrumSummary]:
    """读出参考轨道产物目录里的 0.5 天采样与长窗口主线频率。

    Args:
        directory: 含 ``reference_orbit.npz`` 与 ``spectrum.json`` 的目录。

    Returns:
        参考轨道采样与频谱摘要。
    """
    source = Path(directory)
    with np.load(source / "reference_orbit.npz") as data:
        samples = ReferenceSamples(
            sample_et=data["sample_et"],
            moon_relative_position=data["moon_relative_position"],
            moon_relative_velocity=data["moon_relative_velocity"],
        )
    spectrum = json.loads((source / "spectrum.json").read_text(encoding="utf-8"))
    return samples, SpectrumSummary(omega_d=float(spectrum["omega_d"]))


def main(argv: Sequence[str] | None = None) -> int:
    """命令行入口：读参考轨道产物、拟合各窗口的环面、写产物并读回核对。"""
    parser = argparse.ArgumentParser(description="星历 DRO 参考轨道的准周期环面（#997）。")
    parser.add_argument(
        "--input",
        type=Path,
        required=True,
        help="含 reference_orbit.npz 与 spectrum.json 的目录",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=_ROOT / "scripts" / "research" / "output" / "ephem_dro_torus_s46m",
        help="产物目录",
    )
    parser.add_argument("--tag", default="S46m", help="参考轨道名")
    parser.add_argument(
        "--centers",
        type=float,
        nargs="+",
        default=list(TORUS_DEFAULTS.centers),
        help="各窗口中心的年数",
    )
    parser.add_argument(
        "--half-years", type=float, default=TORUS_DEFAULTS.half_years, help="窗口半宽，年"
    )
    parser.add_argument("--m-max", type=int, default=QPFIT_DEFAULTS.m_max, help="候选线的 m 上界")
    parser.add_argument(
        "--k-max", type=int, default=QPFIT_DEFAULTS.k_max, help="候选线的 |k|_1 上界"
    )
    parser.add_argument(
        "--klp-max", type=int, default=QPFIT_DEFAULTS.klp_max, help="候选线的 |k_l'| 上界"
    )
    parser.add_argument("--n-max", type=int, default=QPFIT_DEFAULTS.n_max, help="面内线数上限")
    parser.add_argument("--n-max-v", type=int, default=TORUS_DEFAULTS.n_max_v, help="面外线数上限")
    parser.add_argument("--batch", type=int, default=QPFIT_DEFAULTS.batch, help="每批新增的线数")
    parser.add_argument(
        "--phase-deg", type=int, default=QPFIT_DEFAULTS.phase_deg, help="内相位多项式的次数"
    )
    parser.add_argument(
        "--pois-deg", type=int, default=QPFIT_DEFAULTS.pois_deg, help="主线 Poisson 项的次数"
    )
    parser.add_argument(
        "--final-iterations",
        type=int,
        default=QPFIT_DEFAULTS.final_iterations,
        help="末一遍高斯牛顿的迭代次数",
    )
    parser.add_argument("--fast-refine", action="store_true", help="峰的频率用抛物线插值精化")
    parser.add_argument("--workers", type=int, default=2, help="同时拟合的窗口数，须为正")
    parser.add_argument("--serial", action="store_true", help="不建进程池，等价于 --workers 1")
    parser.add_argument("--quiet", action="store_true", help="不打印逐批进度")
    args = parser.parse_args(argv)

    workers = 1 if args.serial else args.workers
    if workers < 1:
        parser.error("--workers 必须为正整数。")
    qpfit = replace(
        QPFIT_DEFAULTS,
        m_max=args.m_max,
        k_max=args.k_max,
        klp_max=args.klp_max,
        n_max=args.n_max,
        batch=args.batch,
        phase_deg=args.phase_deg,
        pois_deg=args.pois_deg,
        final_iterations=args.final_iterations,
        fast_refine=args.fast_refine,
        verbose=not args.quiet,
    )
    options = TorusOptions(
        centers=tuple(args.centers), half_years=args.half_years, n_max_v=args.n_max_v, qpfit=qpfit
    )
    reference, spectrum = load_inputs(args.input)
    torus = fit_torus(
        reference,
        spectrum,
        options=options,
        tag=args.tag,
        workers=workers,
        report=print,
    )
    command = [
        Path(sys.executable).name,
        "scripts/research/ephem_dro_torus.py",
        *(sys.argv[1:] if argv is None else argv),
    ]
    manifest = write_products(
        args.output,
        torus,
        options=options,
        inputs=(args.input / "reference_orbit.npz", args.input / "spectrum.json"),
        command=command,
    )
    try:
        load_products(manifest)
    except ValueError as error:
        print(f"产物校验失败：{error}")
        return 1
    print(f"产物：{manifest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
