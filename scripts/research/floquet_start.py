"""Floquet 起点基（#995）。

研究包 ``dro_ephem_model_20261206`` 的 ``core/dm_propagate.m``、
``substitute/dm_seed_floquet.m`` 与 ``substitute/dm_floquet.m`` 按 Python 重写：
在对称于零的窗口上带 STM 传播 S46m 初值，做 NAFF 与格点识别，构造起点基 B0
与常数标准型 D。产物是 #992 长期 B 的输入。

B0 的列序是 p0、f0、面内 Q/P、面外 Q/P，D 是剪切对加两个椭圆对的直和。
B(t) = PhiRot(t) B0 exp(-D t) 有界且准周期。

NAFF 复用 ``scripts.research.ephem_dro_reference`` 的实现（#991），格点分类来自
``scripts.research.ephem_analysis``，数值内核沿用 ``scripts.research.ephem_dro_kernel``（#990）。

运行（仓库根目录，DE430 内核由 ``SPICE_KERNEL_DIR`` 指定）::

    SPICE_KERNEL_DIR=/path/to/kernels .venv/bin/python scripts/research/floquet_start.py \
        --run --output scripts/research/output/floquet_start_s46m

``SPICE_KERNEL_DIR`` 指向含 ``de430.bsp`` 的目录，不设时取 ``kernels/de430.bsp``。
``--workers`` 控制并行进程数，缺省取 CPU 逻辑核数。±60 年窗口的传播在 384 核机器上
约 5 分钟，顺序单次打靶约 35 分钟。默认 pytest 不跑长弧，只覆盖短窗口、解析合成窗口与产物。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import cast

import numpy as np
from scipy.linalg import null_space

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.ephem_analysis import (  # noqa: E402
    LATTICE_MAX_K,
    LATTICE_MAX_M,
    LATTICE_TOL,
    LatticeResult,
    lattice,
)
from scripts.research.ephem_dro_kernel import (  # noqa: E402
    DAY_S,
    EXTERNAL_MU,
    LU,
    MU_EARTH,
    S46M_X0,
    TU,
    BatchIntegrator,
    De430Ephemeris,
    PointMassForceModel,
    default_de430_path,
)
from scripts.research.ephem_dro_reference import (  # noqa: E402
    OMEGA_E,
    S46M_PRESET,
    SYMPLECTIC_J,
    YEAR_DAYS,
    NaffResult,
    naff,
    rotating_axes,
    to_rotating,
)
from scripts.research.ephem_parallel import (  # noqa: E402
    CONTINUITY_TOLERANCE,
    SEED_MACRO_DAYS,
    SEED_SEQUENCE,
    ShootingError,
    block_count,
    integrate_steps,
    parallel_map,
    shoot_grid,
)

__all__ = [
    "J_S",
    "LAMBDA0_REF",
    "NAFF_TERMS",
    "RATIO_REF",
    "S46M_EXPECT",
    "S46M_NU_GUESS",
    "AcceptanceCheck",
    "FloquetStart",
    "FloquetStartError",
    "PresetExpectation",
    "SymmetricWindow",
    "WindowSummary",
    "build_floquet_start",
    "evaluate_acceptance",
    "floquet_start_from_window",
    "format_report",
    "load_products",
    "main",
    "propagate_symmetric_window",
    "symplectic_gram_schmidt",
    "write_products",
]

#: 2x2 辛形式，起点基的每一对模态向量用。
_J2 = np.array([[0.0, 1.0], [-1.0, 0.0]])
#: 起点基与长期 B 的目标辛形式 blkdiag(J2, J2, J2)，列序 (q1, p1, q2, p2, q3, p3)。
#: 长期 B（#992）共用这一个定义。
J_S = np.block(
    [[_J2, np.zeros((2, 4))], [np.zeros((2, 2)), _J2, np.zeros((2, 2))], [np.zeros((2, 4)), _J2]]
)

#: S46m 的模态频率初值 [nu_p, nu_v]，rad/TU（研究包 pipeline/dm_presets.m），取自参考轨道预设。
S46M_NU_GUESS = (S46M_PRESET.nu_p, S46M_PRESET.nu_v)
#: 平衡规范 lambda0 = LAMBDA0_REF * sqrt(r / RATIO_REF) 的两个常数
#: （研究包 pipeline/dm_run_reference.m）。
LAMBDA0_REF = 37.95
RATIO_REF = 22.71742562177176
#: 逃逸判据：月心距低于 2000 km。
_ESCAPE_DISTANCE_LU = 2000.0 / LU
#: 研究包 dm_seed_floquet 的 NAFF 项数。
NAFF_TERMS = {"main_line": 60, "substitute": 150, "vertical": 40, "in_plane": 60}
#: 调用共用 NAFF 时显式给出的设置，取值与 ephem_dro_reference 的缺省值一致。
#: NAFF 窗函数 ``(1 + cos(2 pi tau / T))^p`` 的指数 p。
NAFF_WINDOW_POWER = 2
#: 已提取的线两侧不再取峰的范围，单位 Rayleigh 分辨率。
NAFF_MIN_SEPARATION = 0.5
#: 残差峰值低于 ``tolerance × 初始残差峰值`` 时停止提取。
NAFF_TOLERANCE = 1e-14
#: 频率相对预设值的阈值，omega_D 与 nu_v 用这个值。
_FREQUENCY_TOLERANCE = 1e-6
#: nu_p 相对 preset 的 expect.nuP 的阈值。研究包 dm_presets 的 expect.nuP 与它自己的
#: nuGuess 相差 1.37e-6，1e-6 低于 preset 自身的精度，所以放宽到 2e-6。
_NU_P_TOLERANCE = 2e-6
#: nu_p 相对初值 nuGuess 的阈值，数值一致性核对。收敛的 nu_p 与 nuGuess 相差 2.3e-10。
_NU_P_GUESS_TOLERANCE = 1e-8
#: dm_seed_floquet 在初值失败时依次尝试的 nu_p 与 nu_v 偏移。
_NU_P_OFFSETS = (0.0, 0.001, -0.001, 0.003, -0.003, 0.006, -0.006)
_NU_V_OFFSETS = (0.0, 0.001, -0.001, 0.003, -0.003)
#: dm_propagate 计算相对辛缺陷的取样间隔。
_DEFECT_STRIDE = 500
_PRODUCT_NAME = "floquet_start.npz"
_MANIFEST_NAME = "manifest.json"
_MANIFEST_SCHEMA = "e2m2e.floquet_start/3"


class FloquetStartError(RuntimeError):
    """起点基构造失败：窗口逃逸，或在初值附近找不到低阶模态线。"""


@dataclass(frozen=True)
class PresetExpectation:
    """研究包 pipeline/dm_presets.m 给出的 S46m 核对值。

    三个频率取自 ``ephem_dro_reference`` 的参考轨道预设 ``S46M_PRESET.expect``，
    起点基与参考轨道不各自记一份。

    Attributes:
        omega_d: 格点基频，rad/TU。
        nu_p: 面内椭圆频率，rad/TU。
        nu_v: 面外椭圆频率，rad/TU。
        lambda0: 平衡规范的初始尺度。
    """

    omega_d: float = cast(float, S46M_PRESET.expect["omega_d"])
    nu_p: float = cast(float, S46M_PRESET.expect["nu_p"])
    nu_v: float = cast(float, S46M_PRESET.expect["nu_v"])
    lambda0: float = 44.122


#: S46m 的核对值。
S46M_EXPECT = PresetExpectation()


@dataclass(frozen=True, eq=False)
class SymmetricWindow:
    """对称于零的窗口上的传播结果。

    Attributes:
        t: 网格时刻，TU，形状 ``(N,)``，对称于零。
        x: 地心 J2000 状态，形状 ``(N, 6)``。
        q: 相对月球的位置在旋转轴下的分量，形状 ``(N, 3)``。
        p: 相对月球的速度在旋转轴下的分量，形状 ``(N, 3)``。
        phi_rot: 旋转系 STM，形状 ``(N, 6, 6)``，零时刻为单位阵。
        c0: 零时刻的旋转轴，形状 ``(3, 3)``，列序 ex、ey、ez。
        moon_distance: 地月距，LU，形状 ``(N,)``。
        escaped: 网格上是否出现过低于 2000 km 的月心距。
        relative_symplectic_defect: 旋转系 STM 的相对辛缺陷，口径同研究包
            dm_propagate：每 500 点取样，取 ``||P^T J P - J||_F / max(1, ||P||_2^2)`` 的最大值。
        half_years: 半窗长度，年。
        dt_tu: 网格步长，TU。
        kernel_path: DE430 内核路径。
        macro_days: GBS 宏步，天。
        gbs_sequence: GBS 子步序列。
        processes: 传播用的进程数，1 表示顺序单次打靶。
        blocks: 每个方向的时间块数，1 表示不分块。
        passes: 各批牛顿修正轮数的最大值，顺序传播为 0。
        continuity_defect: 收敛后块间连续性缺陷的最大 2 范数，顺序传播为 0。
    """

    t: np.ndarray
    x: np.ndarray
    q: np.ndarray
    p: np.ndarray
    phi_rot: np.ndarray
    c0: np.ndarray
    moon_distance: np.ndarray
    escaped: bool
    relative_symplectic_defect: float
    half_years: float
    dt_tu: float
    kernel_path: str
    macro_days: float
    gbs_sequence: tuple[int, ...]
    processes: int
    blocks: int
    passes: int
    continuity_defect: float

    @property
    def k0(self) -> int:
        """零时刻的网格下标。"""
        return (self.t.size - 1) // 2

    def summary(self) -> WindowSummary:
        """传播的摘要，随起点基写进产物。"""
        return WindowSummary(
            x0=self.x[self.k0].copy(),
            c0=self.c0.copy(),
            half_years=self.half_years,
            dt_tu=self.dt_tu,
            samples=int(self.t.size),
            escaped=self.escaped,
            stm_symplectic_defect=self.relative_symplectic_defect,
            mean_km=float(np.mean(np.linalg.norm(self.q, axis=1)) * LU),
            kernel_path=self.kernel_path,
            macro_days=self.macro_days,
            gbs_sequence=self.gbs_sequence,
            processes=self.processes,
            blocks=self.blocks,
            passes=self.passes,
            continuity_defect=self.continuity_defect,
        )


@dataclass(frozen=True, eq=False)
class WindowSummary:
    """对称窗口传播的摘要。

    Attributes:
        x0: 初值，地心 J2000，零时刻。
        c0: 零时刻的旋转轴。
        half_years: 半窗长度，年。
        dt_tu: 网格步长，TU。
        samples: 网格点数。
        escaped: 是否逃逸。
        stm_symplectic_defect: 旋转系 STM 的相对辛缺陷。
        mean_km: 相对月球的平均距离，km。
        kernel_path: DE430 内核路径。
        macro_days: GBS 宏步，天。
        gbs_sequence: GBS 子步序列。
        processes: 传播用的进程数，1 表示顺序单次打靶。
        blocks: 每个方向的时间块数，1 表示不分块。
        passes: 各批牛顿修正轮数的最大值，顺序传播为 0。
        continuity_defect: 收敛后块间连续性缺陷的最大 2 范数，顺序传播为 0。
    """

    x0: np.ndarray
    c0: np.ndarray
    half_years: float
    dt_tu: float
    samples: int
    escaped: bool
    stm_symplectic_defect: float
    mean_km: float
    kernel_path: str
    macro_days: float
    gbs_sequence: tuple[int, ...]
    processes: int
    blocks: int
    passes: int
    continuity_defect: float


def propagate_symmetric_window(
    x0: np.ndarray,
    half_years: float = 60.0,
    dt_tu: float = 0.2,
    *,
    kernel_path: str | os.PathLike[str] | None = None,
    processes: int | None = None,
    blocks: int | None = None,
    tolerance: float = CONTINUITY_TOLERANCE,
) -> SymmetricWindow:
    """在对称于零的窗口上带 STM 传播初值，输出均匀网格上的状态与旋转系 STM。

    网格是 ``t = k·dt``，k 从 -n 到 n，``n = floor(T/2 / dt)``。旋转系坐标是
    相对月球的位置与速度在瞬时旋转轴下的分量，旋转轴取 ex 与 rM 同向、ez 与 rM×vM 同向、
    ey = ez×ex。旋转系 STM 是 ``blkdiag(C^T, C^T) Phi(t, 0) blkdiag(C0, C0)``。

    窗口较长且进程数大于 1 时用分块锚定多重打靶并行传播（见 ``ephem_parallel``），
    每块不超过 2 步。短窗口、``blocks`` 小于 2 或 ``processes`` 为 1
    时顺序单次打靶。

    Args:
        x0: 初值，地心 J2000，形状 ``(6,)``，零时刻，各分量有限。
        half_years: 半窗长度，年。
        dt_tu: 网格步长，TU。
        kernel_path: DE430 内核路径，缺省取 ``SPICE_KERNEL_DIR`` 下的 de430.bsp。
        processes: 进程数，缺省取 ``os.cpu_count()``。
        blocks: 每个方向的时间块数，缺省按窗口长度取，每块不超过 2 步。
        tolerance: 分块锚定打靶的块间连续性判据，缺省 :data:`CONTINUITY_TOLERANCE`。

    Returns:
        窗口上的状态、旋转系坐标与旋转系 STM。

    Raises:
        ValueError: 初值形状不对或含非有限值，半窗、步长、进程数或时间块数不为正。
        ShootingError: 分块打靶没有收敛，或传播结果含非有限值。
    """
    x0 = np.asarray(x0, dtype=float)
    if x0.shape != (6,):
        raise ValueError(f"初值的形状是 {x0.shape}，应为 (6,)。")
    if not np.isfinite(x0).all():
        raise ValueError("初值必须有限。")
    if not half_years > 0.0:
        raise ValueError("半窗长度必须为正。")
    if not dt_tu > 0.0:
        raise ValueError("网格步长必须为正。")
    workers = (os.cpu_count() or 1) if processes is None else processes
    if workers < 1:
        raise ValueError("进程数必须为正。")
    if blocks is not None and blocks < 1:
        raise ValueError("时间块数必须为正。")
    n = int(np.floor(half_years * YEAR_DAYS * DAY_S / TU / dt_tu + 1e-9))
    block_total = block_count(n) if blocks is None else blocks
    path = default_de430_path() if kernel_path is None else Path(kernel_path)
    ephemeris = De430Ephemeris.from_file(path)
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)

    t = np.arange(-n, n + 1) * dt_tu
    moon = ephemeris.evaluate_double(t * TU)
    r_m = moon.positions[:, 0]
    v_m = moon.velocities[:, 0]

    passes = 0
    continuity_defect = 0.0
    if block_total >= 2 and workers > 1:
        shot = shoot_grid(
            x0, n, dt_tu, path, blocks=block_total, workers=workers, tolerance=tolerance
        )
        x, phi = shot.states, shot.stms
        passes, continuity_defect = shot.passes, shot.max_defect
    else:

        def sweep(sign: int) -> tuple[np.ndarray, np.ndarray]:
            """从零时刻向一个方向逐格积分，返回各格的状态与地心 STM ``Phi(t, 0)``。"""
            return integrate_steps(integrator, x0, sign, 0, n, dt_tu)

        x = np.empty((2 * n + 1, 6))
        phi = np.empty((2 * n + 1, 6, 6))
        forward_states, forward_stms = sweep(1)
        x[n:] = forward_states
        phi[n:] = forward_stms
        backward_states, backward_stms = sweep(-1)
        x[: n + 1] = backward_states[::-1]
        phi[: n + 1] = backward_stms[::-1]
        block_total = 1
        workers = 1
    if not (np.isfinite(x).all() and np.isfinite(phi).all()):
        raise ShootingError("传播结果含非有限值，积分发散。")

    axes = rotating_axes(r_m, v_m)
    q = np.einsum("kji,kj->ki", axes, x[:, :3] - r_m)
    p = np.einsum("kji,kj->ki", axes, x[:, 3:] - v_m)
    phi_rot = to_rotating(phi, axes, axes[n])

    defect = 0.0
    for k in range(0, t.size, _DEFECT_STRIDE):
        sample = phi_rot[k]
        defect = max(
            defect,
            float(
                np.linalg.norm(sample.T @ SYMPLECTIC_J @ sample - SYMPLECTIC_J, "fro")
                / max(1.0, float(np.linalg.norm(sample, 2)) ** 2)
            ),
        )

    moon_distance = np.linalg.norm(r_m, axis=1)
    return SymmetricWindow(
        t=t,
        x=x,
        q=q,
        p=p,
        phi_rot=phi_rot,
        c0=axes[n].copy(),
        moon_distance=moon_distance,
        escaped=bool(np.any(np.linalg.norm(x[:, :3] - r_m, axis=1) < _ESCAPE_DISTANCE_LU)),
        relative_symplectic_defect=defect,
        half_years=float(half_years),
        dt_tu=float(dt_tu),
        kernel_path=str(ephemeris.path),
        macro_days=integrator.macro_days,
        gbs_sequence=integrator.sequence,
        processes=workers,
        blocks=block_total,
        passes=passes,
        continuity_defect=continuity_defect,
    )


@dataclass(frozen=True, eq=False)
class FloquetStart:
    """Floquet 起点基与常数标准型。

    Attributes:
        b0: 起点基，形状 ``(6, 6)``，列序 p0、f0、面内 Q/P、面外 Q/P。
        d: 常数标准型，形状 ``(6, 6)``。
        kappa: 剪切系数。
        nu_p: 面内椭圆频率，rad/TU，正。
        nu_v: 面外椭圆频率，rad/TU，正。
        omega_d: 格点基频，rad/TU。
        mu_p: 面内模态线的带符号指数，rad/TU。
        mu_v: 面外模态线的带符号指数，rad/TU。
        krein_p: 面内椭圆对的 Krein 符号。
        krein_v: 面外椭圆对的 Krein 符号。
        hamiltonian_sign_p: 面内模态的 Hamiltonian 符号。
        hamiltonian_sign_v: 面外模态的 Hamiltonian 符号。
        line_p: 面内模态线的频率，rad/TU。
        line_v: 面外模态线的频率，rad/TU。
        p0_fourier_angle: 切向 p0 的方向与 Fourier 切向的夹角，rad。
        tangent_scale_imag_ratio: 主线定标因子的虚部与实部之比。
        gram_eigenvalues: 窗口 Gram 矩阵的特征值，降序。
        p0_alignment: 对偶基第一列与 p0 的对齐度。
        tangent_check: ``Phi·p0`` 与 Fourier 切向解的最大相对差。
        symplectic_defect_b0: ``B0^T J B0 - J_s`` 的 Frobenius 范数，B0 已做辛 Gram-Schmidt。
        symplectic_defect_raw: 辛 Gram-Schmidt 之前原始基的辛缺陷，口径同研究包 dm_floquet。
        col_max: ``B(t)`` 各列范数的最大值。
        norm_max: ``B(t)`` 谱范数的最大值，每 50 点取样。
        col_rms_by_decile: ``B(t)`` 各列范数按十个等分时段的均方根，形状 ``(6, 10)``。
        nu_guess: 构造时用的模态频率初值。
        propagation: 传播窗口的摘要。
    """

    b0: np.ndarray
    d: np.ndarray
    kappa: float
    nu_p: float
    nu_v: float
    omega_d: float
    mu_p: float
    mu_v: float
    krein_p: float
    krein_v: float
    hamiltonian_sign_p: float
    hamiltonian_sign_v: float
    line_p: float
    line_v: float
    p0_fourier_angle: float
    tangent_scale_imag_ratio: float
    gram_eigenvalues: np.ndarray
    p0_alignment: float
    tangent_check: float
    symplectic_defect_b0: float
    symplectic_defect_raw: float
    col_max: np.ndarray
    norm_max: float
    col_rms_by_decile: np.ndarray
    nu_guess: tuple[float, float]
    propagation: WindowSummary


def build_floquet_start(
    x0: np.ndarray,
    half_years: float = 60.0,
    dt_tu: float = 0.2,
    *,
    nu_guess: Sequence[float] = S46M_NU_GUESS,
    kernel_path: str | os.PathLike[str] | None = None,
    processes: int | None = None,
    blocks: int | None = None,
) -> FloquetStart:
    """从初值出发生成 Floquet 起点基。

    Args:
        x0: 初值，地心 J2000，形状 ``(6,)``，零时刻。
        half_years: 半窗长度，年。
        dt_tu: 网格步长，TU。
        nu_guess: 模态频率初值 [nu_p, nu_v]，rad/TU。
        kernel_path: DE430 内核路径，缺省取 ``SPICE_KERNEL_DIR`` 下的 de430.bsp。
        processes: 进程数，缺省取 ``os.cpu_count()``。
        blocks: 每个方向的时间块数，缺省按窗口长度取，每块不超过 2 步。

    Returns:
        起点基、常数标准型与诊断量。
    """
    window = propagate_symmetric_window(
        x0, half_years, dt_tu, kernel_path=kernel_path, processes=processes, blocks=blocks
    )
    return floquet_start_from_window(window, nu_guess, processes=processes)


def floquet_start_from_window(
    window: SymmetricWindow,
    nu_guess: Sequence[float] = S46M_NU_GUESS,
    *,
    processes: int | None = None,
) -> FloquetStart:
    """在已传播的对称窗口上构造 Floquet 起点基。

    Args:
        window: 对称窗口上的传播结果。
        nu_guess: 模态频率初值 [nu_p, nu_v]，rad/TU。
        processes: NAFF 的并行进程数，缺省取 ``os.cpu_count()``。

    Returns:
        起点基、常数标准型与诊断量。

    Raises:
        FloquetStartError: 窗口逃逸，或在初值附近找不到低阶模态线。
    """
    if window.escaped:
        raise FloquetStartError("传播窗口内轨道逃逸，月心距低于 2000 km，不构造起点基。")
    if window.t.size <= max(NAFF_TERMS.values()):
        raise ValueError(
            f"窗口有 {window.t.size} 个采样点，不多于 NAFF 的最大项数 "
            f"{max(NAFF_TERMS.values())}，窗口太短。"
        )
    workers = (os.cpu_count() or 1) if processes is None else processes
    if workers < 1:
        raise ValueError("进程数必须为正。")
    decomposition = _decompose(window, workers)
    modes = _bounded_modes(decomposition, workers)

    guess = np.asarray(nu_guess, dtype=float).reshape(-1)
    for offset_p in _NU_P_OFFSETS:
        for offset_v in _NU_V_OFFSETS:
            try:
                return _assemble(
                    decomposition,
                    modes,
                    guess + np.array([offset_p, offset_v]),
                    (float(guess[0]), float(guess[1])),
                )
            except FloquetStartError:
                continue
    raise FloquetStartError(f"在初值 {guess.tolist()} 附近没有找到低阶模态线。")


@dataclass(frozen=True, eq=False)
class _BoundedModes:
    """有界五维子空间与两路模态信号。

    Attributes:
        s5: 辛补空间的正交基，形状 ``(6, 5)``。
        y5: 五个基向量在窗口上的解，形状 ``(N, 6, 5)``。
        line_v: 面外模态信号的 NAFF 分解。
        class_v: 面外模态信号的格点分类。
        line_p: 面内模态信号的 NAFF 分解。
        class_p: 面内模态信号的格点分类。
    """

    s5: np.ndarray
    y5: np.ndarray
    line_v: NaffResult
    class_v: LatticeResult
    line_p: NaffResult
    class_p: LatticeResult


def _bounded_modes(decomposition: _Decomposition, workers: int) -> _BoundedModes:
    """辛补空间上的五个基向量，以及面外与面内两路模态信号。

    两路信号的 NAFF 彼此独立，在同一次 ``parallel_map`` 里并行。替身分解在它们之前完成。
    """
    t, phi, omega_d = decomposition.t, decomposition.phi, decomposition.omega_d
    s5 = null_space((decomposition.p0 @ SYMPLECTIC_J).reshape(1, 6))
    y5 = np.einsum("kij,jl->kil", phi, s5)
    vertical = s5 @ (s5.T @ np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0]))
    in_plane = s5 @ (s5.T @ np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0]))
    y_v = phi @ vertical
    y_in = phi @ in_plane
    line_v, line_p = parallel_map(
        _naff_task,
        [
            (t, y_v[:, 2], NAFF_TERMS["vertical"]),
            (t, y_in[:, 0] + 1j * y_in[:, 1], NAFF_TERMS["in_plane"]),
        ],
        workers,
    )
    class_v = lattice(line_v.omega, line_v.amplitude, omega_d, OMEGA_E, refine_omega_d=False)
    class_p = lattice(line_p.omega, line_p.amplitude, omega_d, OMEGA_E, refine_omega_d=False)
    return _BoundedModes(s5, y5, line_v, class_v, line_p, class_p)


@dataclass(frozen=True, eq=False)
class _Decomposition:
    """替身分解与切向：构造有界子空间与组装起点基用到的中间量。

    Attributes:
        window: 对称窗口上的传播结果。
        t: 网格时刻，TU。
        w: 归一化的 Hann^2 窗。
        phi: 旋转系 STM。
        p0: 切向，方向取窗口 Gram 矩阵的最大特征向量，尺度由主线系数定标。
        p_t: ``Phi·p0``，形状 ``(N, 6)``。
        omega_d: 格点基频，rad/TU。
        p0_fourier_angle: p0 的方向与 Fourier 切向的夹角，rad。
        tangent_scale_imag_ratio: 主线定标因子的虚部与实部之比。
        gram_eigenvalues: 窗口 Gram 矩阵的特征值，降序。
        tangent_check: ``Phi·p0`` 与 Fourier 切向解的最大相对差。
    """

    window: SymmetricWindow
    t: np.ndarray
    w: np.ndarray
    phi: np.ndarray
    p0: np.ndarray
    p_t: np.ndarray
    omega_d: float
    p0_fourier_angle: float
    tangent_scale_imag_ratio: float
    gram_eigenvalues: np.ndarray
    tangent_check: float


def _decompose(window: SymmetricWindow, workers: int) -> _Decomposition:
    """替身分解与切向 p0。

    主线与四路替身信号的 NAFF 彼此独立，同一批并行执行。
    """
    t = window.t
    phi = window.phi_rot
    span = t[-1] - t[0]
    w = (1.0 + np.cos(2.0 * np.pi * (t - t.mean()) / span)) ** NAFF_WINDOW_POWER
    w = w / w.sum()

    # 主线给出 omega_D 与切向定标，四路信号给出 Fourier 切向。
    z1 = window.q[:, 0] + 1j * window.q[:, 1]
    signals = (z1, window.p[:, 0] + 1j * window.p[:, 1], window.q[:, 2], window.p[:, 2])
    main, *lines = parallel_map(
        _naff_task,
        [(t, z1, NAFF_TERMS["main_line"])]
        + [(t, signal, NAFF_TERMS["substitute"]) for signal in signals],
        workers,
    )
    omega_d = lattice(main.omega, main.amplitude, -main.omega[0], OMEGA_E, tol=LATTICE_TOL).omega_d
    classes = [
        lattice(line.omega, line.amplitude, omega_d, OMEGA_E, tol=LATTICE_TOL, refine_omega_d=False)
        for line in lines
    ]
    p0_fourier, p_t = _tangent(lines, classes, t)

    gram = np.einsum("kji,kjl->il", phi, phi)
    eigenvalues, eigenvectors = np.linalg.eigh(0.5 * (gram + gram.T))
    order = np.argsort(eigenvalues)[::-1]
    p_dir = SYMPLECTIC_J @ eigenvectors[:, order[0]]
    p0_fourier_angle = float(
        np.arccos(
            min(1.0, abs(p_dir @ p0_fourier) / (np.linalg.norm(p_dir) * np.linalg.norm(p0_fourier)))
        )
    )
    y_dir = phi @ p_dir
    weight = np.sum(w * (y_dir[:, 0] + 1j * y_dir[:, 1]) * np.exp(1j * omega_d * t))
    scale = -1j * main.coefficient[0] / weight
    p0 = scale.real * p_dir
    p_t_num = phi @ p0
    tangent_check = float(
        np.max(np.linalg.norm(p_t_num - p_t.T, axis=1)) / np.max(np.linalg.norm(p_t.T, axis=1))
    )
    return _Decomposition(
        window=window,
        t=t,
        w=w,
        phi=phi,
        p0=p0,
        p_t=p_t_num,
        omega_d=omega_d,
        p0_fourier_angle=p0_fourier_angle,
        tangent_scale_imag_ratio=float(abs(scale.imag) / abs(scale.real)),
        gram_eigenvalues=eigenvalues[order],
        tangent_check=tangent_check,
    )


def _naff(t: np.ndarray, y: np.ndarray, n_terms: int) -> NaffResult:
    """按 manifest 记录的设置调用共用的 NAFF。"""
    return naff(
        t,
        y,
        n_terms,
        window_power=NAFF_WINDOW_POWER,
        min_separation=NAFF_MIN_SEPARATION,
        tolerance=NAFF_TOLERANCE,
    )


def _naff_task(task: tuple[np.ndarray, np.ndarray, int]) -> NaffResult:
    """worker 进程内的一次 NAFF，参数是 ``(t, signal, n_terms)``。"""
    return _naff(*task)


def _tangent(
    lines: Sequence[NaffResult], classes: Sequence[LatticeResult], t: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Fourier 切向 p0f 与切向解 pT（形状 ``(6, N)``），只用格点线。"""
    derivative: list[complex] = []
    solution: list[np.ndarray] = []
    for line, lattice_class in zip(lines, classes, strict=True):
        on_lattice = lattice_class.is_lattice
        terms = 1j * lattice_class.m[on_lattice] * line.coefficient[on_lattice]
        derivative.append(complex(np.sum(terms)))
        values = np.zeros(t.size, dtype=complex)
        for term, omega in zip(terms, line.omega[on_lattice], strict=True):
            values += term * np.exp(1j * omega * t)
        solution.append(values)
    p0_fourier = np.array(
        [
            derivative[0].real,
            derivative[0].imag,
            derivative[2].real,
            derivative[1].real,
            derivative[1].imag,
            derivative[3].real,
        ]
    )
    p_t = np.array(
        [
            solution[0].real,
            solution[0].imag,
            solution[2].real,
            solution[1].real,
            solution[1].imag,
            solution[3].real,
        ]
    )
    return p0_fourier, p_t


def _mode_line(
    line: NaffResult, lattice_class: LatticeResult, omega_d: float, nu_guess: float
) -> tuple[float, float]:
    """最强的非格点线里阶数最低的模态线。

    模态线满足 ``omega = s*nu + m*omegaD + k.omegaE``，阶数 ``|m| + |k|_1 <= 3``，
    ``nu`` 与初值相差不到 0.003。返回线的频率与带符号指数 ``mu = s*nu``。
    """
    axis = np.arange(-3, 4)
    mk = np.stack(np.meshgrid(axis, axis, axis, axis, axis, indexing="ij"), axis=-1).reshape(-1, 5)
    order = np.abs(mk).sum(axis=1)
    mk = mk[order <= 3]
    order = order[order <= 3]
    ell = mk[:, 0] * omega_d + mk[:, 1:] @ OMEGA_E

    free = np.flatnonzero(~lattice_class.is_lattice)
    # 实信号的共轭线振幅相等，顺序由取整决定。按振幅降序、频率降序排定，取前六条。
    free = free[np.lexsort((-line.omega[free], -line.amplitude[free]))][:6]
    for j in free:
        best = np.inf
        omega_line = mu = np.nan
        for sign in (1.0, -1.0):
            nu = sign * (line.omega[j] - ell)
            ok = np.flatnonzero(np.abs(nu - nu_guess) < 0.003)
            if ok.size:
                i = ok[int(np.argmin(order[ok] + np.abs(nu[ok] - nu_guess)))]
                if order[i] < best:
                    best = float(order[i])
                    omega_line = float(line.omega[j])
                    mu = float(line.omega[j] - ell[i])
        if np.isfinite(best):
            return omega_line, mu
    raise FloquetStartError(f"在 {nu_guess:.4f} 附近没有找到低阶模态线。")


def _dual(y5: np.ndarray, w: np.ndarray, t: np.ndarray, omega: float) -> np.ndarray:
    """有界子空间上频率 ``omega`` 的谐波平均给出的对偶向量，长度 5。"""
    harmonic = np.einsum("kij,k->ij", y5, w * np.exp(-1j * omega * t))
    return np.linalg.svd(harmonic)[2][0]


def _real_pair(vector: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """复向量的实部与虚部配成 Q/P 对，按 ``Q^T J P`` 的符号归一。"""
    q = vector.real
    p = vector.imag
    moment = float(q @ SYMPLECTIC_J @ p)
    sign = float(np.sign(moment))
    size = np.sqrt(abs(moment))
    return q / size, sign * p / size, sign


def _exp_minus_d(d: np.ndarray, t: np.ndarray) -> np.ndarray:
    """``exp(-D t)`` 的解析式，形状 ``(N, 6, 6)``。"""
    out = np.zeros((t.size, 6, 6))
    out[:, 0, 0] = 1.0
    out[:, 0, 1] = -d[0, 1] * t
    out[:, 1, 1] = 1.0
    for start in (2, 4):
        coefficient = d[start, start + 1]
        angle = abs(coefficient) * t
        sign = np.sign(coefficient)
        out[:, start, start] = np.cos(angle)
        out[:, start + 1, start + 1] = np.cos(angle)
        out[:, start, start + 1] = -sign * np.sin(angle)
        out[:, start + 1, start] = sign * np.sin(angle)
    return out


def symplectic_gram_schmidt(b0: np.ndarray) -> np.ndarray:
    """辛 Gram-Schmidt：把起点基化成严格辛阵，口径同研究包 dm_B_build 的 sgs。

    第一对归一到 ``p0^T J f0 = 1``，后两对依次对前面的对做辛正交化，再归一到
    ``Q^T J P = 1``。对偶向量给出的原始基在两对椭圆向量之间有约 1e-4 的辛
    交叉项，这里把它消掉。
    """

    def pairing(x: np.ndarray, y: np.ndarray) -> float:
        return float(x @ SYMPLECTIC_J @ y)

    out = b0.copy()
    out[:, 1] /= pairing(out[:, 0], out[:, 1])
    for start in (2, 4):
        for column in (start, start + 1):
            for i in range(0, start - 1, 2):
                e, f, u = out[:, i], out[:, i + 1], out[:, column]
                out[:, column] = u - pairing(u, f) * e + pairing(u, e) * f
        out[:, start + 1] /= pairing(out[:, start], out[:, start + 1])
    return out


def _assemble(
    decomposition: _Decomposition,
    modes: _BoundedModes,
    guess: np.ndarray,
    nu_guess: tuple[float, float],
) -> FloquetStart:
    """由模态线、对偶向量与作用量方向组装 B0 与 D。"""
    t, w, phi, p0, p_t = (
        decomposition.t,
        decomposition.w,
        decomposition.phi,
        decomposition.p0,
        decomposition.p_t,
    )
    omega_d = decomposition.omega_d
    line_omega_v, mu_v = _mode_line(modes.line_v, modes.class_v, omega_d, float(guess[1]))
    line_omega_p, mu_p = _mode_line(modes.line_p, modes.class_p, omega_d, float(guess[0]))

    eta0 = _dual(modes.y5, w, t, -omega_d)
    eta_p = _dual(modes.y5, w, t, line_omega_p)
    eta_v = _dual(modes.y5, w, t, line_omega_v)
    dual_matrix = np.vstack([eta0, eta_p, np.conj(eta_p), eta_v, np.conj(eta_v)])
    w6 = np.linalg.solve(dual_matrix.T, modes.s5.T).T
    p0_alignment = float(
        abs(np.vdot(w6[:, 0], p0)) / (np.linalg.norm(w6[:, 0]) * np.linalg.norm(p0))
    )
    q_p, p_p, krein_p = _real_pair(w6[:, 1])
    q_v, p_v, krein_v = _real_pair(w6[:, 3])

    # 作用量方向 f0：omega(p0, f0) = 1，且与两对椭圆向量辛正交。
    constraints = np.vstack(
        [
            p0 @ SYMPLECTIC_J,
            q_p @ SYMPLECTIC_J,
            p_p @ SYMPLECTIC_J,
            q_v @ SYMPLECTIC_J,
            p_v @ SYMPLECTIC_J,
        ]
    )
    f0 = np.linalg.pinv(constraints) @ np.array([1.0, 0.0, 0.0, 0.0, 0.0])
    raw_b0 = np.column_stack([p0, f0, q_p, p_p, q_v, p_v])
    raw_defect = float(np.linalg.norm(raw_b0.T @ SYMPLECTIC_J @ raw_b0 - J_S, "fro"))
    b0 = symplectic_gram_schmidt(raw_b0)
    kappa = float(
        np.sum(t * np.sum(p_t * (phi @ f0), axis=1)) / np.sum(t**2 * np.sum(p_t * p_t, axis=1))
    )
    d = np.zeros((6, 6))
    d[0, 1] = kappa
    d[2:4, 2:4] = krein_p * mu_p * _J2
    d[4:6, 4:6] = krein_v * mu_v * _J2

    b_t = np.einsum("kij,jl,klm->kim", phi, b0, _exp_minus_d(d, t))
    col_norm = np.linalg.norm(b_t, axis=1)
    edges = np.linspace(t[0], t[-1], 11)
    col_rms = np.empty((6, 10))
    for j in range(10):
        inside = (t >= edges[j]) & (t <= edges[j + 1])
        col_rms[:, j] = np.sqrt(np.mean(col_norm[inside] ** 2, axis=0))

    return FloquetStart(
        b0=b0,
        d=d,
        kappa=kappa,
        nu_p=abs(mu_p),
        nu_v=abs(mu_v),
        omega_d=float(omega_d),
        mu_p=mu_p,
        mu_v=mu_v,
        krein_p=krein_p,
        krein_v=krein_v,
        hamiltonian_sign_p=krein_p * float(np.sign(mu_p)),
        hamiltonian_sign_v=krein_v * float(np.sign(mu_v)),
        line_p=line_omega_p,
        line_v=line_omega_v,
        p0_fourier_angle=decomposition.p0_fourier_angle,
        tangent_scale_imag_ratio=decomposition.tangent_scale_imag_ratio,
        gram_eigenvalues=decomposition.gram_eigenvalues,
        p0_alignment=p0_alignment,
        tangent_check=decomposition.tangent_check,
        symplectic_defect_b0=float(np.linalg.norm(b0.T @ SYMPLECTIC_J @ b0 - J_S, "fro")),
        symplectic_defect_raw=raw_defect,
        col_max=col_norm.max(axis=0),
        norm_max=float(np.linalg.norm(b_t[::50], 2, axis=(1, 2)).max()),
        col_rms_by_decile=col_rms,
        nu_guess=nu_guess,
        propagation=decomposition.window.summary(),
    )


@dataclass(frozen=True)
class AcceptanceCheck:
    """一条验收判定：名称、说明、实测值、判据与结论。"""

    name: str
    description: str
    value: float
    criterion: str
    passed: bool


def basis_scale(b0: np.ndarray) -> tuple[float, float]:
    """起点基的比值 ``r = |B0(:,2)| / |B0(:,1)|`` 与平衡规范尺度 lambda0。"""
    ratio = float(np.linalg.norm(b0[:, 1]) / np.linalg.norm(b0[:, 0]))
    return ratio, LAMBDA0_REF * float(np.sqrt(ratio / RATIO_REF))


def _relative(value: float, expected: float) -> float:
    """相对差 ``|value - expected| / |expected|``。"""
    return abs(value - expected) / abs(expected)


def evaluate_acceptance(
    result: FloquetStart, expected: PresetExpectation = S46M_EXPECT
) -> tuple[AcceptanceCheck, ...]:
    """按任务要求的验收标准逐条判定起点基。

    Args:
        result: 起点基构造结果。
        expected: 核对值，缺省取研究包 dm_presets 的 S46m。

    Returns:
        逐条判定，含实测值、判据与结论。
    """
    b0_defect = float(np.max(np.abs(result.b0.T @ SYMPLECTIC_J @ result.b0 - J_S)))
    d_expected = np.zeros((6, 6))
    d_expected[0, 1] = result.kappa
    d_expected[2:4, 2:4] = -result.nu_p * _J2
    d_expected[4:6, 4:6] = -result.nu_v * _J2
    d_error = float(np.max(np.abs(result.d - d_expected)))
    nu_min = min(result.nu_p, result.nu_v)
    _, lambda0 = basis_scale(result.b0)
    propagation = result.propagation

    def within(name: str, description: str, value: float, tolerance: float) -> AcceptanceCheck:
        """实测值不超过阈值的判定，判据文案由阈值生成。"""
        return AcceptanceCheck(
            name, description, float(value), f"<= {tolerance:g}", value <= tolerance
        )

    return (
        within("b0_symplectic", "B0 相对 J_s 的最大元素误差", b0_defect, 1e-12),
        within("d_normal_form", "D 相对剪切对加两个椭圆对直和的最大元素误差", d_error, 1e-15),
        AcceptanceCheck("nu_positive", "nu_p 与 nu_v 的较小值", float(nu_min), "> 0", nu_min > 0.0),
        within(
            "omega_d",
            "omega_D 相对预设的相对差",
            _relative(result.omega_d, expected.omega_d),
            _FREQUENCY_TOLERANCE,
        ),
        within(
            "nu_p", "nu_p 相对预设的相对差", _relative(result.nu_p, expected.nu_p), _NU_P_TOLERANCE
        ),
        within(
            "nu_p_vs_guess",
            "nu_p 相对初值 nuGuess 的相对差",
            _relative(result.nu_p, result.nu_guess[0]),
            _NU_P_GUESS_TOLERANCE,
        ),
        within(
            "nu_v",
            "nu_v 相对预设的相对差",
            _relative(result.nu_v, expected.nu_v),
            _FREQUENCY_TOLERANCE,
        ),
        within("lambda0", "lambda0 相对预设的相对差", _relative(lambda0, expected.lambda0), 1e-3),
        AcceptanceCheck(
            "window_not_escaped",
            "窗口内是否逃逸（1 为逃逸）",
            float(propagation.escaped),
            "== 0",
            not propagation.escaped,
        ),
        within(
            "stm_symplectic_defect",
            "旋转系 STM 的相对辛缺陷",
            propagation.stm_symplectic_defect,
            1e-9,
        ),
    )


def format_report(result: FloquetStart, checks: Sequence[AcceptanceCheck]) -> str:
    """关键结果与逐条验收判定的文本报告。"""
    ratio, lambda0 = basis_scale(result.b0)
    propagation = result.propagation
    lines = [
        f"omega_D {result.omega_d:.10f}，nu_p {result.nu_p:.9f}，"
        f"nu_v {result.nu_v:.9f}，kappa {result.kappa:.7f}",
        f"lambda0 {lambda0:.3f}，r {ratio:.4f}",
        f"B0 辛缺陷 {result.symplectic_defect_b0:.3e}"
        f"（正交化前 {result.symplectic_defect_raw:.3e}），"
        f"p0 对齐 {result.p0_alignment:.9f}，"
        f"切向检验 {result.tangent_check:.3e}，定标虚实比 {result.tangent_scale_imag_ratio:.3e}",
        f"Krein 符号 面内 {result.krein_p:+.0f}、面外 {result.krein_v:+.0f}，"
        f"Hamiltonian 符号 面内 {result.hamiltonian_sign_p:+.0f}、"
        f"面外 {result.hamiltonian_sign_v:+.0f}",
        f"格点线 面内 {result.line_p:.9f}、面外 {result.line_v:.9f}",
        f"窗口 ±{propagation.half_years:g} 年，{propagation.samples} 点，"
        f"平均月心距 {propagation.mean_km:.0f} km",
    ]
    for check in checks:
        lines.append(
            f"{check.description}：{check.value:.6g}（判据 {check.criterion}）"
            f"{'通过' if check.passed else '失败'}"
        )
    lines.append(
        "验收结论：" + ("全部通过" if all(check.passed for check in checks) else "存在失败项")
    )
    return "\n".join(lines)


def _sha256(path: Path) -> str:
    """文件的 SHA-256 校验和。"""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def write_products(
    result: FloquetStart,
    out_dir: str | os.PathLike[str],
    *,
    checks: Sequence[AcceptanceCheck] = (),
) -> Path:
    """把起点基写成 npz 与 manifest，返回 manifest 路径。

    manifest 记录初值、窗口、步长、内核与积分器设置、NAFF 与格点设置、核对值、
    诊断量、验收判定与产物文件的校验和。

    Args:
        result: 起点基构造结果。
        out_dir: 产物目录，不存在时创建。
        checks: 验收判定，写进 manifest。

    Returns:
        manifest 路径。
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    propagation = result.propagation
    product = out / _PRODUCT_NAME
    np.savez(
        product,
        b0=result.b0,
        d=result.d,
        kappa=result.kappa,
        nu_p=result.nu_p,
        nu_v=result.nu_v,
        omega_d=result.omega_d,
        mu_p=result.mu_p,
        mu_v=result.mu_v,
        krein_p=result.krein_p,
        krein_v=result.krein_v,
        hamiltonian_sign_p=result.hamiltonian_sign_p,
        hamiltonian_sign_v=result.hamiltonian_sign_v,
        line_p=result.line_p,
        line_v=result.line_v,
        p0_fourier_angle=result.p0_fourier_angle,
        tangent_scale_imag_ratio=result.tangent_scale_imag_ratio,
        gram_eigenvalues=result.gram_eigenvalues,
        p0_alignment=result.p0_alignment,
        tangent_check=result.tangent_check,
        symplectic_defect_b0=result.symplectic_defect_b0,
        symplectic_defect_raw=result.symplectic_defect_raw,
        col_max=result.col_max,
        norm_max=result.norm_max,
        col_rms_by_decile=result.col_rms_by_decile,
        nu_guess=np.asarray(result.nu_guess, dtype=float),
        x0=propagation.x0,
        c0=propagation.c0,
        half_years=propagation.half_years,
        dt_tu=propagation.dt_tu,
        samples=propagation.samples,
        escaped=propagation.escaped,
        stm_symplectic_defect=propagation.stm_symplectic_defect,
        mean_km=propagation.mean_km,
        kernel_path=np.asarray(propagation.kernel_path),
        macro_days=propagation.macro_days,
        gbs_sequence=np.asarray(propagation.gbs_sequence, dtype=int),
        processes=propagation.processes,
        blocks=propagation.blocks,
        passes=propagation.passes,
        continuity_defect=propagation.continuity_defect,
    )

    ratio, lambda0 = basis_scale(result.b0)
    manifest = {
        "schema": _MANIFEST_SCHEMA,
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "state": {
            "x0": propagation.x0.tolist(),
            "nu_guess": list(result.nu_guess),
            "units": "地心 J2000，LU 与 LU/TU，零时刻为 J2000 TDB",
        },
        "window": {
            "half_years": propagation.half_years,
            "dt_tu": propagation.dt_tu,
            "samples": propagation.samples,
            "escaped": propagation.escaped,
            "mean_km": propagation.mean_km,
        },
        "kernel": {
            "path": propagation.kernel_path,
            "sha256": _sha256(Path(propagation.kernel_path)),
        },
        "integrator": {
            "macro_days": propagation.macro_days,
            "sequence": list(propagation.gbs_sequence),
            "processes": propagation.processes,
            "blocks_per_side": propagation.blocks,
            "newton_passes_max": propagation.passes,
            "continuity_defect": propagation.continuity_defect,
            "continuity_tolerance": CONTINUITY_TOLERANCE,
            "continuity_norm": "块间 6 维状态差的 2 范数，位置 LU 与速度 LU/TU 混合",
            "seed_macro_days": SEED_MACRO_DAYS if propagation.blocks >= 2 else None,
            "seed_sequence": list(SEED_SEQUENCE) if propagation.blocks >= 2 else None,
        },
        "constants": {
            "LU": LU,
            "TU": TU,
            "mu_earth": MU_EARTH,
            "external_mu": EXTERNAL_MU.tolist(),
            "omega_e": OMEGA_E.tolist(),
        },
        "naff": {
            "window_power": NAFF_WINDOW_POWER,
            "min_separation": NAFF_MIN_SEPARATION,
            "tolerance": NAFF_TOLERANCE,
            "terms": NAFF_TERMS,
        },
        "lattice": {"tol": LATTICE_TOL, "max_m": LATTICE_MAX_M, "max_k": LATTICE_MAX_K},
        "expected": {
            "omega_d": S46M_EXPECT.omega_d,
            "nu_p": S46M_EXPECT.nu_p,
            "nu_v": S46M_EXPECT.nu_v,
            "lambda0": S46M_EXPECT.lambda0,
            "nu_guess": list(S46M_NU_GUESS),
            "nu_p_expect_vs_guess": _relative(S46M_EXPECT.nu_p, S46M_NU_GUESS[0]),
            "source": "研究包 pipeline/dm_presets.m",
        },
        "computed": {
            "omega_d": result.omega_d,
            "nu_p": result.nu_p,
            "nu_v": result.nu_v,
            "kappa": result.kappa,
            "r": ratio,
            "lambda0": lambda0,
            "nu_p_vs_guess": _relative(result.nu_p, result.nu_guess[0]),
            "nu_p_vs_expect": _relative(result.nu_p, S46M_EXPECT.nu_p),
        },
        "diagnostics": {
            "symplectic_defect_b0": result.symplectic_defect_b0,
            "symplectic_defect_raw": result.symplectic_defect_raw,
            "p0_alignment": result.p0_alignment,
            "tangent_check": result.tangent_check,
            "p0_fourier_angle": result.p0_fourier_angle,
            "tangent_scale_imag_ratio": result.tangent_scale_imag_ratio,
            "krein_p": result.krein_p,
            "krein_v": result.krein_v,
            "hamiltonian_sign_p": result.hamiltonian_sign_p,
            "hamiltonian_sign_v": result.hamiltonian_sign_v,
            "line_p": result.line_p,
            "line_v": result.line_v,
            "gram_eigenvalues": result.gram_eigenvalues.tolist(),
            "col_max": result.col_max.tolist(),
            "norm_max": result.norm_max,
            "col_rms_by_decile": result.col_rms_by_decile.tolist(),
            "stm_symplectic_defect": propagation.stm_symplectic_defect,
        },
        "acceptance": [asdict(check) for check in checks],
        "files": [
            {
                "name": _PRODUCT_NAME,
                "bytes": product.stat().st_size,
                "sha256": _sha256(product),
            }
        ],
    }
    manifest_path = out / _MANIFEST_NAME
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return manifest_path


def load_products(manifest_path: str | os.PathLike[str]) -> FloquetStart:
    """按 manifest 读回起点基，先核对产物文件的校验和。

    Args:
        manifest_path: manifest 路径，产物文件在同一目录。

    Returns:
        起点基构造结果。

    Raises:
        ValueError: 产物文件缺失或校验和与 manifest 不符。
    """
    manifest_path = Path(manifest_path)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("schema") != _MANIFEST_SCHEMA:
        raise ValueError(
            f"manifest 的 schema 是 {manifest.get('schema')}，本版本只读 {_MANIFEST_SCHEMA}。"
        )
    for entry in manifest["files"]:
        path = manifest_path.parent / entry["name"]
        if not path.is_file() or _sha256(path) != entry["sha256"]:
            raise ValueError(f"{entry['name']} 的校验和与 manifest 不符。")

    with np.load(manifest_path.parent / _PRODUCT_NAME) as data:
        scalar = lambda name: float(data[name])  # noqa: E731
        return FloquetStart(
            b0=data["b0"],
            d=data["d"],
            kappa=scalar("kappa"),
            nu_p=scalar("nu_p"),
            nu_v=scalar("nu_v"),
            omega_d=scalar("omega_d"),
            mu_p=scalar("mu_p"),
            mu_v=scalar("mu_v"),
            krein_p=scalar("krein_p"),
            krein_v=scalar("krein_v"),
            hamiltonian_sign_p=scalar("hamiltonian_sign_p"),
            hamiltonian_sign_v=scalar("hamiltonian_sign_v"),
            line_p=scalar("line_p"),
            line_v=scalar("line_v"),
            p0_fourier_angle=scalar("p0_fourier_angle"),
            tangent_scale_imag_ratio=scalar("tangent_scale_imag_ratio"),
            gram_eigenvalues=data["gram_eigenvalues"],
            p0_alignment=scalar("p0_alignment"),
            tangent_check=scalar("tangent_check"),
            symplectic_defect_b0=scalar("symplectic_defect_b0"),
            symplectic_defect_raw=scalar("symplectic_defect_raw"),
            col_max=data["col_max"],
            norm_max=scalar("norm_max"),
            col_rms_by_decile=data["col_rms_by_decile"],
            nu_guess=(float(data["nu_guess"][0]), float(data["nu_guess"][1])),
            propagation=WindowSummary(
                x0=data["x0"],
                c0=data["c0"],
                half_years=scalar("half_years"),
                dt_tu=scalar("dt_tu"),
                samples=int(data["samples"]),
                escaped=bool(data["escaped"]),
                stm_symplectic_defect=scalar("stm_symplectic_defect"),
                mean_km=scalar("mean_km"),
                kernel_path=str(data["kernel_path"]),
                macro_days=scalar("macro_days"),
                gbs_sequence=tuple(int(value) for value in data["gbs_sequence"]),
                processes=int(data["processes"]),
                blocks=int(data["blocks"]),
                passes=int(data["passes"]),
                continuity_defect=scalar("continuity_defect"),
            ),
        )


def main(argv: Sequence[str] | None = None) -> int:
    """命令行入口：``--run`` 生成 S46m 的起点基并写出产物，全部验收判定通过返回 0。"""
    parser = argparse.ArgumentParser(description="S46m 的 Floquet 起点基（#995）。")
    parser.add_argument("--run", action="store_true", help="传播 ±60 年窗口并构造起点基")
    parser.add_argument(
        "--output",
        type=Path,
        default=_ROOT / "scripts" / "research" / "output" / "floquet_start_s46m",
        help="产物目录",
    )
    parser.add_argument(
        "--kernel", default=None, help="DE430 内核路径，缺省取 SPICE_KERNEL_DIR 下的 de430.bsp"
    )
    parser.add_argument("--workers", type=int, default=None, help="并行进程数，缺省取 CPU 逻辑核数")
    args = parser.parse_args(argv)
    if not args.run:
        parser.error("当前只有 --run 一项功能。")
    if args.workers is not None and args.workers < 1:
        parser.error("--workers 必须为正整数。")

    try:
        result = build_floquet_start(S46M_X0, kernel_path=args.kernel, processes=args.workers)
    except (FloquetStartError, ShootingError) as error:
        print(f"构造失败：{error}")
        return 1
    checks = evaluate_acceptance(result)
    manifest = write_products(result, args.output, checks=checks)
    try:
        load_products(manifest)
    except ValueError as error:
        print(f"产物校验失败：{error}")
        return 1
    print(format_report(result, checks))
    print(f"产物：{manifest}")
    return 0 if all(check.passed for check in checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
