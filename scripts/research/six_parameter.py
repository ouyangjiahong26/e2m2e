"""六参数表征与相位匹配正反变换（#993）。

研究包 ``dro_ephem_model_20261206`` 的 ``param/dm_pc_physical``、``dm_pc_fromz``、
``dm_pc_toz``、``dm_pc_state2param``、``dm_pc_param2state``、``dm_pc_matched`` 与
``dm_pc_matched_inv`` 按 Python 重写：在 #992 的长期 B 与 #997 的环面表示之上标定
物理换算系数，并实现同步与匹配两种模式的正反变换。

参考轨道邻域的相对状态用线性坐标 ``z = B(t)^-1 delta`` 表示，六个分量依次是沿轨相位
坐标 q1、尺寸坐标 p1、面内与面外两对作用量-角。物理换算把 q1 读成沿轨相位 dTheta
（rad）与沿轨偏移 dS（km），把 p1 读成尺寸偏差 dR（km），把两对作用量读成面内与面外
的均方根位置振幅 A_p、A_v（km）。同步模式取同时刻的参考轨道作基准，只在沿轨偏移小于
约 50 km 时可用。匹配模式取环面上内相位相同的点 ``K(theta_ref(t) + dTheta, phi(t))``
作基准，dTheta 由相位网格搜索加牛顿迭代求解，使 q1 分量为零，尺寸偏差目标用它读数。
匹配模式的基取内相位相同处的时间平移基 ``B(t + dTheta / omega_d)``，研究包 B3 记录它
相对真实相位匹配基的 Floquet 缺陷随相位偏移增大，Delta theta 为 0.1、0.3、1、pi/2、pi rad 时
依次为 1.4%、4.1%、8.4%、9.8%、16.8%。因此匹配模式在距分支切割 ±pi 不足 0.1 rad 时
明确报错，不静默给出另一支的读数，适用上限为 :data:`MATCHED_PHASE_LIMIT`。

运行（仓库根目录，需要内核）::

    .venv/bin/python scripts/research/six_parameter.py --run \
        --b ~/codes/e2m2e-research/artifacts/issue992/long_term_b_s46m/manifest.json \
        --torus ~/codes/e2m2e-research/artifacts/issue997/ephem_dro_torus_s46m/manifest.json \
        --output scripts/research/output/six_parameter_s46m

默认 pytest 不跑长弧，只覆盖解析构造的 B 与环面。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from collections.abc import Sequence
from dataclasses import asdict, dataclass, fields, replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy.linalg import expm

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.ephem_dro_kernel import (  # noqa: E402
    DAY_S,
    EXTERNAL_MU,
    LU,
    MU_EARTH,
    TU,
    BatchIntegrator,
    De430Ephemeris,
    PointMassForceModel,
    default_de430_path,
)
from scripts.research.ephem_dro_reference import (  # noqa: E402
    SYMPLECTIC_J,
    YEAR_DAYS,
    to_rotating,
)
from scripts.research.ephem_dro_torus import TorusRepresentation, evaluate_torus  # noqa: E402
from scripts.research.ephem_dro_torus import load_products as load_torus  # noqa: E402
from scripts.research.floquet_start import J_S, AcceptanceCheck  # noqa: E402
from scripts.research.long_term_b import BAtTime, LongTermB, column_rms, evaluate_b  # noqa: E402
from scripts.research.long_term_b import load_products as load_long_term_b  # noqa: E402

__all__ = [
    "MATCHED_GRID",
    "MATCHED_PHASE_LIMIT",
    "PARAMS_TOLERANCE",
    "PHASE_STRIDE",
    "PHASE_WINDOW_YEARS",
    "Q1_TOLERANCE",
    "REQUIRED_TORUS_WINDOWS",
    "REQUIRED_TORUS_YEARS",
    "S46M_EXPECT",
    "SIZE_STRIDE",
    "STATE_TOLERANCE_KM",
    "SYNC_APPLICABLE_KM",
    "CharacterizationParameters",
    "ExampleResult",
    "PhysicalScales",
    "ResearchExpectation",
    "canonical_invariants",
    "compute_physical_scales",
    "evaluate_acceptance",
    "format_report",
    "from_z",
    "gauge_scale",
    "load_products",
    "main",
    "params_to_state",
    "run_example",
    "state_to_params",
    "to_z",
    "write_products",
]

#: 标定 c_theta 与 s_a 的相位窗口，年。研究包 dm_pc_physical 取 -40 到 +120 年。
PHASE_WINDOW_YEARS = (-40.0, 120.0)
#: 相位窗口内的采样步长。研究包每 10 个 0.5 天采样取一个。
PHASE_STRIDE = 10
#: 标定 s_r、k_p、k_v 的采样步长。研究包在全部采样上每 4 个取一个。
SIZE_STRIDE = 4


@dataclass(frozen=True)
class PhysicalScales:
    """准 Floquet 坐标到物理量的换算系数。

    Attributes:
        c_theta: 单位 q1 的沿轨相位，rad。
        c_theta_rel_resid_median: ``b1`` 与 ``c_theta dK/dtheta`` 的相对残差中位数。
        c_theta_rel_resid_max: 同一相对残差的最大值。
        s_a: 单位沿轨相位的沿轨偏移，km/rad。
        s_r: 单位 p1 的尺寸偏差，km。
        tangent_mean_radial: ``rhat . b1`` 的时间平均，km，规范不变时为零。
        k_p: 单位 sqrt(2I) 的面内模态位置振幅，km。
        k_v: 单位 sqrt(2I) 的面外模态位置振幅，km。
        kappa: 长期 B 的剪切系数。
        omega_d: 环面第一个窗口的面内主线频率，rad/TU。
    """

    c_theta: float
    c_theta_rel_resid_median: float
    c_theta_rel_resid_max: float
    s_a: float
    s_r: float
    tangent_mean_radial: float
    k_p: float
    k_v: float
    kappa: float
    omega_d: float


@dataclass(frozen=True)
class CharacterizationParameters:
    """参考轨道邻域一个状态的六参数表征。

    Attributes:
        z: 准 Floquet 坐标，B 的列序 (q1, p1, q2, p2, q3, p3)，形状 ``(6,)``。
        x: 同一坐标按平动点代码的顺序 (q1, q2, q3, p1, p2, p3)，形状 ``(6,)``。
        q1: 沿轨相位坐标。
        p1: 尺寸坐标。
        ip: 面内作用量。
        thp: 面内角，rad，取值 ``[0, 2 pi)``。
        iv: 面外作用量。
        thv: 面外角，rad，取值 ``[0, 2 pi)``。
        d_theta: 沿轨相位偏移，rad。
        d_s: 沿轨偏移，km。
        d_r: 尺寸偏差，km。
        a_p: 面内模态的位置振幅，km，均方根口径。
        a_v: 面外模态的位置振幅，km，均方根口径。
        mode: 变换模式，``"sync"`` 或 ``"matched"``。
        tau: 匹配模式的时间平移 ``dTheta / omega_d``，TU，同步模式为零。
        q1_residual: 匹配模式的 ``|q1~|`` 残差，同步模式为零。
    """

    z: np.ndarray
    x: np.ndarray
    q1: float
    p1: float
    ip: float
    thp: float
    iv: float
    thv: float
    d_theta: float
    d_s: float
    d_r: float
    a_p: float
    a_v: float
    mode: str
    tau: float = 0.0
    q1_residual: float = 0.0

    @property
    def sync_applicable(self) -> bool:
        """同步映射是否在适用范围内，即沿轨偏移小于 :data:`SYNC_APPLICABLE_KM`。"""
        return self.mode == "sync" and abs(self.d_s) < SYNC_APPLICABLE_KM


#: 我们的列序 (q1, p1, q2, p2, q3, p3) 到平动点代码顺序 (q1, q2, q3, p1, p2, p3) 的置换。
_LP_ORDER = np.array([0, 2, 4, 1, 3, 5])
#: :class:`PhysicalScales` 的字段名，产物按它逐字段读写。
_FIELDS = tuple(field.name for field in fields(PhysicalScales))


def to_z(q1: float, p1: float, ip: float, thp: float, iv: float, thv: float) -> np.ndarray:
    """由剪切对与作用量-角组成准 Floquet 坐标。

    Args:
        q1: 沿轨相位坐标。
        p1: 尺寸坐标。
        ip: 面内作用量。
        thp: 面内角，rad。
        iv: 面外作用量。
        thv: 面外角，rad。

    Returns:
        形状 ``(6,)`` 的坐标，列序 (q1, p1, q2, p2, q3, p3)。
    """
    return np.array(
        [
            q1,
            p1,
            np.sqrt(2.0 * ip) * np.cos(thp),
            np.sqrt(2.0 * ip) * np.sin(thp),
            np.sqrt(2.0 * iv) * np.cos(thv),
            np.sqrt(2.0 * iv) * np.sin(thv),
        ]
    )


def from_z(z: np.ndarray, scales: PhysicalScales) -> CharacterizationParameters:
    """由准 Floquet 坐标读出六个参数与物理量。

    Args:
        z: 准 Floquet 坐标，列序 (q1, p1, q2, p2, q3, p3)，形状 ``(6,)``。
        scales: 物理换算系数。

    Returns:
        六个参数与物理量。
    """
    z = np.asarray(z, dtype=float)
    q1, p1 = float(z[0]), float(z[1])
    ip = float((z[2] ** 2 + z[3] ** 2) / 2.0)
    iv = float((z[4] ** 2 + z[5] ** 2) / 2.0)
    thp = float(np.mod(np.arctan2(z[3], z[2]), 2.0 * np.pi))
    thv = float(np.mod(np.arctan2(z[5], z[4]), 2.0 * np.pi))
    d_theta = scales.c_theta * q1
    return CharacterizationParameters(
        z=z.copy(),
        x=z[_LP_ORDER].copy(),
        q1=q1,
        p1=p1,
        ip=ip,
        thp=thp,
        iv=iv,
        thv=thv,
        d_theta=float(d_theta),
        d_s=float(scales.s_a * d_theta),
        d_r=float(scales.s_r * p1),
        a_p=float(scales.k_p * np.sqrt(2.0 * ip)),
        a_v=float(scales.k_v * np.sqrt(2.0 * iv)),
        mode="sync",
    )


def compute_physical_scales(
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    *,
    kernel_path: str | os.PathLike[str] | None = None,
) -> PhysicalScales:
    """由长期 B 与环面标定准 Floquet 坐标到物理量的换算系数。

    ``c_theta`` 是 ``b1(t) = c_theta dK/dtheta(t)`` 的最小二乘系数，``s_a`` 是
    ``dK/dtheta`` 位置部分的均方根模长乘 LU。``s_r`` 是 ``rhat . b2`` 位置部分的时间
    平均乘 LU，即单位 p1 引起的平均月心距变化。``k_p`` 与 ``k_v`` 是面内与面外两个模态
    列位置部分的均方根振幅乘 LU，对应单位 ``sqrt(2I)``。

    Args:
        long_term_b: 长期 B。
        torus: 环面表示。
        kernel_path: DE430 内核路径，缺省取 ``SPICE_KERNEL_DIR`` 下的 de430.bsp。

    Returns:
        换算系数与诊断量。

    Raises:
        ValueError: 相位窗口内没有采样。
    """
    sample_t = long_term_b.sample_et / TU
    years = sample_t * TU / DAY_S / YEAR_DAYS
    start, end = PHASE_WINDOW_YEARS
    window = np.flatnonzero((years >= start) & (years <= end))[::PHASE_STRIDE]
    if window.size == 0:
        raise ValueError(f"相位窗口 {start:g} 到 {end:g} 年内没有采样。")
    _, derivative = evaluate_torus(torus, sample_t[window], 0.0)
    tangent_column = long_term_b.sample_b[window, :, 0]
    c_theta = float(np.sum(tangent_column * derivative) / np.sum(derivative * derivative))
    residual = np.linalg.norm(tangent_column - c_theta * derivative, axis=1) / np.linalg.norm(
        tangent_column, axis=1
    )
    s_a = float(np.sqrt(np.mean(np.sum(derivative[:, :3] ** 2, axis=1))) * LU)

    size = np.arange(0, sample_t.size, SIZE_STRIDE)
    rotating = evaluate_b(long_term_b, sample_t[size], kernel_path=kernel_path).rotating
    radial = rotating[:, :3] / np.linalg.norm(rotating[:, :3], axis=1, keepdims=True)
    columns = long_term_b.sample_b[size]
    s_r = float(np.mean(np.sum(radial * columns[:, :3, 1], axis=1)) * LU)
    tangent = float(np.mean(np.sum(radial * columns[:, :3, 0], axis=1)) * LU)

    def amplitude(first: int, second: int) -> float:
        """两个模态列位置部分的均方根振幅，km。"""
        squares = np.sum(columns[:, :3, first] ** 2, axis=1) + np.sum(
            columns[:, :3, second] ** 2, axis=1
        )
        return float(np.sqrt(np.mean(squares / 2.0)) * LU)

    return PhysicalScales(
        c_theta=c_theta,
        c_theta_rel_resid_median=float(np.median(residual)),
        c_theta_rel_resid_max=float(np.max(residual)),
        s_a=s_a,
        s_r=s_r,
        tangent_mean_radial=tangent,
        k_p=amplitude(2, 3),
        k_v=amplitude(4, 5),
        kappa=long_term_b.kappa,
        omega_d=torus.windows[0].in_plane.w_d,
    )


#: 同步映射的沿轨偏移适用范围，km。研究包记录同时刻映射只在偏移小于约 50 km 时有效。
SYNC_APPLICABLE_KM = 50.0
#: 匹配模式在环面上做相位网格搜索的格点数。
MATCHED_GRID = 72
#: 匹配模式牛顿迭代的收敛阈值，rad。
_MATCHED_STEP_TOLERANCE = 1e-13
#: 匹配模式单遍牛顿迭代的次数上限。
_MATCHED_ITERATIONS = 20
#: 匹配模式重取时间平移基的遍数上限。每遍冻结基做牛顿，再按新的内相位重取基，
#: 是一个线性收敛的不动点迭代，研究包固定做两遍，两遍不足以把 q1 残差压到 1e-10。
_MATCHED_PASSES = 100
#: 匹配模式沿轨相位距分支切割 ±pi 的最小余量，rad。时间平移基在 ±pi 附近与真实
#: 相位匹配基的 Floquet 缺陷达到研究包 B3 记录的 16.8%，分支切割两侧给出的
#: dTheta、dS 与 dR 也不一致，余量以内明确报错。
_MATCHED_BRANCH_MARGIN = 0.1
#: 匹配模式沿轨相位绝对值的适用上限，rad。
MATCHED_PHASE_LIMIT = np.pi - _MATCHED_BRANCH_MARGIN
#: 无量纲状态到 km 与 km/s 的换算。
_TO_PHYSICAL = np.array([LU] * 3 + [LU / TU] * 3)


def _symplectic_inverse(b: np.ndarray) -> np.ndarray:
    """``B^T J B = J_s`` 的辛逆 ``B^-1 = -J_s B^T J``。"""
    return -J_S @ b.T @ SYMPLECTIC_J


def _rotating_deviation(reference: BAtTime, state: np.ndarray) -> np.ndarray:
    """惯性状态相对参考轨道的偏差，换到月心旋转正则坐标。"""
    nondimensional = np.asarray(state, dtype=float) / _TO_PHYSICAL
    deviation = nondimensional - reference.inertial[0]
    axes = reference.axes[0]
    return np.concatenate([axes.T @ deviation[:3], axes.T @ deviation[3:]])


def _inertial_state(reference: BAtTime, deviation: np.ndarray) -> np.ndarray:
    """月心旋转正则坐标的偏差换回地心 J2000 状态，km 与 km/s。"""
    axes = reference.axes[0]
    rotated = np.concatenate([axes @ deviation[:3], axes @ deviation[3:]])
    return (reference.inertial[0] + rotated) * _TO_PHYSICAL


def _check_state(state: np.ndarray) -> np.ndarray:
    """状态必须是长度 6 的一维数组。"""
    values = np.asarray(state, dtype=float)
    if values.shape != (6,):
        raise ValueError(f"状态的形状是 {values.shape}，应为 (6,)。")
    return values


def _check_mode(mode: str) -> None:
    """模式必须是 ``sync`` 或 ``matched``。"""
    if mode not in ("sync", "matched"):
        raise ValueError(f"未知的模式 {mode!r}，应为 'sync' 或 'matched'。")


def _check_matched_phase(d_theta: float) -> float:
    """把匹配相位折到 (-pi, pi]，拒绝分支切割 ±pi 附近的值。

    Args:
        d_theta: 沿轨相位，rad。

    Returns:
        折到 (-pi, pi] 的沿轨相位。

    Raises:
        ValueError: 相位距分支切割 ±pi 不足 0.1 rad。
    """
    wrapped = float(np.mod(d_theta + np.pi, 2.0 * np.pi) - np.pi)
    if abs(wrapped) > MATCHED_PHASE_LIMIT:
        raise ValueError(
            f"匹配模式的沿轨相位 {wrapped:+.6f} rad 距分支切割 ±pi 不足 "
            f"{_MATCHED_BRANCH_MARGIN:g} rad。时间平移基在 ±pi 附近不成立，研究包 B3 "
            "记录 Delta theta=pi 时 Floquet 缺陷 16.8%，请把 |dTheta| 限制在 "
            f"{MATCHED_PHASE_LIMIT:.3f} rad 以内。"
        )
    return wrapped


def state_to_params(
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    scales: PhysicalScales,
    t: float,
    state: Sequence[float] | np.ndarray,
    mode: str = "sync",
    *,
    kernel_path: str | os.PathLike[str] | None = None,
) -> CharacterizationParameters:
    """参考轨道邻域一个状态的六参数表征。

    同步模式取同时刻的参考轨道作基准，``z = B(t)^-1 (qp - qp_ref(t))``。匹配模式取
    环面上内相位相同的点作基准，``qp_ref = K(theta_ref(t) + dTheta, phi(t))``，``dTheta``
    由环面上的相位网格搜索加牛顿迭代求解，使 ``q1~`` 为零。

    Args:
        long_term_b: 长期 B。
        torus: 环面表示。
        scales: 物理换算系数。
        t: 时刻，TU，从 J2000 TDB 起算。
        state: 地心 J2000 状态，km 与 km/s，形状 ``(6,)``。
        mode: ``"sync"`` 或 ``"matched"``。
        kernel_path: DE430 内核路径，缺省取 ``SPICE_KERNEL_DIR`` 下的 de430.bsp。

    Returns:
        六个参数、准 Floquet 坐标与模式相关的诊断量。

    Raises:
        ValueError: 模式未知、状态形状不对、时刻超出 B 的覆盖，或匹配相位落在
            分支切割 ±pi 附近。
    """
    _check_mode(mode)
    values = _check_state(state)
    reference = evaluate_b(long_term_b, t, kernel_path=kernel_path)
    if mode == "sync":
        z = _symplectic_inverse(reference.b[0]) @ _rotating_deviation(reference, values)
        return replace(from_z(z, scales), mode="sync")
    return _matched_params(long_term_b, torus, scales, t, reference, values, kernel_path)


def _matched_params(
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    scales: PhysicalScales,
    t: float,
    reference: BAtTime,
    state: np.ndarray,
    kernel_path: str | os.PathLike[str] | None,
) -> CharacterizationParameters:
    """匹配模式的六参数表征，``dTheta`` 使 ``q1~`` 为零。"""
    qp = reference.rotating[0] + _rotating_deviation(reference, state)
    w_d = torus.windows[0].in_plane.w_d

    def basis(d_theta: float) -> np.ndarray:
        """内相位相同处的时间平移基 ``B(t + dTheta / omega_d)``。"""
        return evaluate_b(long_term_b, t + d_theta / w_d, kernel_path=kernel_path).b[0]

    grid = 2.0 * np.pi * np.arange(MATCHED_GRID) / MATCHED_GRID
    candidates, _ = evaluate_torus(torus, np.full(MATCHED_GRID, t), grid)
    d_theta = float(grid[int(np.argmin(np.linalg.norm(candidates[:, :3] - qp[:3], axis=1)))])
    for _ in range(_MATCHED_ITERATIONS):
        point, derivative = evaluate_torus(torus, t, d_theta)
        direction = derivative[0, :3]
        step = float(direction @ (qp[:3] - point[0, :3])) / float(direction @ direction)
        d_theta += step
        if abs(step) < _MATCHED_STEP_TOLERANCE:
            break
    d_theta = _check_matched_phase(d_theta)

    for _ in range(_MATCHED_PASSES):
        inverse = _symplectic_inverse(basis(d_theta))
        start = d_theta
        for _ in range(_MATCHED_ITERATIONS):
            point, derivative = evaluate_torus(torus, t, d_theta)
            residual = inverse @ (qp - point[0])
            slope = -(inverse @ derivative[0])
            step = float(-residual[0] / slope[0])
            d_theta += step
            if abs(step) < _MATCHED_STEP_TOLERANCE:
                break
        if abs(d_theta - start) < _MATCHED_STEP_TOLERANCE:
            break
    d_theta = _check_matched_phase(d_theta)

    inverse = _symplectic_inverse(basis(d_theta))
    point, _ = evaluate_torus(torus, t, d_theta)
    coordinates = inverse @ (qp - point[0])
    z = coordinates.copy()
    z[0] = d_theta / scales.c_theta
    return replace(
        from_z(z, scales),
        d_theta=d_theta,
        d_s=float(scales.s_a * d_theta),
        mode="matched",
        tau=float(d_theta / w_d),
        q1_residual=float(abs(coordinates[0])),
    )


def params_to_state(
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    scales: PhysicalScales,
    t: float,
    params: CharacterizationParameters | Sequence[float] | np.ndarray,
    mode: str = "sync",
    *,
    kernel_path: str | os.PathLike[str] | None = None,
) -> np.ndarray:
    """六参数表征对应的地心 J2000 状态，:func:`state_to_params` 的逆。

    同步模式 ``qp = qp_ref(t) + B(t) z``。匹配模式先把 dTheta 折到 (-pi, pi] 再检查适用
    上限，然后取 ``qp = K(theta_ref(t) + dTheta, phi(t)) + B(t + dTheta / omega_d) z~``，
    ``z~`` 的第一分量按定义取零。

    Args:
        long_term_b: 长期 B。
        torus: 环面表示。
        scales: 物理换算系数。
        t: 时刻，TU，从 J2000 TDB 起算。
        params: :class:`CharacterizationParameters`，或 B 列序的准 Floquet 坐标，形状 ``(6,)``。
        mode: ``"sync"`` 或 ``"matched"``。
        kernel_path: DE430 内核路径，缺省取 ``SPICE_KERNEL_DIR`` 下的 de430.bsp。

    Returns:
        地心 J2000 状态，km 与 km/s，形状 ``(6,)``。

    Raises:
        ValueError: 模式未知、坐标形状不对、时刻超出 B 的覆盖，或匹配相位落在
            分支切割 ±pi 附近。
    """
    _check_mode(mode)
    z = _check_state(params.z if isinstance(params, CharacterizationParameters) else params)
    reference = evaluate_b(long_term_b, t, kernel_path=kernel_path)
    if mode == "sync":
        return _inertial_state(reference, reference.b[0] @ z)
    w_d = torus.windows[0].in_plane.w_d
    d_theta = _check_matched_phase(
        float(
            params.d_theta
            if isinstance(params, CharacterizationParameters)
            else z[0] * scales.c_theta
        )
    )
    point, _ = evaluate_torus(torus, t, d_theta)
    shifted = z.copy()
    shifted[0] = 0.0
    basis = evaluate_b(long_term_b, t + d_theta / w_d, kernel_path=kernel_path).b[0]
    return _inertial_state(reference, point[0] + basis @ shifted - reference.rotating[0])


# ---------------------------------------------------------------------------
# 示例、验收判定与报告
# ---------------------------------------------------------------------------

#: 参数到状态再到参数的相对误差上限。
PARAMS_TOLERANCE = 1e-10
#: 状态到参数再到状态的位置误差上限，km。
STATE_TOLERANCE_KM = 1e-10
#: 匹配模式的 q1 残差上限。
Q1_TOLERANCE = 1e-10
#: 环面表示要求的窗口个数与合并覆盖范围，年（#997 的两个 ±60 年窗口）。
REQUIRED_TORUS_WINDOWS = 2
REQUIRED_TORUS_YEARS = (-60.0, 140.0)
#: 离网格 B 验收在覆盖范围内的取样点数。
_B_PROPAGATION_SAMPLES = 17
#: 独立传递的 B 与 ``evaluate_b`` 的相对差上限。两条路径的起点状态、起点 B 与积分
#: 弧长都不同，在覆盖范围内多点取样的实测最坏值在 1e-10 量级。
_B_PROPAGATION_TOLERANCE = 1e-10
#: 产物文件名与 manifest schema。
_PRODUCT_NAME = "six_parameter.npz"
_MANIFEST_NAME = "manifest.json"
_MANIFEST_SCHEMA = "e2m2e.six_parameter/1"


@dataclass(frozen=True)
class ResearchExpectation:
    """研究包 ``计算步骤说明.md`` 记录的 S46m 物理换算结果。

    五个标定值与全范围 kappa 取自研究包对 -449 到 +600 年长期 B 的标定。研究 B 相对
    本仓库某次选取的 B 有一个有效规范尺度 s：b1 乘 s、b2 除以 s、kappa 除以 s^2，于是
    c_theta 乘 s、s_r 除以 s。s 由 kappa 之比定出。规范不变量 c_theta s_r、
    c_theta kappa / s_r 与 kappa / s_r^2 对 s 不变，它们与文档值的相对差最大 2.1e-5，说明选取
    窗口的残余影响在 1e-5 到 2e-5 量级。rms|b1| rms|b2| 也与 s 无关，但随选取窗口改变。
    k_p 与 k_v 还依赖模态列的归一化。s_a 只依赖环面。属 ADR 0055 的结果性数值，
    只作人工对照，不进断言。

    Attributes:
        c_theta: 单位 q1 的沿轨相位，rad。
        s_r: 单位 p1 的尺寸偏差，km。
        s_a: 单位沿轨相位的沿轨偏移，km/rad。
        k_p: 单位 sqrt(2I) 的面内模态位置振幅，km。
        k_v: 单位 sqrt(2I) 的面外模态位置振幅，km。
        kappa: 全范围选取的剪切系数，用于确定规范尺度 s。
        product_full: 全范围选取的 rms|b1| 与 rms|b2| 乘积。
    """

    c_theta: float = 18.565
    s_r: float = 146803.0
    s_a: float = 46122.0
    k_p: float = 503803.0
    k_v: float = 167278.0
    kappa: float = -0.69793
    product_full: float = 11.2


#: S46m 的文档值。
S46M_EXPECT = ResearchExpectation()

#: 标定口径说明：窗口、规范与均方根口径。
CALIBRATION_NOTES: tuple[str, ...] = (
    "c_theta 与 s_a 取相位窗口 -40 到 +120 年内每第 10 个 0.5 天采样，"
    "s_r、k_p 与 k_v 取长期 B 全部采样上每第 4 个。",
    "c_theta 是 b1(t) = c_theta dK/dtheta(t) 在六个分量上的最小二乘系数。规范关系为 "
    "b1 乘 s、b2 除以 s、kappa 除以 s^2，因此 c_theta 乘 s、s_r 除以 s。",
    "s_a 是 dK/dtheta 位置部分的均方根（rms）模长乘 LU，只依赖环面。",
    "s_r 是 rhat . b2 位置部分的时间平均乘 LU。规范关系为 b2 除以 s，因此 s_r 除以 s。",
    "k_p 与 k_v 是两个模态列位置部分的均方根（rms）振幅乘 LU，A = k sqrt(2I) 给出的是 "
    "rms 振幅，不是峰值，两者还依赖模态列的归一化。",
    "文档值来自研究包对全范围 -449 到 +600 年长期 B 的标定。规范尺度 "
    "s = sqrt(kappa / kappa_doc) 由 kappa 之比定出，把本仓库的 B 换到文档规范。"
    "c_theta 与 s_r 的差异由 s 解释。规范不变量 c_theta s_r、c_theta kappa / s_r 与 "
    "kappa / s_r^2 与文档值的相对差最大 2.1e-5，说明选取窗口的残余影响在 1e-5 到 2e-5 量级。"
    "rms|b1| rms|b2| 与规范无关，但随选取窗口改变。",
)


@dataclass(frozen=True)
class ExampleResult:
    """一个模式的示例：构造参数、状态、读回参数与两个方向的往返误差。

    Attributes:
        mode: 变换模式，``"sync"`` 或 ``"matched"``。
        t: 示例时刻，TU。
        target: 构造状态所用的参数。
        state: 参数到状态得到的地心 J2000 状态，km 与 km/s。
        recovered: 由状态读回的参数。
        params_relative_error: 参数到状态再到参数，六个参数的归一化最大误差。
            线性分量按 1 km 的绝对下限折算，角度误差按 2 pi 取环差后乘模态振幅，
            同样按 1 km 归一化。
        state_position_error_km: 状态到参数再到状态的位置误差，km。
    """

    mode: str
    t: float
    target: CharacterizationParameters
    state: np.ndarray
    recovered: CharacterizationParameters
    params_relative_error: float
    state_position_error_km: float


#: 参数误差的绝对下限，km。接近零的线性分量按该量级计算相对误差，角度误差乘上
#: 模态振幅后也按该量级归一化，使 1e-12 km 的目标与小振幅角度不会假失败。
_PARAMETER_FLOOR_KM = 1.0


def _wrapped_angle_difference(recovered: float, target: float) -> float:
    """两个角度在 (-pi, pi] 上的环差。"""
    return float(np.mod(recovered - target + np.pi, 2.0 * np.pi) - np.pi)


def _parameter_error(
    target: CharacterizationParameters, recovered: CharacterizationParameters
) -> float:
    """六个参数的归一化误差，量纲为一。

    线性分量按 ``|out - value| / max(|value|, 1 km)``。角度先按 2 pi 取环差，再乘该模态
    的位置振幅折算成 km，按同一个 1 km 下限归一化，使小振幅的角误差按它对位置的
    实际影响计。接近零的分量有绝对下限，目标为零的线性分量也参与比较。作用量为零时
    模态角没有定义，不参与比较。
    """
    pairs = [
        (target.d_s, recovered.d_s, 0.0),
        (target.d_r, recovered.d_r, 0.0),
        (target.a_p, recovered.a_p, 0.0),
        (target.a_v, recovered.a_v, 0.0),
    ]
    if target.ip > 0.0:
        pairs.append((target.thp, recovered.thp, target.a_p))
    if target.iv > 0.0:
        pairs.append((target.thv, recovered.thv, target.a_v))
    errors = []
    for value, out, amplitude in pairs:
        if amplitude > 0.0:
            difference = _wrapped_angle_difference(out, value)
            errors.append(abs(difference) * amplitude / _PARAMETER_FLOOR_KM)
        else:
            errors.append(abs(out - value) / max(abs(value), _PARAMETER_FLOOR_KM))
    return float(max(errors, default=0.0))


def run_example(
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    scales: PhysicalScales,
    t: float,
    z: Sequence[float] | np.ndarray,
    mode: str,
    *,
    kernel_path: str | os.PathLike[str] | None = None,
) -> ExampleResult:
    """从参数到状态再回到参数，并反向走一遍，记录两个方向的往返误差。

    Args:
        long_term_b: 长期 B。
        torus: 环面表示。
        scales: 物理换算系数。
        t: 示例时刻，TU。
        z: 构造状态所用的准 Floquet 坐标，列序 (q1, p1, q2, p2, q3, p3)。
        mode: ``"sync"`` 或 ``"matched"``。
        kernel_path: DE430 内核路径，缺省取 ``SPICE_KERNEL_DIR`` 下的 de430.bsp。

    Returns:
        示例的构造参数、状态、读回参数与两个方向的往返误差。
    """
    target = replace(from_z(np.asarray(z, dtype=float), scales), mode=mode)
    state = params_to_state(long_term_b, torus, scales, t, z, mode, kernel_path=kernel_path)
    recovered = state_to_params(long_term_b, torus, scales, t, state, mode, kernel_path=kernel_path)
    back = params_to_state(long_term_b, torus, scales, t, recovered, mode, kernel_path=kernel_path)
    return ExampleResult(
        mode=mode,
        t=float(t),
        target=target,
        state=state,
        recovered=recovered,
        params_relative_error=_parameter_error(target, recovered),
        state_position_error_km=float(np.linalg.norm(back[:3] - state[:3])),
    )


def _propagated_b(
    long_term_b: LongTermB, t: float, kernel_path: str | os.PathLike[str] | None
) -> np.ndarray:
    """从节点独立传递的 ``B(t) = Phi_rot(t, t_j) B(t_j) exp(-D (t - t_j))``。

    ``evaluate_b`` 从前一个 0.5 天采样出发，这里从它所在的 2 天节点出发，起点状态、
    起点 B 与积分弧长都不同，两条路径只在积分误差内一致。
    """
    node_t = long_term_b.node_et / TU
    node = int(np.clip(np.searchsorted(node_t, t, side="right") - 1, 0, node_t.size - 1))
    tau = t - node_t[node]
    start = evaluate_b(long_term_b, node_t[node], kernel_path=kernel_path)
    ephemeris = De430Ephemeris.from_file(
        default_de430_path() if kernel_path is None else Path(kernel_path)
    )
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    _, stm = integrator.integrate(start.inertial[0], node_t[node], t, with_stm=True)
    assert stm is not None
    end = evaluate_b(long_term_b, t, kernel_path=kernel_path)
    phi = to_rotating(stm, end.axes[0:1], start.axes[0:1])[0]
    return phi @ long_term_b.node_b[node] @ expm(-long_term_b.d * tau)


def _off_grid_times(long_term_b: LongTermB) -> np.ndarray:
    """覆盖范围内均匀取样、避开采样点的时刻，TU。

    每个时刻取在某两个相邻 0.5 天采样之间的 0.3 处，覆盖 B 的第一个到最后一个
    采样区间，两端都包含在内。
    """
    sample_t = long_term_b.sample_et / TU
    indices = np.linspace(0, sample_t.size - 2, _B_PROPAGATION_SAMPLES).astype(int)
    return sample_t[indices] + 0.3 * (sample_t[indices + 1] - sample_t[indices])


def _torus_covers(torus: TorusRepresentation, t: float) -> bool:
    """时刻 ``t`` 是否落在它所用窗口的采样范围内。"""
    window = torus.windows[int(torus.window_index(t)[0])]
    years = t * TU / DAY_S / YEAR_DAYS
    return bool(window.year_start <= years <= window.year_end)


def evaluate_acceptance(
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    examples: Sequence[ExampleResult],
    *,
    kernel_path: str | os.PathLike[str] | None = None,
) -> tuple[AcceptanceCheck, ...]:
    """按任务要求的验收标准逐条判定六参数表征。

    互逆层看两个方向的往返误差，匹配层看 q1 残差，适用层看同步模式的沿轨偏移，
    覆盖层看示例时刻是否落在 B 与环面的覆盖内，B 层看采样点取存储值、覆盖范围内
    多个离网格时刻用独立 STM 传递并取最坏值。标定值与文档值的对照是结果性数值，
    写在报告与 manifest 的对照节里，不作判定。

    Args:
        long_term_b: 长期 B。
        torus: 环面表示。
        examples: 各模式的示例结果。
        kernel_path: DE430 内核路径，缺省取 ``SPICE_KERNEL_DIR`` 下的 de430.bsp。

    Returns:
        逐条判定，含实测值、判据与结论。
    """
    sample_t = long_term_b.sample_et / TU
    middle = sample_t.size // 2
    on_grid = float(sample_t[middle])

    def within(name: str, description: str, value: float, tolerance: float) -> AcceptanceCheck:
        """实测值不超过阈值的判定，判据文案由阈值生成。"""
        return AcceptanceCheck(
            name, description, float(value), f"<= {tolerance:g}", value <= tolerance
        )

    matched = [example for example in examples if example.mode == "matched"]
    required_start, required_end = REQUIRED_TORUS_YEARS
    sync = [example for example in examples if example.mode == "sync"]
    stored = evaluate_b(long_term_b, on_grid, kernel_path=kernel_path).b[0]
    b_differences = []
    for time in _off_grid_times(long_term_b):
        propagated = evaluate_b(long_term_b, float(time), kernel_path=kernel_path).b[0]
        independent = _propagated_b(long_term_b, float(time), kernel_path)
        b_differences.append(
            float(np.max(np.abs(propagated - independent)) / np.max(np.abs(independent)))
        )
    in_b = sum(1 for example in examples if sample_t[0] <= example.t <= sample_t[-1])
    in_torus = sum(1 for example in examples if _torus_covers(torus, example.t))

    return (
        within(
            "params_round_trip",
            "参数到状态再到参数的最大相对误差",
            max(example.params_relative_error for example in examples),
            PARAMS_TOLERANCE,
        ),
        within(
            "state_round_trip",
            "状态到参数再到状态的最大位置误差（km）",
            max(example.state_position_error_km for example in examples),
            STATE_TOLERANCE_KM,
        ),
        AcceptanceCheck(
            "matched_example",
            "匹配模式的示例个数",
            float(len(matched)),
            ">= 1",
            len(matched) >= 1,
        ),
        within(
            "matched_q1_residual",
            "匹配模式的最大 q1 残差",
            max((example.recovered.q1_residual for example in matched), default=0.0),
            Q1_TOLERANCE,
        ),
        AcceptanceCheck(
            "sync_example",
            "同步模式的示例个数",
            float(len(sync)),
            ">= 1",
            len(sync) >= 1,
        ),
        within(
            "sync_applicability",
            "同步模式示例的最大沿轨偏移（km）",
            max((abs(example.recovered.d_s) for example in sync), default=0.0),
            SYNC_APPLICABLE_KM,
        ),
        AcceptanceCheck(
            "example_in_b_coverage",
            "示例时刻落在 B 覆盖内的个数",
            float(in_b),
            f"== {len(examples)}",
            in_b == len(examples),
        ),
        AcceptanceCheck(
            "torus_window_count",
            "环面窗口的个数",
            float(len(torus.windows)),
            f"== {REQUIRED_TORUS_WINDOWS}",
            len(torus.windows) == REQUIRED_TORUS_WINDOWS,
        ),
        AcceptanceCheck(
            "torus_window_width",
            "环面窗口宽度与两倍半宽的最大差（年）",
            _torus_width_defect(torus),
            "<= 0",
            _torus_width_defect(torus) <= 0.0,
        ),
        AcceptanceCheck(
            "torus_coverage_gap",
            "环面窗口之间的最大空隙（年）",
            _torus_gap(torus),
            "<= 0",
            _torus_gap(torus) <= 0.0,
        ),
        AcceptanceCheck(
            "torus_coverage_start",
            "环面窗口合并覆盖的起点（年）",
            float(min(window.year_start for window in torus.windows)),
            f"<= {required_start:g}",
            min(window.year_start for window in torus.windows) <= required_start,
        ),
        AcceptanceCheck(
            "torus_coverage_end",
            "环面窗口合并覆盖的终点（年）",
            float(max(window.year_end for window in torus.windows)),
            f">= {required_end:g}",
            max(window.year_end for window in torus.windows) >= required_end,
        ),
        AcceptanceCheck(
            "example_in_torus_coverage",
            "示例时刻落在环面窗口内的个数",
            float(in_torus),
            f"== {len(examples)}",
            in_torus == len(examples),
        ),
        within(
            "b_on_grid",
            "采样点上 B 与存储值的最大差",
            float(np.max(np.abs(stored - long_term_b.sample_b[middle]))),
            0.0,
        ),
        within(
            "b_between_samples",
            f"覆盖范围内 {_B_PROPAGATION_SAMPLES} 个离网格时刻上 B 与独立 STM 传递的最大相对差",
            max(b_differences),
            _B_PROPAGATION_TOLERANCE,
        ),
    )


def _torus_gap(torus: TorusRepresentation) -> float:
    """按起点排序后相邻窗口之间的最大空隙，年，窗口相接时为零。"""
    ordered = sorted(torus.windows, key=lambda window: window.year_start)
    return float(
        max(
            (
                following.year_start - current.year_end
                for current, following in zip(ordered, ordered[1:], strict=False)
            ),
            default=0.0,
        )
    )


def _torus_width_defect(torus: TorusRepresentation) -> float:
    """各窗口宽度与两倍半宽的最大差，年，宽度都对时为零。"""
    return float(
        max(
            abs((window.year_end - window.year_start) - 2.0 * torus.half_years)
            for window in torus.windows
        )
    )


def _relative(value: float, expected: float) -> float:
    """相对差 ``|value - expected| / |expected|``。"""
    return abs(value - expected) / abs(expected)


def gauge_scale(scales: PhysicalScales, reference_kappa: float) -> float:
    """本仓库 B 相对参考剪切系数的规范尺度 s，``kappa_ref = kappa / s^2``。

    ``b1`` 乘 ``s``、``b2`` 除以 ``s`` 时 ``kappa`` 除以 ``s^2``，所以由两个剪切系数
    之比开方得到。参考值取研究包记录的同一窗口 ``kappa``。
    """
    return float(np.sqrt(scales.kappa / reference_kappa))


def canonical_invariants(scales: PhysicalScales, product: float | None = None) -> dict[str, float]:
    """规范不变量：前三项对规范尺度不变，``rms|b1| rms|b2|`` 与规范无关但随窗口改变。

    Args:
        scales: 物理换算系数。
        product: ``rms|b1| rms|b2|``，给出时一并返回。

    Returns:
        按名称索引的不变量。
    """
    invariants = {
        "c_theta_s_r": float(scales.c_theta * scales.s_r),
        "c_theta_kappa_over_s_r": float(scales.c_theta * scales.kappa / scales.s_r),
        "kappa_over_s_r_squared": float(scales.kappa / scales.s_r**2),
    }
    if product is not None:
        invariants["rms_b1_rms_b2"] = float(product)
    return invariants


def _gauge_invariants(
    scales: PhysicalScales, expected: ResearchExpectation, product: float | None
) -> dict[str, tuple[float, float]]:
    """规范不变量与文档值的对照，返回 ``(computed, expected)``。

    前三项对规范尺度不变，可直接与文档值比较。``rms|b1| rms|b2|`` 也与规范无关，
    但随选取窗口改变，未传入长期 B 时省略。
    """
    computed = canonical_invariants(scales)
    reference = {
        "c_theta_s_r": expected.c_theta * expected.s_r,
        "c_theta_kappa_over_s_r": expected.c_theta * expected.kappa / expected.s_r,
        "kappa_over_s_r_squared": expected.kappa / expected.s_r**2,
    }
    invariants = {name: (value, reference[name]) for name, value in computed.items()}
    if product is not None:
        invariants["rms_b1_rms_b2"] = (product, expected.product_full)
    return invariants


def format_report(
    scales: PhysicalScales,
    examples: Sequence[ExampleResult],
    checks: Sequence[AcceptanceCheck],
    *,
    product: float | None = None,
) -> str:
    """标定值、与文档值的对照、各模式示例与逐条验收判定的文本报告。"""
    expected = S46M_EXPECT
    scale = gauge_scale(scales, expected.kappa)
    invariants = _gauge_invariants(scales, expected, product)
    lines = [
        f"c_theta {scales.c_theta:.6f}（文档 {expected.c_theta:g}，"
        f"相对差 {_relative(scales.c_theta, expected.c_theta):.3e}）",
        f"s_r {scales.s_r:.1f} km（文档 {expected.s_r:.0f}，"
        f"相对差 {_relative(scales.s_r, expected.s_r):.3e}）",
        f"s_a {scales.s_a:.1f} km/rad（文档 {expected.s_a:.0f}，"
        f"相对差 {_relative(scales.s_a, expected.s_a):.3e}）",
        f"k_p {scales.k_p:.1f} km（文档 {expected.k_p:.0f}，"
        f"相对差 {_relative(scales.k_p, expected.k_p):.3e}）",
        f"k_v {scales.k_v:.1f} km（文档 {expected.k_v:.0f}，"
        f"相对差 {_relative(scales.k_v, expected.k_v):.3e}）",
        f"规范尺度 s {scale:.6f}：c_theta 乘 s 为 {scales.c_theta * scale:.6f}"
        f"（文档 {expected.c_theta:g}），s_r 除以 s 为 {scales.s_r / scale:.1f} km"
        f"（文档 {expected.s_r:.0f}）",
        "规范不变量 "
        + "、".join(
            f"{name} {value:.6g}（文档 {reference:.6g}，相对差 {_relative(value, reference):.3e}）"
            for name, (value, reference) in invariants.items()
        ),
        f"b1 与 c_theta dK/dtheta 的相对残差中位数 {scales.c_theta_rel_resid_median:.3e}，"
        f"最大 {scales.c_theta_rel_resid_max:.3e}",
        f"rhat . b1 的时间平均 {scales.tangent_mean_radial:.3e} km",
    ]
    lines.extend(CALIBRATION_NOTES)
    for example in examples:
        params = example.recovered
        lines.append(
            f"示例 {example.mode}：dTheta {params.d_theta:.8f} rad，dS {params.d_s:.6f} km，"
            f"dR {params.d_r:.6f} km，A_p {params.a_p:.6f} km，A_v {params.a_v:.6f} km，"
            f"参数往返相对误差 {example.params_relative_error:.3e}，"
            f"状态往返位置误差 {example.state_position_error_km:.3e} km"
        )
        if example.mode == "matched":
            lines.append(f"  q1 残差 {params.q1_residual:.3e}")
        elif not params.sync_applicable:
            lines.append(
                f"  沿轨偏移 {abs(params.d_s):.1f} km 超过同步映射的适用范围 "
                f"{SYNC_APPLICABLE_KM:g} km，同步读数不可用，请改用匹配模式"
            )
    for check in checks:
        lines.append(
            f"{check.description}：{check.value:.6g}（判据 {check.criterion}）"
            f"{'通过' if check.passed else '失败'}"
        )
    lines.append(
        "验收结论：" + ("全部通过" if all(check.passed for check in checks) else "存在失败项")
    )
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# 产物与命令行
# ---------------------------------------------------------------------------

#: 示例的六个物理量：沿轨偏移、尺寸偏差、面内与面外振幅、两个模态角。
_EXAMPLE_SYNC = dict(d_s_km=5.0, d_r_km=10.0, a_p_km=5.0, a_v_km=2.0, thp=0.3, thv=1.1)
#: 匹配模式示例取内相位偏移 0.5 rad，沿轨偏移超出同步映射的适用范围。
_EXAMPLE_MATCHED = dict(d_theta=0.5, d_r_km=100.0, a_p_km=5.0, a_v_km=2.0, thp=0.3, thv=1.1)
#: 示例时刻相对 ET 0 的天数。取在 0.5 天采样网格之外，变换走 STM 传递的 B。
EXAMPLE_EPOCH_DAYS = 0.37


def _sha256(path: Path) -> str:
    """文件的 SHA-256 校验和。"""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _file_entry(path: Path) -> dict[str, object]:
    """文件的名称、字节数与 SHA-256。"""
    return {"name": path.name, "bytes": path.stat().st_size, "sha256": _sha256(path)}


def _input_entry(manifest_path: Path, product_name: str) -> dict[str, object]:
    """输入产物的记录：产物文件与它的 manifest。"""
    return {
        **_file_entry(manifest_path.parent / product_name),
        "manifest": manifest_path.name,
        "manifest_sha256": _sha256(manifest_path),
    }


def _parameters_arrays(params: CharacterizationParameters, prefix: str) -> dict[str, np.ndarray]:
    """一组参数的 npz 数组。"""
    return {
        f"{prefix}z": params.z,
        f"{prefix}x": params.x,
        f"{prefix}q1": np.asarray(params.q1),
        f"{prefix}p1": np.asarray(params.p1),
        f"{prefix}ip": np.asarray(params.ip),
        f"{prefix}thp": np.asarray(params.thp),
        f"{prefix}iv": np.asarray(params.iv),
        f"{prefix}thv": np.asarray(params.thv),
        f"{prefix}d_theta": np.asarray(params.d_theta),
        f"{prefix}d_s": np.asarray(params.d_s),
        f"{prefix}d_r": np.asarray(params.d_r),
        f"{prefix}a_p": np.asarray(params.a_p),
        f"{prefix}a_v": np.asarray(params.a_v),
        f"{prefix}mode": np.asarray(params.mode),
        f"{prefix}tau": np.asarray(params.tau),
        f"{prefix}q1_residual": np.asarray(params.q1_residual),
    }


def _parameters_from_arrays(data: Any, prefix: str) -> CharacterizationParameters:
    """由 npz 数组读回一组参数。"""
    return CharacterizationParameters(
        z=np.asarray(data[f"{prefix}z"]),
        x=np.asarray(data[f"{prefix}x"]),
        q1=float(data[f"{prefix}q1"]),
        p1=float(data[f"{prefix}p1"]),
        ip=float(data[f"{prefix}ip"]),
        thp=float(data[f"{prefix}thp"]),
        iv=float(data[f"{prefix}iv"]),
        thv=float(data[f"{prefix}thv"]),
        d_theta=float(data[f"{prefix}d_theta"]),
        d_s=float(data[f"{prefix}d_s"]),
        d_r=float(data[f"{prefix}d_r"]),
        a_p=float(data[f"{prefix}a_p"]),
        a_v=float(data[f"{prefix}a_v"]),
        mode=str(data[f"{prefix}mode"].item()),
        tau=float(data[f"{prefix}tau"]),
        q1_residual=float(data[f"{prefix}q1_residual"]),
    )


def _example_arrays(example: ExampleResult, index: int) -> dict[str, np.ndarray]:
    """一个示例的 npz 数组。"""
    prefix = f"e{index}_"
    return {
        **_parameters_arrays(example.target, f"{prefix}target_"),
        **_parameters_arrays(example.recovered, f"{prefix}recovered_"),
        f"{prefix}t": np.asarray(example.t),
        f"{prefix}state": example.state,
        f"{prefix}params_relative_error": np.asarray(example.params_relative_error),
        f"{prefix}state_position_error_km": np.asarray(example.state_position_error_km),
    }


def _example_from_arrays(data: Any, index: int) -> ExampleResult:
    """由 npz 数组读回一个示例。"""
    prefix = f"e{index}_"
    return ExampleResult(
        mode=str(data[f"{prefix}target_mode"].item()),
        t=float(data[f"{prefix}t"]),
        target=_parameters_from_arrays(data, f"{prefix}target_"),
        state=np.asarray(data[f"{prefix}state"]),
        recovered=_parameters_from_arrays(data, f"{prefix}recovered_"),
        params_relative_error=float(data[f"{prefix}params_relative_error"]),
        state_position_error_km=float(data[f"{prefix}state_position_error_km"]),
    )


def _window_years(long_term_b: LongTermB | None) -> list[float]:
    """长期 B 的覆盖窗口，年。"""
    if long_term_b is None:
        return []
    return [
        float(long_term_b.sample_et[0] / DAY_S / YEAR_DAYS),
        float(long_term_b.sample_et[-1] / DAY_S / YEAR_DAYS),
    ]


def _window_entry(
    long_term_b: LongTermB | None,
    torus: TorusRepresentation | None,
    examples: Sequence[ExampleResult],
) -> dict[str, object]:
    """manifest 的窗口记录：B 的覆盖、环面各窗口的年数范围与示例时刻。"""
    return {
        "b_years": _window_years(long_term_b),
        "torus_windows": [
            {
                "center_years": window.center_years,
                "year_start": window.year_start,
                "year_end": window.year_end,
            }
            for window in (torus.windows if torus is not None else ())
        ],
        "example_years": [float(example.t * TU / DAY_S / YEAR_DAYS) for example in examples],
    }


def _example_entry(example: ExampleResult) -> dict[str, object]:
    """manifest 里的一个示例记录。"""
    params = example.recovered
    return {
        "mode": example.mode,
        "t_tu": example.t,
        "d_theta_rad": params.d_theta,
        "d_s_km": params.d_s,
        "d_r_km": params.d_r,
        "a_p_km": params.a_p,
        "a_v_km": params.a_v,
        "thp_rad": params.thp,
        "thv_rad": params.thv,
        "tau_tu": params.tau,
        "q1_residual": params.q1_residual,
        "sync_applicable": params.sync_applicable,
        "params_relative_error": example.params_relative_error,
        "state_position_error_km": example.state_position_error_km,
    }


def write_products(
    scales: PhysicalScales,
    examples: Sequence[ExampleResult],
    checks: Sequence[AcceptanceCheck],
    out_dir: str | os.PathLike[str],
    *,
    long_term_b: LongTermB | None = None,
    torus: TorusRepresentation | None = None,
    b_manifest: str | os.PathLike[str] | None = None,
    torus_manifest: str | os.PathLike[str] | None = None,
    command: Sequence[str] | None = None,
) -> Path:
    """把物理换算系数与示例写成 npz 与 manifest，返回 manifest 路径。

    manifest 记录窗口、标定口径、标定值、与文档值的对照、各模式示例、验收判定、
    输入产物与产物文件的校验和，以及重跑命令。

    Args:
        scales: 物理换算系数。
        examples: 各模式的示例结果。
        checks: 验收判定。
        out_dir: 产物目录，不存在时创建。
        long_term_b: 长期 B，给出时在 manifest 里记它的覆盖窗口。
        torus: 环面表示，给出时在 manifest 里记各窗口的年数范围。
        b_manifest: #992 长期 B 产物的 manifest 路径。
        torus_manifest: #997 环面产物的 manifest 路径。
        command: 重跑命令，写进 manifest。

    Returns:
        manifest 路径。
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    product = out / _PRODUCT_NAME
    arrays: dict[str, np.ndarray] = {field: np.asarray(getattr(scales, field)) for field in _FIELDS}
    for index, example in enumerate(examples):
        arrays.update(_example_arrays(example, index))
    np.savez_compressed(product, **arrays)

    expected = S46M_EXPECT
    computed = asdict(scales)
    product_rms = column_rms(long_term_b)[2] if long_term_b is not None else None
    scale_factor = gauge_scale(scales, expected.kappa)
    gauge_invariants = _gauge_invariants(scales, expected, product_rms)
    invariant_note = "前三项对规范尺度不变，并与文档值吻合。"
    if product_rms is not None:
        invariant_note += "rms|b1| rms|b2| 也与规范无关，但随选取窗口改变。"
    manifest: dict[str, object] = {
        "schema": _MANIFEST_SCHEMA,
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "calibration": {
            "phase_window_years": list(PHASE_WINDOW_YEARS),
            "phase_stride": PHASE_STRIDE,
            "size_stride": SIZE_STRIDE,
            "notes": list(CALIBRATION_NOTES),
        },
        "scales": computed,
        "expected": {**asdict(expected), "source": "研究包 计算步骤说明.md 第二步"},
        "window": _window_entry(long_term_b, torus, examples),
        "comparison": {
            "window_years": _window_years(long_term_b),
            "note": (
                "文档值来自研究包对全范围 -449 到 +600 年长期 B 的标定。规范尺度 s 由 "
                "kappa 之比定出，c_theta 与 s_r 的差异由 s 解释。三个规范不变量与文档值"
                "相对差最大 2.1e-5，说明选取窗口的残余影响在 1e-5 到 2e-5 量级。"
            ),
            "gauge_scale": scale_factor,
            "gauge_relation": (
                "s = sqrt(kappa / kappa_doc)，b1 乘 s、b2 除以 s、kappa 除以 s^2、"
                "s_r 除以 s、c_theta 乘 s"
            ),
            "invariants": {
                name: {
                    "computed": value,
                    "expected": reference,
                    "relative_difference": _relative(value, reference),
                }
                for name, (value, reference) in gauge_invariants.items()
            },
            "invariant_note": invariant_note,
            **{
                name: {
                    "computed": computed[name],
                    "expected": getattr(expected, name),
                    "relative_difference": _relative(computed[name], getattr(expected, name)),
                }
                for name in ("c_theta", "s_r", "s_a", "k_p", "k_v")
            },
        },
        "examples": [_example_entry(example) for example in examples],
        "acceptance": [asdict(check) for check in checks],
        "files": [_file_entry(product)],
    }
    if command is not None:
        manifest["command"] = list(command)
    if b_manifest is not None or torus_manifest is not None:
        inputs: dict[str, object] = {}
        if b_manifest is not None:
            inputs["long_term_b"] = _input_entry(Path(b_manifest), "long_term_b.npz")
        if torus_manifest is not None:
            inputs["torus"] = _input_entry(Path(torus_manifest), "torus.npz")
        manifest["input"] = inputs
    manifest_path = out / _MANIFEST_NAME
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return manifest_path


def load_products(
    manifest_path: str | os.PathLike[str],
) -> tuple[PhysicalScales, tuple[ExampleResult, ...]]:
    """按 manifest 读回物理换算系数与示例，先核对产物文件的校验和。

    Args:
        manifest_path: manifest 路径，产物文件在同一目录。

    Returns:
        物理换算系数与各模式的示例。

    Raises:
        ValueError: manifest 的 schema 不是本版本，或产物文件缺失、校验和与 manifest 不符。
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
        scales = PhysicalScales(**{field: float(data[field]) for field in _FIELDS})
        examples = tuple(
            _example_from_arrays(data, index) for index in range(len(manifest["examples"]))
        )
    return scales, examples


def main(argv: Sequence[str] | None = None) -> int:
    """命令行入口：读长期 B 与环面产物，标定、跑两种模式的示例并写出产物。"""
    parser = argparse.ArgumentParser(description="S46m 的六参数表征与相位匹配正反变换（#993）。")
    parser.add_argument("--run", action="store_true", help="标定并写出产物")
    parser.add_argument("--b", type=Path, help="#992 长期 B 产物的 manifest 路径")
    parser.add_argument("--torus", type=Path, help="#997 环面产物的 manifest 路径")
    parser.add_argument(
        "--output",
        type=Path,
        default=_ROOT / "scripts" / "research" / "output" / "six_parameter_s46m",
        help="产物目录",
    )
    parser.add_argument(
        "--epoch-days",
        type=float,
        default=EXAMPLE_EPOCH_DAYS,
        help="示例时刻相对 ET 0 的天数",
    )
    args = parser.parse_args(argv)
    if not args.run:
        parser.error("当前只有 --run 一项功能。")
    if args.b is None or args.torus is None:
        parser.error("--run 需要 --b 与 --torus。")

    try:
        long_term_b = load_long_term_b(args.b)
        torus = load_torus(args.torus)
        scales = compute_physical_scales(long_term_b, torus)
    except ValueError as error:
        print(f"标定失败：{error}")
        return 1

    t = args.epoch_days * DAY_S / TU
    targets = (
        (
            "sync",
            to_z(
                q1=_EXAMPLE_SYNC["d_s_km"] / (scales.s_a * scales.c_theta),
                p1=_EXAMPLE_SYNC["d_r_km"] / scales.s_r,
                ip=(_EXAMPLE_SYNC["a_p_km"] / scales.k_p) ** 2 / 2.0,
                thp=_EXAMPLE_SYNC["thp"],
                iv=(_EXAMPLE_SYNC["a_v_km"] / scales.k_v) ** 2 / 2.0,
                thv=_EXAMPLE_SYNC["thv"],
            ),
        ),
        (
            "matched",
            to_z(
                q1=_EXAMPLE_MATCHED["d_theta"] / scales.c_theta,
                p1=_EXAMPLE_MATCHED["d_r_km"] / scales.s_r,
                ip=(_EXAMPLE_MATCHED["a_p_km"] / scales.k_p) ** 2 / 2.0,
                thp=_EXAMPLE_MATCHED["thp"],
                iv=(_EXAMPLE_MATCHED["a_v_km"] / scales.k_v) ** 2 / 2.0,
                thv=_EXAMPLE_MATCHED["thv"],
            ),
        ),
    )
    try:
        examples = tuple(run_example(long_term_b, torus, scales, t, z, mode) for mode, z in targets)
        checks = evaluate_acceptance(long_term_b, torus, examples)
    except ValueError as error:
        print(f"示例失败：{error}")
        return 1
    manifest = write_products(
        scales,
        examples,
        checks,
        args.output,
        long_term_b=long_term_b,
        torus=torus,
        b_manifest=args.b,
        torus_manifest=args.torus,
        command=[
            "python",
            "scripts/research/six_parameter.py",
            "--run",
            "--b",
            str(args.b),
            "--torus",
            str(args.torus),
            "--output",
            str(args.output),
            "--epoch-days",
            str(args.epoch_days),
        ],
    )
    try:
        load_products(manifest)
    except ValueError as error:
        print(f"产物校验失败：{error}")
        return 1
    print(format_report(scales, examples, checks, product=column_rms(long_term_b)[2]))
    print(f"产物：{manifest}")
    return 0 if all(check.passed for check in checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
