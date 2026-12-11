"""研究包 A1 到 C0a 验证的复现（#1004）。

研究包 ``dro_ephem_model_20261206`` 的 ``validation/dm_val_*`` 是任务要求，本模块按它们
复现三组验证：A1 的 Fourier 与格点、A3 的非线性传播、B2 的作用量与二阶漂移、
B3 的时间平移变换缺陷、B4 的族方向、C0a 的 22 个检验目标。

研究记录只作人工对照（ADR 0055），不进入断言。默认 pytest 只跑合成数据与短弧，
100 年长弧由 ``run_validation.py`` 手动运行。

模块只被 ``scripts/`` 下的研究入口与 ``tests/tools/`` 的回归测试使用。
"""

from __future__ import annotations

import json
import math
import multiprocessing
import sys
import zipfile
import zlib
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
from scipy.linalg import expm

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.b_gauge import shear_gauge  # noqa: E402
from scripts.research.dro_model.errors import ProductFileError  # noqa: E402
from scripts.research.dro_model.lattice import lattice  # noqa: E402
from scripts.research.dro_model.manifest import LEGACY_SCHEMAS, read_manifest  # noqa: E402
from scripts.research.dro_model.naff import naff  # noqa: E402
from scripts.research.dro_model.products import (  # noqa: E402
    LongTermB,
    PhysicalScales,
    SixParameter,
    Torus,
)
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
from scripts.research.ephem_dro_reference import rotating_axes, to_rotating  # noqa: E402
from scripts.research.ephem_dro_torus import evaluate_torus  # noqa: E402
from scripts.research.long_term_b import evaluate_b  # noqa: E402
from scripts.research.six_parameter import params_to_state, state_to_params  # noqa: E402

__all__ = [
    "A1_RECORD",
    "A3_RECORD",
    "B2_RECORD",
    "B3_SHIFTS",
    "B3_RECORD",
    "B4_RECORD",
    "C0A_RECORD",
    "DAY_S",
    "LU",
    "OMEGA_E",
    "PHYSICAL",
    "SYMPLECTIC_J",
    "SYMPLECTIC_JS",
    "TU",
    "ActionDrift",
    "MATCHED_ROUNDTRIP_KM",
    "FamilyDirection",
    "FourierValidation",
    "NonlinearValidation",
    "PhaseShiftValidation",
    "ReferenceContext",
    "TargetComparison",
    "build_context",
    "fourier_validation",
    "load_long_term_b",
    "load_reference_arrays",
    "load_scales",
    "load_torus",
    "nonlinear_validation",
    "phase_shift_validation",
    "family_direction",
    "action_drift",
    "target_comparison",
    "reference_floor",
    "target_objects",
]

#: 一年的天数，取值与研究包相同。
YEAR_DAYS = 365.25
#: 四个外频（l、l'、D、F 的平均变率），rad/TU，取自研究包 `core/dm_constants.m`。
OMEGA_E = np.array([0.99154828857, 0.07480066375, 0.92519871658, 1.00402177967])
#: 辛矩阵 J。
SYMPLECTIC_J = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])
#: 分块对角的 J_s，列序 (q1, p1, q2, p2, q3, p3)。
_J2 = np.array([[0.0, 1.0], [-1.0, 0.0]])
SYMPLECTIC_JS = np.block(
    [
        [_J2, np.zeros((2, 2)), np.zeros((2, 2))],
        [np.zeros((2, 2)), _J2, np.zeros((2, 2))],
        [np.zeros((2, 2)), np.zeros((2, 2)), _J2],
    ]
)
#: 无量纲状态到 km 与 km/s 的换算。
PHYSICAL = np.array([LU] * 3 + [LU / TU] * 3)

#: 研究记录（`计算步骤说明.md` 与 README 第 6 节），只作人工对照，不进入断言。
A1_RECORD = {
    "lattice_fraction": 0.915,
    "in_plane_residual_min": 0.09,
    "in_plane_residual_max": 0.20,
}
A3_RECORD = {
    "relative_error_10d": 6.5e-5,
    "relative_error_1y": 2.5e-3,
    "relative_error_100y": 7.6e-2,
}
B2_RECORD = {"in_plane": -7.19, "vertical": -17.09, "mixed": -265.0}
#: B3 的相位偏移，rad。研究结果的顺序与之对应。
B3_SHIFTS = np.array([0.0, 0.01, 0.1, 0.3, 1.0, math.pi / 2.0, math.pi])
B3_RECORD = np.array([0.0021, 0.0005, 0.014, 0.041, 0.084, 0.098, 0.168])
B4_RECORD = {"S46b": {"true_km": 685.2, "read_km": 680.0, "relative_difference": -0.007}}
C0A_RECORD = {
    "S46m": {"size_km": 2.83, "in_plane_km": 8.5, "out_of_plane_km": 0.46, "along_track_km": 4.5},
    "S46b": {"size_km": 1.01, "in_plane_km": 3.2},
}


# ---------------------------------------------------------------------------
# 结果文件读取与上下文
# ---------------------------------------------------------------------------


def _manifest(path: str | Path) -> dict[str, Any]:
    """读一份研究结果文件的 manifest，按其 tool 核对 schema 与校验和。"""
    target = Path(path)
    payload = json.loads(target.read_text(encoding="utf-8"))
    tool = str(payload.get("tool", ""))
    if not tool:
        schema = payload.get("schema")
        for candidate, schemas in LEGACY_SCHEMAS.items():
            if schema in schemas:
                tool = candidate
                break
    if not tool:
        raise ProductFileError(f"{target} 没有 tool 字段，schema 也不在旧编号表里。")
    return read_manifest(target, tool=tool)


def _product_arrays(path: str | Path) -> dict[str, np.ndarray]:
    """读 manifest 指向的唯一 npz 结果文件。"""
    target = Path(path)
    payload = _manifest(target)
    names = [
        str(entry["name"])
        for entry in payload.get("files", ())
        if str(entry["name"]).endswith(".npz")
    ]
    if len(names) != 1:
        raise ProductFileError(f"{target} 指向 {len(names)} 个 npz 结果文件，应为一个。")
    with np.load(target.parent / names[0]) as data:
        return {name: np.asarray(data[name]) for name in data.files}


def load_long_term_b(path: str | Path) -> LongTermB:
    """按 manifest 读回长期准 Floquet 变换 B(t)。"""
    target = Path(path)
    payload = _manifest(target)
    with np.load(target.parent / _npz_name(payload)) as data:
        values = {name: np.asarray(data[name]) for name in data.files}
    window = None
    if "select_window" not in values:
        node_et = values["node_et"]
        window = (
            float(node_et[0]) / DAY_S / YEAR_DAYS,
            float(node_et[-1]) / DAY_S / YEAR_DAYS,
        )
    return LongTermB.from_arrays(values, select_window=window)


def load_torus(path: str | Path) -> Torus:
    """按 manifest 读回环面表示。"""
    return Torus.from_arrays(_product_arrays(path))


def load_scales(path: str | Path) -> PhysicalScales:
    """按 manifest 读回六参数标定的物理换算系数。"""
    return SixParameter.from_arrays(_product_arrays(path)).scales


def load_reference_arrays(path: str | Path) -> dict[str, np.ndarray] | None:
    """按 manifest 读回参考轨道结果文件。不给路径时返回 None。"""
    return None if path is None else _product_arrays(path)


def _npz_name(payload: dict[str, Any]) -> str:
    """manifest 里唯一的 npz 结果文件名。"""
    names = [
        str(entry["name"])
        for entry in payload.get("files", ())
        if str(entry["name"]).endswith(".npz")
    ]
    if len(names) != 1:
        raise ProductFileError(f"manifest 指向 {len(names)} 个 npz 结果文件，应为一个。")
    return names[0]


@dataclass(frozen=True, eq=False)
class ReferenceContext:
    """一条参考轨道的验证上下文。

    Attributes:
        name: 参考轨道名，例如 S46m。
        long_term_b: 长期准 Floquet 变换 B(t)。
        torus: 环面表示。
        scales: 物理换算系数。
        ephemeris: DE430 星历。
        integrator: 批量 GBS 积分器。
        node_et: 节点历元，s。
        node_states: 节点状态，LU 与 LU/TU。
        sample_et: 0.5 天采样历元，s。
        sample_states: 采样状态，LU 与 LU/TU。
        sample_axes: 采样时刻的旋转系，形状 ``(N, 3, 3)``。
        moon_relative_position: 采样时刻的月心旋转系位置，LU。
        moon_relative_velocity: 采样时刻的月心旋转系速度，LU/TU。
        anchor_index: 锚定节点（ET -0.5 天）的下标。
    """

    name: str
    long_term_b: LongTermB
    torus: Torus
    scales: PhysicalScales
    ephemeris: De430Ephemeris
    integrator: BatchIntegrator
    node_et: np.ndarray
    node_states: np.ndarray
    sample_et: np.ndarray
    sample_states: np.ndarray
    sample_axes: np.ndarray
    moon_relative_position: np.ndarray
    moon_relative_velocity: np.ndarray
    anchor_index: int


def build_context(
    name: str,
    long_term_b_path: str | Path,
    torus_path: str | Path,
    scales_path: str | Path,
    *,
    reference_path: str | Path | None = None,
    kernel_path: str | Path | None = None,
    corrected: bool = False,
) -> ReferenceContext:
    """装配一条参考轨道的验证上下文。

    Args:
        name: 参考轨道名。
        long_term_b_path: 长期准 Floquet 变换 B(t) 结果文件的 manifest。
        torus_path: 环面表示结果文件的 manifest。
        scales_path: 六参数标定结果文件的 manifest。
        reference_path: 参考轨道结果文件的 manifest。不给时采样状态取自 B(t)。
        kernel_path: DE430 内核路径，缺省取 ``SPICE_KERNEL_DIR`` 下的 de430.bsp。
        corrected: 是否对 B(t) 做剪切规范修正。

    Returns:
        验证上下文。

    Raises:
        ValueError: 节点与采样网格不匹配，或找不到锚定节点。
    """
    long_term_b = load_long_term_b(long_term_b_path)
    if corrected:
        long_term_b = shear_gauge(long_term_b).corrected
    torus = load_torus(torus_path)
    scales = load_scales(scales_path)
    ephemeris = De430Ephemeris.from_file(
        default_de430_path() if kernel_path is None else Path(kernel_path)
    )
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    orbit = load_reference_arrays(reference_path) if reference_path is not None else None
    if orbit is not None:
        sample_et = np.asarray(orbit["sample_et"], dtype=float)
        sample_states = np.asarray(orbit["sample_states"], dtype=float)
        node_et = np.asarray(orbit["node_et"], dtype=float)
    else:
        sample_et = np.asarray(long_term_b.sample_et, dtype=float)
        sample_states = np.asarray(long_term_b.sample_states, dtype=float)
        node_et = np.asarray(long_term_b.node_et, dtype=float)
    if sample_et.size != 4 * (node_et.size - 1) + 1:
        raise ValueError(f"节点与采样网格不匹配：{node_et.size} 个节点，{sample_et.size} 个采样。")
    node_states = sample_states[::4]
    moon = ephemeris.evaluate_double(sample_et)
    sample_axes = rotating_axes(moon.positions[:, 0], moon.velocities[:, 0])
    rho = np.einsum("nji,nj->ni", sample_axes, sample_states[:, :3] - moon.positions[:, 0])
    prho = np.einsum("nji,nj->ni", sample_axes, sample_states[:, 3:] - moon.velocities[:, 0])
    anchor = np.flatnonzero(np.abs(node_et + 0.5 * DAY_S) < 1.0)
    if anchor.size != 1:
        raise ValueError(f"{name} 的节点网格上没有唯一的 ET -0.5 天节点。")
    return ReferenceContext(
        name=name,
        long_term_b=long_term_b,
        torus=torus,
        scales=scales,
        ephemeris=ephemeris,
        integrator=integrator,
        node_et=node_et,
        node_states=node_states,
        sample_et=sample_et,
        sample_states=sample_states,
        sample_axes=sample_axes,
        moon_relative_position=rho,
        moon_relative_velocity=prho,
        anchor_index=int(anchor[0]),
    )


# ---------------------------------------------------------------------------
# A1：B 元素的 Fourier 与格点
# ---------------------------------------------------------------------------


@dataclass(frozen=True, eq=False)
class FourierValidation:
    """A1 的结果：36 个 B 元素的谱线与截断残差。

    Attributes:
        tag: 参考轨道名。
        btag: 长期准 Floquet 变换 B(t) 的标识。
        half_years: 分析窗口的半宽，年。
        n_lines: 每个元素取的正频率谱线数。
        omega_d: 格点基频，rad/TU。
        residual: 各元素相对 rms 截断残差，形状 ``(6, 6)``。
        column_residual: 各列残差的行最大值，形状 ``(6,)``。
        lattice_fraction: 正频率谱线平方幅度落在格点上的比例。
        first_line_fraction: 各元素最强一条谱线的平方幅度落在格点上的比例。
        lattice_line_count: 落在格点上的谱线数。
        total_line_count: 参与统计的正频率谱线数。
        omega: 各条谱线的频率，形状 ``(36, n_terms)``，不足处填 NaN。
        amplitude: 各条谱线的幅度。
        cosine: 实形式余弦系数。
        sine: 实形式正弦系数。
        m: 最近格点值的 m。
        k: 最近格点值的 k，形状 ``(36, n_terms, 4)``。
        is_lattice: 各条谱线是否落在格点上。
        error: 各条谱线与最近格点值的差，rad/TU。
        count: 各元素实际提取的谱线数。
        constant: 各元素的常数项。
        rms: 各元素去常数后的 rms。
    """

    tag: str
    btag: str
    half_years: float
    n_lines: int
    omega_d: float
    residual: np.ndarray
    column_residual: np.ndarray
    lattice_fraction: float
    first_line_fraction: float
    lattice_line_count: int
    total_line_count: int
    omega: np.ndarray
    amplitude: np.ndarray
    cosine: np.ndarray
    sine: np.ndarray
    m: np.ndarray
    k: np.ndarray
    is_lattice: np.ndarray
    error: np.ndarray
    count: np.ndarray
    constant: np.ndarray
    rms: np.ndarray

    def arrays(self) -> dict[str, np.ndarray]:
        """结果文件 npz 的字段。"""
        return {
            name: np.asarray(getattr(self, name))
            for name in (
                "residual",
                "column_residual",
                "omega",
                "amplitude",
                "cosine",
                "sine",
                "m",
                "k",
                "is_lattice",
                "error",
                "count",
                "constant",
                "rms",
            )
        }


def _odd_window(years: np.ndarray, half_years: float) -> np.ndarray:
    """|year| <= half_years 的样本下标，个数取奇数，使窗口中心落在采样上。"""
    index = np.flatnonzero(np.abs(years) <= half_years)
    if index.size == 0:
        raise ValueError(f"±{half_years:g} 年内没有采样。")
    if index.size % 2 == 0:
        index = index[:-1]
    return index


def fourier_validation(
    context: ReferenceContext,
    *,
    half_years: float = 100.0,
    n_lines: int = 15,
    report: Callable[[str], None] | None = None,
) -> FourierValidation:
    """A1：B 元素的 NAFF 谱线、格点识别与列截断残差。

    每个元素在 ±``half_years`` 年的 0.5 天采样上做 NAFF，取 ``2 * n_lines`` 个复谱线，
    正频率部分按实形式 ``C cos(w t) + S sin(w t)`` 给出，再用 ``m omega_D + k.omega_E``
    分类。截断残差是 NAFF 加权残差 rms 与去常数信号 rms 之比。

    Args:
        context: 验证上下文。
        half_years: 分析窗口的半宽，年。
        n_lines: 每个元素取的正频率谱线数。
        report: 进度回调。

    Returns:
        谱线表、残差矩阵与格点比例。
    """
    log = report if report is not None else (lambda _message: None)
    long_term_b = context.long_term_b
    years = context.sample_et / DAY_S / YEAR_DAYS
    index = _odd_window(years, half_years)
    t = context.sample_et[index] / TU
    t = t - 0.5 * (t[0] + t[-1])
    terms = 2 * n_lines
    omega = np.full((36, terms), np.nan)
    amplitude = np.full((36, terms), np.nan)
    cosine = np.full((36, terms), np.nan)
    sine = np.full((36, terms), np.nan)
    m = np.zeros((36, terms), dtype=int)
    k = np.zeros((36, terms, 4), dtype=int)
    is_lattice = np.zeros((36, terms), dtype=bool)
    error = np.full((36, terms), np.nan)
    count = np.zeros(36, dtype=int)
    constant = np.zeros(36)
    rms = np.zeros(36)
    residual = np.zeros((6, 6))
    lattice_power = 0.0
    total_power = 0.0
    lattice_lines = 0
    total_lines = 0
    omega_d = float(context.torus.windows[0].in_plane.w_d)
    for row in range(6):
        for column in range(6):
            element = 6 * row + column
            y = long_term_b.sample_b[index, row, column]
            result = naff(t, y, terms)
            positive = result.omega > 0.0
            frequencies = result.omega[positive]
            coefficients = result.coefficient[positive]
            c_values = 2.0 * np.real(coefficients)
            s_values = -2.0 * np.imag(coefficients)
            amps = 2.0 * np.abs(coefficients)
            order = np.argsort(-amps)
            frequencies = frequencies[order]
            c_values = c_values[order]
            s_values = s_values[order]
            amps = amps[order]
            classified = lattice(
                frequencies,
                amps,
                omega_d,
                OMEGA_E,
                tol=2e-5,
                refine_omega_d=False,
                max_m=8,
                max_k=6,
            )
            n = min(frequencies.size, terms)
            count[element] = n
            omega[element, :n] = frequencies[:n]
            amplitude[element, :n] = amps[:n]
            cosine[element, :n] = c_values[:n]
            sine[element, :n] = s_values[:n]
            m[element, :n] = classified.m[:n]
            k[element, :n] = classified.k[:n]
            is_lattice[element, :n] = classified.is_lattice[:n]
            error[element, :n] = classified.error[:n]
            constant[element] = float(np.real(result.constant))
            rms[element] = float(result.signal_rms)
            residual[row, column] = float(
                result.residual_rms / max(result.signal_rms, np.finfo(float).eps)
            )
            lattice_power += float(np.sum(amps[classified.is_lattice] ** 2))
            total_power += float(np.sum(amps**2))
            lattice_lines += int(np.count_nonzero(classified.is_lattice))
            total_lines += int(frequencies.size)
    column_residual = np.max(residual, axis=0)
    first_power = float(np.nansum(amplitude[:, 0] ** 2))
    first_lattice = float(np.nansum(amplitude[:, 0] ** 2 * is_lattice[:, 0]))
    first_fraction = first_lattice / max(first_power, np.finfo(float).eps)
    log(
        f"A1 {context.name}：{index.size} 个采样，格点谱线 {lattice_lines}/{total_lines}，"
        f"平方幅度占比 {lattice_power / max(total_power, np.finfo(float).eps):.3f}，"
        f"首线占比 {first_fraction:.3f}"
    )
    return FourierValidation(
        tag=context.name,
        btag=str(long_term_b.node_et[0]),
        half_years=float(half_years),
        n_lines=int(n_lines),
        omega_d=omega_d,
        residual=residual,
        column_residual=column_residual,
        lattice_fraction=float(lattice_power / max(total_power, np.finfo(float).eps)),
        first_line_fraction=first_fraction,
        lattice_line_count=lattice_lines,
        total_line_count=total_lines,
        omega=omega,
        amplitude=amplitude,
        cosine=cosine,
        sine=sine,
        m=m,
        k=k,
        is_lattice=is_lattice,
        error=error,
        count=count,
        constant=constant,
        rms=rms,
    )


# ---------------------------------------------------------------------------
# A3：非线性传播
# ---------------------------------------------------------------------------


def _exp_d(d: np.ndarray, t: np.ndarray) -> np.ndarray:
    """``exp(D t)`` 的解析式，D 是剪切对加两个椭圆对的直和，形状 ``(N, 6, 6)``。"""
    t = np.asarray(t, dtype=float).reshape(-1)
    out = np.zeros((t.size, 6, 6))
    out[:, 0, 0] = 1.0
    out[:, 1, 1] = 1.0
    out[:, 0, 1] = d[0, 1] * t
    for start in (2, 4):
        angle = d[start + 1, start] * t
        out[:, start, start] = np.cos(angle)
        out[:, start + 1, start + 1] = np.cos(angle)
        out[:, start, start + 1] = -np.sin(angle)
        out[:, start + 1, start] = np.sin(angle)
    return out


#: A3 的四个扰动方向，六参数坐标 (q1, p1, q2, p2, q3, p3)。
PERTURBATION_DIRECTIONS = np.array(
    [
        [0.0, 0.0, 1.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 1.0, 1.0],
        [0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, -1.0, 1.0, -1.0],
    ]
)
#: A3 的方向名。
PERTURBATION_NAMES = ("面内", "面外", "剪切 p1", "混合")


@dataclass(frozen=True, eq=False)
class NonlinearValidation:
    """A3 的结果：20 条扰动轨道与完整模型、线性模型和标准形预测的比较。

    Attributes:
        tag: 参考轨道名。
        years: 传播窗口，年。
        amps_km: 各方向的振幅，km。
        directions: 四个方向的六参数坐标，形状 ``(4, 6)``。
        direction_names: 方向名。
        meta: 每条轨迹的方向下标与振幅，形状 ``(nP, 2)``。
        z0: 各轨迹的初始六参数坐标，形状 ``(6, nP)``。
        t_tu: 采样时刻相对 t0 的时间，TU。
        yr: 采样时刻相对 t0 的年数。
        err_nl: 完整模型与标准形预测之间的位置偏差，km，形状 ``(nS, nP)``。
        err_lin: 线性模型与标准形预测之间的位置偏差，km。
        predicted_norm: 标准形预测的位置幅度，km。
        z_nl: 完整模型的六参数坐标，形状 ``(6, nS, nP)``。
        d: 常数标准形。
        t0_tu: 起始节点时刻，TU。
        node_count: 2 天节点段数。
    """

    tag: str
    years: float
    amps_km: np.ndarray
    directions: np.ndarray
    direction_names: tuple[str, ...]
    meta: np.ndarray
    z0: np.ndarray
    t_tu: np.ndarray
    yr: np.ndarray
    err_nl: np.ndarray
    err_lin: np.ndarray
    predicted_norm: np.ndarray
    z_nl: np.ndarray
    d: np.ndarray
    t0_tu: float
    node_count: int

    def relative_errors(self, direction: int = 0, amplitude_km: float = 1.0) -> dict[str, float]:
        """指定方向与振幅的轨迹在 10 天、1 年、100 年处的相对误差。"""
        candidates = np.flatnonzero(
            (self.meta[:, 0] == direction)
            & np.isclose(self.meta[:, 1], amplitude_km, rtol=0.0, atol=1e-12)
        )
        if candidates.size != 1:
            raise ValueError(f"方向 {direction} 振幅 {amplitude_km:g} km 的轨迹不唯一。")
        column = int(candidates[0])
        out: dict[str, float] = {}
        for label, years in (("10d", 10.0 / YEAR_DAYS), ("1y", 1.0), ("100y", 100.0)):
            index = int(np.argmin(np.abs(self.yr - years)))
            norm = self.predicted_norm[index, column]
            out[label] = float(self.err_nl[index, column] / max(norm, np.finfo(float).eps))
        return out


def nonlinear_validation(
    context: ReferenceContext,
    *,
    years: float = 100.0,
    amps_km: Sequence[float] = (0.1, 1.0, 10.0, 100.0, 1000.0),
    report: Callable[[str], None] | None = None,
) -> NonlinearValidation:
    """A3：从锚定节点出发传播 20 条扰动轨道 100 年。

    四个方向（面内、面外、剪切 p1、混合）各五个振幅，按 ``|dr(t0)| = amplitude`` 缩放，
    与参考轨道一起从锚定节点用批量 GBS 推进，每 0.5 天取样。线性模型用各段旋转系 STM
    逐段复合，标准形预测取 ``B(t) exp(D t) z0``。

    Args:
        context: 验证上下文。
        years: 传播窗口，年。
        amps_km: 各方向的振幅，km。
        report: 进度回调。

    Returns:
        20 条轨迹的偏差、六参数坐标与诊断量。
    """
    log = report if report is not None else (lambda _message: None)
    long_term_b = context.long_term_b
    i0 = context.anchor_index
    t0 = float(context.node_et[i0] / TU)
    d = np.asarray(long_term_b.d, dtype=float)
    b0 = np.asarray(long_term_b.node_b[i0], dtype=float)
    axes0 = np.asarray(context.sample_axes[4 * i0], dtype=float)
    rotation0 = np.block([[axes0, np.zeros((3, 3))], [np.zeros((3, 3)), axes0]])
    z0_columns: list[np.ndarray] = []
    meta: list[tuple[int, float]] = []
    for direction, vector in enumerate(PERTURBATION_DIRECTIONS):
        displacement = b0 @ vector
        scale = 1.0 / (np.linalg.norm(displacement[:3]) * LU)
        for amplitude in amps_km:
            z0_columns.append(vector * scale * amplitude)
            meta.append((direction, float(amplitude)))
    z0 = np.column_stack(z0_columns)
    perturbations = context.node_states[i0][:, None] + rotation0 @ (b0 @ z0)
    states = np.vstack([context.node_states[i0][None, :], perturbations.T])
    node_count = int(round(years * YEAR_DAYS / 2.0))
    if i0 + node_count >= context.node_et.size:
        raise ValueError("传播窗口超出参考轨道的节点覆盖。")
    columns = states.shape[0]
    samples = np.empty((4 * node_count + 1, columns, 6))
    samples[0] = states
    log(f"A3 {context.name}：{columns - 1} 条扰动轨道，{node_count} 个 2 天段")
    for j in range(node_count):
        nodes = np.full(columns, context.node_et[i0 + j])
        result = context.integrator.integrate_segments(
            nodes, states, with_stm=False, keep=(4, 8, 12, 16)
        )
        samples[1 + 4 * j : 1 + 4 * j + 4] = result.samples
        states = result.states
        if report is not None and (j + 1) % 2000 == 0:
            log(f"  {j + 1}/{node_count} 段")
    segments = context.integrator.integrate_segments(
        context.node_et[i0 : i0 + node_count],
        context.node_states[i0 : i0 + node_count],
        with_stm=True,
        keep=(4, 8, 12, 16),
    )
    stm = segments.sample_stm.transpose(1, 0, 2, 3)
    rows = np.arange(node_count)
    end_axes = context.sample_axes[4 * (i0 + rows)[:, None] + np.arange(1, 5)[None, :]]
    start_axes = context.sample_axes[4 * (i0 + rows)][:, None]
    stm_rotating = to_rotating(stm, end_axes, start_axes)
    n_s = 4 * node_count + 1
    phi_all = np.empty((n_s, 6, 6))
    phi = np.eye(6)
    phi_all[0] = phi
    for j in range(node_count):
        for k in range(4):
            phi_all[4 * j + k + 1] = stm_rotating[j, k] @ phi
        phi = stm_rotating[j, 3] @ phi
    t_tu = context.sample_et[4 * i0 : 4 * i0 + n_s] / TU - t0
    years_axis = t_tu * TU / DAY_S / YEAR_DAYS
    pred = np.einsum(
        "nij,njk->nik",
        np.asarray(long_term_b.sample_b[4 * i0 : 4 * i0 + n_s]),
        np.einsum("nij,jk->nik", _exp_d(d, t_tu), z0),
    )
    linear = np.einsum("nij,jp->nip", phi_all, b0 @ z0)
    deviation = samples[:, 1:, :] - samples[:, :1, :]
    axes = context.sample_axes[4 * i0 : 4 * i0 + n_s]
    rotating = np.empty_like(deviation)
    rotating[:, :, :3] = np.einsum("nji,npj->npi", axes, deviation[:, :, :3])
    rotating[:, :, 3:] = np.einsum("nji,npj->npi", axes, deviation[:, :, 3:])
    deviation_rotating = rotating.transpose(0, 2, 1)
    predicted_norm = np.linalg.norm(pred[:, :3, :], axis=1) * LU
    err_nl = np.linalg.norm(deviation_rotating[:, :3, :] - pred[:, :3, :], axis=1) * LU
    err_lin = np.linalg.norm(linear[:, :3, :] - pred[:, :3, :], axis=1) * LU
    temp = np.einsum("ij,njp->nip", SYMPLECTIC_J, deviation_rotating)
    z_nl = -np.einsum(
        "ij,njk->nik",
        SYMPLECTIC_JS,
        np.einsum("nji,njp->nip", np.asarray(long_term_b.sample_b[4 * i0 : 4 * i0 + n_s]), temp),
    ).transpose(1, 0, 2)
    log("A3 完成")
    return NonlinearValidation(
        tag=context.name,
        years=float(years),
        amps_km=np.asarray(amps_km, dtype=float),
        directions=PERTURBATION_DIRECTIONS.copy(),
        direction_names=PERTURBATION_NAMES,
        meta=np.asarray(meta, dtype=float),
        z0=z0,
        t_tu=t_tu,
        yr=years_axis,
        err_nl=err_nl,
        err_lin=err_lin,
        predicted_norm=predicted_norm,
        z_nl=z_nl,
        d=d,
        t0_tu=t0,
        node_count=node_count,
    )


# ---------------------------------------------------------------------------
# B2：作用量守恒与沿轨相位的二阶漂移
# ---------------------------------------------------------------------------


@dataclass(frozen=True, eq=False)
class ActionDrift:
    """B2 的结果：作用量守恒与二阶漂移系数。

    Attributes:
        btag: 长期准 Floquet 变换 B(t) 的标识。
        meta: 每条轨迹的方向下标与振幅，形状 ``(nP, 2)``。
        direction_names: 方向名。
        yr: 采样时刻，年。
        kappa: 剪切系数。
        conservation: 1、10、100 年窗口内的最大相对变化与尺寸漂移，形状 ``(nP, 3, 3)``。
        t_valid: 同步映射的有效年限，年。
        a0: 初始的 Ap、Av 与 dR，形状 ``(nP, 3)``。
        d_s: 沿轨偏移，km。
        a_p: 面内振幅，km。
        a_v: 面外振幅，km。
        d_r: 尺寸偏差，km。
        slope: q1 的线性斜率，1/TU。
        coef_direction: 二阶漂移的方向系数。
        dnu_p: 面内频率偏移，rad/TU。
        dnu_v: 面外频率偏移，rad/TU。
        coef_by_direction: 按方向取中位的系数。
        coef_spread: 同方向 1 到 100 km 的离散度。
        joint_fit: 面内与面外作用量的联合拟合系数。
        joint_rows: 联合拟合的设计矩阵。
        joint_residual: 联合拟合的残差。
        t_exceed: 沿轨预测误差超过 1 km 与 10 km 的时刻，形状 ``(nP, 2, 2)``。
        pred_err_linear: 线性预测的沿轨误差，km。
        pred_err_second: 二阶预测的沿轨误差，km。
        drift_km_per_year_1km: 1 km 振幅的沿轨漂移，km/年。
    """

    btag: str
    meta: np.ndarray
    direction_names: tuple[str, ...]
    yr: np.ndarray
    kappa: float
    conservation: np.ndarray
    t_valid: np.ndarray
    a0: np.ndarray
    d_s: np.ndarray
    a_p: np.ndarray
    a_v: np.ndarray
    d_r: np.ndarray
    slope: np.ndarray
    coef_direction: np.ndarray
    dnu_p: np.ndarray
    dnu_v: np.ndarray
    coef_by_direction: dict[int, float]
    coef_spread: dict[int, float]
    joint_fit: np.ndarray
    joint_rows: np.ndarray
    joint_residual: np.ndarray
    t_exceed: np.ndarray
    pred_err_linear: np.ndarray
    pred_err_second: np.ndarray
    drift_km_per_year_1km: np.ndarray


def action_drift(
    validation: NonlinearValidation,
    scales: PhysicalScales,
    *,
    max_along_offset_km: float = 50.0,
) -> ActionDrift:
    """B2：由 A3 的 20 条轨迹给出作用量守恒与二阶漂移系数。

    作用量按模态振幅 ``A_p``、``A_v`` 与尺寸 ``dR`` 统计，1、10、100 年窗口内取最大
    变化。沿轨相位 ``q1`` 的漂移按 ``dq1/dt = kappa p1 + c I`` 拟合，``I`` 取面内或
    面外作用量。预测检验从 t0 的参数外推整条轨迹，给出沿轨误差超过 1 km 与 10 km 的
    时刻。

    Args:
        validation: A3 的结果。
        scales: 物理换算系数。
        max_along_offset_km: 同步映射的有效沿轨偏移，km。

    Returns:
        作用量守恒、系数与预测检验。
    """
    z = validation.z_nl
    t = validation.t_tu
    yr = validation.yr
    d = validation.d
    kappa = float(d[0, 1])
    nu_p = float(d[3, 2])
    nu_v = float(d[5, 4])
    count = z.shape[2]
    conservation = np.full((count, 3, 3), np.nan)
    t_valid = np.zeros(count)
    a0 = np.zeros((count, 3))
    d_s = np.zeros((z.shape[1], count))
    a_p = np.zeros_like(d_s)
    a_v = np.zeros_like(d_s)
    d_r = np.zeros_like(d_s)
    slope = np.full(count, np.nan)
    coef_direction = np.full(count, np.nan)
    dnu_p = np.full(count, np.nan)
    dnu_v = np.full(count, np.nan)
    rows: list[list[float]] = []
    targets: list[float] = []
    for c in range(count):
        ip = (z[2, :, c] ** 2 + z[3, :, c] ** 2) / 2.0
        iv = (z[4, :, c] ** 2 + z[5, :, c] ** 2) / 2.0
        a_p[:, c] = scales.k_p * np.sqrt(2.0 * ip)
        a_v[:, c] = scales.k_v * np.sqrt(2.0 * iv)
        d_r[:, c] = scales.s_r * z[1, :, c]
        d_s[:, c] = scales.s_a * scales.c_theta * z[0, :, c]
        a0[c] = [a_p[0, c], a_v[0, c], d_r[0, c]]
        valid = np.flatnonzero(np.abs(d_s[:, c] - d_s[0, c]) > max_along_offset_km)
        t_valid[c] = yr[valid[0]] if valid.size else yr[-1]
        for window_index, window in enumerate((1.0, 10.0, 100.0)):
            mask = yr <= min(window, t_valid[c])
            conservation[c, 0, window_index] = np.max(np.abs(a_p[mask, c] - a_p[0, c])) / max(
                a_p[0, c], np.finfo(float).eps
            )
            conservation[c, 1, window_index] = np.max(np.abs(a_v[mask, c] - a_v[0, c])) / max(
                a_v[0, c], np.finfo(float).eps
            )
            conservation[c, 2, window_index] = np.max(np.abs(d_r[mask, c] - d_r[0, c]))
        direction = int(validation.meta[c, 0])
        amplitude = float(validation.meta[c, 1])
        if direction == 2:
            continue
        mask = yr <= t_valid[c]
        tv = t[mask]
        fit = np.polyfit(tv, z[0, mask, c], 1)
        reference_action = float(np.mean(ip[mask])) if direction != 1 else float(np.mean(iv[mask]))
        slope[c] = fit[0]
        coef_direction[c] = (fit[0] - kappa * z[1, 0, c]) / reference_action
        theta_p = np.unwrap(np.arctan2(z[3, mask, c], z[2, mask, c]))
        theta_v = np.unwrap(np.arctan2(z[5, mask, c], z[4, mask, c]))
        dnu_p[c] = np.polyfit(tv, theta_p, 1)[0] - nu_p
        dnu_v[c] = np.polyfit(tv, theta_v, 1)[0] - nu_v
        if 1.0 <= amplitude <= 100.0:
            rows.append([ip[0], iv[0]])
            targets.append(float(fit[0] - kappa * z[1, 0, c]))
    design = np.asarray(rows, dtype=float)
    objective = np.asarray(targets, dtype=float)
    joint_fit = np.linalg.lstsq(design, objective, rcond=None)[0] if design.size else np.zeros(2)
    joint_residual = objective - design @ joint_fit if design.size else np.zeros(0)
    coef_by_direction: dict[int, float] = {}
    coef_spread: dict[int, float] = {}
    for direction in (0, 1, 3):
        mask = (
            (validation.meta[:, 0] == direction)
            & (validation.meta[:, 1] >= 1.0)
            & (validation.meta[:, 1] <= 100.0)
        )
        median = float(np.median(coef_direction[mask]))
        coef_by_direction[direction] = median
        coef_spread[direction] = (
            float(np.max(np.abs(coef_direction[mask] / median - 1.0)))
            if median != 0.0
            else float("nan")
        )
    t_exceed = np.full((count, 2, 2), np.nan)
    pred_err_linear = np.zeros_like(d_s)
    pred_err_second = np.zeros_like(d_s)
    for c in range(count):
        ip0 = (z[2, 0, c] ** 2 + z[3, 0, c] ** 2) / 2.0
        iv0 = (z[4, 0, c] ** 2 + z[5, 0, c] ** 2) / 2.0
        direction = int(validation.meta[c, 0])
        pred_linear = z[0, 0, c] + kappa * z[1, 0, c] * t
        if direction == 2:
            pred_second = pred_linear
        elif direction == 1:
            pred_second = pred_linear + coef_by_direction[1] * iv0 * t
        else:
            pred_second = pred_linear + coef_by_direction[0] * ip0 * t
        pred_err_linear[:, c] = np.abs(scales.s_a * scales.c_theta * (z[0, :, c] - pred_linear))
        pred_err_second[:, c] = np.abs(scales.s_a * scales.c_theta * (z[0, :, c] - pred_second))
        for level_index, level in enumerate((1.0, 10.0)):
            hit = np.flatnonzero(pred_err_linear[:, c] > level)
            if hit.size:
                t_exceed[c, level_index, 0] = yr[hit[0]]
            hit = np.flatnonzero(pred_err_second[:, c] > level)
            if hit.size:
                t_exceed[c, level_index, 1] = yr[hit[0]]
    tu_per_year = YEAR_DAYS * 86400.0 / TU
    drift = (
        scales.s_a
        * scales.c_theta
        * tu_per_year
        * np.array(
            [
                coef_by_direction[0] / (2.0 * scales.k_p**2),
                coef_by_direction[1] / (2.0 * scales.k_v**2),
                coef_by_direction[3] / (2.0 * scales.k_p**2),
            ]
        )
    )
    return ActionDrift(
        btag=validation.tag,
        meta=validation.meta,
        direction_names=validation.direction_names,
        yr=yr,
        kappa=kappa,
        conservation=conservation,
        t_valid=t_valid,
        a0=a0,
        d_s=d_s,
        a_p=a_p,
        a_v=a_v,
        d_r=d_r,
        slope=slope,
        coef_direction=coef_direction,
        dnu_p=dnu_p,
        dnu_v=dnu_v,
        coef_by_direction=coef_by_direction,
        coef_spread=coef_spread,
        joint_fit=joint_fit,
        joint_rows=design,
        joint_residual=joint_residual,
        t_exceed=t_exceed,
        pred_err_linear=pred_err_linear,
        pred_err_second=pred_err_second,
        drift_km_per_year_1km=drift,
    )


# ---------------------------------------------------------------------------
# B3：时间平移变换的 Floquet 缺陷
# ---------------------------------------------------------------------------


@dataclass(frozen=True, eq=False)
class PhaseShiftValidation:
    """B3 的结果：相位平移点上时间平移变换的 Floquet 缺陷。

    Attributes:
        tag: 参考轨道名。
        t0_tu: 检验节点的时刻，TU。
        h_days: 传播时长，天。
        shifts: 相位偏移，rad。
        defect: Floquet 缺陷，相对 Frobenius 范数。
        torus_km: 传播后状态相对环面的位置差，km。
        omega_d: 环面精修基频，rad/TU。
        d: 常数标准形。
    """

    tag: str
    t0_tu: float
    h_days: float
    shifts: np.ndarray
    defect: np.ndarray
    torus_km: np.ndarray
    omega_d: float
    d: np.ndarray


def phase_shift_validation(
    context: ReferenceContext,
    *,
    shifts: Sequence[float] = B3_SHIFTS,
    h_days: float = 2.0,
    report: Callable[[str], None] | None = None,
) -> PhaseShiftValidation:
    """B3：在相位平移的环面点上检验时间平移变换。

    对每个相位偏移 ``dTheta``，取环面点 ``K(theta_ref(t0) + dTheta, phi(t0))``，带 STM
    积分 ``h_days`` 天。时间平移变换取 ``B(t + dTheta / omega_D)``，缺陷为
    ``||B1 - Phi_rot B0 exp(-D h)|| / ||B1||``。

    Args:
        context: 验证上下文。
        shifts: 相位偏移，rad。
        h_days: 传播时长，天。
        report: 进度回调。

    Returns:
        各偏移的缺陷与环面一致性。
    """
    log = report if report is not None else (lambda _message: None)
    i0 = context.anchor_index
    t0 = float(context.node_et[i0] / TU)
    h = h_days * DAY_S / TU
    omega_d = float(context.torus.windows[0].in_plane.w_d)
    axes0 = np.asarray(context.sample_axes[4 * i0], dtype=float)
    rotation0 = np.block([[axes0, np.zeros((3, 3))], [np.zeros((3, 3)), axes0]])
    moon0 = context.ephemeris.evaluate_double(np.array([t0 * TU]))
    values = np.asarray(shifts, dtype=float)
    defect = np.zeros(values.size)
    torus_km = np.zeros(values.size)
    moon_t0 = np.concatenate([moon0.positions[0, 0], moon0.velocities[0, 0]])
    for q, shift in enumerate(values):
        point0 = evaluate_torus(context.torus, np.array([t0]), float(shift))[0][0]
        x0 = moon_t0 + rotation0 @ point0
        propagated, stm = context.integrator.integrate(x0[None, :], t0, t0 + h, with_stm=True)
        assert stm is not None
        moon1 = context.ephemeris.evaluate_double(np.array([(t0 + h) * TU]))
        state1 = np.concatenate([moon1.positions[0, 0], moon1.velocities[0, 0]])
        axes1 = rotating_axes(moon1.positions[:, 0], moon1.velocities[:, 0])[0]
        rotation1 = np.block([[axes1, np.zeros((3, 3))], [np.zeros((3, 3)), axes1]])
        point1 = evaluate_torus(context.torus, np.array([t0 + h]), float(shift))[0][0]
        local = rotation1.T @ (propagated[0] - state1)
        torus_km[q] = float(np.linalg.norm(local[:3] - point1[:3]) * LU)
        tau = float(shift) / omega_d
        b0 = evaluate_b(context.long_term_b, t0 + tau).b[0]
        b1 = evaluate_b(context.long_term_b, t0 + h + tau).b[0]
        propagated_rotating = rotation1.T @ stm[0] @ rotation0
        residual = b1 - propagated_rotating @ b0 @ expm(-context.long_term_b.d * h)
        defect[q] = float(np.linalg.norm(residual) / np.linalg.norm(b1))
        log(f"  dTheta {shift:+.3f}：环面漂移 {torus_km[q]:.3f} km，缺陷 {defect[q]:.2e}")
    return PhaseShiftValidation(
        tag=context.name,
        t0_tu=t0,
        h_days=float(h_days),
        shifts=values,
        defect=defect,
        torus_km=torus_km,
        omega_d=omega_d,
        d=np.asarray(context.long_term_b.d, dtype=float),
    )


# ---------------------------------------------------------------------------
# B4：族方向
# ---------------------------------------------------------------------------


@dataclass(frozen=True, eq=False)
class FamilyDirection:
    """B4 的结果：把邻近尺寸的轨道映射到参考轨道的匹配参数。

    Attributes:
        reference: 参考轨道名。
        neighbor: 邻近轨道名。
        t_tu: 采样时刻，TU。
        yr: 采样时刻，年。
        reference_mean_km: 参考轨道的平均月心距，km。
        neighbor_mean_km: 邻近轨道的平均月心距，km。
        d_r_true_km: 平均月心距之差，km。
        d_r_mean_km: 映射给出的参数读数的均值，km。
        d_r_std_km: 映射给出的参数读数的标准差，km。
        a_p_mean_km: 面内振幅的参数读数的均值，km。
        a_p_max_km: 面内振幅的参数读数的最大值，km。
        a_v_mean_km: 面外振幅的参数读数的均值，km。
        d_omega_true: 邻近轨道与参考轨道的 omega_D 之差，rad/TU。
        d_omega_measured: 由 dTheta 漂移读出的频率差，rad/TU。
        theta_residual_km: dTheta 线性拟合的残差，km。
        sample_count: 可用样本数。
    """

    reference: str
    neighbor: str
    t_tu: np.ndarray
    yr: np.ndarray
    reference_mean_km: float
    neighbor_mean_km: float
    d_r_true_km: float
    d_r_mean_km: float
    d_r_std_km: float
    a_p_mean_km: float
    a_p_max_km: float
    a_v_mean_km: float
    d_omega_true: float
    d_omega_measured: float
    theta_residual_km: float
    sample_count: int


def family_direction(
    context: ReferenceContext,
    *,
    neighbor_name: str,
    neighbor_sample_et: np.ndarray,
    neighbor_states: np.ndarray,
    neighbor_rho: np.ndarray,
    neighbor_omega_d: float,
    years: tuple[float, float] = (0.0, 40.0),
    step_days: float = 20.0,
    report: Callable[[str], None] | None = None,
) -> FamilyDirection:
    """B4：把邻近尺寸的轨道换成参考轨道的匹配参数，读出族方向。

    对精确表征，邻近轨道应给出常数尺寸偏差、接近零的模态振幅与线性的相位漂移。
    偏差度量族方向的曲率，即线性映射在 p1 上的非线性。

    Args:
        context: 参考轨道的验证上下文。
        neighbor_name: 邻近轨道名。
        neighbor_sample_et: 邻近轨道的 0.5 天采样历元，s。
        neighbor_states: 邻近轨道的采样状态，LU 与 LU/TU。
        neighbor_rho: 邻近轨道的月心旋转系位置，LU。
        neighbor_omega_d: 邻近轨道的 omega_D，rad/TU。
        years: 采样窗口，年。
        step_days: 采样间隔，天。
        report: 进度回调。

    Returns:
        真值、参数读数与相位漂移。
    """
    log = report if report is not None else (lambda _message: None)
    reference_years = context.sample_et / DAY_S / YEAR_DAYS
    mask = (reference_years >= years[0]) & (reference_years <= years[1])
    index = np.flatnonzero(mask)[:: int(round(2.0 * step_days))]
    t = context.sample_et[index] / TU
    step = float(neighbor_sample_et[1] - neighbor_sample_et[0])
    offsets = np.round((t * TU - neighbor_sample_et[0]) / step).astype(int)
    offsets = np.clip(offsets, 0, neighbor_sample_et.size - 1)
    if np.max(np.abs(neighbor_sample_et[offsets] - t * TU)) > 1.0:
        raise ValueError("邻近轨道与参考轨道的采样网格不对齐。")
    states_row = neighbor_states[offsets] * PHYSICAL
    d_r: list[float] = []
    a_p: list[float] = []
    a_v: list[float] = []
    d_theta: list[float] = []
    kept: list[float] = []
    for row in range(t.size):
        try:
            params = state_to_params(
                context.long_term_b,
                context.torus,
                context.scales,
                float(t[row]),
                states_row[row],
                "matched",
            )
        except ValueError:
            continue
        d_r.append(params.d_r)
        a_p.append(params.a_p)
        a_v.append(params.a_v)
        d_theta.append(params.d_theta)
        kept.append(float(t[row]))
    if len(kept) < 8:
        raise ValueError(f"族方向 {neighbor_name} 的匹配映射可用样本只有 {len(kept)} 个。")
    theta = np.unwrap(np.asarray(d_theta, dtype=float))
    design = np.column_stack([np.ones_like(kept), np.asarray(kept, dtype=float)])
    coefficients = np.linalg.lstsq(design, theta, rcond=None)[0]
    residual = theta - design @ coefficients
    reference_mean = float(np.mean(np.linalg.norm(context.moon_relative_position, axis=1)) * LU)
    neighbor_mean = float(np.mean(np.linalg.norm(neighbor_rho, axis=1)) * LU)
    result = FamilyDirection(
        reference=context.name,
        neighbor=neighbor_name,
        t_tu=np.asarray(kept, dtype=float),
        yr=np.asarray(kept, dtype=float) * TU / DAY_S / YEAR_DAYS,
        reference_mean_km=reference_mean,
        neighbor_mean_km=neighbor_mean,
        d_r_true_km=neighbor_mean - reference_mean,
        d_r_mean_km=float(np.mean(d_r)),
        d_r_std_km=float(np.std(d_r)),
        a_p_mean_km=float(np.mean(a_p)),
        a_p_max_km=float(np.max(a_p)),
        a_v_mean_km=float(np.mean(a_v)),
        d_omega_true=float(neighbor_omega_d - context.scales.omega_d),
        d_omega_measured=float(coefficients[1]),
        theta_residual_km=float(np.max(np.abs(residual)) * context.scales.s_a),
        sample_count=len(kept),
    )
    log(
        f"B4 {context.name} <- {neighbor_name}：真值 {result.d_r_true_km:+.1f} km，"
        f"参数读数 {result.d_r_mean_km:+.1f} ± {result.d_r_std_km:.1f} km，"
        f"面内 {result.a_p_mean_km:.1f} km，面外 {result.a_v_mean_km:.2f} km"
    )
    return result


# ---------------------------------------------------------------------------
# C0a：22 个检验目标
# ---------------------------------------------------------------------------


@dataclass(frozen=True, eq=False)
class TargetDefinition:
    """一个检验目标的构造定义。

    Attributes:
        index: 目标编号，从 1 起。
        label: 中文说明。
        kind: ``torus`` 取环面点，``z`` 取六参数坐标。
        z: 六参数坐标，``torus`` 目标为零。
        d_theta: 环面点的内相位偏移，rad。
        true_d_r_km: 真实的尺寸偏差，km。
        true_a_p_km: 真实的面内振幅，km。
        true_a_v_km: 真实的面外振幅，km。
        true_d_s_km: 真实的沿轨偏移，km。
    """

    index: int
    label: str
    kind: str
    z: np.ndarray
    d_theta: float
    true_d_r_km: float
    true_a_p_km: float
    true_a_v_km: float
    true_d_s_km: float


def target_objects(scales: PhysicalScales) -> tuple[TargetDefinition, ...]:
    """按研究包 `dm_val_targets` 的定义构造 22 个目标。"""
    k_p = scales.k_p
    k_v = scales.k_v
    s_r = scales.s_r

    def z_target(
        index: int,
        label: str,
        vector: Sequence[float],
        shift: float,
    ) -> TargetDefinition:
        z = np.asarray(vector, dtype=float)
        ip = (z[2] ** 2 + z[3] ** 2) / 2.0
        iv = (z[4] ** 2 + z[5] ** 2) / 2.0
        return TargetDefinition(
            index=index,
            label=label,
            kind="z",
            z=z,
            d_theta=float(shift),
            true_d_r_km=float(scales.s_r * z[1]),
            true_a_p_km=float(k_p * math.sqrt(2.0 * ip)),
            true_a_v_km=float(k_v * math.sqrt(2.0 * iv)),
            true_d_s_km=float(scales.s_a * (shift + scales.c_theta * z[0])),
        )

    def torus_target(index: int, label: str, shift: float) -> TargetDefinition:
        return TargetDefinition(
            index=index,
            label=label,
            kind="torus",
            z=np.zeros(6),
            d_theta=float(shift),
            true_d_r_km=0.0,
            true_a_p_km=0.0,
            true_a_v_km=0.0,
            true_d_s_km=float(scales.s_a * shift),
        )

    definitions = [
        torus_target(1, "环面点 dTheta=pi/2", math.pi / 2.0),
        torus_target(2, "环面点 dTheta=pi", math.pi),
        torus_target(3, "环面点 dTheta=-pi/2", -math.pi / 2.0),
        z_target(4, "面内 10 km，dTheta=pi", [0, 0, 10 / k_p, 0, 0, 0], math.pi),
        z_target(5, "面外 10 km，dTheta=pi", [0, 0, 0, 0, 10 / k_v, 0], math.pi),
        z_target(6, "尺寸 +100 km", [0, 100 / s_r, 0, 0, 0, 0], 0.0),
        z_target(7, "尺寸 -100 km", [0, -100 / s_r, 0, 0, 0, 0], 0.0),
        z_target(8, "尺寸 +300 km", [0, 300 / s_r, 0, 0, 0, 0], 0.0),
        z_target(9, "尺寸 +100 km，dTheta=pi", [0, 100 / s_r, 0, 0, 0, 0], math.pi),
        z_target(
            10,
            "综合：dTheta=pi/2、尺寸 30 km、面内 10 km、面外 10 km",
            [0, 30 / s_r, 10 / k_p, 0, 10 / k_v, 0],
            math.pi / 2.0,
        ),
        z_target(11, "尺寸 +3 km", [0, 3 / s_r, 0, 0, 0, 0], 0.0),
        z_target(12, "尺寸 -3 km", [0, -3 / s_r, 0, 0, 0, 0], 0.0),
        z_target(13, "尺寸 +10 km", [0, 10 / s_r, 0, 0, 0, 0], 0.0),
        z_target(14, "尺寸 -10 km", [0, -10 / s_r, 0, 0, 0, 0], 0.0),
        z_target(15, "尺寸 +30 km", [0, 30 / s_r, 0, 0, 0, 0], 0.0),
        z_target(16, "尺寸 -30 km", [0, -30 / s_r, 0, 0, 0, 0], 0.0),
        z_target(17, "面内 100 km", [0, 0, 100 / k_p, 0, 0, 0], 0.0),
        z_target(18, "面外 100 km", [0, 0, 0, 0, 100 / k_v, 0], 0.0),
        z_target(19, "面内 1 km", [0, 0, 1 / k_p, 0, 0, 0], 0.0),
        z_target(20, "面内 10 km", [0, 0, 10 / k_p, 0, 0, 0], 0.0),
        z_target(21, "面外 1 km", [0, 0, 0, 0, 1 / k_v, 0], 0.0),
        z_target(22, "面外 10 km", [0, 0, 0, 0, 10 / k_v, 0], 0.0),
    ]
    return tuple(definitions)


@dataclass(frozen=True, eq=False)
class TargetComparison:
    """C0a 的结果：22 个目标的真值、同步与匹配模式的参数读数。

    Attributes:
        reference: 参考轨道名。
        labels: 各目标的说明。
        years: 传播窗口，年。
        times_tu: 读取参数的采样时刻，TU。
        yr: 读取参数的采样时刻，年。
        x0: 各目标的初始状态，形状 ``(6, 22)``。
        true_d_r_km: 真实的尺寸偏差，km。
        true_a_p_km: 真实的面内振幅，km。
        true_a_v_km: 真实的面外振幅，km。
        true_d_s_km: 真实的沿轨偏移，km。
        sync_d_r: 同步映射读出的尺寸偏差，km，形状 ``(nT, 22)``。
        sync_a_p: 同步映射读出的面内振幅。
        sync_a_v: 同步映射读出的面外振幅。
        sync_d_s: 同步映射读出的沿轨偏移。
        sync_d_theta: 同步映射的相位偏移。
        matched_d_r: 匹配映射读出的尺寸偏差。
        matched_a_p: 匹配映射读出的面内振幅。
        matched_a_v: 匹配映射读出的面外振幅。
        matched_d_s: 匹配映射读出的沿轨偏移。
        matched_d_theta: 匹配映射的相位偏移。
        matched_valid: 匹配映射是否可用。
        d_r_true_km: 全程平均月心距之差，km。
        d_r_true_10: 分 10 年块的平均月心距之差，km，形状 ``(10, 22)``。
        reference_mean_km: 参考轨道的平均月心距，km。
        floor: 参考轨道自身在匹配模式下的参数读数抖动，km，键为 size_km、
            in_plane_km、out_of_plane_km、along_track_km。
    """

    reference: str
    labels: tuple[str, ...]
    years: float
    times_tu: np.ndarray
    yr: np.ndarray
    x0: np.ndarray
    true_d_r_km: np.ndarray
    true_a_p_km: np.ndarray
    true_a_v_km: np.ndarray
    true_d_s_km: np.ndarray
    sync_d_r: np.ndarray
    sync_a_p: np.ndarray
    sync_a_v: np.ndarray
    sync_d_s: np.ndarray
    sync_d_theta: np.ndarray
    matched_d_r: np.ndarray
    matched_a_p: np.ndarray
    matched_a_v: np.ndarray
    matched_d_s: np.ndarray
    matched_d_theta: np.ndarray
    matched_valid: np.ndarray
    d_r_true_km: np.ndarray
    d_r_true_10: np.ndarray
    reference_mean_km: float
    floor: dict[str, float]

    def accuracy(self) -> list[dict[str, float]]:
        """各目标的匹配模式参数读数相对真值的均方根误差。"""
        rows: list[dict[str, float]] = []
        for column in range(self.true_d_r_km.size):
            valid = self.matched_valid[:, column]
            if not np.any(valid):
                rows.append({"index": float(column + 1), "valid": 0.0})
                continue
            row: dict[str, float] = {
                "index": float(column + 1),
                "valid": float(np.count_nonzero(valid)),
            }
            for name, values, truth in (
                ("d_r_rms_km", self.matched_d_r, self.true_d_r_km),
                ("a_p_rms_km", self.matched_a_p, self.true_a_p_km),
                ("a_v_rms_km", self.matched_a_v, self.true_a_v_km),
                ("d_s_rms_km", self.matched_d_s, self.true_d_s_km),
            ):
                error = values[:, column][valid] - truth[column]
                row[name] = float(np.sqrt(np.mean(error**2)))
            rows.append(row)
        return rows


def _construct_targets(
    context: ReferenceContext, definitions: Sequence[TargetDefinition]
) -> np.ndarray:
    """构造 22 个目标的初始地心 J2000 状态，km 与 km/s，形状 ``(22, 6)``。"""
    i0 = context.anchor_index
    t0 = float(context.node_et[i0] / TU)
    axes0 = np.asarray(context.sample_axes[4 * i0], dtype=float)
    rotation0 = np.block([[axes0, np.zeros((3, 3))], [np.zeros((3, 3)), axes0]])
    reference_state = context.node_states[i0] * PHYSICAL
    columns = []
    for definition in definitions:
        if definition.kind == "torus":
            reference = evaluate_b(context.long_term_b, t0)
            point = evaluate_torus(context.torus, np.array([t0]), definition.d_theta)[0][0]
            deviation = (point - reference.rotating[0]) * PHYSICAL
            columns.append(reference_state + rotation0 @ deviation)
        elif definition.d_theta == 0.0:
            columns.append(
                params_to_state(
                    context.long_term_b,
                    context.torus,
                    context.scales,
                    t0,
                    definition.z,
                    "sync",
                )
            )
        else:
            columns.append(_matched_state(context, t0, definition.z, definition.d_theta))
    return np.column_stack(columns).T


def _matched_state(
    context: ReferenceContext, t0: float, z: np.ndarray, d_theta: float
) -> np.ndarray:
    """相位匹配目标的初始状态，不检查 ±pi 的分支切割余量。

    研究包 `dm_val_targets` 在 dTheta=pi 上构造目标。``six_parameter.params_to_state``
    按 #999 的结论拒绝该分支，验证脚本按研究包的公式直接构造，读回时再按可用性记录。
    """
    reference = evaluate_b(context.long_term_b, t0)
    point = evaluate_torus(context.torus, np.array([t0]), d_theta)[0][0]
    shifted = np.asarray(z, dtype=float).copy()
    shifted[0] = 0.0
    omega_d = float(context.torus.windows[0].in_plane.w_d)
    basis = evaluate_b(context.long_term_b, t0 + d_theta / omega_d).b[0]
    deviation = point + basis @ shifted - reference.rotating[0]
    axes = reference.axes[0]
    rotated = np.concatenate([axes @ deviation[:3], axes @ deviation[3:]])
    return (reference.inertial[0] + rotated) * PHYSICAL


def _propagate_columns(
    context: ReferenceContext,
    states: np.ndarray,
    years: float,
    *,
    report: Callable[[str], None] | None = None,
    label: str = "",
) -> np.ndarray:
    """从锚定节点把若干条轨迹传播 ``years`` 年，返回 0.5 天采样，形状 ``(nS, N, 6)``。"""
    i0 = context.anchor_index
    columns = states.shape[0]
    node_count = int(round(years * YEAR_DAYS / 2.0))
    if i0 + node_count >= context.node_et.size:
        raise ValueError("传播窗口超出参考轨道的节点覆盖。")
    samples = np.empty((4 * node_count + 1, columns, 6))
    states_run = np.asarray(states, dtype=float) / PHYSICAL
    samples[0] = states_run
    log = report if report is not None else (lambda _message: None)
    for j in range(node_count):
        nodes = np.full(columns, context.node_et[i0 + j])
        result = context.integrator.integrate_segments(
            nodes, states_run, with_stm=False, keep=(4, 8, 12, 16)
        )
        samples[1 + 4 * j : 1 + 4 * j + 4] = result.samples
        states_run = result.states
        if report is not None and (j + 1) % 2000 == 0:
            log(f"  {label}{j + 1}/{node_count} 段")
    return samples * PHYSICAL


_FORK_CONTEXT: ReferenceContext | None = None

#: 参数读取的分块行数。任务按轨迹与时间片切分，长弧各进程负载均衡。
MAP_CHUNK = 256
#: 匹配模式参数读数的往返位置差上限，km。自洽样本用解出的参数重建状态与输入一致到
#: 1e-9 km 以下，相位求解落到别的分支时重建差在几十 km 以上，超限的参数读数
#: 按不可用处理，不计入精度统计。
MATCHED_ROUNDTRIP_KM = 1.0


def _map_chunk(
    arguments: tuple[int, int, np.ndarray, np.ndarray],
) -> tuple[int, int, np.ndarray, np.ndarray, np.ndarray]:
    """一条轨迹在一段时间片上的同步与匹配参数。"""
    column, start, times, states = arguments
    context = _FORK_CONTEXT
    if context is None:
        raise RuntimeError("映射上下文未设置。")
    count = times.size
    sync = np.full((count, 5), np.nan)
    matched = np.full((count, 5), np.nan)
    valid = np.zeros(count, dtype=bool)
    for row in range(count):
        state = states[row]
        synchronous = state_to_params(
            context.long_term_b, context.torus, context.scales, float(times[row]), state, "sync"
        )
        sync[row] = [
            synchronous.d_r,
            synchronous.a_p,
            synchronous.a_v,
            synchronous.d_s,
            synchronous.d_theta,
        ]
        try:
            phase = state_to_params(
                context.long_term_b,
                context.torus,
                context.scales,
                float(times[row]),
                state,
                "matched",
            )
        except ValueError:
            continue
        rebuilt = params_to_state(
            context.long_term_b,
            context.torus,
            context.scales,
            float(times[row]),
            phase,
            "matched",
        )
        if float(np.linalg.norm(rebuilt[:3] - state[:3])) > MATCHED_ROUNDTRIP_KM:
            continue
        matched[row] = [phase.d_r, phase.a_p, phase.a_v, phase.d_s, phase.d_theta]
        valid[row] = True
    return column, start, sync, matched, valid


def _map_columns(
    context: ReferenceContext,
    times: np.ndarray,
    states: np.ndarray,
    *,
    workers: int = 1,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """读取各轨迹在各时刻的同步与匹配参数。

    任务按 (轨迹, 时间片) 切分，给出 ``workers`` 大于 1 时用 fork 进程池，
    一条轨迹很长的情形也能均分到各进程，并在每完成 20 块时打印一行进度。

    Args:
        context: 验证上下文。
        times: 各时刻，TU，形状 ``(nT,)``。
        states: 各轨迹的状态，km 与 km/s，形状 ``(nT, nC, 6)``。
        workers: 进程数，1 表示就地计算。

    Returns:
        同步模式的参数读数、匹配模式的参数读数与匹配可用标记，形状分别为
        ``(nT, nC, 5)``、``(nT, nC, 5)`` 与 ``(nT, nC)``。参数读数依次为尺寸、面内、
        面外、沿轨与相位偏移。
    """
    global _FORK_CONTEXT
    rows, columns = states.shape[0], states.shape[1]
    times = np.asarray(times, dtype=float)
    tasks = [
        (
            column,
            start,
            times[start : start + MAP_CHUNK],
            states[start : start + MAP_CHUNK, column, :],
        )
        for column in range(columns)
        for start in range(0, rows, MAP_CHUNK)
    ]
    sync = np.full((rows, columns, 5), np.nan)
    matched = np.full((rows, columns, 5), np.nan)
    valid = np.zeros((rows, columns), dtype=bool)

    def absorb(result: tuple[int, int, np.ndarray, np.ndarray, np.ndarray]) -> None:
        """把一块结果写回整表。"""
        column, start, chunk_sync, chunk_matched, chunk_valid = result
        size = chunk_sync.shape[0]
        sync[start : start + size, column] = chunk_sync
        matched[start : start + size, column] = chunk_matched
        valid[start : start + size, column] = chunk_valid

    _FORK_CONTEXT = context
    try:
        if workers > 1 and "fork" in multiprocessing.get_all_start_methods():
            fork = multiprocessing.get_context("fork")
            with fork.Pool(processes=min(workers, len(tasks))) as pool:
                for done, result in enumerate(pool.imap_unordered(_map_chunk, tasks), start=1):
                    absorb(result)
                    if done % 20 == 0 or done == len(tasks):
                        print(f"  参数读取 {done}/{len(tasks)} 块", flush=True)
        else:
            for task in tasks:
                absorb(_map_chunk(task))
    finally:
        _FORK_CONTEXT = None
    return sync, matched, valid


def reference_floor(
    context: ReferenceContext,
    *,
    years: float = 100.0,
    stride_days: float = 10.0,
    workers: int = 1,
) -> dict[str, float]:
    """参考轨道自身在匹配模式下的参数读数抖动，即六参数表征的精度下限。

    Args:
        context: 验证上下文。
        years: 统计窗口，年。
        stride_days: 采样间隔，天。
        workers: 进程数。

    Returns:
        尺寸、面内、面外与沿轨参数读数的均方根与最大值，km。
    """
    i0 = context.anchor_index
    node_count = int(round(years * YEAR_DAYS / 2.0))
    stride = max(1, int(round(2.0 * stride_days)))
    index = 4 * i0 + np.arange(0, 4 * node_count + 1, stride)
    times = context.sample_et[index] / TU
    states = (context.sample_states[index] * PHYSICAL)[:, None, :]
    _, matched, valid = _map_columns(context, times, states, workers=workers)
    if not np.any(valid):
        raise ValueError("参考轨道的匹配模式参数读数全部不可用。")
    values = matched[valid]
    floor = {
        "size_km": float(np.sqrt(np.mean(values[:, 0] ** 2))),
        "in_plane_km": float(np.sqrt(np.mean(values[:, 1] ** 2))),
        "out_of_plane_km": float(np.sqrt(np.mean(values[:, 2] ** 2))),
        "along_track_km": float(np.sqrt(np.mean(values[:, 3] ** 2))),
        "size_max_km": float(np.max(np.abs(values[:, 0]))),
        "in_plane_max_km": float(np.max(values[:, 1])),
        "out_of_plane_max_km": float(np.max(values[:, 2])),
        "along_track_max_km": float(np.max(np.abs(values[:, 3]))),
        "valid_samples": float(np.count_nonzero(valid)),
        "samples": float(valid.size),
    }
    return floor


def _read_c0a_cache(
    cache: Path,
    *,
    reference: str,
    years: float,
    batch: np.ndarray,
    expected_rows: int,
) -> np.ndarray | None:
    """读回 C0a 的目标状态缓存，与本次输入不符时返回 None。

    缓存记录轨迹名、传播窗口与初始状态，命中条件是三者一致且状态形状
    ``(expected_rows, batch 行数, 6)``。缺记录字段的旧格式缓存一律失配。
    损坏或截断的缓存文件按失配处理，走重算。截断的 npz 开头仍是 zip
    魔数，np.load 对它抛 zipfile.BadZipFile 或 zlib.error，一并捕获。
    """
    try:
        with np.load(cache) as data:
            if not {"reference", "years", "x0", "states"} <= set(data.files):
                return None
            states = np.asarray(data["states"], dtype=float)
            if states.shape != (expected_rows, batch.shape[0], 6):
                return None
            if str(data["reference"]) != reference or float(data["years"]) != float(years):
                return None
            if not np.array_equal(np.asarray(data["x0"], dtype=float), batch):
                return None
    except (OSError, ValueError, KeyError, zipfile.BadZipFile, zlib.error):
        return None
    return states


def target_comparison(
    context: ReferenceContext,
    *,
    years: float = 100.0,
    stride_days: float = 10.0,
    workers: int = 1,
    cache: Path | None = None,
    report: Callable[[str], None] | None = None,
) -> TargetComparison:
    """C0a：构造 22 个目标，积分 100 年，读取同步与匹配参数。

    Args:
        context: 验证上下文。
        years: 传播窗口，年。
        stride_days: 读取参数的采样间隔，天。
        workers: 读取参数的进程数。
        cache: 目标状态的缓存文件，内容与本次的轨迹名、窗口与初始状态一致时
            直接读回，否则重算并覆盖。旧格式缓存（只存状态）视为失配。
        report: 进度回调。

    Returns:
        22 个目标的真值与参数读数、平均月心距之差与精度下限。
    """
    log = report if report is not None else (lambda _message: None)
    definitions = target_objects(context.scales)
    x0 = _construct_targets(context, definitions)
    batch = np.vstack([context.node_states[context.anchor_index] * PHYSICAL, x0])
    i0 = context.anchor_index
    node_count = int(round(years * YEAR_DAYS / 2.0))
    expected_rows = 4 * node_count + 1
    states = None
    if cache is not None and cache.is_file():
        states = _read_c0a_cache(
            cache,
            reference=context.name,
            years=years,
            batch=batch,
            expected_rows=expected_rows,
        )
    if states is not None:
        log(f"C0a {context.name}：读回已传播的目标状态 {cache}")
    else:
        states = _propagate_columns(context, batch, years, report=report, label="C0a ")
        if cache is not None:
            cache.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(cache, states=states, reference=context.name, years=years, x0=batch)
            log(f"C0a {context.name}：目标状态写入 {cache}")
    stride = max(1, int(round(2.0 * stride_days)))
    local = np.arange(0, 4 * node_count + 1, stride)
    if local[-1] != 4 * node_count:
        local = np.append(local, 4 * node_count)
    times = context.sample_et[4 * i0 + local] / TU
    selected = states[local]
    log(f"C0a {context.name}：{len(definitions)} 个目标，{times.size} 个读取时刻")
    sync, matched, valid = _map_columns(context, times, selected[:, 1:, :], workers=workers)
    all_rows = 4 * i0 + np.arange(states.shape[0])
    axes_all = context.sample_axes[all_rows]
    relative_all = context.moon_relative_position[all_rows]
    moon_all = context.sample_states[all_rows, :3] * LU - np.einsum(
        "nij,nj->ni", axes_all, relative_all * LU
    )
    reference_distance = np.linalg.norm(relative_all, axis=1) * LU
    reference_mean = float(np.mean(reference_distance))
    distances = np.linalg.norm(states[:, 1:, :3] - moon_all[:, None, :], axis=2)
    d_r_true = np.mean(distances, axis=0) - reference_mean
    year_axis = times * TU / DAY_S / YEAR_DAYS
    all_years = context.sample_et[all_rows] / DAY_S / YEAR_DAYS
    block = np.minimum(np.floor((all_years - all_years[0]) / 10.0).astype(int), 9)
    d_r_true_10 = np.empty((10, distances.shape[1]))
    for window in range(10):
        mask = block == window
        if np.any(mask):
            d_r_true_10[window] = np.mean(distances[mask], axis=0) - np.mean(
                reference_distance[mask]
            )
        else:
            d_r_true_10[window] = np.nan
    floor = reference_floor(context, years=years, stride_days=stride_days, workers=workers)
    return TargetComparison(
        reference=context.name,
        labels=tuple(item.label for item in definitions),
        years=float(years),
        times_tu=times,
        yr=year_axis,
        x0=x0.T,
        true_d_r_km=np.array([item.true_d_r_km for item in definitions]),
        true_a_p_km=np.array([item.true_a_p_km for item in definitions]),
        true_a_v_km=np.array([item.true_a_v_km for item in definitions]),
        true_d_s_km=np.array([item.true_d_s_km for item in definitions]),
        sync_d_r=sync[:, :, 0],
        sync_a_p=sync[:, :, 1],
        sync_a_v=sync[:, :, 2],
        sync_d_s=sync[:, :, 3],
        sync_d_theta=sync[:, :, 4],
        matched_d_r=matched[:, :, 0],
        matched_a_p=matched[:, :, 1],
        matched_a_v=matched[:, :, 2],
        matched_d_s=matched[:, :, 3],
        matched_d_theta=matched[:, :, 4],
        matched_valid=valid,
        d_r_true_km=d_r_true,
        d_r_true_10=d_r_true_10,
        reference_mean_km=reference_mean,
        floor=floor,
    )
