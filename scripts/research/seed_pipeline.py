"""星历种子、自由模态清理输入与局部筛选（#1002）。

研究包 `dro_ephem_model_20261206` 的 `substitute/dm_seed_map`、`dm_seed_probe`、
`dm_seed_prepare` 与 `dm_scan_batch` 按 Python 重写。阶段 1 把阶段 0 的 CRTBP 族成员
放进 DE430 旋转系，积分回 ET 0 得到星历种子，测出自由线频率，写出模态投影牛顿的输入，
并在种子附近沿尺寸方向逐点筛选。

映射取脉动坐标：在月地距等于长度单位的历元（ET 0 前 3.82 天）把 CRTBP 状态按当时
的地月距、径向速率与角速度放进 DE430 旋转系，再积分回 ET 0。直接在 ET 0 映射时月地距
比长度单位大 4.6%，多数尺寸会落到别的族成员或逃逸。

自由模态清理本身在 scripts.research.dro_family_scan 的 `modal_projection_step` 与
`clean_seed`，本模块只写清理要用的四个字段。局部筛选按研究包 `dm_scan_batch` 的
口径：每个尺寸偏移 `eps` 取 `xs + blkdiag(C0, C0) eps B0(:, 2)`，在 ±60 年窗口上
分解格点与自由线，记录与规范无关的作用量起伏、模态列的切向增长与最小共振距离。

运行（仓库根目录，需要 DE430 内核）::

    .venv/bin/python scripts/research/seed_pipeline.py seed --output <产物目录>
        --family <族表 manifest> --section-radius 0.11

    .venv/bin/python scripts/research/seed_pipeline.py scan --output <产物目录>
        --seed <种子 manifest> --eps -0.0005 0 0.0005

默认 pytest 只跑 5 天窗口的映射与 0.2 年窗口的探测，不跑 60 年筛选。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import block_diag

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.crtbp_family import (  # noqa: E402
    IN_PLANE_SHIFT,
    VERTICAL_SHIFT,
    FamilyMember,
    dro_seed,
)
from scripts.research.crtbp_family import (  # noqa: E402
    load_products as load_family,
)
from scripts.research.ephem_analysis import lattice  # noqa: E402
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
from scripts.research.ephem_dro_reference import naff  # noqa: E402
from scripts.research.floquet_start import (  # noqa: E402
    FloquetStart,
    build_floquet_start,
    floquet_start_from_window,
    propagate_symmetric_window,
)

__all__ = [
    "DEFAULT_EPOCH_DAYS",
    "DEFAULT_SLOPES",
    "SEED_PRODUCT",
    "ScanRow",
    "SeedMap",
    "SeedProbe",
    "load_seed",
    "main",
    "scan_batch",
    "seed_map",
    "seed_prepare",
    "seed_probe",
    "write_scan_products",
    "write_seed_products",
]

#: 脉动映射的历元，J2000 起算的天数，研究包取月地距等于长度单位处的 -3.82 天。
DEFAULT_EPOCH_DAYS = -3.82
#: 面内与面外频率随格点基频的斜率，研究包在 46,000 km 一带的取值。
DEFAULT_SLOPES = (0.055, 0.0891)
#: 种子产物文件名。
SEED_PRODUCT = "seedmap.npz"
#: 地球、太阳与月球轨道三个方向的角速度，rad/TU。
OMEGA_E = np.array([0.99154828857, 0.07480066375, 0.92519871658, 1.00402177967])
#: 自由线的搜索半宽，rad/TU。
FREE_LINE_WINDOW = 0.012
#: 格点识别的相对容差。
LATTICE_TOLERANCE = 3e-5


def _ephemeris(kernel_path: str | os.PathLike[str] | None) -> De430Ephemeris:
    """按给定路径或缺省路径打开 DE430 星历。"""
    path = default_de430_path() if kernel_path is None else Path(kernel_path)
    return De430Ephemeris.from_file(path)


def _rotating_axes(r_m: np.ndarray, v_m: np.ndarray) -> np.ndarray:
    """月心旋转系 `C = [ex, ey, ez]`，`ex` 沿月球方向，`ez` 沿 `rM x vM`。"""
    ex = r_m / np.linalg.norm(r_m)
    h = np.cross(r_m, v_m)
    ez = h / np.linalg.norm(h)
    ey = np.cross(ez, ex)
    return np.column_stack([ex, ey, ez])


@dataclass(frozen=True)
class SeedProbe:
    """短窗口探测的结果。

    Attributes:
        escaped: 窗口内是否逃逸或月心距超过 5e5 km。
        span_years: 实际窗口的半宽，年。
        seconds: 传播与分解的耗时，s。
        dist_km: 月心距的最小、平均与最大值，km。
        omega_d: 格点基频，rad/TU。
        nu_p_pred: 由族表与平均修正给出的面内频率，rad/TU。
        nu_v_pred: 由族表与平均修正给出的面外频率，rad/TU。
        km_at_omega_d: 族表在实测格点基频处的平均月心距，km。
        line_minus: 面内 -nu_p 附近最强非格点线的频率，rad/TU，找不到时为 NaN。
        amp_minus_km: 同上的幅度，km，找不到时为零。
        line_plus: 面内 +nu_p 附近最强非格点线的频率，rad/TU，找不到时为 NaN。
        amp_plus_km: 同上的幅度，km，找不到时为零。
        line_v: 面外 omega_D - nu_v 附近最强非格点线的频率，rad/TU，找不到时为 NaN。
        amp_v_km: 同上的幅度，km，找不到时为零。
        main_km: 主线的幅度，km。
    """

    escaped: bool
    span_years: float
    seconds: float
    dist_km: tuple[float, float, float]
    omega_d: float = math.nan
    nu_p_pred: float = math.nan
    nu_v_pred: float = math.nan
    km_at_omega_d: float = math.nan
    line_minus: float = math.nan
    amp_minus_km: float = math.nan
    line_plus: float = math.nan
    amp_plus_km: float = math.nan
    line_v: float = math.nan
    amp_v_km: float = math.nan
    main_km: float = math.nan


@dataclass(frozen=True)
class SeedMap:
    """模态投影牛顿的输入与映射诊断。

    Attributes:
        tag: 种子名。
        x0: ET 0 的地心 J2000 状态，LU 与 LU/TU。
        targets: 面内与面外自由线目标，rad/TU。
        target_omega_d: 目标对应的格点基频，rad/TU。
        slopes: 面内与面外频率随格点基频的斜率。
        section_radius: CRTBP 截面半径，LU。
        mode: 映射模式，pulsating 或 unscaled。
        epoch_days: 映射历元，J2000 起算的天数。
        omega_d_crtbp: CRTBP 种子的格点基频，rad/TU。
        mean_km_crtbp: CRTBP 种子在族表里的平均月心距，km。
        moon_distance: 映射历元的地月距，LU。
        angular_rate: 映射历元的月心角速度，1/TU。
        radial_rate: 映射历元的径向速率，LU/TU。
        probe: 探测结果，给出目标时为空。
    """

    tag: str
    x0: np.ndarray
    targets: tuple[float, float]
    target_omega_d: float
    slopes: tuple[float, float]
    section_radius: float
    mode: str
    epoch_days: float
    omega_d_crtbp: float
    mean_km_crtbp: float
    moon_distance: float
    angular_rate: float
    radial_rate: float
    probe: SeedProbe | None = None


def _family_interpolation(family: list[FamilyMember], radius: float) -> tuple[float, float, float]:
    """族表在截面半径处的 `(vy, half_period, mean_km)`。"""
    radii = np.array([member.radius for member in family])
    order = np.argsort(radii)
    radii = radii[order]
    vy = np.array([family[index].vy for index in order])
    half = np.array([family[index].half_period for index in order])
    mean_km = np.array([family[index].mean_km for index in order])
    return (
        float(np.interp(radius, radii, vy)),
        float(np.interp(radius, radii, half)),
        float(np.interp(radius, radii, mean_km)),
    )


def seed_map(
    section_radius: float,
    family: list[FamilyMember],
    *,
    mode: str = "pulsating",
    epoch_days: float = DEFAULT_EPOCH_DAYS,
    kernel_path: str | os.PathLike[str] | None = None,
) -> SeedMap:
    """把指定截面半径的 CRTBP DRO 映射成 DE430 在 ET 0 的种子。

    Args:
        section_radius: CRTBP 截面半径，LU。
        family: 阶段 0 的族表，用于插值初值。
        mode: pulsating 按当时的地月距、径向速率与角速度换算，unscaled 只旋转。
        epoch_days: 映射历元，J2000 起算的天数。
        kernel_path: DE430 内核路径。

    Returns:
        种子状态与映射诊断。

    Raises:
        ValueError: 映射模式未知，或历元超出内核覆盖。
    """
    if mode not in ("pulsating", "unscaled"):
        raise ValueError(f"未知的映射模式 {mode}。")
    vy, half_period, mean_km = _family_interpolation(family, section_radius)
    seed = dro_seed(
        section_radius,
        initial_vy=vy,
        half_period_guess=half_period,
        rtol=2e-13,
        atol=2e-15,
        max_step=0.005,
        shooting_tolerance=2e-13,
        max_iterations=25,
    )
    ephemeris = _ephemeris(kernel_path)
    et = epoch_days * DAY_S
    low, high = ephemeris.coverage
    if not low <= et <= high:
        raise ValueError(f"映射历元 {et} s 超出内核覆盖 {low} 到 {high}。")
    moon = ephemeris.evaluate_double(et)
    r_m = np.asarray(moon.positions).reshape(-1, 3)[0]
    v_m = np.asarray(moon.velocities).reshape(-1, 3)[0]
    distance = float(np.linalg.norm(r_m))
    axes = _rotating_axes(r_m, v_m)
    angular_rate = float(np.linalg.norm(np.cross(r_m, v_m)) / distance**2)
    radial_rate = float(np.dot(r_m, v_m) / distance)
    state = np.asarray(seed.initial_state, dtype=float)
    rho = state[:3] - np.array([1.0, 0.0, 0.0])
    prel = state[3:] - np.array([0.0, 1.0, 0.0])
    if mode == "pulsating":
        position = r_m + axes @ (distance * rho)
        velocity = v_m + axes @ (radial_rate * rho + distance * angular_rate * prel)
    else:
        position = r_m + axes @ rho
        velocity = v_m + axes @ prel
    epoch_state = np.concatenate([position, velocity])
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    x0, _stm = integrator.integrate(epoch_state, et / TU, 0.0, with_stm=False)
    return SeedMap(
        tag=f"S{section_radius * 1e5:.0f}",
        x0=np.asarray(x0[0], dtype=float),
        targets=(math.nan, math.nan),
        target_omega_d=math.nan,
        slopes=DEFAULT_SLOPES,
        section_radius=float(section_radius),
        mode=mode,
        epoch_days=float(epoch_days),
        omega_d_crtbp=seed.omega_d,
        mean_km_crtbp=mean_km,
        moon_distance=distance,
        angular_rate=angular_rate,
        radial_rate=radial_rate,
    )


def _propagate_grid(
    x0: np.ndarray,
    half_years: float,
    dt_tu: float,
    kernel_path: str | os.PathLike[str] | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """在 ±half_years 窗口上按 dt_tu 采样传播，不带状态转移矩阵。

    Returns:
        时刻、地心状态、月心旋转系位置与速度。
    """
    ephemeris = _ephemeris(kernel_path)
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    span = half_years * 365.25 * DAY_S / TU
    count = int(math.floor(span / dt_tu + 1e-9))
    times = np.arange(-count, count + 1) * dt_tu

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        return integrator.rhs_at(t, y)

    solution = solve_ivp(
        rhs,
        (0.0, times[-1]),
        np.asarray(x0, dtype=float).reshape(6),
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
        max_step=0.05,
        t_eval=times[times >= 0.0],
    )
    if not solution.success:
        raise RuntimeError(f"前向传播失败：{solution.message}")
    forward = solution.y.T
    solution = solve_ivp(
        rhs,
        (0.0, times[0]),
        np.asarray(x0, dtype=float).reshape(6),
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
        max_step=0.05,
        t_eval=times[times <= 0.0][::-1],
    )
    if not solution.success:
        raise RuntimeError(f"后向传播失败：{solution.message}")
    backward = solution.y.T[::-1]
    states = np.vstack([backward[:-1], forward])
    if states.shape[0] != times.size:
        raise RuntimeError(f"采样点数 {states.shape[0]} 与时刻数 {times.size} 不符。")
    moon = ephemeris.evaluate_double(times * TU)
    r_m = moon.positions[:, 0]
    v_m = moon.velocities[:, 0]
    axes = np.stack([_rotating_axes(r_m[index], v_m[index]) for index in range(times.size)])
    q = np.einsum("kji,kj->ki", axes, states[:, :3] - r_m)
    p = np.einsum("kji,kj->ki", axes, states[:, 3:] - v_m)
    return times, states, q, p


def _pick_line(line: Any, classification: Any, target: float, window: float) -> tuple[float, float]:
    """目标频率附近最强的非格点线，没有时频率返回 NaN、幅度返回零。"""
    inside = np.flatnonzero(np.abs(line.omega - target) < window)
    inside = inside[~classification.is_lattice[inside]]
    if inside.size == 0:
        return math.nan, 0.0
    best = inside[int(np.argmax(line.amplitude[inside]))]
    return float(line.omega[best]), float(line.amplitude[best] * LU)


def seed_probe(
    x0: np.ndarray,
    family: list[FamilyMember],
    *,
    years: float = 30.0,
    dt_tu: float = 0.2,
    kernel_path: str | os.PathLike[str] | None = None,
) -> SeedProbe:
    """在 ±years 年窗口上测格点基频、自由线与平均月心距。

    Args:
        x0: ET 0 的地心 J2000 状态，LU 与 LU/TU。
        family: 阶段 0 的族表，用于把格点基频换成预测频率与平均月心距。
        years: 窗口半宽，年。
        dt_tu: 采样步长，TU。
        kernel_path: DE430 内核路径。

    Returns:
        探测结果，逃逸时除耗时与窗口外均为非有限值。
    """
    started = time.perf_counter()
    times, _states, q, _p = _propagate_grid(x0, years, dt_tu, kernel_path)
    distance = np.linalg.norm(q, axis=1) * LU
    escaped = bool(np.max(distance) > 5e5)
    probe = SeedProbe(
        escaped=escaped,
        span_years=float(years),
        seconds=time.perf_counter() - started,
        dist_km=(float(np.min(distance)), float(np.mean(distance)), float(np.max(distance))),
    )
    if escaped:
        return probe
    plane = q[:, 0] + 1j * q[:, 1]
    main = naff(times, plane, 80)
    main_class = lattice(main.omega, main.amplitude, -main.omega[0], OMEGA_E, tol=LATTICE_TOLERANCE)
    omega_d = float(main_class.omega_d)
    vertical = naff(times, q[:, 2], 40)
    vertical_class = lattice(
        vertical.omega,
        vertical.amplitude,
        omega_d,
        OMEGA_E,
        tol=LATTICE_TOLERANCE,
        refine_omega_d=False,
    )
    order = np.argsort([member.omega_d for member in family])
    omega_sorted = np.array([member.omega_d for member in family])[order]
    nu_p_series = np.array([member.nu_p for member in family])[order]
    nu_v_series = np.array([member.nu_v for member in family])[order]
    mean_series = np.array([member.mean_km for member in family])[order]
    nu_p0 = float(np.interp(omega_d, omega_sorted, nu_p_series))
    nu_v0 = float(np.interp(omega_d, omega_sorted, nu_v_series))
    nu_p = nu_p0 + IN_PLANE_SHIFT * (1.0 - nu_p0)
    nu_v = nu_v0 + VERTICAL_SHIFT * (1.0 - nu_v0)
    line_minus, amp_minus = _pick_line(main, main_class, -nu_p, FREE_LINE_WINDOW)
    line_plus, amp_plus = _pick_line(main, main_class, nu_p, FREE_LINE_WINDOW)
    line_v, amp_v = _pick_line(vertical, vertical_class, omega_d - nu_v, FREE_LINE_WINDOW)
    return SeedProbe(
        escaped=False,
        span_years=float(years),
        seconds=time.perf_counter() - started,
        dist_km=probe.dist_km,
        omega_d=omega_d,
        nu_p_pred=nu_p,
        nu_v_pred=nu_v,
        km_at_omega_d=float(np.interp(omega_d, omega_sorted, mean_series)),
        line_minus=line_minus,
        amp_minus_km=amp_minus,
        line_plus=line_plus,
        amp_plus_km=amp_plus,
        line_v=line_v,
        amp_v_km=amp_v,
        main_km=float(main.amplitude[0] * LU),
    )


def seed_prepare(
    tag: str,
    family: list[FamilyMember],
    *,
    section_radius: float | None = None,
    x0: np.ndarray | None = None,
    targets: tuple[float, float] | None = None,
    target_omega_d: float | None = None,
    slopes: tuple[float, float] = DEFAULT_SLOPES,
    mode: str = "pulsating",
    epoch_days: float = DEFAULT_EPOCH_DAYS,
    probe_years: float = 30.0,
    kernel_path: str | os.PathLike[str] | None = None,
) -> SeedMap:
    """写出模态投影牛顿的输入：初值、两条自由线目标、目标格点基频与斜率。

    给出 targets 时直接使用（例如筛选点的频率），否则在 probe_years 年窗口上探测。

    Args:
        tag: 种子名。
        family: 阶段 0 的族表。
        section_radius: 截面半径，给出时先做映射。
        x0: 直接给出的 ET 0 初值，优先于截面半径。
        targets: 直接给出的两条自由线目标，rad/TU。
        target_omega_d: 直接给出的目标格点基频，rad/TU。
        slopes: 面内与面外频率随格点基频的斜率。
        mode: 映射模式。
        epoch_days: 映射历元，J2000 起算的天数。
        probe_years: 探测窗口半宽，年。
        kernel_path: DE430 内核路径。

    Returns:
        种子映射，含探测结果或给定目标。

    Raises:
        ValueError: 既没有初值也没有截面半径，或映射后的种子逃逸。
    """
    if x0 is None:
        if section_radius is None:
            raise ValueError("给出 x0 或 section_radius 之一。")
        mapped = seed_map(
            section_radius, family, mode=mode, epoch_days=epoch_days, kernel_path=kernel_path
        )
    else:
        mapped = SeedMap(
            tag=tag,
            x0=np.asarray(x0, dtype=float).reshape(6),
            targets=(math.nan, math.nan),
            target_omega_d=math.nan,
            slopes=DEFAULT_SLOPES,
            section_radius=math.nan,
            mode="given",
            epoch_days=math.nan,
            omega_d_crtbp=math.nan,
            mean_km_crtbp=math.nan,
            moon_distance=math.nan,
            angular_rate=math.nan,
            radial_rate=math.nan,
        )
    if targets is not None:
        if target_omega_d is None:
            raise ValueError("给出 targets 时须同时给出 target_omega_d。")
        return SeedMap(
            **{
                **asdict(mapped),
                "tag": tag,
                "x0": mapped.x0,
                "targets": (float(targets[0]), float(targets[1])),
                "target_omega_d": float(target_omega_d),
                "slopes": (float(slopes[0]), float(slopes[1])),
            }
        )
    probe = seed_probe(mapped.x0, family, years=probe_years, kernel_path=kernel_path)
    if probe.escaped:
        raise ValueError(f"{tag}：映射后的种子在 ±{probe_years:g} 年窗口内逃逸。")
    if not (math.isfinite(probe.line_minus) and math.isfinite(probe.line_v)):
        raise ValueError(f"{tag}：探测没有找到两条自由线。")
    return SeedMap(
        **{
            **asdict(mapped),
            "tag": tag,
            "x0": mapped.x0,
            "targets": (probe.line_minus, probe.line_v),
            "target_omega_d": probe.omega_d,
            "slopes": (float(slopes[0]), float(slopes[1])),
            "probe": probe,
        }
    )


def _exp_generator(d: np.ndarray, t: np.ndarray) -> np.ndarray:
    """`exp(-D t)` 的解析式，形状 `(N, 6, 6)`。"""
    t = np.asarray(t, dtype=float).reshape(-1)
    out = np.zeros((t.size, 6, 6))
    out[:, 0, 0] = 1.0
    out[:, 1, 1] = 1.0
    out[:, 0, 1] = -d[0, 1] * t
    for start in (2, 4):
        angle = d[start + 1, start] * t
        out[:, start, start] = np.cos(angle)
        out[:, start + 1, start + 1] = np.cos(angle)
        out[:, start, start + 1] = np.sin(angle)
        out[:, start + 1, start] = -np.sin(angle)
    return out


def _resonance_divisors(omega_d: float, nu_p: float, nu_v: float) -> dict[str, list[list[float]]]:
    """各类共振的最小距离与阶数，口径同研究包 `dm_scan_batch` 的 divisors。"""
    axis = np.arange(-8, 9)
    mesh = np.meshgrid(axis, axis, axis, axis, indexing="ij")
    grid = np.stack(mesh, axis=-1).reshape(-1, 4)
    order = np.abs(grid).sum(axis=1)
    keep = order <= 10
    grid = grid[keep]
    order = order[keep]
    base = grid @ OMEGA_E
    odd_vertical = grid[:, 3] % 2 == 1
    even_vertical = ~odd_vertical

    def smallest(
        distance: np.ndarray, total_order: np.ndarray, mask: np.ndarray
    ) -> list[list[float]]:
        """前两条最小距离与它们各自的阶数。"""
        values = np.abs(distance[mask])
        orders = total_order[mask]
        if values.size == 0:
            return []
        index = np.argsort(values)[:2]
        return [[float(values[i]), float(orders[i])] for i in index]

    result: dict[str, list[list[float]]] = {}
    result["twist1"] = smallest(omega_d + base, 1 + order, 1 + order <= 8)
    result["twist2"] = smallest(2.0 * omega_d + base, 2 + order, 2 + order <= 10)
    in_plane: list[list[float]] = []
    vertical: list[list[float]] = []
    parametric: list[list[float]] = []
    for multiple in range(-2, 3):
        in_plane += smallest(
            nu_p + multiple * omega_d + base,
            1 + abs(multiple) + order,
            1 + abs(multiple) + order <= 10,
        )
        vertical += smallest(
            nu_v + multiple * omega_d + base,
            1 + abs(multiple) + order,
            (1 + abs(multiple) + order <= 11) & odd_vertical,
        )
        parametric += smallest(
            2.0 * nu_p + multiple * omega_d + base,
            2 + abs(multiple) + order,
            2 + abs(multiple) + order <= 10,
        )
        parametric += smallest(
            2.0 * nu_v + multiple * omega_d + base,
            2 + abs(multiple) + order,
            (2 + abs(multiple) + order <= 10) & even_vertical,
        )
        parametric += smallest(
            nu_p + nu_v + multiple * omega_d + base,
            2 + abs(multiple) + order,
            (2 + abs(multiple) + order <= 10) & odd_vertical,
        )
        parametric += smallest(
            nu_p - nu_v + multiple * omega_d + base,
            2 + abs(multiple) + order,
            (2 + abs(multiple) + order <= 10) & odd_vertical,
        )
    result["in_plane"] = sorted(in_plane, key=lambda row: row[0])[:2]
    result["vertical"] = sorted(vertical, key=lambda row: row[0])[:2]
    result["parametric"] = sorted(parametric, key=lambda row: row[0])[:2]
    return result


@dataclass(frozen=True)
class ScanRow:
    """一个尺寸偏移的筛选结果。

    Attributes:
        eps: 沿尺寸方向的偏移参数。
        ok: 该点是否构造成功。
        escaped: 窗口内是否逃逸。
        mean_km: 平均月心距，km。
        omega_d: 格点基频，rad/TU。
        nu_p: 面内频率，rad/TU。
        nu_v: 面外频率，rad/TU。
        kappa: 剪切系数。
        beta_rms: 去掉 `[1, t, t^2]` 后切向分量的均方根。
        beta_max: 同上的最大值。
        action_rms: 作用量起伏，按 `beta_rms sqrt(mean |b1|^2)` 折算。
        perp_rms: `b2` 去掉切向分量后的法向均方根。
        tan_growth_p: 面内模态列的切向增长，边缘与中心之比。
        tan_growth_v: 面外模态列的切向增长。
        divisors: 各类共振的最小距离与阶数。
        seconds: 该点耗时，s。
        error: 失败原因。
    """

    eps: float
    ok: bool = False
    escaped: bool = False
    mean_km: float = math.nan
    omega_d: float = math.nan
    nu_p: float = math.nan
    nu_v: float = math.nan
    kappa: float = math.nan
    beta_rms: float = math.nan
    beta_max: float = math.nan
    action_rms: float = math.nan
    perp_rms: float = math.nan
    tan_growth_p: float = math.nan
    tan_growth_v: float = math.nan
    divisors: dict[str, list[list[float]]] = field(default_factory=dict)
    seconds: float = math.nan
    error: str | None = None


def _scan_metrics(
    window: Any, start: FloquetStart
) -> tuple[float, float, float, float, float, float]:
    """由窗口与起点基算出作用量起伏、法向残差与切向增长。"""
    generator = _exp_generator(start.d, window.t)
    basis = np.einsum("kij,kjl->kil", window.phi_rot, start.b0 @ generator)
    b1 = basis[:, :, 0]
    b2 = basis[:, :, 1]
    norm1 = np.sum(b1**2, axis=1)
    beta = np.sum(b1 * b2, axis=1) / norm1
    t = window.t
    design = np.column_stack([np.ones_like(t), t, t**2])
    residual = beta - design @ np.linalg.lstsq(design, beta, rcond=None)[0]
    perp = np.linalg.norm(b2 - beta[:, None] * b1, axis=1)
    years = t / 365.25 / DAY_S * TU
    center = np.abs(years) < 0.2 * window.half_years
    edge = np.abs(years) > 0.8 * window.half_years
    growth = np.zeros((4, t.size))
    for offset, column in enumerate((2, 3, 4, 5)):
        growth[offset] = np.abs(np.sum(b1 * basis[:, :, column], axis=1)) / np.sqrt(norm1)
    in_plane = float(
        np.sqrt(
            np.mean(np.sum(growth[:2, edge] ** 2, axis=0))
            / np.mean(np.sum(growth[:2, center] ** 2, axis=0))
        )
    )
    vertical = float(
        np.sqrt(
            np.mean(np.sum(growth[2:, edge] ** 2, axis=0))
            / np.mean(np.sum(growth[2:, center] ** 2, axis=0))
        )
    )
    beta_rms = float(np.sqrt(np.mean(residual**2)))
    return (
        beta_rms,
        float(np.max(np.abs(residual))),
        float(beta_rms * math.sqrt(float(np.mean(norm1)))),
        float(np.sqrt(np.mean(perp**2))),
        in_plane,
        vertical,
    )


def scan_batch(
    seed: SeedMap,
    *,
    offsets: np.ndarray,
    half_years: float = 60.0,
    dt_tu: float = 0.2,
    processes: int = 1,
    kernel_path: str | os.PathLike[str] | None = None,
    continuity_tolerance: float = 1e-10,
    report: Callable[[str], None] | None = None,
) -> list[ScanRow]:
    """在种子附近沿尺寸方向逐点筛选。

    每个偏移取 `xs + blkdiag(C0, C0) eps B0(:, 2)`，在 ±half_years 窗口上带 STM
    传播，用种子频率加上斜率修正作为模态初值构造 Floquet 起点基，再按与规范无关的
    作用量起伏、法向残差与切向增长记录。

    Args:
        seed: 已清理或已知的种子映射。
        offsets: 尺寸偏移参数序列。
        half_years: 窗口半宽，年。
        dt_tu: 窗口网格步长，TU。
        processes: 传播的进程数。
        kernel_path: DE430 内核路径。
        continuity_tolerance: 分块打靶的块间连续性判据。
        report: 进度回调。

    Returns:
        逐点的筛选结果。
    """
    log = report if report is not None else (lambda _message: None)
    base = build_floquet_start(
        seed.x0,
        half_years=half_years,
        dt_tu=dt_tu,
        nu_guess=(-seed.targets[0], seed.target_omega_d - seed.targets[1]),
        kernel_path=kernel_path,
        processes=processes,
    )
    rows: list[ScanRow] = []
    for offset in np.asarray(offsets, dtype=float):
        started = time.perf_counter()
        try:
            window = propagate_symmetric_window(
                seed.x0,
                half_years=half_years,
                dt_tu=dt_tu,
                kernel_path=kernel_path,
                processes=processes,
                tolerance=continuity_tolerance,
            )
            x0 = window.x[window.k0] + block_diag(window.c0, window.c0) @ (
                float(offset) * base.b0[:, 1]
            )
            window = propagate_symmetric_window(
                x0,
                half_years=half_years,
                dt_tu=dt_tu,
                kernel_path=kernel_path,
                processes=processes,
                tolerance=continuity_tolerance,
            )
            if window.escaped:
                rows.append(
                    ScanRow(
                        eps=float(offset),
                        escaped=True,
                        seconds=time.perf_counter() - started,
                        error="窗口内逃逸",
                    )
                )
                log(f"eps {offset:+.4e}：窗口内逃逸")
                continue
            plane = window.q[:, 0] + 1j * window.q[:, 1]
            main = naff(window.t, plane, 80)
            main_class = lattice(main.omega, main.amplitude, -main.omega[0], OMEGA_E, tol=2e-5)
            shift = float(main_class.omega_d) - base.omega_d
            guess = (
                base.nu_p + seed.slopes[0] * shift,
                base.nu_v + seed.slopes[1] * shift,
            )
            start = floquet_start_from_window(window, guess, processes=processes)
            beta_rms, beta_max, action_rms, perp_rms, growth_p, growth_v = _scan_metrics(
                window, start
            )
            row = ScanRow(
                eps=float(offset),
                ok=True,
                mean_km=float(np.mean(np.linalg.norm(window.q, axis=1)) * LU),
                omega_d=start.omega_d,
                nu_p=start.nu_p,
                nu_v=start.nu_v,
                kappa=start.kappa,
                beta_rms=beta_rms,
                beta_max=beta_max,
                action_rms=action_rms,
                perp_rms=perp_rms,
                tan_growth_p=growth_p,
                tan_growth_v=growth_v,
                divisors=_resonance_divisors(start.omega_d, start.nu_p, start.nu_v),
                seconds=time.perf_counter() - started,
            )
            log(
                f"eps {offset:+.4e}：平均月心距 {row.mean_km:.0f} km，"
                f"格点基频 {row.omega_d:.7f}，作用量起伏 {row.action_rms:.2f} km"
            )
            rows.append(row)
        except (RuntimeError, ValueError) as error:
            rows.append(
                ScanRow(
                    eps=float(offset),
                    seconds=time.perf_counter() - started,
                    error=str(error),
                )
            )
            log(f"eps {offset:+.4e} 失败：{error}")
    return rows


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


def _finite(value: Any) -> float | None:
    """JSON 可写的有限浮点数，非有限值写 null。"""
    number = float(value)
    return number if math.isfinite(number) else None


def write_seed_products(
    output: str | os.PathLike[str],
    seed: SeedMap,
    *,
    command: list[str] | None = None,
    inputs: list[Path] | None = None,
) -> Path:
    """把种子映射写成 npz 与带校验和的 manifest。

    Args:
        output: 产物目录，不存在时创建。
        seed: 种子映射。
        command: 重跑命令。
        inputs: 输入文件路径，写进 manifest。

    Returns:
        manifest 路径。
    """
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    product = out / SEED_PRODUCT
    probe = asdict(seed.probe) if seed.probe is not None else {}
    np.savez_compressed(
        product,
        x0=np.asarray(seed.x0, dtype=float),
        targets=np.asarray(seed.targets, dtype=float),
        target_omega_d=np.asarray(seed.target_omega_d),
        slopes=np.asarray(seed.slopes, dtype=float),
        section_radius=np.asarray(seed.section_radius),
        mode=np.asarray(seed.mode),
        epoch_days=np.asarray(seed.epoch_days),
        omega_d_crtbp=np.asarray(seed.omega_d_crtbp),
        mean_km_crtbp=np.asarray(seed.mean_km_crtbp),
        moon_distance=np.asarray(seed.moon_distance),
        angular_rate=np.asarray(seed.angular_rate),
        radial_rate=np.asarray(seed.radial_rate),
        probe_omega_d=np.asarray(probe.get("omega_d", math.nan)),
        probe_nu_p_pred=np.asarray(probe.get("nu_p_pred", math.nan)),
        probe_nu_v_pred=np.asarray(probe.get("nu_v_pred", math.nan)),
        probe_km_at_omega_d=np.asarray(probe.get("km_at_omega_d", math.nan)),
        probe_line_minus=np.asarray(probe.get("line_minus", math.nan)),
        probe_amp_minus_km=np.asarray(probe.get("amp_minus_km", math.nan)),
        probe_line_plus=np.asarray(probe.get("line_plus", math.nan)),
        probe_amp_plus_km=np.asarray(probe.get("amp_plus_km", math.nan)),
        probe_line_v=np.asarray(probe.get("line_v", math.nan)),
        probe_amp_v_km=np.asarray(probe.get("amp_v_km", math.nan)),
        probe_main_km=np.asarray(probe.get("main_km", math.nan)),
    )
    probe_fields = (
        {
            name: (_finite(value) if not isinstance(value, (tuple, list)) else list(value))
            for name, value in probe.items()
            if name != "dist_km"
        }
        | {"dist_km": list(probe.get("dist_km", ()))}
        if probe
        else None
    )
    payload = {
        "schema": "e2m2e.seed_pipeline/1",
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "tag": seed.tag,
        "command": list(command) if command is not None else [],
        "seed": {
            "targets": list(seed.targets),
            "target_omega_d": _finite(seed.target_omega_d),
            "slopes": list(seed.slopes),
            "section_radius": _finite(seed.section_radius),
            "mode": seed.mode,
            "epoch_days": _finite(seed.epoch_days),
            "omega_d_crtbp": _finite(seed.omega_d_crtbp),
            "mean_km_crtbp": _finite(seed.mean_km_crtbp),
            "moon_distance": _finite(seed.moon_distance),
            "angular_rate": _finite(seed.angular_rate),
            "radial_rate": _finite(seed.radial_rate),
            "probe": probe_fields,
        },
        "input": [
            {**_file_entry(path), "path": str(path)} for path in (inputs or []) if path.is_file()
        ],
        "files": [_file_entry(product)],
    }
    (out / "SHA256SUMS").write_text(f"{_sha256(product)}  {product.name}" + "\n", encoding="utf-8")
    manifest = out / "manifest.json"
    manifest.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return manifest


def load_seed(manifest_path: str | os.PathLike[str]) -> SeedMap:
    """按 manifest 读回种子映射，先核对产物校验和。"""
    manifest_file = Path(manifest_path)
    manifest = json.loads(manifest_file.read_text(encoding="utf-8"))
    directory = manifest_file.parent
    for entry in manifest["files"]:
        path = directory / str(entry["name"])
        if not path.is_file() or _sha256(path) != entry["sha256"]:
            raise ValueError(f"产物文件 {path} 缺失或校验和不符。")
    with np.load(directory / SEED_PRODUCT) as data:
        values = manifest["seed"]
        probe_values = values["probe"]
        probe = (
            SeedProbe(
                escaped=False,
                span_years=0.0,
                seconds=0.0,
                dist_km=tuple(float(value) for value in probe_values["dist_km"]),
                omega_d=float(probe_values["omega_d"]),
                nu_p_pred=float(probe_values["nu_p_pred"]),
                nu_v_pred=float(probe_values["nu_v_pred"]),
                km_at_omega_d=float(probe_values["km_at_omega_d"]),
                line_minus=float(probe_values["line_minus"]),
                amp_minus_km=float(probe_values["amp_minus_km"]),
                line_plus=float(probe_values["line_plus"]),
                amp_plus_km=float(probe_values["amp_plus_km"]),
                line_v=float(probe_values["line_v"]),
                amp_v_km=float(probe_values["amp_v_km"]),
                main_km=float(probe_values["main_km"]),
            )
            if probe_values
            else None
        )
        return SeedMap(
            tag=str(manifest["tag"]),
            x0=np.asarray(data["x0"], dtype=float),
            targets=(float(values["targets"][0]), float(values["targets"][1])),
            target_omega_d=float(values["target_omega_d"]),
            slopes=(float(values["slopes"][0]), float(values["slopes"][1])),
            section_radius=float(values["section_radius"]),
            mode=str(values["mode"]),
            epoch_days=float(values["epoch_days"]),
            omega_d_crtbp=float(values["omega_d_crtbp"]),
            mean_km_crtbp=float(values["mean_km_crtbp"]),
            moon_distance=float(values["moon_distance"]),
            angular_rate=float(values["angular_rate"]),
            radial_rate=float(values["radial_rate"]),
            probe=probe,
        )


def write_scan_products(
    output: str | os.PathLike[str],
    rows: list[ScanRow],
    *,
    seed_tag: str,
    half_years: float,
    command: list[str] | None = None,
    inputs: list[Path] | None = None,
) -> Path:
    """把筛选结果写成 npz、CSV 与带校验和的 manifest。"""
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    product = out / "screen.npz"
    np.savez_compressed(
        product,
        eps=np.array([row.eps for row in rows]),
        ok=np.array([row.ok for row in rows]),
        escaped=np.array([row.escaped for row in rows]),
        mean_km=np.array([row.mean_km for row in rows]),
        omega_d=np.array([row.omega_d for row in rows]),
        nu_p=np.array([row.nu_p for row in rows]),
        nu_v=np.array([row.nu_v for row in rows]),
        kappa=np.array([row.kappa for row in rows]),
        beta_rms=np.array([row.beta_rms for row in rows]),
        beta_max=np.array([row.beta_max for row in rows]),
        action_rms=np.array([row.action_rms for row in rows]),
        perp_rms=np.array([row.perp_rms for row in rows]),
        tan_growth_p=np.array([row.tan_growth_p for row in rows]),
        tan_growth_v=np.array([row.tan_growth_v for row in rows]),
    )
    lines = [
        "eps,ok,escaped,mean_km,omega_d,nu_p,nu_v,kappa,action_rms,perp_rms,"
        "tan_growth_p,tan_growth_v,seconds,error"
    ]
    for row in rows:
        lines.append(
            ",".join(
                [
                    f"{row.eps:+.6e}",
                    "yes" if row.ok else "no",
                    "yes" if row.escaped else "no",
                    f"{row.mean_km:.3f}" if math.isfinite(row.mean_km) else "",
                    f"{row.omega_d:.9f}" if math.isfinite(row.omega_d) else "",
                    f"{row.nu_p:.9f}" if math.isfinite(row.nu_p) else "",
                    f"{row.nu_v:.9f}" if math.isfinite(row.nu_v) else "",
                    f"{row.kappa:.6f}" if math.isfinite(row.kappa) else "",
                    f"{row.action_rms:.4e}" if math.isfinite(row.action_rms) else "",
                    f"{row.perp_rms:.4e}" if math.isfinite(row.perp_rms) else "",
                    f"{row.tan_growth_p:.4f}" if math.isfinite(row.tan_growth_p) else "",
                    f"{row.tan_growth_v:.4f}" if math.isfinite(row.tan_growth_v) else "",
                    f"{row.seconds:.0f}",
                    row.error or "",
                ]
            )
        )
    (out / "screen.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    payload = {
        "schema": "e2m2e.seed_scan/1",
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seed_tag": seed_tag,
        "half_years": float(half_years),
        "command": list(command) if command is not None else [],
        "rows": [
            {
                "eps": _finite(row.eps),
                "ok": row.ok,
                "escaped": row.escaped,
                "mean_km": _finite(row.mean_km),
                "omega_d": _finite(row.omega_d),
                "nu_p": _finite(row.nu_p),
                "nu_v": _finite(row.nu_v),
                "kappa": _finite(row.kappa),
                "beta_rms": _finite(row.beta_rms),
                "beta_max": _finite(row.beta_max),
                "action_rms": _finite(row.action_rms),
                "perp_rms": _finite(row.perp_rms),
                "tan_growth_p": _finite(row.tan_growth_p),
                "tan_growth_v": _finite(row.tan_growth_v),
                "divisors": row.divisors,
                "seconds": _finite(row.seconds),
                "error": row.error,
            }
            for row in rows
        ],
        "input": [
            {**_file_entry(path), "path": str(path)} for path in (inputs or []) if path.is_file()
        ],
    }
    (out / "screen.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    products = [product, out / "screen.csv", out / "screen.json"]
    (out / "SHA256SUMS").write_text(
        "\n".join(f"{_sha256(path)}  {path.name}" for path in products) + "\n", encoding="utf-8"
    )
    manifest = {
        "schema": "e2m2e.seed_scan/1",
        "created_utc": payload["created_utc"],
        "seed_tag": seed_tag,
        "half_years": float(half_years),
        "command": payload["command"],
        "rows": payload["rows"],
        "input": payload["input"],
        "files": [_file_entry(path) for path in products],
        "sums": _file_entry(out / "SHA256SUMS"),
    }
    manifest_path = out / "manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return manifest_path


def main(argv: list[str] | None = None) -> int:
    """命令行入口：写出种子映射或筛选结果。"""
    parser = argparse.ArgumentParser(description="星历种子与局部筛选（#1002）。")
    sub = parser.add_subparsers(dest="stage", required=True)
    seed_parser = sub.add_parser("seed", help="写出模态投影牛顿的输入")
    seed_parser.add_argument("--output", type=Path, required=True, help="产物目录")
    seed_parser.add_argument("--family", type=Path, required=True, help="阶段 0 的 manifest")
    seed_parser.add_argument("--tag", default="S46", help="种子名")
    seed_parser.add_argument("--section-radius", type=float, default=0.11, help="截面半径，LU")
    seed_parser.add_argument("--mode", choices=("pulsating", "unscaled"), default="pulsating")
    seed_parser.add_argument("--epoch-days", type=float, default=DEFAULT_EPOCH_DAYS)
    seed_parser.add_argument("--probe-years", type=float, default=30.0)
    seed_parser.add_argument("--kernel", type=Path, help="DE430 内核路径")
    seed_parser.add_argument("--from-manifest", type=Path, help="用已有种子的初值重新探测")
    scan_parser = sub.add_parser("scan", help="沿尺寸方向筛选")
    scan_parser.add_argument("--output", type=Path, required=True, help="产物目录")
    scan_parser.add_argument("--seed", type=Path, required=True, help="种子 manifest")
    scan_parser.add_argument("--eps", type=float, nargs="+", required=True, help="尺寸偏移序列")
    scan_parser.add_argument("--half-years", type=float, default=60.0)
    scan_parser.add_argument("--processes", type=int, default=1)
    scan_parser.add_argument(
        "--continuity",
        type=float,
        default=1e-10,
        help="分块打靶的块间连续性判据",
    )
    scan_parser.add_argument("--kernel", type=Path, help="DE430 内核路径")
    args = parser.parse_args(argv)
    if args.stage == "seed":
        family, _map_result = load_family(args.family)
        if args.from_manifest is not None:
            base = load_seed(args.from_manifest)
            seed = seed_prepare(
                args.tag,
                family,
                x0=base.x0,
                probe_years=args.probe_years,
                kernel_path=args.kernel,
            )
        else:
            seed = seed_prepare(
                args.tag,
                family,
                section_radius=args.section_radius,
                mode=args.mode,
                epoch_days=args.epoch_days,
                probe_years=args.probe_years,
                kernel_path=args.kernel,
            )
        manifest = write_seed_products(
            args.output, seed, command=[sys.executable, *sys.argv], inputs=[args.family]
        )
        print(f"{seed.tag}：目标 {seed.targets} 于格点基频 {seed.target_omega_d:.7f}")
        print(f"产物已写入 {manifest.parent}")
        return 0
    seed = load_seed(args.seed)
    rows = scan_batch(
        seed,
        offsets=np.asarray(args.eps, dtype=float),
        half_years=args.half_years,
        processes=args.processes,
        continuity_tolerance=args.continuity,
        kernel_path=args.kernel,
        report=print,
    )
    manifest = write_scan_products(
        args.output,
        rows,
        seed_tag=seed.tag,
        half_years=args.half_years,
        command=[sys.executable, *sys.argv],
        inputs=[args.seed],
    )
    print(f"{len(rows)} 个筛选点，产物已写入 {manifest.parent}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
