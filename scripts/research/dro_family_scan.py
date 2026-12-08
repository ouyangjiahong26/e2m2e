#!/usr/bin/env python
"""DRO 家族参数化适用区间扫描（#1000）。

在 4.4 到 4.8 万 km 的候选区间取五到七个成员，覆盖 S46m 与 S46b，按四条门槛判定
参数化是否成立，给出通过区间与失效模式。成员由 S46m 的 Floquet 起点基沿尺寸方向
延拓得到，自由模态用模态投影牛顿清理（研究包 ``substitute/dm_seed_clean`` 与
``dm_mpn_step``），其余链路复用 #991 到 #999 的脚本。

门槛
----

1. 参考构造收敛且节点连续性优于 1e-14。
2. 长期 B 的结构成立，A2 的 D 常数性残差不超过 1e-10。
3. 全时段频谱的三条自由线都小于 1 km，近共振指数与记录同量级。
4. 环面三维 rms 小于 10 km，参数往返优于 1e-10，10 个频闪周期的作用量漂移小于 1%。

产物
----

每个成员一个目录，含种子、起点基、全时段参考轨道与频谱、全时段长期 B、环面与
成员摘要。扫描根目录写 ``members.json``、``manifest.json``、``SHA256SUMS`` 与
``size_error.svg``。产物目录不属于仓库，不要提交。

运行
----

重计算，默认 pytest 不跑::

    .venv/bin/python scripts/research/dro_family_scan.py --run \\
        --output ~/codes/e2m2e-research/artifacts/issue1000 \\
        --base-floquet ~/codes/e2m2e-research/artifacts/issue995/floquet_start_s46m/manifest.json

S46m 可复用 #998 与 #997 的产物，省去全时段重算::

    --s46m-reference .../issue998/ephem_dro_s46m_full \\
    --s46m-b .../issue998/long_term_b_s46m_full \\
    --s46m-torus .../issue997/ephem_dro_torus_s46m
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import sys
import time
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field, fields, replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy.linalg import null_space

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.ephem_analysis import lattice  # noqa: E402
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
    GUESS_FAST,
    OMEGA_E,
    YEAR_DAYS,
    LongWindowSpectrum,
    ReferenceOrbit,
    ReferenceOrbitPreset,
    build_reference_orbit,
    extend_reference_orbit,
    measure_spectrum,
    naff,
)
from scripts.research.ephem_dro_reference import (  # noqa: E402
    write_products as write_reference_products,
)
from scripts.research.ephem_dro_torus import (  # noqa: E402
    TORUS_DEFAULTS,
    TorusRepresentation,
    fit_torus,
)
from scripts.research.ephem_dro_torus import load_products as load_torus  # noqa: E402
from scripts.research.ephem_dro_torus import (  # noqa: E402
    write_products as write_torus_products,
)
from scripts.research.floquet_start import (  # noqa: E402
    SYMPLECTIC_J,
    FloquetStart,
    FloquetStartError,
    build_floquet_start,
    propagate_symmetric_window,
)
from scripts.research.floquet_start import load_products as load_floquet  # noqa: E402
from scripts.research.floquet_start import (  # noqa: E402
    write_products as write_floquet_products,
)
from scripts.research.long_term_b import (  # noqa: E402
    LongTermB,
    ReferenceGrid,
    build_long_term_b,
    column_rms,
    constant_normal_form_defect,
    evaluate_acceptance,
    load_reference_grid,  # noqa: E402
)
from scripts.research.long_term_b import load_products as load_long_term_b  # noqa: E402
from scripts.research.six_parameter import (  # noqa: E402
    PARAMS_TOLERANCE,
    PhysicalScales,
    canonical_invariants,
    compute_physical_scales,
    gauge_scale,
    params_to_state,
    run_example,
    state_to_params,
    to_z,
)

__all__ = [
    "A2_TOLERANCE",
    "ACTION_DRIFT_LIMIT",
    "CANDIDATE_SIZES_KM",
    "CONTINUITY_LIMIT",
    "FREE_LINE_LIMIT_KM",
    "FULL_SPAN_YEARS",
    "MemberMetrics",
    "RECORDED_INDICES",
    "RESONANCE_MAX_ORDER",
    "S46B_PRESET",
    "TORUS_RMS_LIMIT_KM",
    "evaluate_member",
    "main",
    "nearest_resonance",
    "passing_interval",
    "resonance_roots",
    "render_svg",
]

#: 候选区间内的成员尺寸，km。46,087 与 46,772 分别是 S46m 与 S46b。
CANDIDATE_SIZES_KM = (44600.0, 46087.0, 46772.0, 47400.0, 48000.0)
#: 参考构造的节点连续性上限。
CONTINUITY_LIMIT = 1e-14
#: A2 的 D 常数性残差上限。
A2_TOLERANCE = 1e-10
#: 自由线上限，km。
FREE_LINE_LIMIT_KM = 1.0
#: 环面三维 rms 上限，km。
TORUS_RMS_LIMIT_KM = 10.0
#: 10 个频闪周期的作用量相对漂移上限。
ACTION_DRIFT_LIMIT = 0.01
#: 全时段参考轨道的窗口，年。
FULL_SPAN_YEARS = (-449.0, 600.0)
#: 低阶共振的阶数上限，口径同研究包 ``dm_family_map`` 的 nPV。
RESONANCE_MAX_ORDER = 5
#: 全时段频谱的格点阶数上限，口径同研究包 ``dm_lw_spectrum`` 的缺省。
SPECTRUM_MAX_ORDER = 14
#: 模态投影窗口的块间连续性判据。自由模态幅度以 km 计，1e-10 的块间缺陷远低于
#: 共振线可分辨的精度，同时避免坏种子在 1e-12 上耗尽牛顿轮数。
MPN_CONTINUITY_TOLERANCE = 1e-10
#: 近共振指数的研究记录（S46m 取 #998 的全时段结果，S46b 取研究包记录）。
RECORDED_INDICES: dict[str, tuple[float, float, float]] = {
    "S46m": (9.346220373300804, 0.0553887531352993, 0.36167680988878753),
    "S46b": (0.25, 0.33, 2.1),
}
#: 研究包 ``pipeline/dm_presets.m`` 的 S46b 初值与模态频率。
S46B_X0 = np.array(
    [
        -0.6795637256509403,
        -0.6163353046010923,
        -0.1755339703227089,
        0.8805936204979736,
        -0.8782643428948886,
        -0.4013309914041613,
    ]
)
S46B_PRESET = ReferenceOrbitPreset(
    name="S46b",
    x0=S46B_X0,
    nu_p=0.940665920124293,
    nu_v=0.7194371752002513,
    mean_moon_distance_km=46772.0,
    expect={},
)
#: 规范化标准的参考剪切系数，只用于 S46m 的记录对照。
S46M_RECORDED_KAPPA_FULL = -0.69793
#: 研究包记录的规范不变量，用于 S46m 的记录对照。
S46M_RECORDED_INVARIANTS = {
    "c_theta_s_r": 2725436.0,
    "c_theta_kappa_over_s_r": 18.565 * -0.69793 / 146803.0,
    "kappa_over_s_r_squared": -0.69793 / 146803.0**2,
}
#: 成员摘要文件名。
_MEMBER_NAME = "member.json"
_SUMMARY_NAME = "members.json"
_MANIFEST_NAME = "manifest.json"
_SUMS_NAME = "SHA256SUMS"
_FIGURE_NAME = "size_error.svg"


@dataclass(frozen=True)
class MpnStep:
    """一次模态投影牛顿步的结果。

    Attributes:
        x: 修正后的初值。
        omega_d: 格点基频，rad/TU。
        line_p: 面内自由线，rad/TU。
        line_v: 面外自由线，rad/TU。
        amp_p_km: 面内自由线的谐波幅度，km。
        amp_modal_km: 面内模态幅度，km。
        amp_v_km: 面外自由线的谐波幅度，km。
        mean_km: 窗口内平均月心距，km。
        escaped: 窗口内是否逃逸。
        correction_km: 初值修正的位置分量，km。
        seconds: 传播与分解的耗时，s。
    """

    x: np.ndarray
    omega_d: float
    line_p: float
    line_v: float
    amp_p_km: float
    amp_modal_km: float
    amp_v_km: float
    mean_km: float
    escaped: bool
    correction_km: float
    seconds: float


@dataclass
class MemberMetrics:
    """一个扫描成员的判定输入与结果。

    Attributes:
        label: 成员名。
        target_km: 候选尺寸，km。
        mean_km: 参考轨道的平均月心距，km。
        omega_d: 格点基频，rad/TU。
        nu_p: 面内椭圆频率，rad/TU。
        nu_v: 面外椭圆频率，rad/TU。
        free_lines_km: 三条自由线，km。
        i_p: 面内近共振指数。
        i_v: 面外近共振指数。
        i_t: 扭转指数。
        torus_rms_km: 各窗口三维 rms 的最大值，km。
        params_round_trip: 参数往返的最大相对误差。
        action_drift: 10 个频闪周期的最大作用量相对漂移。
        a2_max: A2 残差的最大值。
        a2_median: A2 残差的中位数。
        continuity_max: 节点连续性缺陷的最大值。
        reference_converged: 参考构造是否收敛。
        structure_passed: 长期 B 的结构验收是否全部通过。
        lambda0: 长期 B 的平衡规范尺度。
        invariants: 规范不变量。
        gauge_scale: 相对研究记录的规范尺度，只在有记录时给出。
        resonance_km: 最近低阶共振距离，km。
        resonance: 最近共振的组合说明。
        failure: 构造阶段的失败原因，成功时为 None。
        checks: 逐条门槛的 ``(名称, 实测值, 判据, 是否通过)``。
        passed: 四条门槛是否全部通过。
        failure_modes: 未通过的门槛名。
    """

    label: str
    target_km: float
    mean_km: float = math.nan
    omega_d: float = math.nan
    nu_p: float = math.nan
    nu_v: float = math.nan
    free_lines_km: tuple[float, float, float] = (math.nan, math.nan, math.nan)
    i_p: float = math.nan
    i_v: float = math.nan
    i_t: float = math.nan
    torus_rms_km: float = math.nan
    params_round_trip: float = math.nan
    action_drift: float = math.nan
    a2_max: float = math.nan
    a2_median: float = math.nan
    continuity_max: float = math.nan
    reference_converged: bool = False
    structure_passed: bool = False
    lambda0: float = math.nan
    invariants: dict[str, float] = field(default_factory=dict)
    gauge_scale: float | None = None
    resonance_km: float = math.nan
    resonance: str = ""
    failure: str | None = None
    checks: list[tuple[str, float, str, bool]] = field(default_factory=list)
    passed: bool = False
    failure_modes: list[str] = field(default_factory=list)


def _json_text(payload: Any) -> str:
    """严格的 JSON 文本，非有限值只允许写 null。"""
    return json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n"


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


def _relative(value: float, reference: float) -> float:
    """相对差 ``|value - reference| / |reference|``。"""
    return float(abs(value - reference) / abs(reference))


def _low_order_combinations(max_order: int) -> list[tuple[int, tuple[int, int, int, int]]]:
    """阶数不超过上限的共振组合 ``(m, k)``，去掉零向量。"""
    axis = np.arange(-max_order, max_order + 1)
    mesh = np.meshgrid(axis, axis, axis, axis, axis, indexing="ij")
    grid = np.stack(mesh, axis=-1).reshape(-1, 5)
    order = np.abs(grid).sum(axis=1)
    keep = (order <= max_order) & (order > 0)
    return [(int(row[0]), tuple(int(value) for value in row[1:])) for row in grid[keep]]


def resonance_roots(
    sizes: Sequence[float],
    omega_d: Sequence[float],
    nu_p: Sequence[float],
    nu_v: Sequence[float],
) -> list[tuple[float, str]]:
    """相邻成员之间低阶共振函数的零点，两端各按最后一段外推 1000 km。

    面内用 ``nu_p``，面外用 ``nu_v``，共振函数是 ``nu - (m omega_D + k.omega_E)``，
    阶数为 ``|m| + |k|_1``。
    """
    sizes = np.asarray(sizes, dtype=float)
    omega = np.asarray(omega_d, dtype=float)
    in_plane = np.asarray(nu_p, dtype=float)
    vertical = np.asarray(nu_v, dtype=float)
    roots: list[tuple[float, str]] = []
    for multiple, wave in _low_order_combinations(RESONANCE_MAX_ORDER):
        force = multiple * omega + np.asarray(wave) @ OMEGA_E
        label = f"m={multiple},k={list(wave)}"
        for value, name in ((in_plane, f"P({label})"), (vertical, f"V({label})")):
            curve = value - force
            for index in range(sizes.size - 1):
                left, right = curve[index], curve[index + 1]
                if left == 0.0:
                    roots.append((float(sizes[index]), name))
                if left * right < 0.0:
                    weight = left / (left - right)
                    roots.append(
                        (float(sizes[index] + weight * (sizes[index + 1] - sizes[index])), name)
                    )
            slope_end = (curve[-1] - curve[-2]) / (sizes[-1] - sizes[-2])
            if slope_end != 0.0:
                extrapolated = sizes[-1] - curve[-1] / slope_end
                if sizes[-1] < extrapolated <= sizes[-1] + 1000.0:
                    roots.append((float(extrapolated), name))
            slope_start = (curve[1] - curve[0]) / (sizes[1] - sizes[0])
            if slope_start != 0.0:
                extrapolated = sizes[0] - curve[0] / slope_start
                if sizes[0] - 1000.0 <= extrapolated < sizes[0]:
                    roots.append((float(extrapolated), name))
    return roots


def nearest_resonance(rows: Sequence[MemberMetrics]) -> None:
    """按成员自身的频率与尺寸估计每个成员到最近低阶共振的距离，写回记录。"""
    valid = sorted(
        (row for row in rows if not math.isnan(row.omega_d) and not math.isnan(row.mean_km)),
        key=lambda row: row.mean_km,
    )
    if len(valid) < 2:
        return
    roots = resonance_roots(
        [row.mean_km for row in valid],
        [row.omega_d for row in valid],
        [row.nu_p for row in valid],
        [row.nu_v for row in valid],
    )
    if not roots:
        return
    positions = np.array([root[0] for root in roots])
    for row in valid:
        distances = np.abs(positions - row.mean_km)
        index = int(np.argmin(distances))
        row.resonance_km = float(distances[index])
        row.resonance = roots[index][1]


def _indices_same_order(label: str, values: tuple[float, float, float]) -> bool:
    """近共振指数与记录是否同量级，无记录时只要求有限且非负。"""
    if not all(math.isfinite(value) and value >= 0.0 for value in values):
        return False
    record = RECORDED_INDICES.get(label)
    if record is None:
        return True
    return all(
        0.1 <= value / reference <= 10.0
        for value, reference in zip(values, record, strict=True)
        if reference > 0.0
    )


def evaluate_member(row: MemberMetrics) -> MemberMetrics:
    """按四条门槛判定一个成员，写回 checks、passed 与 failure_modes。"""
    if row.failure is not None:
        row.checks = []
        row.passed = False
        row.failure_modes = [row.failure]
        return row
    free_max = max(row.free_lines_km)
    reference_ok = row.reference_converged and row.continuity_max < CONTINUITY_LIMIT
    structure_ok = row.structure_passed and row.a2_max <= A2_TOLERANCE
    spectrum_ok = free_max < FREE_LINE_LIMIT_KM and _indices_same_order(
        row.label, (row.i_p, row.i_v, row.i_t)
    )
    characterization_ok = (
        row.torus_rms_km < TORUS_RMS_LIMIT_KM
        and row.params_round_trip < PARAMS_TOLERANCE
        and row.action_drift < ACTION_DRIFT_LIMIT
    )
    row.checks = [
        (
            "reference",
            row.continuity_max,
            "converged and max defect < 1e-14",
            reference_ok,
        ),
        ("structure", row.a2_max, "structure passes and A2 max <= 1e-10", structure_ok),
        ("spectrum", free_max, "free lines < 1 km and indices match record", spectrum_ok),
        (
            "characterization",
            max(
                row.torus_rms_km / TORUS_RMS_LIMIT_KM,
                row.params_round_trip / PARAMS_TOLERANCE,
                row.action_drift / ACTION_DRIFT_LIMIT,
            ),
            "torus rms < 10 km, round trip < 1e-10, action drift < 1%",
            characterization_ok,
        ),
    ]
    row.failure_modes = [name for name, _value, _criterion, ok in row.checks if not ok]
    row.passed = all(ok for _name, _value, _criterion, ok in row.checks)
    return row


def passing_interval(rows: Sequence[MemberMetrics]) -> tuple[float, float] | None:
    """通过成员的最长连续尺寸区间，区间内不能夹着未通过的成员。

    没有通过成员时返回 None。按平均月心距排序后遍历全部成员，遇到未通过成员就清空
    当前区间，因此失败的成员会把区间切开。
    """
    best: list[MemberMetrics] = []
    current: list[MemberMetrics] = []
    for row in sorted(rows, key=lambda item: item.mean_km):
        if row.passed:
            current.append(row)
            if len(current) > len(best):
                best = list(current)
        else:
            current = []
    if not best:
        return None
    return (best[0].mean_km, best[-1].mean_km)


def _log_position(value: float, low: float, high: float, bottom: float, top: float) -> float:
    """把正数按对数映射到图上的纵坐标。"""
    clamped = min(max(value, low), high)
    fraction = (math.log10(clamped) - math.log10(low)) / (math.log10(high) - math.log10(low))
    return bottom - fraction * (bottom - top)


def _svg_text(x: float, y: float, text: str, *, size: int = 12, anchor: str = "start") -> str:
    """一行 SVG 文本。"""
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" font-family="sans-serif" font-size="{size}" '
        f'text-anchor="{anchor}">{text}</text>'
    )


def render_svg(rows: Sequence[MemberMetrics], path: str | os.PathLike[str]) -> Path:
    """画尺寸误差图：上格是 km 量纲的自由线与环面残差，下格是无量纲的往返与漂移。"""
    output = Path(path)
    width, height = 960, 640
    left, right = 90.0, 930.0
    top_a, bottom_a = 70.0, 300.0
    top_b, bottom_b = 370.0, 600.0
    sized = sorted(rows, key=lambda row: row.mean_km)
    finite = [row for row in sized if math.isfinite(row.mean_km)]
    low = min((row.mean_km for row in finite), default=44000.0) - 200.0
    high = max((row.mean_km for row in finite), default=48000.0) + 200.0

    def x_of(size: float) -> float:
        return left + (size - low) / (high - low) * (right - left)

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        _svg_text(
            width / 2,
            30,
            "DRO parameterization applicability (issue #1000)",
            size=18,
            anchor="middle",
        ),
    ]
    interval = passing_interval(rows)
    if interval is not None:
        x0, x1 = x_of(interval[0]), x_of(interval[1])
        for panel_top, panel_bottom in ((top_a, bottom_a), (top_b, bottom_b)):
            parts.append(
                f'<rect x="{x0:.1f}" y="{panel_top:.1f}" width="{max(x1 - x0, 1.0):.1f}" '
                f'height="{panel_bottom - panel_top:.1f}" fill="#dff3e2"/>'
            )
    for panel_top, panel_bottom, low_value, high_value, title, ylabel in (
        (top_a, bottom_a, 1e-3, 1e2, "km metrics", "km"),
        (top_b, bottom_b, 1e-15, 1e2, "dimensionless metrics", "relative"),
    ):
        parts.append(
            f'<rect x="{left}" y="{panel_top}" width="{right - left}" '
            f'height="{panel_bottom - panel_top}" fill="none" stroke="#333"/>'
        )
        parts.append(_svg_text(left, panel_top - 8, title, size=14))
        parts.append(_svg_text(20, (panel_top + panel_bottom) / 2, ylabel, size=12))
        for exponent in range(int(math.log10(low_value)), int(math.log10(high_value)) + 1):
            value = 10.0**exponent
            y = _log_position(value, low_value, high_value, panel_bottom, panel_top)
            parts.append(
                f'<line x1="{left}" y1="{y:.1f}" x2="{right}" y2="{y:.1f}" '
                f'stroke="#ddd" stroke-dasharray="3 3"/>'
            )
            parts.append(_svg_text(left - 8, y + 4, f"1e{exponent}", size=10, anchor="end"))
    series = (
        (
            top_a,
            bottom_a,
            1e-3,
            1e2,
            "free line",
            "#c0392b",
            lambda row: max(row.free_lines_km),
        ),
        (top_a, bottom_a, 1e-3, 1e2, "torus rms", "#2980b9", lambda row: row.torus_rms_km),
        (
            top_b,
            bottom_b,
            1e-15,
            1e2,
            "round trip",
            "#8e44ad",
            lambda row: row.params_round_trip,
        ),
        (
            top_b,
            bottom_b,
            1e-15,
            1e2,
            "action drift",
            "#d35400",
            lambda row: row.action_drift,
        ),
    )
    for panel_top, panel_bottom, low_value, high_value, _name, color, getter in series:
        points = []
        for row in finite:
            value = getter(row)
            if math.isnan(value) or value <= 0.0:
                continue
            points.append(
                (
                    x_of(row.mean_km),
                    _log_position(value, low_value, high_value, panel_bottom, panel_top),
                )
            )
        if len(points) > 1:
            path_data = " ".join(
                f"{'M' if index == 0 else 'L'}{x:.1f},{y:.1f}"
                for index, (x, y) in enumerate(points)
            )
            parts.append(f'<path d="{path_data}" fill="none" stroke="{color}" stroke-width="2"/>')
        for (x, y), row in zip(
            points,
            [row for row in finite if not math.isnan(getter(row)) and getter(row) > 0.0],
            strict=True,
        ):
            shape = "circle" if row.passed else "rect"
            if shape == "circle":
                parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5" fill="{color}"/>')
            else:
                parts.append(
                    f'<rect x="{x - 5:.1f}" y="{y - 5:.1f}" width="10" height="10" '
                    f'fill="white" stroke="{color}" stroke-width="2"/>'
                )
    for row in finite:
        x = x_of(row.mean_km)
        parts.append(_svg_text(x, bottom_b + 18, f"{row.mean_km:.0f}", size=10, anchor="middle"))
        parts.append(_svg_text(x, bottom_b + 32, row.label, size=10, anchor="middle"))
    parts.append(_svg_text(left, bottom_b + 50, "mean Moon distance, km", size=12))
    legend_y = 620.0
    legend_x = left
    for name, color in (
        ("free line", "#c0392b"),
        ("torus rms", "#2980b9"),
        ("round trip", "#8e44ad"),
        ("action drift", "#d35400"),
    ):
        parts.append(f'<circle cx="{legend_x}" cy="{legend_y}" r="5" fill="{color}"/>')
        parts.append(_svg_text(legend_x + 10, legend_y + 4, name, size=11))
        legend_x += 130.0
    parts.append("</svg>")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(parts) + "\n", encoding="utf-8")
    return output


def _pick_line(line: Any, classification: Any, target: float, window: float) -> float:
    """目标频率附近最强的非格点线，找不到时返回目标频率本身。"""
    inside = np.flatnonzero(np.abs(line.omega - target) < window)
    inside = inside[~classification.is_lattice[inside]]
    if inside.size == 0:
        return float(target)
    return float(line.omega[inside[int(np.argmax(line.amplitude[inside]))]])


def modal_projection_step(
    x: np.ndarray,
    targets: Sequence[float],
    target_omega_d: float,
    *,
    damping: float = 1.0,
    processes: int = 1,
    kernel_path: str | os.PathLike[str] | None = None,
) -> MpnStep:
    """一次模态投影牛顿步，去掉面内与面外的自由模态。

    研究包 ``substitute/dm_mpn_step`` 的重写：在 ±60 年窗口上对轨道的自由线与线性
    模态解做加窗谐波平均，按线性模态的空间结构解出初值修正，同时保持作用量与相位
    方向不变。``targets`` 是面内与面外自由线的目标频率，``target_omega_d`` 是对应的
    格点基频。修正量按 ``damping`` 缩放。

    Args:
        x: 初值，地心 J2000，LU 与 LU/TU。
        targets: 面内与面外自由线目标，rad/TU。
        target_omega_d: 目标对应的格点基频，rad/TU。
        damping: 修正量的缩放。
        processes: 传播与 NAFF 的进程数。
        kernel_path: DE430 内核路径。

    Returns:
        修正后的初值与诊断量。
    """
    started = time.perf_counter()
    window = propagate_symmetric_window(
        x,
        half_years=60.0,
        dt_tu=0.2,
        kernel_path=kernel_path,
        processes=processes,
        tolerance=MPN_CONTINUITY_TOLERANCE,
    )
    if window.escaped:
        return MpnStep(
            x,
            math.nan,
            math.nan,
            math.nan,
            math.inf,
            math.inf,
            math.inf,
            math.nan,
            True,
            math.nan,
            time.perf_counter() - started,
        )
    t = window.t
    span = t[-1] - t[0]
    weight = (1.0 + np.cos(2.0 * np.pi * (t - t.mean()) / span)) ** 2
    weight = weight / weight.sum()
    in_plane = np.vstack(
        [window.q[:, 0] + 1j * window.q[:, 1], window.p[:, 0] + 1j * window.p[:, 1]]
    )
    vertical = np.vstack([window.q[:, 2], window.p[:, 2]])
    main = naff(t, in_plane[0], 120)
    main_class = lattice(main.omega, main.amplitude, -main.omega[0], OMEGA_E, tol=3e-5)
    omega_d = main_class.omega_d
    vertical_line = naff(t, vertical[0], 60)
    vertical_class = lattice(
        vertical_line.omega,
        vertical_line.amplitude,
        omega_d,
        OMEGA_E,
        tol=3e-5,
        refine_omega_d=False,
    )
    slopes = np.array([0.055, 0.0891])
    shift = omega_d - target_omega_d
    wanted = np.asarray(targets, dtype=float) + np.array([-slopes[0], 1.0 - slopes[1]]) * shift
    orbit_lines = np.array(
        [
            _pick_line(main, main_class, wanted[0], 0.004),
            _pick_line(vertical_line, vertical_class, wanted[1], 0.004),
        ]
    )
    gram = np.einsum("kij,kil->jl", window.phi_rot, window.phi_rot)
    eigenvalues, eigenvectors = np.linalg.eigh(0.5 * (gram + gram.T))
    p0 = SYMPLECTIC_J @ eigenvectors[:, int(np.argmax(eigenvalues))]
    constraint = null_space(np.vstack([p0 @ SYMPLECTIC_J, p0]))
    bounded = null_space((p0 @ SYMPLECTIC_J).reshape(1, 6))
    basis_p = bounded @ (bounded.T @ np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0]))
    basis_v = bounded @ (bounded.T @ np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0]))
    image_p = np.einsum("kij,j->ki", window.phi_rot, basis_p)
    image_v = np.einsum("kij,j->ki", window.phi_rot, basis_v)
    linear_p = naff(t, image_p[:, 0] + 1j * image_p[:, 1], 40)
    linear_v = naff(t, image_v[:, 2], 30)
    class_p = lattice(
        linear_p.omega, linear_p.amplitude, omega_d, OMEGA_E, tol=3e-5, refine_omega_d=False
    )
    class_v = lattice(
        linear_v.omega, linear_v.amplitude, omega_d, OMEGA_E, tol=3e-5, refine_omega_d=False
    )
    linear_lines = np.array(
        [
            _pick_line(linear_p, class_p, orbit_lines[0], 0.012),
            _pick_line(linear_v, class_v, orbit_lines[1], 3e-4),
        ]
    )
    rows = np.zeros((4, 6))
    rhs = np.zeros(4)
    amplitudes = np.zeros(2)
    for index, (observables, parity) in enumerate(((in_plane, "in-plane"), (vertical, "vertical"))):
        orbit_phase = weight * np.exp(-1j * orbit_lines[index] * t)
        linear_phase = weight * np.exp(-1j * linear_lines[index] * t)
        mean_orbit = observables @ orbit_phase
        harmonic = np.zeros((2, 6), dtype=complex)
        for column in range(6):
            response = window.phi_rot[:, :, column]
            if parity == "in-plane":
                signal = np.vstack(
                    [response[:, 0] + 1j * response[:, 1], response[:, 3] + 1j * response[:, 4]]
                )
            else:
                signal = np.vstack([response[:, 2], response[:, 5]])
            harmonic[:, column] = signal @ linear_phase
        left_vectors, singular, right = np.linalg.svd(harmonic)
        coefficient = left_vectors[:, 0] * singular[0]
        dual = right[0]
        amplitude = np.vdot(coefficient, mean_orbit) / np.vdot(coefficient, coefficient)
        amplitudes[index] = abs(amplitude) * np.linalg.norm(coefficient) * LU
        rows[2 * index] = dual.real
        rows[2 * index + 1] = dual.imag
        rhs[2 * index] = -amplitude.real
        rhs[2 * index + 1] = -amplitude.imag
    step = np.linalg.solve(rows @ constraint, rhs)
    correction = constraint @ step
    zero = int(np.argmin(np.abs(t)))
    moon_position = x[:3] - window.c0 @ window.q[zero]
    moon_velocity = x[3:] - window.c0 @ window.p[zero]
    new_x = np.concatenate(
        [
            moon_position + window.c0 @ (window.q[zero] + damping * correction[:3]),
            moon_velocity + window.c0 @ (window.p[zero] + damping * correction[3:]),
        ]
    )
    harmonic_amplitude = np.array(
        [
            abs(np.sum(weight * in_plane[0] * np.exp(-1j * orbit_lines[0] * t))) * LU,
            abs(np.sum(weight * vertical[0] * np.exp(-1j * orbit_lines[1] * t))) * LU,
        ]
    )
    return MpnStep(
        x=new_x,
        omega_d=omega_d,
        line_p=float(orbit_lines[0]),
        line_v=float(orbit_lines[1]),
        amp_p_km=float(harmonic_amplitude[0]),
        amp_modal_km=float(amplitudes[0]),
        amp_v_km=float(harmonic_amplitude[1]),
        mean_km=float(np.mean(np.linalg.norm(window.q, axis=1))) * LU,
        escaped=False,
        correction_km=float(np.linalg.norm(correction[:3]) * LU),
        seconds=time.perf_counter() - started,
    )


def clean_seed(
    x: np.ndarray,
    targets: Sequence[float],
    target_omega_d: float,
    *,
    iterations: int = 9,
    processes: int = 1,
    kernel_path: str | os.PathLike[str] | None = None,
    report: Callable[[str], None] | None = None,
) -> tuple[np.ndarray, list[MpnStep]]:
    """模态投影牛顿链，清理种子的大自由模态。

    研究包 ``substitute/dm_seed_clean`` 的重写：每一步之后更新目标频率与格点基频。
    若自由模态幅度相对上一步没有下降，从上一状态按一半的阻尼重做，阻尼低于 0.1
    时停止。作用量幅度之和小于 1 km 时提前结束。

    Args:
        x: 初始初值。
        targets: 面内与面外自由线目标，rad/TU。
        target_omega_d: 目标格点基频，rad/TU。
        iterations: 迭代次数上限。
        processes: 传播的进程数。
        kernel_path: DE430 内核路径。
        report: 进度回调。

    Returns:
        最好的初值与迭代历史。
    """
    log = report if report is not None else (lambda _message: None)
    damping = 0.5
    schedule = (0.5, 0.7, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0)
    previous_x = x
    previous_merit = math.inf
    previous_step = np.zeros(6)
    best_x = x
    best_merit = math.inf
    history: list[MpnStep] = []
    current_targets = list(targets)
    current_omega = target_omega_d
    for index in range(iterations):
        step = modal_projection_step(
            previous_x,
            current_targets,
            current_omega,
            damping=damping,
            processes=processes,
            kernel_path=kernel_path,
        )
        history.append(step)
        if step.escaped:
            log(f"迭代 {index + 1}：窗口内逃逸")
            if index == 0:
                break
            damping /= 2.0
            if damping < 0.1:
                break
            previous_x = previous_x + damping * previous_step
            continue
        merit = step.amp_p_km + step.amp_modal_km + 10.0 * step.amp_v_km
        accepted = merit <= 1.05 * previous_merit
        log(
            f"迭代 {index + 1}（阻尼 {damping:.2f}）："
            f"平均月心距 {step.mean_km:.0f} km，面内 {step.amp_p_km:.3f} + "
            f"{step.amp_modal_km:.3f} km，面外 {step.amp_v_km:.4f} km，"
            f"修正 {step.correction_km:.3f} km，{step.seconds:.0f} s"
        )
        if not accepted and index > 0:
            damping /= 2.0
            if damping < 0.1:
                break
            previous_x = previous_x + damping * previous_step
            continue
        if merit < best_merit:
            best_merit = merit
            best_x = step.x
        previous_step = step.x - previous_x
        previous_x = step.x
        previous_merit = merit
        damping = schedule[min(index + 1, len(schedule) - 1)]
        current_targets = [step.line_p, step.line_v]
        current_omega = step.omega_d
        if merit < 1.0:
            break
    return np.asarray(best_x, dtype=float), history


def _save_b(result: LongTermB, path: Path) -> None:
    """把长期 B 的全部字段写成 npz。"""
    arrays: dict[str, np.ndarray] = {}
    for item in fields(LongTermB):
        value = getattr(result, item.name)
        arrays[item.name] = np.asarray(value)
    np.savez_compressed(path, **arrays)


def _load_b(path: Path) -> LongTermB:
    """按字段类型读回长期 B。"""
    with np.load(path) as data:
        values: dict[str, Any] = {}
        for item in fields(LongTermB):
            if item.name not in data:
                continue
            array = data[item.name]
            if item.name == "select_window":
                values[item.name] = (float(array[0]), float(array[1]))
            elif item.name == "lm_evaluations" or item.name == "lm_status":
                values[item.name] = tuple(int(value) for value in array)
            elif item.name in ("stride", "anchor_index", "max_evaluations"):
                values[item.name] = int(array)
            elif array.ndim == 0:
                values[item.name] = float(array)
            else:
                values[item.name] = array
    return LongTermB(**values)


def _reference_grid(orbit: ReferenceOrbit) -> ReferenceGrid:
    """参考轨道转成长期 B 构造要的网格。"""
    return ReferenceGrid(
        node_et=np.asarray(orbit.node_et, dtype=float),
        sample_et=np.asarray(orbit.sample_et, dtype=float),
        sample_states=np.asarray(orbit.sample_states, dtype=float),
        stm_rotating=np.asarray(orbit.stm_rotating, dtype=float),
    )


def _crop_reference(orbit: ReferenceOrbit, half_years: float = 140.0) -> ReferenceGrid:
    """参考轨道在 ±half_years 年内的连续网格，供长期 B 与 A2 使用。"""
    years = orbit.node_et / DAY_S / YEAR_DAYS
    inside = np.flatnonzero(np.abs(years) <= half_years)
    if inside.size < 3:
        raise ValueError(f"±{half_years:g} 年内只有 {inside.size} 个节点。")
    # 多带一个节点，使覆盖率判定看到略超 ±half_years 的端点。
    first = max(int(inside[0]) - 1, 0)
    last = min(int(inside[-1]) + 1, years.size - 1)
    if np.any(np.diff(inside) != 1):
        raise ValueError("±half_years 年内的节点不连续。")
    return ReferenceGrid(
        node_et=orbit.node_et[first : last + 1],
        sample_et=orbit.sample_et[4 * first : 4 * last + 1],
        sample_states=orbit.sample_states[4 * first : 4 * last + 1],
        stm_rotating=orbit.stm_rotating[first:last],
    )


def _examples(
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    scales: PhysicalScales,
    *,
    kernel_path: str | os.PathLike[str] | None,
) -> float:
    """跑同步与匹配两个示例，返回参数往返的最大相对误差。"""
    t = 0.0
    sync = to_z(
        q1=5.0 / (scales.s_a * scales.c_theta),
        p1=10.0 / scales.s_r,
        ip=(5.0 / scales.k_p) ** 2 / 2.0,
        thp=0.0,
        iv=(2.0 / scales.k_v) ** 2 / 2.0,
        thv=0.0,
    )
    matched = to_z(
        q1=0.5 / scales.c_theta,
        p1=100.0 / scales.s_r,
        ip=0.0,
        thp=0.0,
        iv=0.0,
        thv=0.0,
    )
    errors = []
    for mode, z in (("sync", sync), ("matched", matched)):
        example = run_example(long_term_b, torus, scales, t, z, mode, kernel_path=kernel_path)
        errors.append(example.params_relative_error)
    return float(max(errors))


def action_drift(
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    scales: PhysicalScales,
    *,
    periods: int = 10,
    kernel_path: str | os.PathLike[str] | None = None,
) -> float:
    """一个纯模态邻域状态在 10 个频闪周期内的最大作用量相对漂移。

    从面内振幅 5 km、面外振幅 2 km、尺寸偏差为零的状态出发，用 DE430 十一体点质量
    模型逐周期传播，每个周期回到参考轨道读取参数，取两对作用量相对初始值的最大变化。
    尺寸偏差取零是为了避开剪切造成的沿轨漂移，使同步读回始终在适用范围内。
    """
    z = to_z(
        q1=0.0,
        p1=0.0,
        ip=(5.0 / scales.k_p) ** 2 / 2.0,
        thp=0.3,
        iv=(2.0 / scales.k_v) ** 2 / 2.0,
        thv=0.7,
    )
    physical = np.array([LU] * 3 + [LU / TU] * 3)
    start = params_to_state(long_term_b, torus, scales, 0.0, z, "sync", kernel_path=kernel_path)
    initial = state_to_params(
        long_term_b, torus, scales, 0.0, start, "sync", kernel_path=kernel_path
    )
    ephemeris = De430Ephemeris.from_file(
        default_de430_path() if kernel_path is None else Path(kernel_path)
    )
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    period = 2.0 * math.pi / torus.windows[0].in_plane.w_d
    state = start / physical
    time_tu = 0.0
    worst = 0.0
    for _ in range(periods):
        state = integrator.integrate(state, time_tu, time_tu + period)[0][0]
        time_tu += period
        recovered = state_to_params(
            long_term_b,
            torus,
            scales,
            time_tu,
            state * physical,
            "sync",
            kernel_path=kernel_path,
        )
        for value, reference in ((recovered.a_p, initial.a_p), (recovered.a_v, initial.a_v)):
            if reference > 0.0:
                worst = max(worst, abs(value - reference) / reference)
    return float(worst)


def _build_floquet(
    directory: Path,
    x0: np.ndarray,
    nu_guess: Sequence[float],
    *,
    processes: int,
    kernel_path: str | os.PathLike[str] | None,
) -> FloquetStart:
    """构造并写出起点基，已有产物时直接读回。"""
    manifest = directory / "manifest.json"
    if manifest.is_file():
        return load_floquet(manifest)
    result = build_floquet_start(
        x0,
        nu_guess=nu_guess,
        kernel_path=kernel_path,
        processes=processes,
    )
    write_floquet_products(result, directory)
    return result


def _reference_summary(directory: Path) -> tuple[float, float, bool]:
    """参考轨道 manifest 里的平均月心距、连续性缺陷与收敛标记。"""
    manifest = json.loads((directory / "manifest.json").read_text(encoding="utf-8"))
    convergence = manifest["convergence"]
    return (
        float(convergence["moon_distance_km"]["mean"]),
        float(convergence["max_defect"]),
        bool(convergence["converged"]),
    )


def _reused_orbit(
    directory: Path,
    preset: ReferenceOrbitPreset,
) -> ReferenceOrbit:
    """由已写出的参考轨道产物恢复网格，未保存的数组置零。"""
    grid = load_reference_grid(directory / "manifest.json")
    return ReferenceOrbit(
        preset=preset,
        x0=np.asarray(preset.x0, dtype=float),
        node_et=grid.node_et,
        node_states=np.zeros((grid.node_et.size, 6)),
        anchor_index=int(np.flatnonzero(np.abs(grid.node_et + 0.5 * DAY_S) < 1.0)[0]),
        defects=np.zeros((grid.node_et.size - 1, 6)),
        history=(),
        tolerance=CONTINUITY_LIMIT,
        converged=True,
        sample_et=grid.sample_et,
        sample_states=grid.sample_states,
        sample_axes=np.zeros((grid.sample_et.size, 3, 3)),
        moon_relative_position=np.zeros((grid.sample_et.size, 3)),
        moon_relative_velocity=np.zeros((grid.sample_et.size, 3)),
        stm_rotating=grid.stm_rotating,
        segment_symplectic_defect=np.zeros(grid.stm_rotating.shape[0]),
    )


def _build_reference(
    directory: Path,
    preset: ReferenceOrbitPreset,
    *,
    workers: int,
    kernel_path: str | os.PathLike[str] | None,
    report: Callable[[str], None] | None = None,
) -> tuple[ReferenceOrbit, LongWindowSpectrum, float, float, bool]:
    """构造全时段参考轨道与频谱，已有产物时读回。

    Returns:
        参考轨道、频谱、平均月心距、节点连续性缺陷的最大值与收敛标记。
    """
    manifest = directory / "manifest.json"
    if manifest.is_file():
        mean_km, continuity, converged = _reference_summary(directory)
        orbit = _reused_orbit(directory, replace(preset, mean_moon_distance_km=mean_km))
        payload = json.loads((directory / "spectrum.json").read_text(encoding="utf-8"))
        return orbit, _spectrum_from_payload(payload), mean_km, continuity, converged
    log = report if report is not None else (lambda _message: None)
    ephemeris = De430Ephemeris.from_file(
        default_de430_path() if kernel_path is None else Path(kernel_path)
    )
    log(f"{preset.name}：构造 ±20 年参考轨道")
    orbit = build_reference_orbit(
        preset,
        ephemeris=ephemeris,
        years_back=20.0,
        years_fwd=20.0,
        workers=workers,
        guess=GUESS_FAST,
        report=report,
    )
    log(f"{preset.name}：推进到 {FULL_SPAN_YEARS[0]:g} 到 {FULL_SPAN_YEARS[1]:g} 年")
    orbit = extend_reference_orbit(
        orbit,
        ephemeris=ephemeris,
        years_back=-FULL_SPAN_YEARS[0],
        years_fwd=FULL_SPAN_YEARS[1],
        workers=workers,
        guess=GUESS_FAST,
        report=report,
    )
    log(f"{preset.name}：测量全时段频谱")
    spectrum = measure_spectrum(orbit, max_order=SPECTRUM_MAX_ORDER)
    write_reference_products(directory, orbit, spectrum, kernel_path=kernel_path)
    mean_km = float(np.mean(np.linalg.norm(orbit.moon_relative_position, axis=1)) * LU)
    continuity = float(np.max(orbit.defects))
    return orbit, spectrum, mean_km, continuity, bool(orbit.converged)


def _spectrum_from_payload(payload: dict[str, Any]) -> LongWindowSpectrum:
    """从频谱 JSON 恢复扫描要用的摘要对象。"""
    from scripts.research.ephem_dro_reference import SpectrumBand

    bands = tuple(
        SpectrumBand(
            name=band["name"],
            signal=band["signal"],
            carrier=band["carrier"],
            parity=band["parity"],
            free_line_km=band["free_line_km"],
            condition=band["condition"],
            rayleigh=band["rayleigh_rad_per_tu"],
            degrees_of_freedom=band["degrees_of_freedom"],
            resolved=band["resolved"],
            sample_count=band["sample_count"],
            offsets=np.zeros(0),
            m=np.zeros(0, dtype=int),
            order=np.zeros(0, dtype=int),
            k=np.zeros((0, 4)),
            amplitude_km=np.zeros(0),
            coefficient=np.zeros(0, dtype=complex),
        )
        for band in payload["bands"]
    )
    return LongWindowSpectrum(
        omega_d=float(payload["omega_d"]),
        nu_p=float(payload["nu_p"]),
        nu_v=float(payload["nu_v"]),
        main_line_km=float(payload["main_line_km"]),
        rayleigh=float(payload["rayleigh_rad_per_tu"]),
        span_tu=float(payload["span_tu"]),
        sample_count=int(payload["sample_count"]),
        bands=bands,
        i_p=float(payload["indices"]["I_P"]),
        i_v=float(payload["indices"]["I_V"]),
        i_t=float(payload["indices"]["I_T"]),
        settings=dict(payload["settings"]),
    )


def _build_torus(
    directory: Path,
    orbit: ReferenceOrbit,
    spectrum: LongWindowSpectrum,
    tag: str,
) -> TorusRepresentation:
    """拟合并写出环面，已有产物时读回。"""
    manifest = directory / "manifest.json"
    if manifest.is_file():
        return load_torus(manifest)
    torus = fit_torus(orbit, spectrum, tag=tag, workers=2)
    write_torus_products(directory, torus, options=TORUS_DEFAULTS)
    return torus


def _load_reused_s46m(
    reference_dir: Path,
    b_dir: Path,
    torus_dir: Path,
    *,
    kernel_path: str | os.PathLike[str] | None,
) -> tuple[ReferenceOrbit, LongWindowSpectrum, LongTermB, TorusRepresentation, float, float, bool]:
    """读回 #998 与 #997 的 S46m 全时段产物。"""
    payload = json.loads((reference_dir / "spectrum.json").read_text(encoding="utf-8"))
    mean_km, continuity, converged = _reference_summary(reference_dir)
    preset = ReferenceOrbitPreset(
        name="S46m",
        x0=S46M_X0,
        nu_p=payload["nu_p"],
        nu_v=payload["nu_v"],
        mean_moon_distance_km=mean_km,
        expect={"omega_d": payload["omega_d"]},
    )
    orbit = _reused_orbit(reference_dir, preset)
    long_term_b = load_long_term_b(b_dir / "manifest.json")
    torus = load_torus(torus_dir / "manifest.json")
    return (
        orbit,
        _spectrum_from_payload(payload),
        long_term_b,
        torus,
        mean_km,
        continuity,
        converged,
    )


def _member_from_products(
    label: str,
    target_km: float,
    orbit: ReferenceOrbit,
    spectrum: LongWindowSpectrum,
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    mean_km: float,
    continuity_max: float,
    converged: bool,
    *,
    grid: ReferenceGrid | None = None,
    kernel_path: str | os.PathLike[str] | None,
) -> MemberMetrics:
    """由已构造的产物计算一个成员的全部判定量。"""
    grid = _reference_grid(orbit) if grid is None else grid
    a2 = constant_normal_form_defect(grid, long_term_b)
    scales = compute_physical_scales(long_term_b, torus, kernel_path=kernel_path)
    round_trip = _examples(long_term_b, torus, scales, kernel_path=kernel_path)
    drift = action_drift(long_term_b, torus, scales, kernel_path=kernel_path)
    _rms_b1, _rms_b2, product = column_rms(long_term_b)
    invariants = canonical_invariants(scales, product)
    structure = all(check.passed for check in evaluate_acceptance(long_term_b))
    gauge = None
    if label == "S46m":
        gauge = gauge_scale(scales, S46M_RECORDED_KAPPA_FULL)
    free = tuple(spectrum.bands[index].free_line_km for index in (0, 1, 3))
    row = MemberMetrics(
        label=label,
        target_km=target_km,
        mean_km=mean_km,
        omega_d=spectrum.omega_d,
        nu_p=spectrum.nu_p,
        nu_v=spectrum.nu_v,
        free_lines_km=(float(free[0]), float(free[1]), float(free[2])),
        i_p=spectrum.i_p,
        i_v=spectrum.i_v,
        i_t=spectrum.i_t,
        torus_rms_km=float(max(window.rms_km for window in torus.windows)),
        params_round_trip=round_trip,
        action_drift=drift,
        a2_max=float(np.max(a2)),
        a2_median=float(np.median(a2)),
        continuity_max=continuity_max,
        reference_converged=converged,
        structure_passed=structure,
        lambda0=long_term_b.lambda0,
        invariants=invariants,
        gauge_scale=gauge,
    )
    return evaluate_member(row)


def _build_member(
    label: str,
    target_km: float,
    directory: Path,
    base: FloquetStart,
    *,
    preset_x0: np.ndarray | None,
    nu_guess: Sequence[float],
    workers: int,
    processes: int,
    b_max_evaluations: int,
    kernel_path: str | os.PathLike[str] | None,
    report: Callable[[str], None] | None,
) -> MemberMetrics:
    """构造一个成员的全部产物并判定。"""
    log = report if report is not None else (lambda _message: None)
    directory.mkdir(parents=True, exist_ok=True)
    seed_path = directory / "seed.npz"
    history: list[MpnStep] = []
    if preset_x0 is not None:
        x0 = np.asarray(preset_x0, dtype=float)
        seed_source = "preset"
    elif seed_path.is_file():
        with np.load(seed_path) as data:
            x0 = np.asarray(data["x0"], dtype=float)
            nu_guess = (float(data["nu_p"]), float(data["nu_v"]))
        seed_source = "saved"
    else:
        weight = (target_km - base.propagation.mean_km) / (
            S46B_PRESET.mean_moon_distance_km - base.propagation.mean_km
        )
        seed = base.propagation.x0 + weight * (S46B_PRESET.x0 - base.propagation.x0)
        log(f"{label}：按 S46m 与 S46b 的割线给出种子，开始模态投影清理")
        x0, history = clean_seed(
            seed,
            [-base.nu_p, base.omega_d - base.nu_v],
            base.omega_d,
            processes=processes,
            kernel_path=kernel_path,
            report=report,
        )
        if not any(not step.escaped for step in history):
            raise ValueError("种子在 ±60 年窗口内每次迭代都逃逸。")
        last = history[-1] if history else None
        nu_guess = (
            (-last.line_p, last.omega_d - last.line_v)
            if last is not None and not last.escaped
            else tuple(nu_guess)
        )
        np.savez_compressed(
            seed_path,
            x0=x0,
            target_km=target_km,
            source="secant",
            nu_p=nu_guess[0],
            nu_v=nu_guess[1],
            history=np.array([step.mean_km for step in history]),
        )
        seed_source = "secant"
    log(f"{label}：种子来源 {seed_source}，构造起点基")
    start = _build_floquet(
        directory / "floquet",
        x0,
        nu_guess,
        processes=processes,
        kernel_path=kernel_path,
    )
    preset = ReferenceOrbitPreset(
        name=label,
        x0=x0,
        nu_p=start.nu_p,
        nu_v=start.nu_v,
        mean_moon_distance_km=target_km,
        expect={"omega_d": start.omega_d},
    )
    log(f"{label}：构造全时段参考轨道与频谱")
    orbit, spectrum, mean_km, continuity, converged = _build_reference(
        directory / "reference",
        preset,
        workers=workers,
        kernel_path=kernel_path,
        report=report,
    )
    log(f"{label}：构造 ±140 年长期 B")
    b_path = directory / "long_term_b.npz"
    b_grid = _crop_reference(orbit)
    if b_path.is_file():
        long_term_b = _load_b(b_path)
    else:
        long_term_b = build_long_term_b(b_grid, start, max_evaluations=b_max_evaluations)
        _save_b(long_term_b, b_path)
        log(
            f"{label}：B 选取状态 {list(long_term_b.lm_status)}，"
            f"函数求值 {list(long_term_b.lm_evaluations)}"
        )
    log(f"{label}：拟合环面")
    torus = _build_torus(directory / "torus", orbit, spectrum, label)
    row = _member_from_products(
        label,
        target_km,
        orbit,
        spectrum,
        long_term_b,
        torus,
        mean_km,
        continuity,
        converged,
        grid=b_grid,
        kernel_path=kernel_path,
    )
    (directory / _MEMBER_NAME).write_text(
        _json_text(member_payload(row)),
        encoding="utf-8",
    )
    return row


def _finite(value: float | None) -> float | None:
    """JSON 可写的有限浮点数，非有限值写 null。"""
    if value is None:
        return None
    number = float(value)
    return number if math.isfinite(number) else None


def member_payload(row: MemberMetrics) -> dict[str, Any]:
    """成员摘要的 JSON 内容，非有限值写 null。"""
    return {
        "label": row.label,
        "target_km": _finite(row.target_km),
        "mean_km": _finite(row.mean_km),
        "mean_km_source": "target" if row.failure is not None else "reference",
        "omega_d": _finite(row.omega_d),
        "nu_p": _finite(row.nu_p),
        "nu_v": _finite(row.nu_v),
        "free_lines_km": [_finite(value) for value in row.free_lines_km],
        "indices": {
            "I_P": _finite(row.i_p),
            "I_V": _finite(row.i_v),
            "I_T": _finite(row.i_t),
        },
        "torus_rms_km": _finite(row.torus_rms_km),
        "params_round_trip": _finite(row.params_round_trip),
        "action_drift": _finite(row.action_drift),
        "a2_max": _finite(row.a2_max),
        "a2_median": _finite(row.a2_median),
        "continuity_max": _finite(row.continuity_max),
        "reference_converged": row.reference_converged,
        "structure_passed": row.structure_passed,
        "lambda0": _finite(row.lambda0),
        "invariants": {name: _finite(value) for name, value in row.invariants.items()},
        "gauge_scale": _finite(row.gauge_scale),
        "resonance_km": _finite(row.resonance_km),
        "resonance": row.resonance,
        "failure": row.failure,
        "checks": [
            {
                "name": name,
                "value": _finite(value),
                "criterion": criterion,
                "passed": passed,
            }
            for name, value, criterion, passed in row.checks
        ],
        "passed": row.passed,
        "failure_modes": row.failure_modes,
    }


def _write_summary(
    output: Path,
    rows: Sequence[MemberMetrics],
    *,
    command: Sequence[str],
    inputs: Sequence[Path],
) -> Path:
    """写扫描摘要、manifest 与校验和。"""
    interval = passing_interval(rows)
    s46m = next((row for row in rows if row.label == "S46m"), None)
    records: dict[str, Any] = {}
    if s46m is not None and s46m.gauge_scale is not None:
        comparisons = {
            "gauge_scale": (s46m.gauge_scale, 1.9021),
            **{
                name: (s46m.invariants[name], reference)
                for name, reference in S46M_RECORDED_INVARIANTS.items()
            },
        }
        records["S46m"] = {
            name: {
                "computed": value,
                "recorded": reference,
                "relative_difference": _relative(value, reference),
                "passed": _relative(value, reference) <= 1e-4,
            }
            for name, (value, reference) in comparisons.items()
        }
    summary = {
        "schema": "e2m2e.dro_family_scan/1",
        "records": records,
        "thresholds": {
            "continuity": CONTINUITY_LIMIT,
            "a2": A2_TOLERANCE,
            "free_line_km": FREE_LINE_LIMIT_KM,
            "torus_rms_km": TORUS_RMS_LIMIT_KM,
            "params_round_trip": PARAMS_TOLERANCE,
            "action_drift": ACTION_DRIFT_LIMIT,
        },
        "candidate_sizes_km": list(CANDIDATE_SIZES_KM),
        "passing_interval_km": list(interval) if interval is not None else None,
        "members": [member_payload(row) for row in rows],
    }
    (output / _SUMMARY_NAME).write_text(_json_text(summary), encoding="utf-8")
    _write_members_csv(output / "members.csv", rows)
    products = sorted(
        path for path in output.rglob("*") if path.is_file() and path.name not in {_SUMS_NAME}
    )
    checksums = [f"{_sha256(path)}  {path.relative_to(output)}" for path in products]
    (output / _SUMS_NAME).write_text("\n".join(checksums) + "\n", encoding="utf-8")
    manifest = {
        "schema": "e2m2e.dro_family_scan/1",
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "command": list(command),
        "inputs": [{**_file_entry(path), "path": str(path)} for path in inputs if path.is_file()],
        "summary": {
            "members": len(rows),
            "passed": sum(1 for row in rows if row.passed),
            "passing_interval_km": list(interval) if interval is not None else None,
        },
        "files": [_file_entry(path) for path in products if path.name != _MANIFEST_NAME],
        "sums": _file_entry(output / _SUMS_NAME),
    }
    path = output / _MANIFEST_NAME
    path.write_text(_json_text(manifest), encoding="utf-8")
    return path


def _write_members_csv(path: Path, rows: Sequence[MemberMetrics]) -> None:
    """成员表的 CSV：尺寸、共振距离、自由线、残差、往返、漂移与判定。"""
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "label",
                "mean_km",
                "resonance_km",
                "resonance",
                "free_line_km",
                "torus_rms_km",
                "params_round_trip",
                "action_drift",
                "passed",
                "failure_modes",
            ]
        )
        for row in sorted(rows, key=lambda item: item.mean_km):
            free = max(row.free_lines_km)
            writer.writerow(
                [
                    row.label,
                    f"{row.mean_km:.3f}",
                    f"{row.resonance_km:.3f}" if math.isfinite(row.resonance_km) else "",
                    row.resonance,
                    f"{free:.6g}" if math.isfinite(free) else "",
                    f"{row.torus_rms_km:.6g}" if math.isfinite(row.torus_rms_km) else "",
                    f"{row.params_round_trip:.3e}" if math.isfinite(row.params_round_trip) else "",
                    f"{row.action_drift:.3e}" if math.isfinite(row.action_drift) else "",
                    "yes" if row.passed else "no",
                    "; ".join(row.failure_modes),
                ]
            )


def main(argv: Sequence[str] | None = None) -> int:
    """命令行入口：构造成员、判定与写产物。"""
    parser = argparse.ArgumentParser(description="DRO 家族参数化适用区间扫描（#1000）。")
    parser.add_argument("--run", action="store_true", help="构造并写出产物")
    parser.add_argument("--output", type=Path, help="产物目录")
    parser.add_argument(
        "--sizes",
        type=float,
        nargs="+",
        default=list(CANDIDATE_SIZES_KM),
        help="候选尺寸，km",
    )
    parser.add_argument("--only", nargs="+", help="只跑这些成员名")
    parser.add_argument("--base-floquet", type=Path, help="#995 的 S46m 起点基 manifest")
    parser.add_argument("--s46m-reference", type=Path, help="#998 的 S46m 全时段参考轨道目录")
    parser.add_argument("--s46m-b", type=Path, help="#998 的 S46m 全时段长期 B 目录")
    parser.add_argument("--s46m-torus", type=Path, help="#997 的 S46m 环面目录")
    parser.add_argument("--workers", type=int, default=32, help="批量积分的进程数")
    parser.add_argument("--seed-workers", type=int, default=32, help="种子清理的进程数")
    parser.add_argument(
        "--b-max-evaluations",
        type=int,
        default=100_000,
        help="每次长期 B 选取的函数求值上限",
    )
    parser.add_argument("--kernel", type=Path, help="DE430 内核路径")
    parser.add_argument(
        "--no-summary",
        action="store_true",
        help="只构造成员，不写扫描摘要、图与校验和（并行跑多个成员时用）",
    )
    args = parser.parse_args(argv)
    if not args.run:
        parser.error("当前只有 --run 一项功能。")
    if args.output is None:
        parser.error("--run 需要 --output。")
    if args.base_floquet is None:
        parser.error("--run 需要 --base-floquet。")
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    kernel_path = args.kernel
    base = load_floquet(args.base_floquet)
    rows: list[MemberMetrics] = []

    def report(message: str) -> None:
        """一行进度，带时间。"""
        print(f"[{datetime.now().strftime('%H:%M:%S')}] {message}", flush=True)

    names = {
        round(size): label for size, label in zip(args.sizes, _labels(args.sizes), strict=True)
    }
    for size in args.sizes:
        label = names[round(size)]
        if args.only is not None and label not in args.only:
            continue
        directory = output / f"member_{label}"
        member_path = directory / _MEMBER_NAME
        if member_path.is_file():
            payload = json.loads(member_path.read_text(encoding="utf-8"))
            row = _row_from_payload(payload)
            report(f"{label}：读回已有成员摘要")
        else:
            try:
                if label == "S46m" and args.s46m_reference is not None:
                    assert args.s46m_b is not None and args.s46m_torus is not None
                    (
                        orbit,
                        spectrum,
                        long_term_b,
                        torus,
                        mean_km,
                        continuity,
                        converged,
                    ) = _load_reused_s46m(
                        args.s46m_reference, args.s46m_b, args.s46m_torus, kernel_path=kernel_path
                    )
                    row = _member_from_products(
                        label,
                        size,
                        orbit,
                        spectrum,
                        long_term_b,
                        torus,
                        mean_km,
                        continuity,
                        converged,
                        kernel_path=kernel_path,
                    )
                    directory.mkdir(parents=True, exist_ok=True)
                    member_path.write_text(
                        _json_text(member_payload(row)),
                        encoding="utf-8",
                    )
                else:
                    preset = _preset_for(label)
                    row = _build_member(
                        label,
                        size,
                        directory,
                        base,
                        preset_x0=None if preset is None else preset.x0,
                        nu_guess=(
                            (base.nu_p, base.nu_v) if preset is None else (preset.nu_p, preset.nu_v)
                        ),
                        workers=args.workers,
                        processes=args.seed_workers,
                        b_max_evaluations=args.b_max_evaluations,
                        kernel_path=kernel_path,
                        report=report,
                    )
            except (FloquetStartError, ValueError, RuntimeError, np.linalg.LinAlgError) as error:
                row = evaluate_member(
                    MemberMetrics(
                        label=label,
                        target_km=size,
                        mean_km=size,
                        failure=f"{type(error).__name__}: {error}",
                    )
                )
                directory.mkdir(parents=True, exist_ok=True)
                member_path.write_text(
                    _json_text(member_payload(row)),
                    encoding="utf-8",
                )
                report(f"{label}：构造失败 {row.failure}")
        rows.append(row)
    nearest_resonance(rows)
    for row in rows:
        evaluate_member(row)
        directory = output / f"member_{row.label}"
        (directory / _MEMBER_NAME).write_text(
            _json_text(member_payload(row)),
            encoding="utf-8",
        )
    if args.no_summary:
        print(f"成员 {len(rows)} 个，跳过扫描摘要")
        return 0
    render_svg(rows, output / _FIGURE_NAME)
    inputs = [args.base_floquet]
    for directory in (args.s46m_reference, args.s46m_b, args.s46m_torus):
        if directory is not None:
            manifest = directory / "manifest.json"
            if manifest.is_file():
                inputs.append(manifest)
    _write_summary(output, rows, command=sys.argv, inputs=inputs)
    interval = passing_interval(rows)
    print(
        f"成员 {len(rows)} 个，通过 {sum(1 for row in rows if row.passed)} 个，"
        f"通过区间 {interval if interval is not None else '无'}"
    )
    return 0


def _labels(sizes: Sequence[float]) -> list[str]:
    """成员名：S46m 与 S46b 用记录名，其余按尺寸取整。"""
    labels = []
    for size in sizes:
        if abs(size - 46087.0) < 1.0:
            labels.append("S46m")
        elif abs(size - 46772.0) < 1.0:
            labels.append("S46b")
        else:
            labels.append(f"S{round(size):05d}")
    return labels


def _preset_for(label: str) -> ReferenceOrbitPreset | None:
    """已知预设的初值，其余成员由延拓与清理得到。"""
    if label == "S46m":
        return _s46m_preset()
    if label == "S46b":
        return S46B_PRESET
    return None


def _s46m_preset() -> ReferenceOrbitPreset:
    """S46m 预设，平均月心距取研究值。"""
    return ReferenceOrbitPreset(
        name="S46m",
        x0=S46M_X0,
        nu_p=0.9446989242308904,
        nu_v=0.7248694651392693,
        mean_moon_distance_km=46087.0,
        expect={},
    )


def _row_from_payload(payload: dict[str, Any]) -> MemberMetrics:
    """从成员摘要恢复 :class:`MemberMetrics`，null 记为 NaN。"""

    def number(value: Any) -> float:
        return math.nan if value is None else float(value)

    return MemberMetrics(
        label=payload["label"],
        target_km=number(payload["target_km"]),
        mean_km=number(payload["mean_km"]),
        omega_d=number(payload["omega_d"]),
        nu_p=number(payload["nu_p"]),
        nu_v=number(payload["nu_v"]),
        free_lines_km=tuple(number(value) for value in payload["free_lines_km"]),
        i_p=number(payload["indices"]["I_P"]),
        i_v=number(payload["indices"]["I_V"]),
        i_t=number(payload["indices"]["I_T"]),
        torus_rms_km=number(payload["torus_rms_km"]),
        params_round_trip=number(payload["params_round_trip"]),
        action_drift=number(payload["action_drift"]),
        a2_max=number(payload["a2_max"]),
        a2_median=number(payload["a2_median"]),
        continuity_max=number(payload["continuity_max"]),
        reference_converged=bool(payload["reference_converged"]),
        structure_passed=bool(payload["structure_passed"]),
        lambda0=number(payload["lambda0"]),
        invariants={key: number(value) for key, value in payload["invariants"].items()},
        gauge_scale=None if payload["gauge_scale"] is None else float(payload["gauge_scale"]),
        resonance_km=number(payload["resonance_km"]),
        resonance=str(payload["resonance"]),
        failure=payload["failure"],
        checks=[
            (item["name"], number(item["value"]), item["criterion"], bool(item["passed"]))
            for item in payload["checks"]
        ],
        passed=bool(payload["passed"]),
        failure_modes=list(payload["failure_modes"]),
    )


if __name__ == "__main__":
    raise SystemExit(main())
