#!/usr/bin/env python
"""S46m 抵近观测对比算例（#1001）。

本脚本把 #961 的任务模型与 #963 的逐段修正律搬到星历 DRO 参考轨道 S46m，
并与同尺寸的 CR3BP DRO 标称并排比较。两种标称共享同一时间线、几何、修正律
与段数，差别只在相对运动模型：

- CR3BP 基准：46,000 km 一带的 DRO 周期轨道，用一周期单值矩阵的 Floquet
  模态构造有界绕飞，接近与撤离各用两脉冲。
- B 标称：S46m 的长期 B 与六参数表征。绕飞插入取 ``p1 = 0``，脉冲在准
  Floquet 坐标里按 ``B(t)^-1 [0, dv]`` 映射，相位在观测走廊与最小距离
  约束下扫描。接近与撤离各用两脉冲，终端协议与 #963 相同，不施加第四
  脉冲。

高保真部分沿用 #963 的段首单脉冲终端位置打靶，段数取 7、14、21。对每个
标称给出接近、绕飞、撤离三段的修正速度增量，终端位置与速度误差，禁入球
违约比例与走廊可见性。另给出高保真相对 STM 相对星历质点模型的雅可比
残差、力项子集与差分光压对修正预算的影响。

默认窗口取 4 个频闪周期，接近 1、绕飞 2、撤离 1。10 周期窗口下，46,000 km
的 CR3BP 基准在星历模型第 5 周期后离开地月邻域，第 10 周期地心距约
1.16e6 km，无法作为同尺寸基准。窗口可用 ``--periods`` 调整。

运行（仓库根目录，需要 DE430 内核与高保真 SPICE 内核）::

    SPICE_KERNEL_DIR=kernels .venv/bin/python \\
        scripts/research/s46m_proximity_comparison.py --run \\
        --b ~/codes/e2m2e-research/artifacts/issue992/long_term_b_s46m/manifest.json \\
        --torus ~/codes/e2m2e-research/artifacts/issue997/ephem_dro_torus_s46m/manifest.json \\
        --six ~/codes/e2m2e-research/artifacts/issue993/six_parameter_s46m/manifest.json \\
        --output ~/codes/e2m2e-research/artifacts/issue1001/s46m_proximity_comparison

默认 pytest 不跑长弧，只覆盖解析构造的 B、两脉冲映射与幅度缩放。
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
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy.linalg import expm

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from e2m2e.algorithm.coordinate.synodic_j2000 import SynodicJ2000System  # noqa: E402
from e2m2e.algorithm.design.design_orbit import load_design_kernels  # noqa: E402
from e2m2e.algorithm.dynamics import CR3BPDynamics  # noqa: E402
from e2m2e.algorithm.family.orbits.dro import design_dro  # noqa: E402
from e2m2e.algorithm.family.orbits.walk import earth_moon_system  # noqa: E402
from e2m2e.data.kernels.manager import SPICEManager  # noqa: E402
from e2m2e.status import ConvergenceState  # noqa: E402
from scripts.research.ephem_dro_torus import (  # noqa: E402
    TorusRepresentation,
    evaluate_torus,
)
from scripts.research.ephem_dro_torus import (  # noqa: E402
    load_products as load_torus_products,
)
from scripts.research.high_fidelity_reference import build_reference_model  # noqa: E402
from scripts.research.high_fidelity_relative import (  # noqa: E402
    SynodicFrame,
    target_lvlh_rotation,
)
from scripts.research.long_term_b import (  # noqa: E402
    LongTermB,
    evaluate_b,
)
from scripts.research.long_term_b import (  # noqa: E402
    load_products as load_b_products,
)
from scripts.research.proximity_mission_model import (  # noqa: E402
    DEFAULT_CORRIDOR_DEG,
    DEFAULT_CORRIDOR_SCAN_DEG,
    MissionModel,
    _build_impulse_plan,
    _build_target_orbit,
    _design_flyaround,
    visibility_from_positions,
)
from scripts.research.segment_correction_frequency import (  # noqa: E402
    FINE_SEGMENTS_PER_PERIOD,
    _build_model,
    _fill_metric_state,
    _FrameMatrixCache,
    build_target_grid,
    compose_segment_stms,
    correction_increment,
    impulse_cost_m_s,
    segment_boundaries,
    trajectory_metrics,
)
from scripts.research.six_parameter import (  # noqa: E402
    J_S,
    MATCHED_PHASE_LIMIT,
    SYMPLECTIC_J,
    PhysicalScales,
    state_to_params,
)
from scripts.research.six_parameter import (  # noqa: E402
    load_products as load_six_products,
)

__all__ = [
    "BNominalPlan",
    "ComparisonRow",
    "MissionConfig",
    "NominalTrajectory",
    "TwoImpulseSolution",
    "build_b_nominal",
    "build_cr3bp_baseline",
    "solve_two_impulse",
    "z_impulse",
]

FloatArray = npt.NDArray[np.floating]

#: 长度与时间单位，与研究包 S46m 口径一致。
LU = 384747.981
TU = 375699.843898365
_TO_PHYSICAL = np.array([LU] * 3 + [LU / TU] * 3)
_VELOCITY = np.zeros((6, 3))
_VELOCITY[3:] = np.eye(3)

#: 默认历元，单位 TDB，即长期 B 产物与环面产物的时间零点。
DEFAULT_EPOCH = "J2000 TDB"

#: 除观测窗口外，任务模型默认值与 #961 相同。
DEFAULT_PERIODS = 4.0
DEFAULT_APPROACH_PERIODS = 1.0
DEFAULT_DEPARTURE_PERIODS = 1.0
DEFAULT_INPLANE_KM = 1.0
DEFAULT_NORMAL_KM = 0.4
DEFAULT_KEEP_OUT_KM = 0.1
DEFAULT_APPROACH_KM = 10.0
DEFAULT_DEPARTURE_KM = 50.0
DEFAULT_KEEP_OUT_MARGIN = 2.0
DEFAULT_SEGMENTS = (7, 14, 21)
DEFAULT_CR3BP_AMPLITUDE_KM = 46000.0
DEFAULT_PHASE_POINTS = 12
DEFAULT_FLY_SAMPLES_PER_PERIOD = 20

#: 固定点迭代把绕飞包络缩放到目标尺度时的遍数与容差。
_ENVELOPE_ITERATIONS = 3
_ENVELOPE_TOL = 1e-9

#: 两脉冲映射的条件数告警阈值。
_CONDITION_WARNING = 1e12


@dataclass(frozen=True)
class MissionConfig:
    """两种标称共享的任务模型。"""

    periods: float = DEFAULT_PERIODS
    approach_periods: float = DEFAULT_APPROACH_PERIODS
    departure_periods: float = DEFAULT_DEPARTURE_PERIODS
    inplane_km: float = DEFAULT_INPLANE_KM
    normal_km: float = DEFAULT_NORMAL_KM
    keep_out_km: float = DEFAULT_KEEP_OUT_KM
    approach_km: float = DEFAULT_APPROACH_KM
    departure_km: float = DEFAULT_DEPARTURE_KM
    keep_out_margin: float = DEFAULT_KEEP_OUT_MARGIN
    corridor_deg: float = DEFAULT_CORRIDOR_DEG
    corridor_scan_deg: tuple[float, ...] = DEFAULT_CORRIDOR_SCAN_DEG
    phase_points: int = DEFAULT_PHASE_POINTS
    fly_samples_per_period: int = DEFAULT_FLY_SAMPLES_PER_PERIOD

    @property
    def flyaround_periods(self) -> float:
        """绕飞段时长，单位频闪周期。"""
        return self.periods - self.approach_periods - self.departure_periods

    @property
    def minimum_distance_km(self) -> float:
        """设计要求的绕飞最小相对距离，km。"""
        return self.keep_out_margin * self.keep_out_km

    def validate(self) -> None:
        """校验模型参数。"""
        if self.periods <= 0.0:
            raise ValueError(f"观测窗口须为正，当前 {self.periods}")
        if self.approach_periods <= 0.0 or self.departure_periods <= 0.0:
            raise ValueError("接近与撤离时长须为正")
        if self.flyaround_periods <= 0.0:
            raise ValueError("绕飞时长须为正")
        if self.phase_points < 2:
            raise ValueError(f"相位扫描点数至少为 2，当前 {self.phase_points}")
        if self.fly_samples_per_period < 1:
            raise ValueError("绕飞采样密度须为正")
        for name in ("inplane_km", "normal_km", "keep_out_km", "approach_km", "departure_km"):
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0.0:
                raise ValueError(f"{name} 须为正有限数，当前 {value}")
        if self.approach_km <= self.inplane_km or self.departure_km <= self.inplane_km:
            raise ValueError("接近与撤离距离须大于绕飞面内尺度")
        if not 0.0 < self.corridor_deg < 180.0:
            raise ValueError("走廊半角须在 (0, 180) 度内")


@dataclass(frozen=True)
class TwoImpulseSolution:
    """两脉冲线性映射的解。"""

    status: ConvergenceState
    dv_start: FloatArray
    dv_end: FloatArray
    cost_m_s: float
    condition: float
    residual: float


@dataclass(frozen=True)
class BNominalPlan:
    """S46m 的 B 标称计划。"""

    times: FloatArray
    dvs_synodic: FloatArray
    z_nodes: FloatArray
    z_post: FloatArray
    phase_in: float
    phase_out: float
    amplitude_in: float
    amplitude_out: float
    condition: FloatArray
    start_state_j2000: FloatArray
    terminal_relative_synodic: FloatArray
    open_loop_dv_m_s: float
    phase_scan: tuple[dict[str, float], ...]
    t1: float
    t2: float
    t3: float
    period_tu: float


@dataclass(frozen=True)
class ComparisonRow:
    """一个标称在一个段数下的高保真结果。"""

    nominal: str
    segments_per_period: int
    total_dv_m_s: float
    correction_dv_m_s: float
    approach_correction_dv_m_s: float
    flyaround_correction_dv_m_s: float
    departure_correction_dv_m_s: float
    terminal_position_error_km: float
    terminal_velocity_error_m_s: float
    min_distance_km: float
    keep_out_violation_fraction: float
    visibility_radial: dict[float, float]
    flyaround_visibility_radial: dict[float, float]
    max_segment_stm_norm: float
    elapsed_s: float


@dataclass(frozen=True)
class NominalTrajectory:
    """高保真算例需要的标称轨迹接口。"""

    name: str
    times: FloatArray
    dvs_synodic: FloatArray
    start_state_j2000: FloatArray
    relative: Callable[[FloatArray], FloatArray]
    terminal: FloatArray
    open_loop_dv_m_s: float
    period_tu: float


@dataclass(frozen=True)
class BFrame:
    """一组时刻上的 B、参考状态与环面点。"""

    t: FloatArray
    b: FloatArray
    rotating: FloatArray
    inertial: FloatArray
    axes: FloatArray
    torus: FloatArray


# ---------------------------------------------------------------------------
# 产物与校验和
# ---------------------------------------------------------------------------


def _sha256(path: Path) -> str:
    """文件的 SHA-256 校验和。"""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _file_entry(path: Path) -> dict[str, object]:
    """产物文件的大小与校验和。"""
    return {"name": path.name, "bytes": path.stat().st_size, "sha256": _sha256(path)}


def _input_entry(manifest_path: Path, product_name: str) -> dict[str, object]:
    """输入 manifest 与产物文件的校验和。"""
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    product = manifest_path.parent / product_name
    entry: dict[str, object] = {
        "manifest": str(manifest_path),
        "manifest_sha256": _sha256(manifest_path),
        "schema": manifest.get("schema"),
    }
    if product.is_file():
        entry["product"] = _file_entry(product)
    return entry


# ---------------------------------------------------------------------------
# 准 Floquet 坐标与两脉冲映射
# ---------------------------------------------------------------------------


def z_impulse(b_matrix: npt.ArrayLike, dv: npt.ArrayLike) -> FloatArray:
    """速度脉冲对应的准 Floquet 坐标增量 ``B^-1 [0, dv]``。

    ``dv`` 可以是形状 ``(3,)`` 的单个脉冲，也可以是 ``(3, k)`` 的一组脉冲。
    """
    matrix = np.asarray(b_matrix, dtype=float)
    increment = np.asarray(dv, dtype=float)
    if matrix.shape != (6, 6) or increment.shape[0] != 3 or increment.ndim not in (1, 2):
        raise ValueError("B 须为 (6, 6)，脉冲须为 (3,) 或 (3, k)")
    if increment.ndim == 1:
        vector = np.concatenate([np.zeros(3), increment])
    else:
        vector = np.vstack([np.zeros((3, increment.shape[1])), increment])
    return -J_S @ matrix.T @ SYMPLECTIC_J @ vector


def dv_m_s(dv_nd: npt.ArrayLike) -> float:
    """会合系无量纲速度增量的模，m/s。"""
    return float(np.linalg.norm(np.asarray(dv_nd, dtype=float)) * LU / TU * 1000.0)


def solve_two_impulse(
    b_start: npt.ArrayLike,
    b_end: npt.ArrayLike,
    free_map: npt.ArrayLike,
    z_start: npt.ArrayLike,
    z_target: npt.ArrayLike,
) -> TwoImpulseSolution:
    """用起点与终点各一个脉冲把自由漂移的 ``z_start`` 送到 ``z_target``。"""
    start_matrix = np.asarray(b_start, dtype=float)
    end_matrix = np.asarray(b_end, dtype=float)
    mapping = np.asarray(free_map, dtype=float)
    start = np.asarray(z_start, dtype=float)
    target = np.asarray(z_target, dtype=float)
    for name, value, shape in (
        ("b_start", start_matrix, (6, 6)),
        ("b_end", end_matrix, (6, 6)),
        ("free_map", mapping, (6, 6)),
        ("z_start", start, (6,)),
        ("z_target", target, (6,)),
    ):
        if value.shape != shape:
            raise ValueError(f"{name} 形状须为 {shape}，得到 {value.shape}")
    free = mapping @ start
    design = np.hstack(
        [mapping @ z_impulse(start_matrix, np.eye(3)), z_impulse(end_matrix, np.eye(3))]
    )
    rhs = target - free
    condition = float(np.linalg.cond(design))
    solution, *_ = np.linalg.lstsq(design, rhs, rcond=None)
    residual = float(np.linalg.norm(design @ solution - rhs))
    status = ConvergenceState.CONVERGED if residual < 1e-10 else ConvergenceState.MAX_ITERATIONS
    return TwoImpulseSolution(
        status=status,
        dv_start=solution[:3].copy(),
        dv_end=solution[3:].copy(),
        cost_m_s=dv_m_s(solution[:3]) + dv_m_s(solution[3:]),
        condition=condition,
        residual=residual,
    )


# ---------------------------------------------------------------------------
# B 帧与物理状态
# ---------------------------------------------------------------------------


def _frame_at(
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    times: FloatArray,
    *,
    kernel_path: str | os.PathLike[str] | None,
) -> BFrame:
    """读取各时刻的 B、参考状态与环面点。"""
    reference = evaluate_b(long_term_b, times, kernel_path=kernel_path)
    point, _ = evaluate_torus(torus, times, 0.0)
    return BFrame(
        t=np.asarray(times, dtype=float),
        b=np.asarray(reference.b, dtype=float),
        rotating=np.asarray(reference.rotating, dtype=float),
        inertial=np.asarray(reference.inertial, dtype=float),
        axes=np.asarray(reference.axes, dtype=float),
        torus=np.asarray(point, dtype=float),
    )


def _states_from_z(
    frame: BFrame,
    z: FloatArray,
    scales: PhysicalScales,
    torus: TorusRepresentation,
    long_term_b: LongTermB,
    *,
    kernel_path: str | os.PathLike[str] | None,
) -> FloatArray:
    """把准 Floquet 坐标映射到地心 J2000 状态，km 与 km/s。

    与 :func:`scripts.research.six_parameter.params_to_state` 的匹配模式同一公式：
    ``qp = K(t, dTheta) + B(t + dTheta / omega_d) z~``，``z~`` 首分量取零，
    ``dTheta = c_theta q1``。
    """
    z = np.asarray(z, dtype=float)
    if z.ndim != 2 or z.shape[0] != frame.t.size or z.shape[1] != 6:
        raise ValueError(f"z 形状须为 ({frame.t.size}, 6)，得到 {z.shape}")
    d_theta = np.clip(scales.c_theta * z[:, 0], -MATCHED_PHASE_LIMIT, MATCHED_PHASE_LIMIT)
    if np.all(np.abs(d_theta) < 1e-14):
        shifted_b = frame.b
        point = frame.torus
    else:
        shifted = evaluate_b(
            long_term_b,
            frame.t + d_theta / scales.omega_d,
            kernel_path=kernel_path,
        )
        shifted_b = np.asarray(shifted.b, dtype=float)
        point, _ = evaluate_torus(torus, frame.t, d_theta)
    shifted_z = z.copy()
    shifted_z[:, 0] = 0.0
    qp = np.asarray(point, dtype=float) + np.einsum("nij,nj->ni", shifted_b, shifted_z)
    deviation = qp - frame.rotating
    position = np.einsum("nij,nj->ni", frame.axes, deviation[:, :3])
    velocity = np.einsum("nij,nj->ni", frame.axes, deviation[:, 3:])
    return (
        np.hstack([frame.inertial[:, :3] + position, frame.inertial[:, 3:] + velocity])
        * _TO_PHYSICAL
    )


def _lvlh_positions(
    states_km: FloatArray,
    targets_km: FloatArray,
    moons_km: FloatArray,
) -> FloatArray:
    """追踪器相对目标在目标 LVLH 系的位置，km，形状 ``(n, 3)``。"""
    relative = (
        np.asarray(states_km, dtype=float)[:, :3] - np.asarray(targets_km, dtype=float)[:, :3]
    )
    positions = np.empty_like(relative)
    for index in range(relative.shape[0]):
        rotation = target_lvlh_rotation(targets_km[index], moons_km[index])
        positions[index] = rotation.T @ relative[index]
    return positions


def _state_to_z(
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    scales: PhysicalScales,
    t: float,
    state: FloatArray,
    *,
    kernel_path: str | os.PathLike[str] | None,
) -> FloatArray:
    """一个 J2000 状态的准 Floquet 坐标，匹配模式。"""
    params = state_to_params(
        long_term_b,
        torus,
        scales,
        float(t),
        state,
        mode="matched",
        kernel_path=kernel_path,
    )
    return np.asarray(params.z, dtype=float)


def _radial_target_state(
    target_state: FloatArray,
    moon_state: FloatArray,
    distance_km: float,
    frame: SynodicFrame,
    et: float,
) -> FloatArray:
    """目标径向 ``distance_km`` 处、会合系相对速度为零的追踪器 J2000 状态。"""
    rotation = target_lvlh_rotation(target_state, moon_state)
    target_synodic = frame.from_j2000(np.asarray(target_state, dtype=float), float(et))
    relative = frame.from_j2000_matrix(float(et))[:3, :3] @ (float(distance_km) * rotation[:, 0])
    state_synodic = target_synodic.copy()
    state_synodic[:3] += relative
    return frame.to_j2000(state_synodic, float(et))


# ---------------------------------------------------------------------------
# 绕飞几何与相位优选
# ---------------------------------------------------------------------------


def _scale_flyaround(
    pair: FloatArray,
    frame: BFrame,
    scales: PhysicalScales,
    torus: TorusRepresentation,
    long_term_b: LongTermB,
    targets_km: FloatArray,
    moons_km: FloatArray,
    config: MissionConfig,
    d_matrix: FloatArray,
    t1: float,
    *,
    kernel_path: str | os.PathLike[str] | None,
) -> tuple[FloatArray, FloatArray]:
    """按面内与法向两个目标包络缩放两组模态坐标。

    Returns:
        ``(z_scaled, extents)``，``extents`` 是 ``[面内最大距离, 法向最大距离]``。
    """
    pair = np.asarray(pair, dtype=float).reshape(2, 6)
    scales_pair = np.ones(2)
    target = np.array([config.inplane_km, config.normal_km])
    extents = target.copy()
    propagators = np.array([expm(d_matrix * (float(t) - t1)) for t in frame.t])
    for _ in range(_ENVELOPE_ITERATIONS):
        z = scales_pair[:, None] * pair
        extents = np.zeros(2)
        for index in range(2):
            z_times = propagators @ z[index]
            states = _states_from_z(
                frame, z_times, scales, torus, long_term_b, kernel_path=kernel_path
            )
            positions = _lvlh_positions(states, targets_km, moons_km)
            extents[index] = (
                np.max(np.linalg.norm(positions[:, :2], axis=1))
                if index == 0
                else np.max(np.abs(positions[:, 2]))
            )
        update = np.divide(target, extents, out=np.ones_like(extents), where=extents > 0.0)
        scales_pair = scales_pair * update
        if np.max(np.abs(update - 1.0)) < _ENVELOPE_TOL:
            break
    return scales_pair[:, None] * pair, extents


def _phase_pair(phase_in: float, phase_out: float) -> FloatArray:
    """单位作用量的面内与法向模态坐标。"""
    return np.array(
        [
            [0.0, 0.0, math.cos(phase_in), math.sin(phase_in), 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, math.cos(phase_out), math.sin(phase_out)],
        ]
    )


def _flyaround_z(
    z1: FloatArray,
    d_matrix: FloatArray,
    t1: float,
    times: FloatArray,
) -> FloatArray:
    """绕飞段的准 Floquet 坐标轨迹。"""
    return np.array([expm(d_matrix * (float(t) - t1)) @ z1 for t in times])


def _scan_phases(
    config: MissionConfig,
    fly_frame: BFrame,
    scales: PhysicalScales,
    torus: TorusRepresentation,
    long_term_b: LongTermB,
    targets_km: FloatArray,
    moons_km: FloatArray,
    b_nodes: FloatArray,
    d_matrix: FloatArray,
    z0: FloatArray,
    z3: FloatArray,
    free_maps: tuple[FloatArray, FloatArray, FloatArray],
    t1: float,
    *,
    kernel_path: str | os.PathLike[str] | None,
) -> tuple[dict[str, Any], tuple[dict[str, float], ...]]:
    """扫描面内与法向相位，选满足约束且基准走廊可见性最高的组合。"""
    phases = 2.0 * np.pi * np.arange(config.phase_points) / config.phase_points
    free_approach, free_departure, free_fly = free_maps
    rows: list[dict[str, float]] = []
    best: dict[str, Any] | None = None

    for phase_in in phases:
        for phase_out in phases:
            z_scaled, _ = _scale_flyaround(
                _phase_pair(float(phase_in), float(phase_out)),
                fly_frame,
                scales,
                torus,
                long_term_b,
                targets_km,
                moons_km,
                config,
                d_matrix,
                t1,
                kernel_path=kernel_path,
            )
            z1 = z_scaled[0] + z_scaled[1]
            z1[0] = 0.0
            z1[1] = 0.0
            z_fly = _flyaround_z(z1, d_matrix, t1, fly_frame.t)
            states = _states_from_z(
                fly_frame, z_fly, scales, torus, long_term_b, kernel_path=kernel_path
            )
            positions = _lvlh_positions(states, targets_km, moons_km)
            distances = np.linalg.norm(positions, axis=1)
            visibility = visibility_from_positions(positions, (config.corridor_deg,))[
                float(config.corridor_deg)
            ]
            approach = solve_two_impulse(b_nodes[0], b_nodes[1], free_approach, z0, z1)
            departure = solve_two_impulse(b_nodes[2], b_nodes[3], free_departure, free_fly @ z1, z3)
            cost = dv_m_s(approach.dv_start) + dv_m_s(approach.dv_end) + dv_m_s(departure.dv_start)
            rows.append(
                {
                    "phase_in_rad": float(phase_in),
                    "phase_out_rad": float(phase_out),
                    "min_distance_km": float(distances.min()),
                    "visibility_deg": float(visibility),
                    "cost_m_s": float(cost),
                    "approach_condition": float(approach.condition),
                    "departure_condition": float(departure.condition),
                }
            )
            feasible = (
                distances.min() >= config.minimum_distance_km
                and approach.status is ConvergenceState.CONVERGED
                and departure.status is ConvergenceState.CONVERGED
            )
            if not feasible:
                continue
            key = (float(visibility), -float(cost))
            if best is None or key > (best["visibility_deg"], -best["cost_m_s"]):
                best = {
                    "phase_in": float(phase_in),
                    "phase_out": float(phase_out),
                    "z1": z1.copy(),
                    "states": states,
                    "positions": positions,
                    "visibility_deg": float(visibility),
                    "cost_m_s": float(cost),
                    "min_distance_km": float(distances.min()),
                    "approach": approach,
                    "departure": departure,
                }
    if best is None:
        raise RuntimeError(
            f"相位扫描没有满足最小距离 {config.minimum_distance_km:g} km 与两脉冲收敛的组合"
        )
    return best, tuple(rows)


# ---------------------------------------------------------------------------
# B 标称与 CR3BP 基准
# ---------------------------------------------------------------------------


def build_b_nominal(
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    scales: PhysicalScales,
    config: MissionConfig,
    spice: SPICEManager,
    *,
    kernel_path: str | os.PathLike[str] | None = None,
) -> BNominalPlan:
    """构造 S46m 的 B 标称。"""
    config.validate()
    period = 2.0 * math.pi / scales.omega_d
    t1 = config.approach_periods * period
    t2 = t1 + config.flyaround_periods * period
    t3 = t2 + config.departure_periods * period
    times = np.array([0.0, t1, t2, t3], dtype=float)
    nodes = _frame_at(long_term_b, torus, times, kernel_path=kernel_path)

    dynamics = CR3BPDynamics(earth_moon_system())
    frame = SynodicFrame.from_system(SynodicJ2000System(dynamics.system, spice), 0.0)
    moon0 = np.asarray(spice.get_body_state("MOON", 0.0, "J2000", "EARTH"), dtype=float)
    moon3 = np.asarray(spice.get_body_state("MOON", float(t3 * TU), "J2000", "EARTH"), dtype=float)
    reference0 = _states_from_z(
        _frame_at(long_term_b, torus, np.array([0.0]), kernel_path=kernel_path),
        np.zeros((1, 6)),
        scales,
        torus,
        long_term_b,
        kernel_path=kernel_path,
    )[0]
    reference3 = _states_from_z(
        _frame_at(long_term_b, torus, np.array([t3]), kernel_path=kernel_path),
        np.zeros((1, 6)),
        scales,
        torus,
        long_term_b,
        kernel_path=kernel_path,
    )[0]
    start_state = _radial_target_state(reference0, moon0, config.approach_km, frame, 0.0)
    terminal_state = _radial_target_state(
        reference3, moon3, config.departure_km, frame, float(t3 * TU)
    )
    z0 = _state_to_z(long_term_b, torus, scales, 0.0, start_state, kernel_path=kernel_path)
    z3 = _state_to_z(long_term_b, torus, scales, t3, terminal_state, kernel_path=kernel_path)

    fly_count = max(int(round(config.flyaround_periods * config.fly_samples_per_period)) + 1, 2)
    fly_times = np.linspace(t1, t2, fly_count)
    fly_frame = _frame_at(long_term_b, torus, fly_times, kernel_path=kernel_path)
    fly_moons = np.array(
        [
            np.asarray(spice.get_body_state("MOON", float(et * TU), "J2000", "EARTH"), dtype=float)
            for et in fly_times
        ]
    )
    fly_targets = _states_from_z(
        fly_frame,
        np.zeros((fly_times.size, 6)),
        scales,
        torus,
        long_term_b,
        kernel_path=kernel_path,
    )

    free_approach = expm(long_term_b.d * t1)
    free_departure = expm(long_term_b.d * (t3 - t2))
    free_fly = expm(long_term_b.d * (t2 - t1))
    best, rows = _scan_phases(
        config,
        fly_frame,
        scales,
        torus,
        long_term_b,
        fly_targets,
        fly_moons,
        nodes.b,
        long_term_b.d,
        z0,
        z3,
        (free_approach, free_departure, free_fly),
        t1,
        kernel_path=kernel_path,
    )
    z1 = np.asarray(best["z1"], dtype=float)
    approach: TwoImpulseSolution = best["approach"]
    departure: TwoImpulseSolution = best["departure"]
    z2 = free_fly @ z1
    z_post = np.vstack(
        [
            z0 + z_impulse(nodes.b[0], approach.dv_start),
            z1,
            z2 + z_impulse(nodes.b[2], departure.dv_start),
            z3,
        ]
    )
    dvs = np.vstack([approach.dv_start, approach.dv_end, departure.dv_start, departure.dv_end])
    terminal_z = free_departure @ z_post[2]
    terminal_relative = np.einsum("nij,j->ni", nodes.b[3:4], terminal_z)[0]
    return BNominalPlan(
        times=times,
        dvs_synodic=dvs,
        z_nodes=np.vstack([z0, z1, z2, z3]),
        z_post=z_post,
        phase_in=float(best["phase_in"]),
        phase_out=float(best["phase_out"]),
        amplitude_in=float(np.hypot(z1[2], z1[3])),
        amplitude_out=float(np.hypot(z1[4], z1[5])),
        condition=np.array([approach.condition, departure.condition]),
        start_state_j2000=np.asarray(start_state, dtype=float),
        terminal_relative_synodic=np.asarray(terminal_relative, dtype=float),
        open_loop_dv_m_s=dv_m_s(dvs[0]) + dv_m_s(dvs[1]) + dv_m_s(dvs[2]),
        phase_scan=rows,
        t1=t1,
        t2=t2,
        t3=t3,
        period_tu=period,
    )


def build_cr3bp_baseline(
    config: MissionConfig,
    *,
    amplitude_km: float = DEFAULT_CR3BP_AMPLITUDE_KM,
) -> tuple[Any, Any, MissionModel, Any]:
    """构造 46,000 km 一带的 CR3BP DRO 基准与其四脉冲标称。

    Returns:
        ``(orbit, plan, model, design)``，``design`` 是
        :class:`scripts.research.proximity_mission_model.FlyaroundDesign`。
    """
    config.validate()
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = design_dro(float(amplitude_km), dynamics=dynamics)
    if orbit.period is None:
        raise RuntimeError("CR3BP DRO 修正没有给出周期")
    seed = SimpleNamespace(
        section_synodic=np.asarray(orbit.states[0], dtype=float),
        period_tu=float(orbit.period),
    )
    model = MissionModel(
        periods=config.periods,
        approach_periods=config.approach_periods,
        departure_periods=config.departure_periods,
        inplane_km=config.inplane_km,
        normal_km=config.normal_km,
        keep_out_km=config.keep_out_km,
        approach_km=config.approach_km,
        departure_km=config.departure_km,
        keep_out_margin=config.keep_out_margin,
        corridor_deg=config.corridor_deg,
        corridor_scan_deg=config.corridor_scan_deg,
    )
    period = float(seed.period_tu)
    t1 = config.approach_periods * period
    t2 = t1 + config.flyaround_periods * period
    t3 = t2 + config.departure_periods * period
    times = np.array([0.0, t1, t2, t3], dtype=float)
    orbit_end = t3 + 0.01 * period
    points = max(int(round((orbit_end / period) * model.sample_points_per_period)) + 1, 3)
    target_orbit = _build_target_orbit(dynamics, seed, orbit_end, points)
    design = _design_flyaround(dynamics, target_orbit, seed, model, t1, t2)
    plan = _build_impulse_plan(target_orbit, dynamics, seed, design, model, times)
    return orbit, plan, model, design


# ---------------------------------------------------------------------------
# 高保真逐段修正
# ---------------------------------------------------------------------------


def _b_nominal_trajectory(
    plan: BNominalPlan,
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    *,
    kernel_path: str | os.PathLike[str] | None,
) -> NominalTrajectory:
    """把 B 标称包装成高保真算例接口。"""
    times = np.asarray(plan.times, dtype=float)
    dvs = np.asarray(plan.dvs_synodic, dtype=float)

    def relative(query: FloatArray) -> FloatArray:
        query = np.asarray(query, dtype=float)
        frame = _frame_at(long_term_b, torus, query, kernel_path=kernel_path)
        z = np.empty((query.size, 6))
        for index, t in enumerate(query):
            if t <= times[1]:
                z[index] = expm(long_term_b.d * (t - times[0])) @ plan.z_post[0]
            elif t <= times[2]:
                z[index] = expm(long_term_b.d * (t - times[1])) @ plan.z_post[1]
            else:
                z[index] = expm(long_term_b.d * (t - times[2])) @ plan.z_post[2]
        return np.einsum("nij,nj->ni", frame.b, z)

    return NominalTrajectory(
        name="b",
        times=times,
        dvs_synodic=dvs,
        start_state_j2000=np.asarray(plan.start_state_j2000, dtype=float),
        relative=relative,
        terminal=np.asarray(plan.terminal_relative_synodic, dtype=float),
        open_loop_dv_m_s=float(plan.open_loop_dv_m_s),
        period_tu=float(plan.period_tu),
    )


def _cr3bp_nominal_trajectory(
    dynamics: CR3BPDynamics,
    seed_state: FloatArray,
    plan: Any,
    frame: SynodicFrame,
    et0: float,
    period_tu: float,
) -> NominalTrajectory:
    """把 CR3BP 四脉冲计划包装成高保真算例接口。"""
    times = np.asarray(plan.times, dtype=float)
    dvs = np.asarray(plan.dvs_synodic, dtype=float)
    terminal = np.asarray(plan.nominal_terminal_relative_synodic, dtype=float).copy()
    terminal[3:] -= dvs[-1]
    impulses = [(float(times[1]), dvs[1]), (float(times[2]), dvs[2])]

    def relative(query: FloatArray) -> FloatArray:
        query = np.asarray(query, dtype=float)
        output = np.empty((query.size, 6))
        state = np.asarray(plan.start_state_synodic, dtype=float).copy()
        state[3:] += dvs[0]
        target0 = np.asarray(seed_state, dtype=float)
        current = float(times[0])
        for index in np.argsort(query):
            t = float(query[index])
            for impulse_time, dv in impulses:
                if current < impulse_time <= t + 1e-12:
                    state = np.asarray(
                        dynamics.propagate(state, (current, impulse_time), t_eval=[impulse_time])[
                            "states"
                        ],
                        dtype=float,
                    )[-1]
                    state[3:] += dv
                    current = impulse_time
            state = np.asarray(
                dynamics.propagate(state, (current, t), t_eval=[t])["states"], dtype=float
            )[-1]
            target = np.asarray(
                dynamics.propagate(target0, (float(times[0]), t), t_eval=[t])["states"],
                dtype=float,
            )[-1]
            output[index] = state - target
            current = t
        return output

    return NominalTrajectory(
        name="cr3bp",
        times=times,
        dvs_synodic=dvs,
        start_state_j2000=frame.to_j2000(np.asarray(plan.start_state_synodic, dtype=float), et0),
        relative=relative,
        terminal=terminal,
        open_loop_dv_m_s=float(np.sum(plan.phase_dv_m_s[:3])),
        period_tu=float(period_tu),
    )


def _nominal_increment(
    times: FloatArray,
    dvs: FloatArray,
    at: float,
    tolerance: float,
) -> FloatArray:
    """给定时刻的标称脉冲，非脉冲时刻返回零。"""
    distance = np.abs(times - at)
    index = int(np.argmin(distance))
    if distance[index] <= tolerance:
        return np.asarray(dvs[index], dtype=float)
    return np.zeros(3)


def run_corrected_case(
    model: Any,
    frame: SynodicFrame,
    target_grid: Any,
    nominal: NominalTrajectory,
    config: MissionConfig,
    moon_states: FloatArray,
    sun_states: FloatArray,
    *,
    segments_per_period: int,
    tracker_model: Any | None = None,
    max_steps: int = 200_000,
) -> ComparisonRow:
    """执行段首单脉冲终端位置修正，返回一个对比行。"""
    if FINE_SEGMENTS_PER_PERIOD % int(segments_per_period) != 0:
        raise ValueError(
            f"每周期段数须整除细网格 {FINE_SEGMENTS_PER_PERIOD}，当前 {segments_per_period}"
        )
    started = time.perf_counter()
    tracker_model = model if tracker_model is None else tracker_model
    period = float(nominal.period_tu)
    coarse_tu = segment_boundaries(float(config.periods), int(segments_per_period), period)
    et0 = float(frame.et0)
    coarse_ets = et0 + coarse_tu * frame.time_unit
    tolerance = 1e-7 * period
    nominal_states = nominal.relative(coarse_tu)
    cache = _FrameMatrixCache(frame)
    tracker = np.asarray(nominal.start_state_j2000, dtype=float).copy()
    metric_ets = target_grid.metric_ets
    tracker_metric = np.full((metric_ets.shape[0], 6), np.nan)
    filled = np.zeros(metric_ets.shape[0], dtype=bool)
    correction_cost = 0.0
    total_cost = 0.0
    phase_cost = {"approach": 0.0, "flyaround": 0.0, "departure": 0.0}
    stms: list[FloatArray] = []
    fine_ratio = FINE_SEGMENTS_PER_PERIOD // int(segments_per_period)
    n_coarse = coarse_tu.size - 1

    for index in range(n_coarse):
        fine_start = index * fine_ratio
        fine_end = (index + 1) * fine_ratio
        stm = compose_segment_stms(target_grid.fine_stms[fine_start:fine_end])
        stms.append(stm)
        start_et = float(coarse_ets[index])
        end_et = float(coarse_ets[index + 1])
        target_state = target_grid.fine_states[fine_start]
        relative = cache.from_j2000_matrix(start_et) @ (tracker - target_state)
        increment = _nominal_increment(
            nominal.times, nominal.dvs_synodic, float(coarse_tu[index]), tolerance
        )
        correction, _, _ = correction_increment(
            "position", stm, relative, nominal_states[index + 1], increment
        )
        combined = increment + correction
        total_cost += impulse_cost_m_s(combined, LU, TU)
        correction_value = impulse_cost_m_s(correction, LU, TU)
        correction_cost += correction_value
        t = float(coarse_tu[index])
        if t < nominal.times[1]:
            phase_cost["approach"] += correction_value
        elif t < nominal.times[2]:
            phase_cost["flyaround"] += correction_value
        else:
            phase_cost["departure"] += correction_value
        tracker[3:] += cache.to_j2000_matrix(start_et)[3:, 3:] @ combined
        _fill_metric_state(tracker_metric, filled, metric_ets, start_et, tracker)
        inner = metric_ets[(metric_ets > start_et) & (metric_ets < end_et)]
        if inner.size == 0:
            inner = np.array([end_et])
        result = tracker_model.propagate(
            tracker, (start_et, end_et), t_eval=inner, max_steps=int(max_steps)
        )
        states = np.asarray(result["states"], dtype=float)
        times = np.asarray(result["time"], dtype=float)
        for et_value, state in zip(times, states, strict=True):
            _fill_metric_state(tracker_metric, filled, metric_ets, float(et_value), state)
        tracker = states[-1].copy()

    terminal_et = float(coarse_ets[-1])
    _fill_metric_state(tracker_metric, filled, metric_ets, terminal_et, tracker)
    if not np.all(filled):
        raise RuntimeError(f"指标网格有 {int(np.count_nonzero(~filled))} 个历元未填充")

    terminal_relative = cache.from_j2000_matrix(terminal_et) @ (
        tracker - target_grid.fine_states[-1]
    )
    rotation = target_lvlh_rotation(target_grid.fine_states[-1], moon_states[-1])
    terminal_lvlh = np.concatenate(
        [
            rotation.T @ terminal_relative[:3] * LU,
            rotation.T @ terminal_relative[3:] * LU / TU * 1000.0,
        ]
    )
    nominal_terminal_lvlh = np.concatenate(
        [
            rotation.T @ nominal.terminal[:3] * LU,
            rotation.T @ nominal.terminal[3:] * LU / TU * 1000.0,
        ]
    )
    error = terminal_lvlh - nominal_terminal_lvlh
    terminal_distance = float(np.linalg.norm(terminal_relative[:3]) * LU)
    metrics = trajectory_metrics(
        tracker_metric,
        target_grid.metric_states,
        metric_ets,
        moon_states[:, :3],
        sun_states[:, :3],
        flyaround_start_et=et0 + nominal.times[1] * frame.time_unit,
        flyaround_end_et=et0 + nominal.times[2] * frame.time_unit,
        corridor_scan_deg=config.corridor_scan_deg,
        keep_out_km=config.keep_out_km,
        terminal_distance_km=terminal_distance,
    )
    return ComparisonRow(
        nominal=nominal.name,
        segments_per_period=int(segments_per_period),
        total_dv_m_s=float(total_cost),
        correction_dv_m_s=float(correction_cost),
        approach_correction_dv_m_s=float(phase_cost["approach"]),
        flyaround_correction_dv_m_s=float(phase_cost["flyaround"]),
        departure_correction_dv_m_s=float(phase_cost["departure"]),
        terminal_position_error_km=float(np.linalg.norm(error[:3])),
        terminal_velocity_error_m_s=float(np.linalg.norm(error[3:])),
        min_distance_km=metrics.min_distance_km,
        keep_out_violation_fraction=metrics.keep_out_violation_fraction,
        visibility_radial=metrics.visibility_radial,
        flyaround_visibility_radial=metrics.flyaround_visibility_radial,
        max_segment_stm_norm=float(max(np.linalg.norm(stm, 2) for stm in stms)),
        elapsed_s=time.perf_counter() - started,
    )


# ---------------------------------------------------------------------------
# 诊断：雅可比残差、力项子集、差分光压
# ---------------------------------------------------------------------------


def jacobian_residuals(
    frame: SynodicFrame,
    target_grid: Any,
    point_mass_model: Any,
    *,
    segments_per_period: int,
    period_tu: float,
    periods: float,
    max_steps: int = 200_000,
) -> dict[str, float]:
    """高保真段 STM 相对星历质点模型段 STM 的 Frobenius 残差。"""
    coarse_tu = segment_boundaries(float(periods), int(segments_per_period), float(period_tu))
    fine_ratio = FINE_SEGMENTS_PER_PERIOD // int(segments_per_period)
    et0 = float(frame.et0)
    cache = _FrameMatrixCache(frame)
    residuals: list[float] = []
    for index in range(coarse_tu.size - 1):
        fine_start = index * fine_ratio
        fine_end = (index + 1) * fine_ratio
        full = compose_segment_stms(target_grid.fine_stms[fine_start:fine_end])
        start_et = et0 + float(coarse_tu[index]) * float(frame.time_unit)
        end_et = et0 + float(coarse_tu[index + 1]) * float(frame.time_unit)
        state = np.asarray(target_grid.fine_states[fine_start], dtype=float)
        result = point_mass_model.propagate(
            state,
            (start_et, end_et),
            t_eval=[end_et],
            with_stm=True,
            max_steps=int(max_steps),
        )
        stm = np.asarray(result["stm"], dtype=float)[-1]
        point_mass = cache.from_j2000_matrix(end_et) @ stm @ cache.to_j2000_matrix(start_et)
        denominator = float(np.linalg.norm(point_mass))
        residuals.append(float(np.linalg.norm(full - point_mass) / denominator))
    values = np.asarray(residuals, dtype=float)
    return {
        "median_relative_frobenius": float(np.median(values)),
        "max_relative_frobenius": float(np.max(values)),
        "samples": int(values.size),
    }


def _full_model(spice: SPICEManager) -> Any:
    """全模型力。"""
    return build_reference_model(
        spice,
        earth_degree=10,
        moon_degree=10,
        srp_area=None,
        srp_mass=500.0,
        srp_cr=1.5,
        rtol=1e-12,
        atol=1e-12,
        max_step=3600.0,
    )


def _point_mass_model(spice: SPICEManager) -> Any:
    """星历质点模型。"""
    return _build_model(
        "point_mass",
        spice,
        earth_degree=0,
        moon_degree=0,
        max_step=3600.0,
    )


# ---------------------------------------------------------------------------
# 编排与产物
# ---------------------------------------------------------------------------


def _target_initial_state(
    nominal: str,
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    scales: PhysicalScales,
    seed_state: FloatArray | None,
    frame: SynodicFrame,
    *,
    kernel_path: str | os.PathLike[str] | None,
) -> FloatArray:
    """两种标称共用的目标初始 J2000 状态。"""
    if nominal == "b":
        return _states_from_z(
            _frame_at(long_term_b, torus, np.array([0.0]), kernel_path=kernel_path),
            np.zeros((1, 6)),
            scales,
            torus,
            long_term_b,
            kernel_path=kernel_path,
        )[0]
    assert seed_state is not None
    return frame.to_j2000(np.asarray(seed_state, dtype=float), float(frame.et0))


def run_comparison(
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    scales: PhysicalScales,
    config: MissionConfig,
    spice: SPICEManager,
    *,
    segments: Sequence[int] = DEFAULT_SEGMENTS,
    amplitude_km: float = DEFAULT_CR3BP_AMPLITUDE_KM,
    kernel_path: str | os.PathLike[str] | None = None,
    skip_diagnostics: bool = False,
) -> tuple[dict[str, Any], BNominalPlan]:
    """执行完整对比与原生产物。"""
    started = time.perf_counter()
    b_plan = build_b_nominal(long_term_b, torus, scales, config, spice, kernel_path=kernel_path)
    orbit, cr3bp_plan, _, cr3bp_design = build_cr3bp_baseline(
        config, amplitude_km=float(amplitude_km)
    )
    dynamics = CR3BPDynamics(earth_moon_system())
    synodic = SynodicJ2000System(dynamics.system, spice)
    frame = SynodicFrame.from_system(synodic, 0.0)
    full_model = _full_model(spice)

    cr3bp_nominal = _cr3bp_nominal_trajectory(
        dynamics,
        np.asarray(orbit.states[0], dtype=float),
        cr3bp_plan,
        frame,
        0.0,
        float(orbit.period),
    )
    b_nominal = _b_nominal_trajectory(b_plan, long_term_b, torus, kernel_path=kernel_path)

    cases: list[ComparisonRow] = []
    diagnostics: dict[str, Any] = {}
    for nominal in (cr3bp_nominal, b_nominal):
        if nominal.name == "cr3bp":
            period = float(orbit.period)
            seed_state = np.asarray(orbit.states[0], dtype=float)
        else:
            period = float(b_plan.period_tu)
            seed_state = None
        target_initial = _target_initial_state(
            nominal.name,
            long_term_b,
            torus,
            scales,
            seed_state,
            frame,
            kernel_path=kernel_path,
        )
        target_grid = build_target_grid(
            full_model,
            frame,
            target_initial,
            periods=config.periods,
            period_tu=period,
            samples_per_period=200,
        )
        moon_states = np.array(
            [
                np.asarray(spice.get_body_state("MOON", float(et), "J2000", "EARTH"), dtype=float)
                for et in target_grid.metric_ets
            ]
        )
        sun_states = np.array(
            [
                np.asarray(spice.get_body_state("SUN", float(et), "J2000", "EARTH"), dtype=float)
                for et in target_grid.metric_ets
            ]
        )
        for count in segments:
            cases.append(
                run_corrected_case(
                    full_model,
                    frame,
                    target_grid,
                    nominal,
                    config,
                    moon_states,
                    sun_states,
                    segments_per_period=int(count),
                )
            )
        if nominal.name == "b" and not skip_diagnostics:
            point_mass = _point_mass_model(spice)
            diagnostics["jacobian"] = jacobian_residuals(
                frame,
                target_grid,
                point_mass,
                segments_per_period=int(segments[0]),
                period_tu=period,
                periods=config.periods,
            )
            subset_rows: dict[str, Any] = {}
            for subset in ("point_mass", "earth_non_spherical", "moon_non_spherical"):
                subset_model = _build_model(
                    subset,
                    spice,
                    earth_degree=10,
                    moon_degree=10,
                    max_step=3600.0,
                )
                subset_rows[subset] = asdict(
                    run_corrected_case(
                        full_model,
                        frame,
                        target_grid,
                        nominal,
                        config,
                        moon_states,
                        sun_states,
                        segments_per_period=int(segments[0]),
                        tracker_model=subset_model,
                    )
                )
            diagnostics["force_subsets"] = subset_rows
            srp_rows: dict[str, Any] = {}
            for label, tracker_cr in (("cr_1_5", 1.5), ("cr_2_0", 2.0)):
                srp_model = build_reference_model(
                    spice,
                    earth_degree=10,
                    moon_degree=10,
                    srp_area=5.0,
                    srp_mass=500.0,
                    srp_cr=tracker_cr,
                    rtol=1e-12,
                    atol=1e-12,
                    max_step=3600.0,
                )
                srp_rows[label] = asdict(
                    run_corrected_case(
                        full_model,
                        frame,
                        target_grid,
                        nominal,
                        config,
                        moon_states,
                        sun_states,
                        segments_per_period=int(segments[0]),
                        tracker_model=srp_model,
                    )
                )
            diagnostics["differential_srp"] = {
                "target_srp": None,
                "tracker_area_m2": 5.0,
                "tracker_mass_kg": 500.0,
                "rows": srp_rows,
            }
        if nominal.name == "b":
            diagnostics["b_target_initial_j2000"] = target_initial.tolist()
        else:
            diagnostics["cr3bp_target_initial_j2000"] = target_initial.tolist()

    elapsed = time.perf_counter() - started
    covered = sorted({row.segments_per_period for row in cases})
    requested = sorted({int(value) for value in segments})
    jacobian = diagnostics.get("jacobian", {})
    frame_t1 = _frame_at(long_term_b, torus, np.array([b_plan.t1]), kernel_path=kernel_path)
    insertion_state = _states_from_z(
        frame_t1,
        b_plan.z_post[1][None, :],
        scales,
        torus,
        long_term_b,
        kernel_path=kernel_path,
    )[0]
    insertion = state_to_params(
        long_term_b,
        torus,
        scales,
        float(b_plan.t1),
        insertion_state,
        mode="matched",
        kernel_path=kernel_path,
    )
    acceptance = [
        {
            "name": "cr3bp_baseline",
            "passed": bool(
                orbit.period is not None
                and np.all(np.isfinite(cr3bp_plan.dvs_synodic))
                and float(np.sum(cr3bp_plan.phase_dv_m_s)) > 0.0
                and 1.0 < float(orbit.period) * TU / 86400.0 < 30.0
            ),
            "detail": "46,000 km DRO 周期在 1 到 30 天之间，脉冲有限且总量为正",
        },
        {
            "name": "b_p1_zero",
            "passed": bool(
                abs(float(insertion.p1)) < 1e-10 and float(insertion.q1_residual) < 1e-10
            ),
            "detail": ("把绕飞插入的物理状态送回六参数匹配变换，p1 与 q1 残差均小于 1e-10"),
        },
        {
            "name": "segments_covered",
            "passed": bool(
                covered == requested
                and len(cases) == 2 * len(requested)
                and all(
                    np.isfinite(row.total_dv_m_s)
                    and np.isfinite(row.terminal_position_error_km)
                    and 0.0 <= row.keep_out_violation_fraction <= 1.0
                    for row in cases
                )
            ),
            "detail": "请求段数各有两个标称的结果，且速度增量、终端误差与违约比例有限",
        },
        {
            "name": "diagnostics_present",
            "passed": bool(
                not skip_diagnostics
                and len(diagnostics.get("force_subsets", {})) == 3
                and len(diagnostics.get("differential_srp", {}).get("rows", {})) == 2
            ),
            "detail": "力项子集三项与差分光压两档均已运行并写入结果",
        },
        {
            "name": "jacobian_order",
            "passed": bool(jacobian)
            and float(jacobian.get("median_relative_frobenius", math.inf)) <= 1e-7,
            "detail": "高保真段 STM 相对星历质点模型的中位相对残差不超过 1e-7",
        },
    ]
    payload = {
        "schema": "e2m2e.s46m_proximity_comparison/1",
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "epoch": DEFAULT_EPOCH,
        "config": asdict(config),
        "force_model": {
            "earth_degree": 10,
            "moon_degree": 10,
            "earth_tide": True,
            "moon_tide": True,
            "third_bodies": ["SUN", "VENUS", "JUPITER"],
            "srp": None,
            "max_step_s": 3600.0,
            "rtol": 1e-12,
            "atol": 1e-12,
            "note": (
                "主对比模型不含光压，光压作为独立诊断。"
                "STM 在阴影边界不光滑，跨边界传播会失败（#984）。"
            ),
        },
        "cr3bp_baseline": {
            "amplitude_km": float(amplitude_km),
            "period_tu": float(orbit.period),
            "period_days": float(orbit.period) * TU / 86400.0,
            "open_loop_dv_m_s": float(np.sum(cr3bp_plan.phase_dv_m_s[:3])),
            "phase_dv_m_s": [float(v) for v in cr3bp_plan.phase_dv_m_s],
            "floquet": {
                "pair_angles_deg": [float(v) for v in cr3bp_design.pair_angles_deg],
                "inplane_alpha_rad": float(cr3bp_design.inplane_pair.alpha),
                "normal_alpha_rad": float(cr3bp_design.normal_pair.alpha),
                "inplane_amplitude": float(cr3bp_design.amplitude_in),
                "normal_amplitude": float(cr3bp_design.amplitude_out),
                "inplane_eigenvalue": [
                    float(cr3bp_design.inplane_pair.eigenvalue.real),
                    float(cr3bp_design.inplane_pair.eigenvalue.imag),
                ],
                "normal_eigenvalue": [
                    float(cr3bp_design.normal_pair.eigenvalue.real),
                    float(cr3bp_design.normal_pair.eigenvalue.imag),
                ],
            },
        },
        "b_nominal": {
            "period_tu": float(b_plan.period_tu),
            "period_days": float(b_plan.period_tu) * TU / 86400.0,
            "phase_in_rad": float(b_plan.phase_in),
            "phase_out_rad": float(b_plan.phase_out),
            "amplitude_in": float(b_plan.amplitude_in),
            "amplitude_out": float(b_plan.amplitude_out),
            "open_loop_dv_m_s": float(b_plan.open_loop_dv_m_s),
            "condition": [float(v) for v in b_plan.condition],
            "p1_residual": float(abs(insertion.p1)),
            "q1_residual": float(insertion.q1_residual),
            "phase_scan": list(b_plan.phase_scan),
        },
        "cases": [asdict(row) for row in cases],
        "acceptance": acceptance,
        "diagnostics": diagnostics,
        "elapsed_s": float(elapsed),
    }
    return payload, b_plan


def write_products(
    payload: dict[str, Any],
    plan: BNominalPlan,
    out_dir: str | os.PathLike[str],
    *,
    b_manifest: str | os.PathLike[str],
    torus_manifest: str | os.PathLike[str],
    six_manifest: str | os.PathLike[str],
    command: Sequence[str],
) -> Path:
    """写出 npz 与 manifest，返回 manifest 路径。"""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    product = out / "s46m_proximity_comparison.npz"
    np.savez_compressed(
        product,
        times=plan.times,
        dvs_synodic=plan.dvs_synodic,
        z_nodes=plan.z_nodes,
        z_post=plan.z_post,
        terminal_relative_synodic=plan.terminal_relative_synodic,
    )
    manifest = {
        **payload,
        "input": {
            "long_term_b": _input_entry(Path(b_manifest), "long_term_b.npz"),
            "torus": _input_entry(Path(torus_manifest), "torus.npz"),
            "six_parameter": _input_entry(Path(six_manifest), "six_parameter.npz"),
        },
        "command": list(command),
        "files": [_file_entry(product)],
    }
    manifest_path = out / "manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return manifest_path


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="S46m 抵近观测对比算例（#1001）。")
    parser.add_argument("--run", action="store_true", help="执行完整对比")
    parser.add_argument("--b", required=True, help="长期 B 的 manifest.json")
    parser.add_argument("--torus", required=True, help="环面表示的 manifest.json")
    parser.add_argument("--six", required=True, help="六参数表征的 manifest.json")
    parser.add_argument("--output", required=True, help="产物目录")
    parser.add_argument(
        "--segments",
        default=",".join(str(value) for value in DEFAULT_SEGMENTS),
        help="逗号分隔的每周期段数",
    )
    parser.add_argument("--phase-points", type=int, default=DEFAULT_PHASE_POINTS)
    parser.add_argument(
        "--periods", type=float, default=DEFAULT_PERIODS, help="观测窗口，单位频闪周期"
    )
    parser.add_argument("--cr3bp-amplitude-km", type=float, default=DEFAULT_CR3BP_AMPLITUDE_KM)
    parser.add_argument("--skip-diagnostics", action="store_true", help="跳过力项与光压诊断")
    args = parser.parse_args(argv)
    if not args.run:
        parser.error("当前只有 --run 一项功能。")
    segments = tuple(int(value) for value in args.segments.split(",") if value)
    if not segments:
        parser.error("段数不能为空")
    if any(FINE_SEGMENTS_PER_PERIOD % value != 0 for value in segments):
        parser.error(f"段数须整除细网格 {FINE_SEGMENTS_PER_PERIOD}")

    long_term_b = load_b_products(args.b)
    torus = load_torus_products(args.torus)
    scales, _ = load_six_products(args.six)
    config = MissionConfig(periods=args.periods, phase_points=args.phase_points)
    config.validate()
    spice = SPICEManager()
    load_design_kernels(spice)
    kernel_path = os.environ.get("SPICE_KERNEL_DIR")
    kernel = None if kernel_path is None else Path(kernel_path) / "de430.bsp"
    payload, b_plan = run_comparison(
        long_term_b,
        torus,
        scales,
        config,
        spice,
        segments=segments,
        amplitude_km=args.cr3bp_amplitude_km,
        kernel_path=kernel,
        skip_diagnostics=args.skip_diagnostics,
    )
    manifest = write_products(
        payload,
        b_plan,
        args.output,
        b_manifest=args.b,
        torus_manifest=args.torus,
        six_manifest=args.six,
        command=[sys.executable, *sys.argv],
    )
    print(
        json.dumps(
            {"manifest": str(manifest), "elapsed_s": payload["elapsed_s"]},
            ensure_ascii=False,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
