#!/usr/bin/env python
"""标定高保真相对 STM 的线性有效域（#956）。

研究对象是 #954 的高保真参考轨迹邻域。参考轨迹取 CR3BP 拟 DRO 种子在
地心 J2000 全模型下的开环传播，不要求一周期闭合（#954 决定 A）。在参考
轨迹初始点沿目标 LVLH 的径向、面内沿轨或法向放置追踪器，初速度与目标
相同，即 J2000 相对速度为零。把双轨迹积分的会合系相对状态
``rho_synodic`` 与相对 STM 外推 ``rho_synodic_linear`` 按分离量和弧长
逐点比较。

误差定义
--------

位置误差与速度误差都取相对值：

    e_r = ||r_lin - r_nonlin|| / max(||r_nonlin||, ||r_initial||)
    e_v = ||v_lin - v_nonlin|| / max(||v_nonlin||, ||v_initial||)

分母优先用同一历元非线性相对状态的范数。非线性轨迹接近目标时该范数
可能变小，此时改用初始相对状态范数，避免比值失真。初始分离量为零且
分母仍为零时记为空值并注明，不做除法。位置与速度统一换算到 km 与
km/s 后计算。

阈值边界
--------

给定分离量网格与误差，阈值边界取误差不超过阈值的最大分离量。误差通常
随分离量单调增大，边界落在两个相邻网格点之间时，在 log10 分离量与
log10 误差上做线性插值。所有网格点都超阈值时报告边界小于最小分离量，
所有网格点都在阈值内时报告边界不小于最大分离量，不把网格上限当成真实
边界。弧长边界同理，在 log10 周期上插值。

数值下限
--------

STM 路径与状态传播路径使用同一积分器但不同右端维度，两条路径的终值差
构成数值下限。脚本对每个弧长额外传播一次不带 STM 的目标迹，记录它与
STM 路径目标终值的位置差与速度差。绝对误差低于三倍数值下限的格点标记
为数值下限主导，提示该格点的相对误差不能全部归因于线性化。

用法
----

    .venv/bin/python scripts/research/linear_validity_domain.py \\
        --output /tmp/linear_validity.md

默认历元 2026-01-01T00:00:00 UTC，方向为径向与面内沿轨，分离量 0.1、1、
10、100、1000 km，弧长 0.1、1、10 个频闪周期。默认力模型为 EGM96 地球
10 阶、GRGM900C 月球 10 阶、地球与月球固体潮、太阳与金星木星第三体、
炮弹光压与圆锥阴影，传播容差 1e-12。全模型计算量很大，调试时可降低
``--moon-degree``、关闭光压、减少方向或缩小网格。``--per-case-stm`` 让每个
格点重新传播目标 STM 与追踪器状态，按相对 STM 定义计算相对状态，用于
核对复用目标 STM 的快速路径。
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np
import numpy.typing as npt

try:
    from .high_fidelity_reference import (
        DEFAULT_EPOCHS,
        _period_scaling,
        build_quasi_dro_seed,
        build_reference_model,
    )
    from .high_fidelity_relative import (
        SynodicFrame,
        build_force_model,
        propagate_relative_stm,
        target_lvlh_rotation,
    )
except ImportError:  # 直接按脚本路径运行
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    from research.high_fidelity_reference import (  # type: ignore[no-redef]
        DEFAULT_EPOCHS,
        _period_scaling,
        build_quasi_dro_seed,
        build_reference_model,
    )
    from research.high_fidelity_relative import (  # type: ignore[no-redef]
        SynodicFrame,
        build_force_model,
        propagate_relative_stm,
        target_lvlh_rotation,
    )

from e2m2e.algorithm.coordinate.synodic_j2000 import SynodicJ2000System
from e2m2e.algorithm.design.design_orbit import default_kernel_dir, load_design_kernels
from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.data.kernels.manager import SPICEManager

__all__ = [
    "CaseResult",
    "ThresholdBoundary",
    "boundary_table",
    "build_study_model",
    "direction_offset_j2000",
    "error_matrix",
    "relative_state_error",
    "threshold_boundary",
]

FloatArray = npt.NDArray[np.floating]

DEFAULT_EPOCH = DEFAULT_EPOCHS[0]
DEFAULT_SEPARATIONS_KM = (0.1, 1.0, 10.0, 100.0, 1000.0)
DEFAULT_PERIODS = (0.1, 1.0, 10.0)
DEFAULT_DIRECTIONS = ("radial", "along_track")
DEFAULT_THRESHOLDS = (0.01, 0.05, 0.10)
DEFAULT_EARTH_DEGREE = 10
DEFAULT_MOON_DEGREE = 10
DEFAULT_RTOL = 1e-12
DEFAULT_ATOL = 1e-12
DEFAULT_MAX_STEP = 1800.0
DEFAULT_MAX_STEPS = 500_000
DEFAULT_SRP_AREA = 5.0
DEFAULT_SRP_MASS = 500.0
DEFAULT_SRP_CR = 1.5

#: 绝对误差低于该倍数的数值下限时，标记为数值下限主导。
FLOOR_DOMINANCE_FACTOR = 3.0

#: 方向名到目标 LVLH 旋转矩阵列索引的映射。
_DIRECTION_COLUMNS = {"radial": 0, "along_track": 1, "normal": 2}


@dataclass(frozen=True)
class CaseResult:
    """一个分离量与弧长组合的线性化误差。

    Attributes:
        direction: 目标 LVLH 方向名。
        separation_km: 初始分离量，单位 km。
        periods: 弧长，单位频闪周期。
        arc_seconds: 弧长对应的 SPICE ET 秒数。
        status: ``ok`` 或 ``failed``。
        message: 失败说明正常时为空字符串。
        position_error: 位置相对误差，分母计算失败时为 ``None``。
        velocity_error: 速度相对误差，分母计算失败时为 ``None``。
        position_denominator_km: 位置误差实际使用的分母，单位 km。
        velocity_denominator_km_s: 速度误差实际使用的分母，单位 km/s。
        denominator_floor_used: 是否用初始相对状态范数替代了终值范数。
        absolute_position_error_km: 线性与非线性位置差的范数，单位 km。
        absolute_velocity_error_km_s: 线性与非线性速度差的范数，单位 km/s。
        nonlinear_position_km: 非线性相对位置范数，单位 km。
        nonlinear_velocity_km_s: 非线性相对速度范数，单位 km/s。
        floor_position_km: 该弧长的数值位置下限，单位 km。
        floor_velocity_km_s: 该弧长的数值速度下限，单位 km/s。
        floor_dominated: 绝对误差是否低于三倍数值下限。
        elapsed_s: 该格点耗时，单位 s。
    """

    direction: str
    separation_km: float
    periods: float
    arc_seconds: float
    status: str
    message: str
    position_error: float | None
    velocity_error: float | None
    position_denominator_km: float
    velocity_denominator_km_s: float
    denominator_floor_used: bool
    absolute_position_error_km: float
    absolute_velocity_error_km_s: float
    nonlinear_position_km: float
    nonlinear_velocity_km_s: float
    floor_position_km: float
    floor_velocity_km_s: float
    floor_dominated: bool
    elapsed_s: float


@dataclass(frozen=True)
class ThresholdBoundary:
    """误差不超过阈值的最大网格值。

    Attributes:
        value: 边界值。``status`` 为 ``below_grid`` 或 ``no_data`` 时为 ``None``。
        status: ``ok`` 表示在网格内插值，``below_grid`` 表示小于最小网格值，
            ``above_grid`` 表示不小于最大网格值，``no_data`` 表示没有有效误差。
        lower: 边界下方最近的网格值，无数据时为 ``None``。
        upper: 边界上方最近的网格值，无数据时为 ``None``。
        non_monotonic: 首次越界后又出现不超过阈值的格点。边界仍取首次
            越界点，但调用方应提示误差序列非单调。
    """

    value: float | None
    status: str
    lower: float | None = None
    upper: float | None = None
    non_monotonic: bool = False


@dataclass(frozen=True)
class _ArcContext:
    """一个弧长上复用的目标传播结果。"""

    periods: float
    et_end: float
    arc_seconds: float
    target_end_j2000: FloatArray
    stm_synodic: FloatArray
    incoming: FloatArray
    outgoing: FloatArray
    length_scale_km: float
    velocity_scale_km_s: float
    initial_length_scale_km: float
    initial_velocity_scale_km_s: float
    floor_position_km: float
    floor_velocity_km_s: float


def direction_offset_j2000(
    rotation: npt.ArrayLike,
    direction: str,
    separation_km: float,
) -> FloatArray:
    """构造目标 LVLH 方向上的 J2000 相对状态。

    追踪器速度与目标相同，因此相对速度为零。旋转矩阵的列为
    ``[R, T, N]``，径向取第 0 列，面内沿轨取第 1 列，法向取第 2 列。

    Args:
        rotation: 目标 LVLH 旋转矩阵，形状 ``(3, 3)``。
        direction: ``radial``、``along_track`` 或 ``normal``。
        separation_km: 分离量，单位 km。

    Returns:
        J2000 相对状态 ``[dr, 0]``，形状 ``(6,)``。

    Raises:
        ValueError: 方向名未知，旋转矩阵形状不对，或分离量为负。
    """
    rotation = np.asarray(rotation, dtype=float)
    if rotation.shape != (3, 3):
        raise ValueError("rotation 形状须为 (3, 3)")
    if direction not in _DIRECTION_COLUMNS:
        raise ValueError(f"未知方向 {direction!r}，可选 {sorted(_DIRECTION_COLUMNS)}")
    if separation_km < 0.0:
        raise ValueError("separation_km 不能为负")
    unit = rotation[:, _DIRECTION_COLUMNS[direction]]
    offset = np.zeros(6)
    offset[:3] = float(separation_km) * unit
    return offset


def relative_state_error(
    linear: npt.ArrayLike,
    nonlinear: npt.ArrayLike,
    initial: npt.ArrayLike,
) -> tuple[float | None, float | None, float, float, bool]:
    """计算位置与速度的相对误差。

    分母取同一历元非线性状态范数与初始状态范数中的较大者。两者都为零时
    返回 ``None``，表示该分量没有可用的归一化尺度。

    Args:
        linear: 线性外推的相对状态 ``[dr, dv]``，位置 km，速度 km/s。
        nonlinear: 双轨迹积分的相对状态 ``[dr, dv]``，位置 km，速度 km/s。
        initial: 初始相对状态 ``[dr, dv]``，位置 km，速度 km/s。

    Returns:
        ``(position_error, velocity_error, position_denominator,
        velocity_denominator, floor_used)``。``floor_used`` 表示至少一个
        分量用初始范数替代了终值范数。

    Raises:
        ValueError: 任一状态形状不是 ``(6,)``。
    """
    linear = np.asarray(linear, dtype=float)
    nonlinear = np.asarray(nonlinear, dtype=float)
    initial = np.asarray(initial, dtype=float)
    for name, value in (("linear", linear), ("nonlinear", nonlinear), ("initial", initial)):
        if value.shape != (6,):
            raise ValueError(f"{name} 形状须为 (6,), 得到 {value.shape}")

    absolute = linear - nonlinear
    position_denominator = max(
        float(np.linalg.norm(nonlinear[:3])),
        float(np.linalg.norm(initial[:3])),
    )
    velocity_denominator = max(
        float(np.linalg.norm(nonlinear[3:])),
        float(np.linalg.norm(initial[3:])),
    )
    floor_used = bool(
        np.linalg.norm(nonlinear[:3]) < np.linalg.norm(initial[:3])
        or np.linalg.norm(nonlinear[3:]) < np.linalg.norm(initial[3:])
    )
    position_error = (
        float(np.linalg.norm(absolute[:3])) / position_denominator
        if position_denominator > 0.0
        else None
    )
    velocity_error = (
        float(np.linalg.norm(absolute[3:])) / velocity_denominator
        if velocity_denominator > 0.0
        else None
    )
    return position_error, velocity_error, position_denominator, velocity_denominator, floor_used


def threshold_boundary(
    grid: npt.ArrayLike,
    errors: npt.ArrayLike,
    threshold: float,
) -> ThresholdBoundary:
    """求误差不超过阈值的最大网格值。

    网格须单调递增。有效误差为有限正数，``nan``、``inf`` 与 ``None`` 视为
    无数据。边界取从最小网格值开始连续满足阈值的最后一点与首次越界点。
    所有有效误差都在阈值内时返回最大网格值并标记 ``above_grid``，首个
    有效点就超阈值时返回 ``below_grid``。首次越界后又出现不超过阈值的
    格点时，边界仍取首次越界点，并把 ``non_monotonic`` 置真。边界落在
    两个网格点之间时，在 log10 网格值与 log10 误差上做线性插值，误差为零
    时直接取下方网格值。

    Args:
        grid: 单调递增的网格值。
        errors: 与网格等长的误差，允许 ``nan``。
        threshold: 阈值，须为正数。

    Returns:
        :class:`ThresholdBoundary`。

    Raises:
        ValueError: 阈值非正，或网格与误差长度不一致。
    """
    if threshold <= 0.0:
        raise ValueError("threshold 须为正数")
    grid_values = np.asarray(grid, dtype=float)
    error_values = np.asarray(errors, dtype=float)
    if grid_values.shape != error_values.shape:
        raise ValueError("grid 与 errors 长度须一致")
    if grid_values.ndim != 1:
        raise ValueError("grid 须为一维")
    valid = np.isfinite(error_values) & (error_values >= 0.0)
    if not np.any(valid):
        return ThresholdBoundary(value=None, status="no_data")

    indices = np.flatnonzero(valid)
    crossings = indices[error_values[indices] > threshold]
    if crossings.size == 0:
        last = int(indices[-1])
        return ThresholdBoundary(
            value=float(grid_values[last]),
            status="above_grid",
            lower=float(grid_values[last]),
        )
    first_above = int(crossings[0])
    non_monotonic = bool(np.any(error_values[indices[indices > first_above]] <= threshold))
    previous = indices[indices < first_above]
    if previous.size == 0:
        return ThresholdBoundary(
            value=None,
            status="below_grid",
            upper=float(grid_values[first_above]),
            non_monotonic=non_monotonic,
        )
    last_below = int(previous[-1])
    grid_low = float(grid_values[last_below])
    grid_high = float(grid_values[first_above])
    error_low = float(error_values[last_below])
    error_high = float(error_values[first_above])
    if error_low <= 0.0 or error_high <= error_low or grid_low <= 0.0 or grid_high <= 0.0:
        value = grid_low
    else:
        fraction = (math.log10(threshold) - math.log10(error_low)) / (
            math.log10(error_high) - math.log10(error_low)
        )
        fraction = min(1.0, max(0.0, fraction))
        value = float(
            10.0
            ** (math.log10(grid_low) + fraction * (math.log10(grid_high) - math.log10(grid_low)))
        )
    return ThresholdBoundary(
        value=value,
        status="ok",
        lower=grid_low,
        upper=grid_high,
        non_monotonic=non_monotonic,
    )


def build_study_model(
    spice: SPICEManager,
    *,
    earth_degree: int = DEFAULT_EARTH_DEGREE,
    moon_degree: int = DEFAULT_MOON_DEGREE,
    srp_area: float | None = DEFAULT_SRP_AREA,
    srp_mass: float = DEFAULT_SRP_MASS,
    srp_cr: float = DEFAULT_SRP_CR,
    rtol: float = DEFAULT_RTOL,
    atol: float = DEFAULT_ATOL,
    max_step: float = DEFAULT_MAX_STEP,
) -> Any:
    """按阶次选择全模型或质点星历模型。

    两个阶次都为零时返回 ``build_force_model`` 的质点星历模型，不启用
    固体潮与球谐重力。否则返回 ``build_reference_model`` 的全模型。

    Args:
        spice: 已加载行星历内核的 SPICE 管理器。
        earth_degree: 地球球谐阶次，零表示点质量。
        moon_degree: 月球球谐阶次，零表示第三体引力。
        srp_area: 光压迎风截面积，``None`` 表示关闭光压。
        srp_mass: 光压模型质量，单位 kg。
        srp_cr: 光压反射系数。
        rtol: 传播相对容差。
        atol: 传播绝对容差。
        max_step: 最大积分步长，单位 s。

    Returns:
        配置好容差与力项的 ``ForceModel``。

    Raises:
        ValueError: 只有一个阶次为零，无法混合质点与球谐模型。
    """
    if (earth_degree == 0) != (moon_degree == 0):
        raise ValueError("earth_degree 与 moon_degree 须同时为零或同时不小于 2")
    if earth_degree == 0:
        return build_force_model(
            spice,
            earth_degree=0,
            moon_degree=0,
            srp_area=srp_area,
            srp_mass=srp_mass,
            srp_cr=srp_cr,
            rtol=rtol,
            atol=atol,
            max_step=max_step,
        )
    if earth_degree < 2 or moon_degree < 2:
        raise ValueError("球谐模型阶次须不小于 2")
    return build_reference_model(
        spice,
        earth_degree=earth_degree,
        moon_degree=moon_degree,
        srp_area=srp_area,
        srp_mass=srp_mass,
        srp_cr=srp_cr,
        rtol=rtol,
        atol=atol,
        max_step=max_step,
    )


def _to_physical(rho_synodic: npt.ArrayLike, frame: SynodicFrame, et: float) -> FloatArray:
    """把会合系相对状态换算到 km 与 km/s。"""
    rho = np.asarray(rho_synodic, dtype=float)
    length = frame.characteristic_length(et)
    velocity = frame.velocity_unit(et)
    physical = np.empty(6)
    physical[:3] = rho[:3] * length
    physical[3:] = rho[3:] * velocity
    return physical


def _propagate_state(
    model: Any,
    state: FloatArray,
    t_span: tuple[float, float],
    *,
    max_steps: int,
) -> FloatArray:
    """用配置的最大步长传播纯状态，返回终点状态。

    ``ForceModel.propagate`` 的 6D 编译路径用 ``initial_step`` 控制步长上限，
    ``max_step`` 只对 STM 与 IAS15 路径生效。这里显式传入，保证纯状态
    路径与 STM 路径的步长控制一致。
    """
    result = model.propagate(
        state,
        t_span,
        t_eval=[float(t_span[1])],
        initial_step=model.max_step,
        max_steps=max_steps,
    )
    return np.asarray(result["states"], dtype=float)[-1]


def _build_arc_context(
    model: Any,
    frame: SynodicFrame,
    target_j2000: FloatArray,
    et0: float,
    periods: float,
    period_tu: float,
    *,
    max_steps: int,
) -> _ArcContext:
    """传播目标 STM 与目标状态，构造一个弧长的复用上下文。"""
    et_end = float(et0 + period_tu * periods * frame.time_unit)
    stm = propagate_relative_stm(
        model,
        frame,
        target_j2000,
        (et0, et_end),
        t_eval=[et_end],
        max_steps=max_steps,
    )
    target_only = _propagate_state(model, target_j2000, (et0, et_end), max_steps=max_steps)
    target_end = stm.target_j2000[-1]
    floor = target_end - target_only
    return _ArcContext(
        periods=float(periods),
        et_end=et_end,
        arc_seconds=et_end - float(et0),
        target_end_j2000=target_end,
        stm_synodic=stm.stm_synodic[-1],
        incoming=frame.from_j2000_matrix(et0),
        outgoing=frame.from_j2000_matrix(et_end),
        length_scale_km=frame.characteristic_length(et_end),
        velocity_scale_km_s=frame.velocity_unit(et_end),
        initial_length_scale_km=frame.characteristic_length(et0),
        initial_velocity_scale_km_s=frame.velocity_unit(et0),
        floor_position_km=float(np.linalg.norm(floor[:3])),
        floor_velocity_km_s=float(np.linalg.norm(floor[3:])),
    )


def _case_from_stm(
    model: Any,
    frame: SynodicFrame,
    target_j2000: FloatArray,
    et0: float,
    arc: _ArcContext,
    offset_j2000: FloatArray,
    *,
    direction: str,
    separation_km: float,
    max_steps: int,
) -> CaseResult:
    """用一个弧长的复用目标 STM 计算格点误差。"""
    started = time.perf_counter()
    tracker_j2000 = target_j2000 + offset_j2000
    tracker_end = _propagate_state(model, tracker_j2000, (et0, arc.et_end), max_steps=max_steps)
    rho_initial_synodic = arc.incoming @ offset_j2000
    rho_initial = _to_physical(rho_initial_synodic, frame, et0)
    rho_nonlinear_synodic = arc.outgoing @ (tracker_end - arc.target_end_j2000)
    rho_linear_synodic = arc.stm_synodic @ rho_initial_synodic
    rho_nonlinear = _to_physical(rho_nonlinear_synodic, frame, arc.et_end)
    rho_linear = _to_physical(rho_linear_synodic, frame, arc.et_end)
    return _make_case_result(
        direction=direction,
        separation_km=separation_km,
        arc=arc,
        rho_linear=rho_linear,
        rho_nonlinear=rho_nonlinear,
        rho_initial=rho_initial,
        started=started,
    )


def _case_from_trajectory(
    model: Any,
    frame: SynodicFrame,
    target_j2000: FloatArray,
    et0: float,
    arc: _ArcContext,
    offset_j2000: FloatArray,
    *,
    direction: str,
    separation_km: float,
    max_steps: int,
) -> CaseResult:
    """每个格点重新传播目标 STM，并与追踪器纯状态路径比较。"""
    started = time.perf_counter()
    target_stm = propagate_relative_stm(
        model,
        frame,
        target_j2000,
        (et0, arc.et_end),
        t_eval=[arc.et_end],
        max_steps=max_steps,
    )
    tracker_end = _propagate_state(
        model, target_j2000 + offset_j2000, (et0, arc.et_end), max_steps=max_steps
    )
    rho_initial_synodic = frame.from_j2000_matrix(et0) @ offset_j2000
    rho_initial = _to_physical(rho_initial_synodic, frame, et0)
    rho_nonlinear_synodic = frame.from_j2000_matrix(arc.et_end) @ (
        tracker_end - target_stm.target_j2000[-1]
    )
    rho_linear_synodic = target_stm.stm_synodic[-1] @ rho_initial_synodic
    rho_linear = _to_physical(rho_linear_synodic, frame, arc.et_end)
    rho_nonlinear = _to_physical(rho_nonlinear_synodic, frame, arc.et_end)
    return _make_case_result(
        direction=direction,
        separation_km=separation_km,
        arc=arc,
        rho_linear=rho_linear,
        rho_nonlinear=rho_nonlinear,
        rho_initial=rho_initial,
        started=started,
    )


def _make_case_result(
    *,
    direction: str,
    separation_km: float,
    arc: _ArcContext,
    rho_linear: FloatArray,
    rho_nonlinear: FloatArray,
    rho_initial: FloatArray,
    started: float,
) -> CaseResult:
    """把误差与数值下限整理成结果。"""
    position_error, velocity_error, pos_denom, vel_denom, floor_used = relative_state_error(
        rho_linear,
        rho_nonlinear,
        rho_initial,
    )
    absolute_position = float(np.linalg.norm(rho_linear[:3] - rho_nonlinear[:3]))
    absolute_velocity = float(np.linalg.norm(rho_linear[3:] - rho_nonlinear[3:]))
    floor_dominated = bool(
        absolute_position <= FLOOR_DOMINANCE_FACTOR * arc.floor_position_km
        and absolute_velocity <= FLOOR_DOMINANCE_FACTOR * arc.floor_velocity_km_s
    )
    return CaseResult(
        direction=direction,
        separation_km=float(separation_km),
        periods=arc.periods,
        arc_seconds=arc.arc_seconds,
        status="ok",
        message="",
        position_error=position_error,
        velocity_error=velocity_error,
        position_denominator_km=pos_denom,
        velocity_denominator_km_s=vel_denom,
        denominator_floor_used=floor_used,
        absolute_position_error_km=absolute_position,
        absolute_velocity_error_km_s=absolute_velocity,
        nonlinear_position_km=float(np.linalg.norm(rho_nonlinear[:3])),
        nonlinear_velocity_km_s=float(np.linalg.norm(rho_nonlinear[3:])),
        floor_position_km=arc.floor_position_km,
        floor_velocity_km_s=arc.floor_velocity_km_s,
        floor_dominated=floor_dominated,
        elapsed_s=time.perf_counter() - started,
    )


def _failed_case(
    *,
    direction: str,
    separation_km: float,
    arc: _ArcContext,
    error: Exception,
    started: float,
) -> CaseResult:
    """把积分失败原样记录为结果，不填数值。"""
    return CaseResult(
        direction=direction,
        separation_km=float(separation_km),
        periods=arc.periods,
        arc_seconds=arc.arc_seconds,
        status="failed",
        message=f"{type(error).__name__}: {error}",
        position_error=None,
        velocity_error=None,
        position_denominator_km=float("nan"),
        velocity_denominator_km_s=float("nan"),
        denominator_floor_used=False,
        absolute_position_error_km=float("nan"),
        absolute_velocity_error_km_s=float("nan"),
        nonlinear_position_km=float("nan"),
        nonlinear_velocity_km_s=float("nan"),
        floor_position_km=arc.floor_position_km,
        floor_velocity_km_s=arc.floor_velocity_km_s,
        floor_dominated=False,
        elapsed_s=time.perf_counter() - started,
    )


def error_matrix(
    cases: list[CaseResult],
    direction: str,
    quantity: str,
    separations_km: tuple[float, ...],
    periods: tuple[float, ...],
) -> FloatArray:
    """按分离量与弧长把误差排成矩阵，缺失值填 ``nan``。

    Args:
        cases: 全部格点结果。
        direction: 方向名。
        quantity: ``position`` 或 ``velocity``。
        separations_km: 分离量网格，升序。
        periods: 弧长网格，升序。

    Returns:
        形状 ``(len(separations_km), len(periods))`` 的矩阵。

    Raises:
        ValueError: 误差量名未知。
    """
    if quantity == "position":
        attribute = "position_error"
    elif quantity == "velocity":
        attribute = "velocity_error"
    else:
        raise ValueError(f"未知误差量 {quantity!r}")
    matrix = np.full((len(separations_km), len(periods)), np.nan)
    for case in cases:
        if case.direction != direction or case.status != "ok":
            continue
        value = getattr(case, attribute)
        if value is None:
            continue
        row = int(np.argmin(np.abs(np.asarray(separations_km) - case.separation_km)))
        column = int(np.argmin(np.abs(np.asarray(periods) - case.periods)))
        matrix[row, column] = float(value)
    return matrix


def boundary_table(
    cases: list[CaseResult],
    separations_km: tuple[float, ...],
    periods: tuple[float, ...],
    directions: tuple[str, ...],
    thresholds: tuple[float, ...],
) -> dict[str, Any]:
    """计算按弧长与按分离量排列的阈值边界。

    Args:
        cases: 全部格点结果。
        separations_km: 分离量网格，升序。
        periods: 弧长网格，升序。
        directions: 方向名。
        thresholds: 误差阈值。

    Returns:
        嵌套字典，键为方向名，值为各误差量与阈值下的 ``by_arc`` 与
        ``by_separation`` 列表。
    """
    table: dict[str, Any] = {}
    for direction in directions:
        entry: dict[str, Any] = {}
        for quantity in ("position", "velocity"):
            matrix = error_matrix(cases, direction, quantity, separations_km, periods)
            for threshold in thresholds:
                by_arc = []
                for column, arc_periods in enumerate(periods):
                    boundary = threshold_boundary(separations_km, matrix[:, column], threshold)
                    by_arc.append({"periods": float(arc_periods), **asdict(boundary)})
                by_separation = []
                for row, separation in enumerate(separations_km):
                    boundary = threshold_boundary(periods, matrix[row, :], threshold)
                    by_separation.append({"separation_km": float(separation), **asdict(boundary)})
                key = f"{quantity}/{threshold:g}"
                entry[key] = {"by_arc": by_arc, "by_separation": by_separation}
        table[direction] = entry
    return table


def _boundary_from_item(item: dict[str, Any]) -> ThresholdBoundary:
    """把 JSON 化的边界条目还原成对象，保留非单调标记。"""
    return ThresholdBoundary(
        value=item["value"],
        status=item["status"],
        lower=item["lower"],
        upper=item["upper"],
        non_monotonic=bool(item.get("non_monotonic", False)),
    )


def _boundary_text(boundary: ThresholdBoundary, unit: str) -> str:
    """把阈值边界格式化为 Markdown 单元格。"""
    suffix = "（非单调）" if boundary.non_monotonic else ""
    if boundary.status == "no_data":
        return "无数据"
    if boundary.status == "below_grid":
        upper = boundary.upper if boundary.upper is not None else float("nan")
        return f"< {upper:g} {unit}{suffix}"
    if boundary.status == "above_grid":
        lower = boundary.lower if boundary.lower is not None else float("nan")
        return f">= {lower:g} {unit}{suffix}"
    if boundary.value is None:
        return "无数据"
    return f"{boundary.value:.3g} {unit}{suffix}"


def _format_error(value: float | None, status: str) -> str:
    """把相对误差格式化为百分比单元格。"""
    if value is None:
        return "失败" if status != "ok" else "无归一化尺度"
    if status != "ok":
        return "失败"
    return f"{value * 100.0:.3g}%"


def _format_markdown(
    cases: list[CaseResult],
    boundaries: dict[str, Any],
    contexts: list[_ArcContext],
    config: dict[str, Any],
) -> str:
    """生成 Markdown 结果表。"""
    separations = tuple(config["separations_km"])
    periods = tuple(config["periods"])
    directions = tuple(config["directions"])
    thresholds = tuple(config["thresholds"])
    lines = ["# 高保真相对 STM 线性有效域（#956）", ""]
    lines.append(f"- 历元：{config['epoch']}，et0 = {config['et0']:.3f} s")
    lines.append(
        f"- 参考轨迹：CR3BP 拟 DRO 种子在 {config['grid']} 点、振幅 "
        f"{config['amplitude']:.6f} 下按开环传播，不要求一周期闭合"
    )
    lines.append(
        f"- 频闪周期：种子 {config['seed_period_tu']:.9f} TU，长度尺度倍率 "
        f"{config['period_scale']:.6f}，高保真 {config['period_tu']:.9f} TU，"
        f"{config['period_seconds']:.3f} s，{config['period_days']:.3f} d"
    )
    if config["earth_degree"] > 0:
        model_text = (
            f"地球 {config['earth_degree']} 阶球谐与固体潮，"
            f"月球 {config['moon_degree']} 阶球谐与固体潮，太阳、金星、木星第三体"
        )
    else:
        model_text = "地球、月球、太阳质点引力"
    srp_text = "关闭" if config["srp_area"] is None else f"面积 {config['srp_area']} m2"
    lines.append(
        f"- 力模型：{model_text}，光压{srp_text}、质量 {config['srp_mass']:.0f} kg、"
        f"Cr {config['srp_cr']}"
    )
    lines.append(
        f"- 传播容差：rtol {config['rtol']:.1e}，atol {config['atol']:.1e}，"
        f"最大步长 {config['max_step']:.0f} s"
    )
    lines.append(f"- 分离方向：{', '.join(directions)}，初速度与目标相同，J2000 相对速度为零")
    lines.append(f"- 目标 STM：{'每格点重传' if config['per_case_stm'] else '按弧长复用'}")
    lines.append("")
    lines.append("## 误差定义")
    lines.append("")
    lines.append(
        "位置误差与非线性的相对状态都在同一历元换算到 km 后计算。分母取非线性"
        "相对位置范数与初始相对位置范数中的较大者。速度误差同理，分母取非线性"
        "相对速度范数与初始相对速度范数中的较大者。分母为零时记为空值。"
    )
    lines.append(
        "数值下限是目标轨迹在 STM 路径与纯状态路径下的终值差。绝对误差不超过"
        "三倍数值下限的格点在两表中都标为“下限”，表示该格点的误差不能全部"
        "归因于线性化。"
    )
    lines.append("")
    lines.append("## 数值下限")
    lines.append("")
    lines.append("| 弧长 周期 | 位置 km | 速度 km/s |")
    lines.append("| --- | --- | --- |")
    for context in contexts:
        lines.append(
            f"| {context.periods:g} | {context.floor_position_km:.3e} | "
            f"{context.floor_velocity_km_s:.3e} |"
        )
    lines.append("")
    lines.append("## 误差表")
    lines.append("")
    for direction in directions:
        lines.append(f"### {direction}")
        lines.append("")
        header = ["分离 km"] + [f"{period:g} 周期" for period in periods]
        lines.append("| " + " | ".join(header) + " |")
        lines.append("| " + " | ".join(["---"] * len(header)) + " |")
        for separation in separations:
            cells = [f"{separation:g}"]
            for period in periods:
                match = next(
                    (
                        case
                        for case in cases
                        if case.direction == direction
                        and case.separation_km == separation
                        and case.periods == period
                    ),
                    None,
                )
                if match is None:
                    cells.append("缺失")
                elif match.status != "ok":
                    cells.append("失败")
                else:
                    position = _format_error(match.position_error, match.status)
                    velocity = _format_error(match.velocity_error, match.status)
                    suffix = " 下限" if match.floor_dominated else ""
                    cells.append(f"{position} / {velocity}{suffix}")
            lines.append("| " + " | ".join(cells) + " |")
        lines.append("")
    lines.append("每个单元格为“位置误差 / 速度误差”。")
    lines.append("")
    lines.append("## 阈值边界")
    lines.append("")
    for threshold in thresholds:
        lines.append(f"### 阈值 {threshold * 100.0:g}%")
        lines.append("")
        lines.append("按弧长给出最大分离量。")
        lines.append("")
        header = ["方向", "误差量"] + [f"{period:g} 周期" for period in periods]
        lines.append("| " + " | ".join(header) + " |")
        lines.append("| " + " | ".join(["---"] * len(header)) + " |")
        for direction in directions:
            for quantity, label in (("position", "位置"), ("velocity", "速度")):
                key = f"{quantity}/{threshold:g}"
                row = [direction, label]
                for item in boundaries[direction][key]["by_arc"]:
                    boundary = _boundary_from_item(item)
                    row.append(_boundary_text(boundary, "km"))
                lines.append("| " + " | ".join(row) + " |")
        lines.append("")
        lines.append("按分离量给出最大弧长。")
        lines.append("")
        header = ["方向", "误差量"] + [f"{separation:g} km" for separation in separations]
        lines.append("| " + " | ".join(header) + " |")
        lines.append("| " + " | ".join(["---"] * len(header)) + " |")
        for direction in directions:
            for quantity, label in (("position", "位置"), ("velocity", "速度")):
                key = f"{quantity}/{threshold:g}"
                row = [direction, label]
                for item in boundaries[direction][key]["by_separation"]:
                    boundary = _boundary_from_item(item)
                    row.append(_boundary_text(boundary, "周期"))
                lines.append("| " + " | ".join(row) + " |")
        lines.append("")
    lines.append("## 判读")
    lines.append("")
    failures = [case for case in cases if case.status != "ok"]
    dominated = [case for case in cases if case.status == "ok" and case.floor_dominated]
    lines.append(
        "阈值边界按 log10 分离量与 log10 误差线性插值。标记为小于最小网格值或"
        "不小于最大网格值时，真实边界在测试网格之外，不能据此外推。"
    )
    lines.append("位置与速度是两条独立判据。若要求两者同时满足同一阈值，取两条边界中较严的一条。")
    lines.append(
        "开环参考轨迹不闭合，弧长越长，参考轨道相对 CR3BP 种子的漂移越大。"
        "本表的线性有效域是相对该开环参考轨迹而言，不是相对周期轨道的结论。"
    )
    if dominated:
        lines.append(f"{len(dominated)} 个格点的绝对误差低于三倍数值下限，已在误差表中标注“下限”。")
    if failures:
        lines.append(f"{len(failures)} 个格点积分失败，误差表中标为“失败”，未填数值。")
    else:
        lines.append("全部格点完成积分。")
    lines.append("")
    return "\n".join(lines)


def _json_safe(value: Any) -> Any:
    """把 numpy 标量与非有限浮点转换成标准 JSON 值。"""
    if isinstance(value, dict):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        number = float(value)
        return number if math.isfinite(number) else None
    return value


def _json_payload(
    cases: list[CaseResult],
    boundaries: dict[str, Any],
    contexts: list[_ArcContext],
    config: dict[str, Any],
) -> dict[str, Any]:
    """组装 JSON 输出，非有限浮点写成空值。"""
    return _json_safe(
        {
            "config": config,
            "numerical_floor": [
                {
                    "periods": context.periods,
                    "position_km": context.floor_position_km,
                    "velocity_km_s": context.floor_velocity_km_s,
                }
                for context in contexts
            ],
            "cases": [asdict(case) for case in cases],
            "boundaries": boundaries,
        }
    )


def _parse_floats(value: str, name: str) -> tuple[float, ...]:
    """解析逗号分隔的正数列表。"""
    items = [item.strip() for item in value.split(",") if item.strip()]
    if not items:
        raise ValueError(f"{name} 不能为空")
    numbers = tuple(float(item) for item in items)
    if any(not math.isfinite(number) or number <= 0.0 for number in numbers):
        raise ValueError(f"{name} 须为正有限数")
    return tuple(sorted(set(numbers)))


def _parse_directions(value: str) -> tuple[str, ...]:
    """解析方向列表并去重。"""
    items = [item.strip() for item in value.split(",") if item.strip()]
    unknown = [item for item in items if item not in _DIRECTION_COLUMNS]
    if not items or unknown:
        raise ValueError(f"方向须取自 {sorted(_DIRECTION_COLUMNS)}，当前 {unknown or items}")
    unique: list[str] = []
    for item in items:
        if item not in unique:
            unique.append(item)
    return tuple(unique)


def run_study(
    args: argparse.Namespace,
) -> tuple[list[CaseResult], list[_ArcContext], dict[str, Any]]:
    """加载内核、构造参考轨迹并运行整个网格。"""
    started = time.perf_counter()
    spice = SPICEManager()
    kernel_dir = args.kernel_dir or default_kernel_dir()
    load_design_kernels(spice, kernel_dir)
    et0 = float(spice.utc_to_et(args.epoch))
    dynamics = CR3BPDynamics(earth_moon_system())
    synodic = SynodicJ2000System(dynamics.system, spice)
    frame = SynodicFrame.from_system(synodic, et0)
    seed = build_quasi_dro_seed()
    period_scale = _period_scaling(frame, dynamics)
    period_tu = float(seed.period_tu) * period_scale
    period_seconds = period_tu * frame.time_unit
    target_j2000 = frame.to_j2000(seed.section_synodic, et0)
    moon_j2000 = np.asarray(
        spice.get_body_state("MOON", et0, "J2000", "EARTH"),
        dtype=float,
    )
    rotation = target_lvlh_rotation(target_j2000, moon_j2000)
    model = build_study_model(
        spice,
        earth_degree=args.earth_degree,
        moon_degree=args.moon_degree,
        srp_area=None if args.no_srp else args.srp_area,
        srp_mass=args.srp_mass,
        srp_cr=args.srp_cr,
        rtol=args.rtol,
        atol=args.atol,
        max_step=args.max_step,
    )
    seed_seconds = time.perf_counter() - started

    contexts: list[_ArcContext] = []
    for periods in args.periods:
        contexts.append(
            _build_arc_context(
                model,
                frame,
                target_j2000,
                et0,
                periods,
                period_tu,
                max_steps=args.max_steps,
            )
        )

    cases: list[CaseResult] = []
    for direction in args.directions:
        for separation in args.separations_km:
            offset = direction_offset_j2000(rotation, direction, separation)
            for context in contexts:
                case_started = time.perf_counter()
                try:
                    if args.per_case_stm:
                        case = _case_from_trajectory(
                            model,
                            frame,
                            target_j2000,
                            et0,
                            context,
                            offset,
                            direction=direction,
                            separation_km=separation,
                            max_steps=args.max_steps,
                        )
                    else:
                        case = _case_from_stm(
                            model,
                            frame,
                            target_j2000,
                            et0,
                            context,
                            offset,
                            direction=direction,
                            separation_km=separation,
                            max_steps=args.max_steps,
                        )
                except Exception as error:  # noqa: BLE001
                    case = _failed_case(
                        direction=direction,
                        separation_km=separation,
                        arc=context,
                        error=error,
                        started=case_started,
                    )
                cases.append(case)
                print(
                    f"{direction} {separation:g} km {context.periods:g} 周期 "
                    f"{case.status} {_format_exception_from_case(case)}",
                    flush=True,
                )

    config: dict[str, Any] = {
        "epoch": args.epoch,
        "et0": et0,
        "kernel_dir": kernel_dir,
        "grid": seed.grid,
        "amplitude": seed.amplitude,
        "rotation_number": seed.rotation_number,
        "seed_period_tu": float(seed.period_tu),
        "period_scale": period_scale,
        "period_tu": period_tu,
        "period_seconds": period_seconds,
        "period_days": period_seconds / 86400.0,
        "time_unit_s": frame.time_unit,
        "characteristic_length_km": frame.characteristic_length(et0),
        "velocity_unit_km_s": frame.velocity_unit(et0),
        "earth_degree": args.earth_degree,
        "moon_degree": args.moon_degree,
        "srp_area": None if args.no_srp else args.srp_area,
        "srp_mass": args.srp_mass,
        "srp_cr": args.srp_cr,
        "rtol": args.rtol,
        "atol": args.atol,
        "max_step": args.max_step,
        "max_steps": args.max_steps,
        "separations_km": list(args.separations_km),
        "periods": list(args.periods),
        "directions": list(args.directions),
        "thresholds": list(args.thresholds),
        "per_case_stm": bool(args.per_case_stm),
        "seed_seconds": seed_seconds,
        "total_elapsed_s": time.perf_counter() - started,
    }
    return cases, contexts, config


def _format_exception_from_case(case: CaseResult) -> str:
    """从结果中取出用于终端输出的简短说明。"""
    if case.status != "ok":
        return case.message
    if case.position_error is None or case.velocity_error is None:
        return "分母为零"
    return f"位置 {case.position_error * 100.0:.3g}% 速度 {case.velocity_error * 100.0:.3g}%"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epoch", default=DEFAULT_EPOCH, help="起始历元 UTC")
    parser.add_argument(
        "--separations",
        default=",".join(f"{value:g}" for value in DEFAULT_SEPARATIONS_KM),
        help="逗号分隔的分离量，单位 km",
    )
    parser.add_argument(
        "--periods",
        default=",".join(f"{value:g}" for value in DEFAULT_PERIODS),
        help="逗号分隔的弧长，单位频闪周期",
    )
    parser.add_argument(
        "--directions",
        default=",".join(DEFAULT_DIRECTIONS),
        help="逗号分隔的方向，可选 radial、along_track、normal",
    )
    parser.add_argument(
        "--thresholds",
        default=",".join(f"{value:g}" for value in DEFAULT_THRESHOLDS),
        help="逗号分隔的误差阈值",
    )
    parser.add_argument("--earth-degree", type=int, default=DEFAULT_EARTH_DEGREE)
    parser.add_argument("--moon-degree", type=int, default=DEFAULT_MOON_DEGREE)
    parser.add_argument("--srp-area", type=float, default=DEFAULT_SRP_AREA)
    parser.add_argument("--srp-mass", type=float, default=DEFAULT_SRP_MASS)
    parser.add_argument("--srp-cr", type=float, default=DEFAULT_SRP_CR)
    parser.add_argument("--no-srp", action="store_true", help="关闭太阳光压")
    parser.add_argument("--rtol", type=float, default=DEFAULT_RTOL)
    parser.add_argument("--atol", type=float, default=DEFAULT_ATOL)
    parser.add_argument("--max-step", type=float, default=DEFAULT_MAX_STEP)
    parser.add_argument("--max-steps", type=int, default=DEFAULT_MAX_STEPS)
    parser.add_argument(
        "--per-case-stm",
        action="store_true",
        help="每个格点重新传播目标 STM 与追踪器状态，核对复用目标 STM 的快速路径",
    )
    parser.add_argument("--kernel-dir", default=None, help="SPICE 内核目录，缺省用仓库 kernels/")
    parser.add_argument("--output", default=None, help="Markdown 输出路径")
    parser.add_argument("--json-output", default=None, help="JSON 输出路径")
    args = parser.parse_args(argv)

    try:
        args.separations_km = _parse_floats(args.separations, "--separations")
        args.periods = _parse_floats(args.periods, "--periods")
        args.thresholds = _parse_floats(args.thresholds, "--thresholds")
        args.directions = _parse_directions(args.directions)
    except ValueError as error:
        parser.error(str(error))
    if args.max_steps < 1:
        parser.error("--max-steps 须为正")
    if args.rtol <= 0.0 or args.atol <= 0.0:
        parser.error("--rtol 与 --atol 须为正")

    cases, contexts, config = run_study(args)
    boundaries = boundary_table(
        cases,
        args.separations_km,
        args.periods,
        args.directions,
        args.thresholds,
    )
    text = _format_markdown(cases, boundaries, contexts, config)
    if args.output:
        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(text + "\n", encoding="utf-8")
        json_path = Path(args.json_output) if args.json_output else output.with_suffix(".json")
        json_path.write_text(
            json.dumps(
                _json_payload(cases, boundaries, contexts, config),
                ensure_ascii=False,
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        print(f"写入 {output} 与 {json_path}")
    else:
        print(text)
        if args.json_output:
            Path(args.json_output).write_text(
                json.dumps(
                    _json_payload(cases, boundaries, contexts, config),
                    ensure_ascii=False,
                    indent=2,
                )
                + "\n",
                encoding="utf-8",
            )
            print(f"写入 {args.json_output}")
    return 0 if all(case.status == "ok" for case in cases) else 1


if __name__ == "__main__":
    sys.exit(main())
