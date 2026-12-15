#!/usr/bin/env python
"""高保真逐段修正频率评估（#963）。

本脚本回答 #951 证据标准中的第 5 项：开环 CR3BP 计划放到高保真模型后，
每周期至少需要多少段修正，才能把终端位置误差压到 100 m，同时速度增量
相对开环 CR3BP 增加不超过 10%，禁入球阈值比不超过 5%。

任务模型
--------

直接复用 #961 的 :mod:`scripts.research.proximity_mission_model`：目标取
#954 的 2:1 地月拟 DRO 成员，观测窗口 10 个频闪周期，接近 1 个周期、
绕飞 8 个周期、撤离 1 个周期，绕飞面内 1 km、法向 0.4 km，禁入球
0.1 km，接近 10 km，撤离 50 km。标称计划、相对目标 LVLH 变换与走廊
定义沿用同一模块，不另建几何。

坐标与修正律
------------

目标在高保真模型下按地心 J2000 传播。段边界上的相对状态取追踪器与
目标 J2000 状态之差，经 :class:`~scripts.research.high_fidelity_relative.SynodicFrame`
换到会合系无量纲坐标，与 CR3BP 标称相对状态比较。每个修正段用高保真
相对 STM ``Psi`` 做终端位置打靶：段首施加脉冲后相对状态为

    rho+ = rho + [0, dv_nominal + dv_correction]

其中 ``rho`` 是段首实测相对状态，``dv_nominal`` 是该历元的标称脉冲，
``dv_correction`` 是待求修正。线性预测的段末位置为 ``(Psi rho+)[:3]``，
令它等于 CR3BP 标称在段末的相对位置 ``rho_nominal[:3]``，解三维线性方程

    Psi[0:3, 3:6] dv_correction = rho_nominal[:3] - (Psi rho+)[:3]

即可。``Psi`` 由目标绝对 STM 共轭到会合系得到，是目标邻域的高保真
相对 STM。单脉冲不改变段首位置，段首位置误差由后续修正吸收。脉冲只
改变速度，因此按会合系到 J2000 线性映射的速度块换算后施加。

末端脉冲方案
--------

任务在 t3 结束，不施加标称计划的第四脉冲。修正算例的终端位置由最后
一段段首修正打靶，终端速度是修正律作用后的自由结果。开环基准与修正
算例都不含第四脉冲，两者在同一末端脉冲方案下比较。

段数下限
--------

高保真拟 DRO 研究记录（`docs/plans/quasi-dro-high-fidelity.md`）引用的 DRO 单周期
STM 2 范数约 3e6，若要求每段放大不超过 10 倍，则每周期段数不少于
``ceil(log10(3e6) / log10(10)) = 7``。脚本
同时测量本种子实际的 CR3BP 单周期 STM 范数并给出同式下限，再记录
高保真相对 STM 的实测每段放大与每周期放大。两种定义都写进结果表，
因为实测值可能与 3e6 参考量级不一致。最大段放大在接近段是局部非正态
峰值，绕飞段的段数是否足够，以绕飞段实测放大列为准。

段网格
------

段数取每周期 7、14、21，均整除细网格 42 段每周期。目标相对 STM 在
42 段每周期的细网格上传播一次，按段数组合细段 STM 得到修正段 STM。
同一力模型下的目标轨迹与振幅、段数无关，目标网格在多个算例间复用。

力项子集与振幅
--------------

力项子集取质点基准、加地球非球形、加月球非球形与全模型。质点基准是
地球点质量、月球第三体、太阳与金星、木星第三体。加地球非球形换成
EGM96 地球 10 阶，加月球非球形再换成 GRGM900C 月球 60 阶并补间接项。
全模型在月球非球形基础上加地球与月球固体潮、炮弹光压与地月圆锥阴影，
与 #961 的全模型一致。绕飞振幅取基准面内 1 km、法向 0.4 km，以及放大一倍的
面内 2 km、法向 0.8 km。

指标
----

终端误差在 CR3BP 标称目标的月心 LVLH 系下比较，位置阈值 100 m，速度
照实报告。总速度增量按每个脉冲历元的合矢量范数求和，开环基准取 CR3BP
标称计划不含第四脉冲的前三脉冲之和，增加比例超过 10% 记为不满足。
禁入球阈值比与
走廊可见比例按每周期 400 点并补段边界的采样统计。修正脉冲另按接近、
绕飞与撤离三个阶段分别求和，便于判断速度增量预算被哪个阶段占用。

修正律
------

``--law position`` 是默认的终端位置打靶。``--law velocity`` 只把段首
速度差清零，作为简单全状态反馈的对照。``--law state`` 对终端六维状态
做加权最小二乘，位置行权重由 ``--position-weight`` 给出。结果表与判读
按本批实际使用的法则生成，研究结论以位置打靶为准，其余两种只作对照。

用法
----

    .venv/bin/python scripts/research/segment_correction_frequency.py \\
        --output /tmp/segment.md --json /tmp/segment.json

``--quick`` 用 3 个周期、9 点种子、低阶重力场、单振幅与 7 段每周期做
冒烟。``--seed-json`` 可复用先前结果 JSON 中的种子，避免重复构造环面。
完整扫描可用 ``--subsets``、``--amplitudes`` 与 ``--segments`` 裁剪。
``--open-loop`` 额外给出不做修正的开环行，用于对照终端误差的下降幅度。
``--merge`` 把多个结果 JSON 合并为一张 Markdown 表。
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np
import numpy.typing as npt

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from e2m2e.algorithm.coordinate.synodic_j2000 import SynodicJ2000System  # noqa: E402
from e2m2e.algorithm.design.design_orbit import load_design_kernels  # noqa: E402
from e2m2e.algorithm.dynamics import CR3BPDynamics  # noqa: E402
from e2m2e.algorithm.family.orbits.walk import earth_moon_system  # noqa: E402
from e2m2e.algorithm.proximity.relative_dynamics import (  # noqa: E402
    RelativeDynamics,
    TargetOrbit,
)
from e2m2e.data.kernels.manager import SPICEManager  # noqa: E402
from e2m2e.data.templates.enums import LVLHReference  # noqa: E402
from e2m2e.data.types.orbit import Orbit  # noqa: E402
from scripts.research.high_fidelity_reference import (  # noqa: E402
    QuasiDroSeed,
    build_quasi_dro_seed,
    build_reference_model,
)
from scripts.research.high_fidelity_relative import (  # noqa: E402
    SynodicFrame,
    build_force_model,
)
from scripts.research.proximity_mission_model import (  # noqa: E402
    DEFAULT_APPROACH_KM,
    DEFAULT_DEPARTURE_KM,
    DEFAULT_EPOCH,
    DEFAULT_INPLANE_KM,
    DEFAULT_KEEP_OUT_KM,
    DEFAULT_NORMAL_KM,
    DEFAULT_PERIODS,
    DEFAULT_SAMPLE_POINTS_PER_PERIOD,
    FlyaroundDesign,
    ImpulsePlan,
    MissionModel,
    _build_impulse_plan,
    _build_target_orbit,
    _design_flyaround,
    keep_out_violation_fraction,
    los_angles,
    visibility_fraction,
)

__all__ = [
    "CaseConfig",
    "CaseResult",
    "NominalPlan",
    "SegmentRecord",
    "TargetGrid",
    "TrajectoryMetrics",
    "build_nominal_plan",
    "build_target_grid",
    "compose_segment_stms",
    "correction_increment",
    "cr3bp_monodromy_norm",
    "geometric_metrics",
    "impulse_cost_m_s",
    "nominal_velocity_increment",
    "replay_nominal_relative_states",
    "run_case",
    "segment_amplification_summary",
    "segment_boundaries",
    "segment_lower_bound",
    "segment_phase",
    "solve_terminal_position_increment",
    "trajectory_metrics",
]

FloatArray = npt.NDArray[np.floating]

#: 细网格每周期段数。7、14、21 都整除 42，修正段 STM 由细段 STM 组合。
FINE_SEGMENTS_PER_PERIOD = 42

#: 默认段数扫描，单位段每周期。
DEFAULT_SEGMENTS = (7, 14, 21)

#: 默认绕飞面内振幅扫描，km。法向振幅按基准比例同步放大。
DEFAULT_INPLANE_SCAN_KM = (1.0, 2.0)

#: 基准法向振幅与面内振幅之比。
NORMAL_TO_INPLANE_RATIO = DEFAULT_NORMAL_KM / DEFAULT_INPLANE_KM

#: 力项子集名称。
FORCE_SUBSETS = ("point_mass", "earth_non_spherical", "moon_non_spherical", "full")

#: 修正律名称。position 为终端位置打靶，velocity 为段首速度反馈，
#: state 为终端全状态加权最小二乘。
CORRECTION_LAWS = ("position", "velocity", "state")

#: 修正律的中文说明，用于结果表与判读。
CORRECTION_LAW_DESCRIPTIONS = {
    "position": "段首单脉冲终端位置打靶，使用目标绝对 STM 共轭到会合系的高保真相对 STM",
    "velocity": "段首速度反馈，脉冲把段首相对速度拉回标称速度，位置差留给后续修正",
    "state": "段首全状态加权最小二乘，位置行权重由 --position-weight 给出",
}

#: 任务阶段的中文标签。
PHASE_LABELS = {"approach": "接近段", "flyaround": "绕飞段", "departure": "撤离段"}

#: state 修正律中位置行的相对权重，速度行取 1。
DEFAULT_POSITION_WEIGHT = 10.0

#: 力项子集的中文标签。
FORCE_SUBSET_LABELS = {
    "point_mass": "质点基准",
    "earth_non_spherical": "加地球非球形",
    "moon_non_spherical": "加月球非球形",
    "full": "全模型",
}

#: 验收阈值。
POSITION_THRESHOLD_KM = 0.1
DV_INCREASE_THRESHOLD = 0.10
KEEP_OUT_VIOLATION_THRESHOLD = 0.05

#: DRO 单周期 STM 范数的参考量级与每段允许放大。
REFERENCE_MONODROMY_NORM = 3.0e6
ALLOWED_SEGMENT_AMPLIFICATION = 10.0

#: 快速模式参数。接近、绕飞与撤离各 1 个周期，使标称脉冲落在段边界上。
QUICK_PERIODS = 3.0
QUICK_GRID = 9
QUICK_AMPLITUDE = 0.001
QUICK_SEGMENTS = (7,)
QUICK_INPLANE_KM = (1.0,)
QUICK_EARTH_DEGREE = 2
QUICK_MOON_DEGREE = 10
QUICK_SAMPLE_POINTS_PER_PERIOD = 120

#: 完整模式的力模型阶次。
DEFAULT_EARTH_DEGREE = 10
DEFAULT_MOON_DEGREE = 60
DEFAULT_MAX_STEP = 1800.0

#: 单段传播的最大积分步数。
_MAX_STEPS = 200_000

#: 历元匹配的相对容差，以频闪周期为单位。
_TIME_TOL = 1e-9

#: 结果 JSON 的末端脉冲方案标记。合并前必须逐份校验，旧版四脉冲结果不得混入。
TERMINAL_SCHEME = {
    "fourth_pulse": False,
    "reference": "CR3BP nominal relative state at t3 without the fourth pulse",
}


@dataclass(frozen=True)
class NominalPlan:
    """一条绕飞振幅下的 CR3BP 标称计划。

    Attributes:
        model: 任务模型。
        orbit: CR3BP 目标轨道采样，覆盖任务窗口。
        design: 绕飞设计。
        plan: 四脉冲标称计划。
        times: 四个标称脉冲时刻，TU。
        t1: 绕飞入点时刻，TU。
        t2: 绕飞出点时刻，TU。
        t3: 任务终点时刻，TU。
        nominal_terminal_synodic: 不含第四脉冲的 CR3BP 标称终端相对状态，
            会合系无量纲，形状 ``(6,)``。
        nominal_terminal_lvlh: 不含第四脉冲的标称终端相对状态，目标月心
            LVLH 系，位置 km，速度 km/s，形状 ``(6,)``。
        open_loop_dv_m_s: 不含第四脉冲的开环 CR3BP 计划速度增量，m/s。
    """

    model: MissionModel
    orbit: Orbit
    design: FlyaroundDesign
    plan: ImpulsePlan
    times: FloatArray
    t1: float
    t2: float
    t3: float
    nominal_terminal_synodic: FloatArray
    nominal_terminal_lvlh: FloatArray
    open_loop_dv_m_s: float


@dataclass(frozen=True)
class TargetGrid:
    """高保真目标在细网格与指标采样上的状态与相对 STM。

    Attributes:
        fine_tu: 细网格时间，TU，形状 ``(n_fine + 1,)``。
        fine_ets: 细网格时间，SPICE ET 秒，形状 ``(n_fine + 1,)``。
        fine_states: 细网格边界上的目标 J2000 状态，形状 ``(n_fine + 1, 6)``。
        fine_stms: 各细段的会合系相对 STM，形状 ``(n_fine, 6, 6)``。
        metric_ets: 指标采样历元，SPICE ET 秒，形状 ``(n_metric,)``。
        metric_states: 指标采样历元上的目标 J2000 状态，形状 ``(n_metric, 6)``。
        elapsed_s: 目标网格构建耗时，s。
    """

    fine_tu: FloatArray
    fine_ets: FloatArray
    fine_states: FloatArray
    fine_stms: FloatArray
    metric_ets: FloatArray
    metric_states: FloatArray
    elapsed_s: float


@dataclass(frozen=True)
class TrajectoryMetrics:
    """相对轨迹的距离、禁入球与走廊指标。

    Attributes:
        min_distance_km: 全程最小相对距离，km。
        keep_out_violation_fraction: 全程禁入球阈值比。
        flyaround_min_distance_km: 绕飞段最小相对距离，km。
        flyaround_max_distance_km: 绕飞段最大相对距离，km。
        flyaround_keep_out_violation_fraction: 绕飞段禁入球阈值比。
        visibility_radial: 各走廊半角下相对目标当地径向的可见比例。
        visibility_antisun: 各走廊半角下相对反太阳方向的可见比例。
        flyaround_visibility_radial: 绕飞段各走廊半角下的径向可见比例。
        terminal_distance_km: 终端相对距离，km。
    """

    min_distance_km: float
    keep_out_violation_fraction: float
    flyaround_min_distance_km: float
    flyaround_max_distance_km: float
    flyaround_keep_out_violation_fraction: float
    visibility_radial: dict[float, float]
    visibility_antisun: dict[float, float]
    flyaround_visibility_radial: dict[float, float]
    terminal_distance_km: float


@dataclass(frozen=True)
class SegmentRecord:
    """一个修正段的诊断。

    Attributes:
        index: 段序号，从 0 起。
        start_tu: 段首时刻，TU。
        nominal_dv_m_s: 段首标称脉冲大小，m/s。
        correction_dv_m_s: 段首修正脉冲大小，m/s。
        combined_dv_m_s: 标称与修正合矢量的脉冲大小，m/s。
        position_error_km: 段首施加标称脉冲后、修正前的相对位置误差，km。
        velocity_error_m_s: 同一时刻的相对速度误差，m/s。
        stm_norm: 该段高保真相对 STM 的 2 范数。
        phase: 任务阶段，取 approach、flyaround 或 departure。
    """

    index: int
    start_tu: float
    nominal_dv_m_s: float
    correction_dv_m_s: float
    combined_dv_m_s: float
    position_error_km: float
    velocity_error_m_s: float
    stm_norm: float
    phase: str


@dataclass(frozen=True)
class CaseConfig:
    """一个扫描算例的配置。

    Attributes:
        force_subset: 力项子集名称。
        inplane_km: 绕飞面内振幅，km。
        normal_km: 绕飞法向振幅，km。
        segments_per_period: 每周期修正段数。开环对照行为 1。
        corrected: 是否施加逐段修正。
        law: 修正律名称。开环对照行取 none。
    """

    force_subset: str
    inplane_km: float
    normal_km: float
    segments_per_period: int
    corrected: bool
    law: str = "position"


@dataclass(frozen=True)
class CaseResult:
    """一个扫描算例的结果。

    Attributes:
        config: 算例配置。
        segments: 各修正段诊断。
        total_dv_m_s: 含标称与修正的总速度增量，m/s。
        correction_dv_m_s: 仅修正脉冲的范数之和，m/s。
        approach_correction_dv_m_s: 接近段修正脉冲之和，m/s。
        flyaround_correction_dv_m_s: 绕飞段修正脉冲之和，m/s。
        departure_correction_dv_m_s: 撤离段修正脉冲之和，m/s。
        open_loop_dv_m_s: 同振幅 CR3BP 标称计划的四脉冲之和，m/s。
        dv_increase_ratio: 总速度增量相对开环 CR3BP 的增加比例。
        terminal_position_error_km: 终端相对位置误差，km。
        terminal_velocity_error_m_s: 终端相对速度误差，m/s。
        terminal_error_lvlh: 终端相对状态误差，目标月心 LVLH 系，
            位置 km，速度 km/s，形状 ``(6,)``。
        terminal_relative_lvlh: 实际终端相对状态，目标月心 LVLH 系，
            位置 km，速度 km/s，形状 ``(6,)``。
        metrics: 相对轨迹指标。
        max_segment_stm_norm: 各修正段 STM 2 范数的最大值。
        mean_segment_stm_norm: 各修正段 STM 2 范数的几何平均值。
        max_period_stm_norm: 各频闪周期组合 STM 2 范数的最大值。
        mean_period_stm_norm: 各频闪周期组合 STM 2 范数的几何平均值。
        meets_position: 终端位置误差是否不超过 100 m。
        meets_dv_increase: 速度增量增加比例是否不超过 10%。
        meets_keep_out: 禁入球阈值比是否不超过 5%。
        elapsed_s: 算例耗时，s。
    """

    config: CaseConfig
    segments: tuple[SegmentRecord, ...]
    total_dv_m_s: float
    correction_dv_m_s: float
    approach_correction_dv_m_s: float
    flyaround_correction_dv_m_s: float
    departure_correction_dv_m_s: float
    open_loop_dv_m_s: float
    dv_increase_ratio: float
    terminal_position_error_km: float
    terminal_velocity_error_m_s: float
    terminal_error_lvlh: FloatArray
    terminal_relative_lvlh: FloatArray
    metrics: TrajectoryMetrics
    max_segment_stm_norm: float
    mean_segment_stm_norm: float
    max_period_stm_norm: float
    mean_period_stm_norm: float
    meets_position: bool
    meets_dv_increase: bool
    meets_keep_out: bool
    elapsed_s: float


def segment_phase(start_tu: float, t1: float, t2: float, tolerance: float) -> str:
    """按段首时刻判定任务阶段。

    Args:
        start_tu: 段首时刻，TU。
        t1: 绕飞入点时刻，TU。
        t2: 绕飞出点时刻，TU。
        tolerance: 时间容差，TU。

    Returns:
        ``approach``、``flyaround`` 或 ``departure``。
    """
    if start_tu < float(t1) - float(tolerance):
        return "approach"
    if start_tu < float(t2) - float(tolerance):
        return "flyaround"
    return "departure"


def segment_boundaries(periods: float, segments_per_period: int, period_tu: float) -> FloatArray:
    """返回覆盖任务窗口的等间距段边界。

    Args:
        periods: 任务窗口长度，单位频闪周期。
        segments_per_period: 每周期段数，须为正整数。
        period_tu: 频闪周期，TU。

    Returns:
        段边界时间，TU，形状 ``(periods * segments_per_period + 1,)``。

    Raises:
        ValueError: 段数非正，或 ``periods * segments_per_period`` 不是整数。
    """
    if int(segments_per_period) != segments_per_period or segments_per_period < 1:
        raise ValueError(f"每周期段数须为正整数，当前 {segments_per_period}")
    count = float(periods) * float(segments_per_period)
    if abs(count - round(count)) > 1e-9:
        raise ValueError(f"段数乘周期须为整数，当前 {count}")
    return np.linspace(0.0, float(periods) * float(period_tu), int(round(count)) + 1)


def compose_segment_stms(stms: Sequence[npt.ArrayLike]) -> FloatArray:
    """按时间顺序组合相邻段的 STM。

    Args:
        stms: 依次相邻的段 STM，每个形状 ``(6, 6)``。

    Returns:
        组合后的 STM，形状 ``(6, 6)``。

    Raises:
        ValueError: 列表为空或任一 STM 形状不是 ``(6, 6)``。
    """
    matrices = [np.asarray(stm, dtype=float) for stm in stms]
    if not matrices:
        raise ValueError("段 STM 列表不能为空")
    result = np.eye(6)
    for matrix in matrices:
        if matrix.shape != (6, 6):
            raise ValueError(f"段 STM 形状须为 (6, 6)，得到 {matrix.shape}")
        result = matrix @ result
    return result


def solve_terminal_position_increment(
    stm: npt.ArrayLike,
    relative_state: npt.ArrayLike,
    nominal_terminal_state: npt.ArrayLike,
    nominal_increment: npt.ArrayLike | None = None,
) -> tuple[FloatArray, FloatArray, float]:
    """求解使线性预测段末位置命中标称位置的修正脉冲。

    段首脉冲不改变位置，段首相对状态先叠加标称脉冲，再乘相对 STM 得到
    段末预测。修正脉冲只补速度，因此解三维方程

        stm[0:3, 3:6] @ dv = nominal_terminal[:3] - (stm @ (rho + [0, dv_nominal]))[:3]

    Args:
        stm: 段相对 STM，形状 ``(6, 6)``。
        relative_state: 段首实测相对状态，形状 ``(6,)``。
        nominal_terminal_state: 段末 CR3BP 标称相对状态，形状 ``(6,)``。
        nominal_increment: 段首标称脉冲，形状 ``(3,)``，``None`` 视为零。

    Returns:
        ``(dv, predicted_terminal, position_residual)``。``dv`` 形状 ``(3,)``，
        ``predicted_terminal`` 形状 ``(6,)`` 是加入修正后的线性预测，
        ``position_residual`` 是预测位置与标称位置的二范数，km 与无量纲
        单位一致。速度块奇异时用最小二乘，残差如实返回。

    Raises:
        ValueError: 任一输入形状不符。
    """
    matrix = np.asarray(stm, dtype=float)
    state = np.asarray(relative_state, dtype=float)
    target = np.asarray(nominal_terminal_state, dtype=float)
    if matrix.shape != (6, 6):
        raise ValueError(f"stm 形状须为 (6, 6)，得到 {matrix.shape}")
    if state.shape != (6,):
        raise ValueError(f"relative_state 形状须为 (6,)，得到 {state.shape}")
    if target.shape != (6,):
        raise ValueError(f"nominal_terminal_state 形状须为 (6,)，得到 {target.shape}")
    increment = (
        np.zeros(3) if nominal_increment is None else np.asarray(nominal_increment, dtype=float)
    )
    if increment.shape != (3,):
        raise ValueError(f"nominal_increment 形状须为 (3,)，得到 {increment.shape}")

    post_impulse = state.copy()
    post_impulse[3:] += increment
    predicted = matrix @ post_impulse
    block = matrix[:3, 3:]
    rhs = target[:3] - predicted[:3]
    try:
        dv = np.linalg.solve(block, rhs)
    except np.linalg.LinAlgError:
        dv = np.linalg.lstsq(block, rhs, rcond=None)[0]
    correction = np.zeros(6)
    correction[3:] = dv
    predicted = predicted + matrix @ correction
    residual = float(np.linalg.norm(predicted[:3] - target[:3]))
    return dv, predicted, residual


def nominal_velocity_increment(
    times: npt.ArrayLike,
    increments: npt.ArrayLike,
    time: float,
    *,
    tolerance: float,
) -> FloatArray:
    """返回给定时刻的标称脉冲，没有则返回零矢量。

    Args:
        times: 标称脉冲时刻，TU，形状 ``(n,)``。
        increments: 各标称脉冲，形状 ``(n, 3)``。
        time: 查询时刻，TU。
        tolerance: 判定同一历元的时间容差，TU。

    Returns:
        标称脉冲，形状 ``(3,)``。

    Raises:
        ValueError: 时刻与脉冲形状不一致。
    """
    time_array = np.asarray(times, dtype=float)
    increment_array = np.asarray(increments, dtype=float)
    if time_array.ndim != 1 or increment_array.shape != (time_array.shape[0], 3):
        raise ValueError(
            f"标称脉冲形状不一致：times {time_array.shape}，increments {increment_array.shape}"
        )
    matches = np.where(np.abs(time_array - float(time)) <= float(tolerance))[0]
    if matches.size == 0:
        return np.zeros(3)
    if matches.size > 1:
        raise ValueError(f"时刻 {time} 匹配到多个标称脉冲")
    return increment_array[int(matches[0])].copy()


def impulse_cost_m_s(
    increment: npt.ArrayLike,
    characteristic_length_km: float,
    time_unit_s: float,
) -> float:
    """把会合系无量纲速度增量换成 m/s。

    Args:
        increment: 会合系速度增量，形状 ``(3,)``。
        characteristic_length_km: 会合系特征长度，km。
        time_unit_s: 一个 TU 的秒数。

    Returns:
        速度增量大小，m/s。

    Raises:
        ValueError: 特征长度或时间单位非正。
    """
    if characteristic_length_km <= 0.0 or time_unit_s <= 0.0:
        raise ValueError("特征长度与时间单位须为正")
    return float(np.linalg.norm(np.asarray(increment, dtype=float))) * (
        float(characteristic_length_km) / float(time_unit_s) * 1000.0
    )


def segment_amplification_summary(
    stms: Sequence[npt.ArrayLike],
    segments_per_period: int,
) -> tuple[float, float, float, float]:
    """统计各段与各周期 STM 的 2 范数。

    Args:
        stms: 按时间顺序排列的修正段 STM，每个形状 ``(6, 6)``。
        segments_per_period: 每周期段数，用于按周期组合。

    Returns:
        ``(max_segment, mean_segment, max_period, mean_period)``。均值取
        几何平均。段列表为空或不能整除周期时返回全 ``nan``。
    """
    matrices = [np.asarray(stm, dtype=float) for stm in stms]
    if not matrices:
        return math.nan, math.nan, math.nan, math.nan
    segment_norms = np.array([float(np.linalg.norm(matrix, 2)) for matrix in matrices])
    per_period = int(segments_per_period)
    period_norms: list[float] = []
    if per_period > 0 and len(matrices) % per_period == 0:
        for start in range(0, len(matrices), per_period):
            period_matrix = compose_segment_stms(matrices[start : start + per_period])
            period_norms.append(float(np.linalg.norm(period_matrix, 2)))
    max_period = max(period_norms) if period_norms else math.nan
    mean_period = (
        float(np.exp(np.mean(np.log(np.maximum(period_norms, 1e-300)))))
        if period_norms
        else math.nan
    )
    return (
        float(segment_norms.max()),
        float(np.exp(np.mean(np.log(np.maximum(segment_norms, 1e-300))))),
        max_period,
        mean_period,
    )


def segment_lower_bound(
    monodromy_norm: float,
    allowed_amplification: float = ALLOWED_SEGMENT_AMPLIFICATION,
) -> int:
    """按单周期 STM 范数与每段允许放大给出每周期段数下限。

    Args:
        monodromy_norm: 单周期 STM 的 2 范数。
        allowed_amplification: 每段允许的最大放大倍数，须大于 1。

    Returns:
        每周期最少段数。

    Raises:
        ValueError: 范数非正有限或允许放大不大于 1。
    """
    if not math.isfinite(float(monodromy_norm)) or monodromy_norm <= 0.0:
        raise ValueError(f"单周期 STM 范数须为正有限数，当前 {monodromy_norm}")
    if allowed_amplification <= 1.0:
        raise ValueError(f"每段允许放大须大于 1，当前 {allowed_amplification}")
    return max(1, int(math.ceil(math.log(float(monodromy_norm)) / math.log(allowed_amplification))))


def cr3bp_monodromy_norm(
    dynamics: CR3BPDynamics,
    state_synodic: npt.ArrayLike,
    period_tu: float,
) -> float:
    """返回 CR3BP 一周期单值矩阵的 2 范数。

    Args:
        dynamics: 地月 CR3BP 动力学。
        state_synodic: 起始会合系状态，形状 ``(6,)``。
        period_tu: 一个频闪周期，TU。

    Returns:
        单值矩阵的 2 范数。

    Raises:
        ValueError: 周期非正。
    """
    if period_tu <= 0.0:
        raise ValueError(f"周期须为正，当前 {period_tu}")
    result = dynamics.propagate(
        np.asarray(state_synodic, dtype=float),
        (0.0, float(period_tu)),
        t_eval=[float(period_tu)],
        with_stm=True,
    )
    return float(np.linalg.norm(np.asarray(result["stm"], dtype=float)[-1], 2))


def replay_nominal_relative_states(
    dynamics: CR3BPDynamics,
    seed_state: npt.ArrayLike,
    plan: ImpulsePlan,
    times_tu: npt.ArrayLike,
    *,
    tolerance: float,
    exclude_terminal_pulse: bool = False,
) -> FloatArray:
    """在给定时刻复飞 CR3BP 标称计划并返回相对状态。

    目标按种子状态传播。追踪器从计划起点出发，在每个标称脉冲时刻施加
    脉冲，时刻与脉冲时刻匹配时节点取脉冲后状态，与高保真侧在段首施加脉冲
    的处理方式一致。``exclude_terminal_pulse=True`` 时跳过计划末脉冲，
    用于不含第四脉冲的末端脉冲方案。

    Args:
        dynamics: 地月 CR3BP 动力学。
        seed_state: 目标起始会合系状态，形状 ``(6,)``。
        plan: CR3BP 标称脉冲计划。
        times_tu: 查询时刻，TU，须从计划起点到终点单调递增。
        tolerance: 判定标称脉冲历元的时间容差，TU。
        exclude_terminal_pulse: 是否跳过计划末脉冲。

    Returns:
        相对状态，会合系无量纲，形状 ``(n, 6)``。

    Raises:
        ValueError: 时刻不是单调递增，或起点不是计划起点。
    """
    query = np.asarray(times_tu, dtype=float)
    if query.ndim != 1 or query.size == 0:
        raise ValueError("查询时刻须为非空一维数组")
    if np.any(np.diff(query) <= 0.0):
        raise ValueError("查询时刻须严格递增")
    if abs(query[0] - float(plan.times[0])) > tolerance:
        raise ValueError("查询时刻的起点须为计划起点")
    target_states = np.asarray(
        dynamics.propagate(
            np.asarray(seed_state, dtype=float),
            (float(query[0]), float(query[-1])),
            t_eval=query,
        )["states"],
        dtype=float,
    )
    tracker = np.asarray(plan.start_state_synodic, dtype=float).copy()
    relative = np.empty((query.size, 6))
    for index, epoch in enumerate(query):
        increment = nominal_velocity_increment(
            plan.times, plan.dvs_synodic, float(epoch), tolerance=tolerance
        )
        if exclude_terminal_pulse and abs(float(epoch) - float(plan.times[-1])) <= tolerance:
            increment = np.zeros(3)
        tracker[3:] += increment
        relative[index] = tracker - target_states[index]
        if index + 1 < query.size:
            tracker = np.asarray(
                dynamics.propagate(
                    tracker,
                    (float(epoch), float(query[index + 1])),
                    t_eval=[float(query[index + 1])],
                )["states"],
                dtype=float,
            )[-1]
    return relative


def geometric_metrics(
    relative_positions_km: npt.ArrayLike,
    radial_vectors: npt.ArrayLike,
    antisun_vectors: npt.ArrayLike,
    times_et: npt.ArrayLike,
    *,
    flyaround_start_et: float,
    flyaround_end_et: float,
    corridor_scan_deg: Sequence[float],
    keep_out_km: float,
    terminal_distance_km: float,
) -> TrajectoryMetrics:
    """由相对位置与参考方向计算距离、禁入球与走廊指标。

    Args:
        relative_positions_km: 追踪器减目标的位置，J2000，km，形状 ``(n, 3)``。
        radial_vectors: 目标相对月球的径向矢量，J2000，km，形状 ``(n, 3)``。
        antisun_vectors: 目标相对太阳的反太阳方向矢量，J2000，km，
            形状 ``(n, 3)``。
        times_et: 采样历元，SPICE ET 秒，形状 ``(n,)``。
        flyaround_start_et: 绕飞段起点，SPICE ET 秒。
        flyaround_end_et: 绕飞段终点，SPICE ET 秒。
        corridor_scan_deg: 走廊半角扫描，度。
        keep_out_km: 禁入球半径，km。
        terminal_distance_km: 终端相对距离，km。

    Returns:
        :class:`TrajectoryMetrics`。

    Raises:
        ValueError: 形状不一致或采样为空。
    """
    relative = np.asarray(relative_positions_km, dtype=float)
    radial = np.asarray(radial_vectors, dtype=float)
    antisun = np.asarray(antisun_vectors, dtype=float)
    times = np.asarray(times_et, dtype=float)
    if relative.ndim != 2 or relative.shape[1] != 3:
        raise ValueError(f"相对位置形状须为 (n, 3)，得到 {relative.shape}")
    if radial.shape != relative.shape or antisun.shape != relative.shape:
        raise ValueError("参考方向与相对位置形状不一致")
    if times.shape != (relative.shape[0],):
        raise ValueError(f"采样历元形状须为 ({relative.shape[0]},)，得到 {times.shape}")
    if relative.shape[0] == 0:
        raise ValueError("采样不能为空")
    distances = np.linalg.norm(relative, axis=1)
    radial_angles = los_angles(relative, radial)
    antisun_angles = los_angles(relative, antisun)
    mask = (times >= float(flyaround_start_et)) & (times <= float(flyaround_end_et))
    if not np.any(mask):
        mask = np.ones_like(times, dtype=bool)
    return TrajectoryMetrics(
        min_distance_km=float(distances.min()),
        keep_out_violation_fraction=keep_out_violation_fraction(distances, keep_out_km),
        flyaround_min_distance_km=float(distances[mask].min()),
        flyaround_max_distance_km=float(distances[mask].max()),
        flyaround_keep_out_violation_fraction=keep_out_violation_fraction(
            distances[mask], keep_out_km
        ),
        visibility_radial={
            float(half): visibility_fraction(radial_angles, float(half))
            for half in corridor_scan_deg
        },
        visibility_antisun={
            float(half): visibility_fraction(antisun_angles, float(half))
            for half in corridor_scan_deg
        },
        flyaround_visibility_radial={
            float(half): visibility_fraction(radial_angles[mask], float(half))
            for half in corridor_scan_deg
        },
        terminal_distance_km=float(terminal_distance_km),
    )


def trajectory_metrics(
    tracker_states_j2000: npt.ArrayLike,
    target_states_j2000: npt.ArrayLike,
    sample_ets: npt.ArrayLike,
    moon_positions_j2000: npt.ArrayLike,
    sun_positions_j2000: npt.ArrayLike,
    *,
    flyaround_start_et: float,
    flyaround_end_et: float,
    corridor_scan_deg: Sequence[float],
    keep_out_km: float,
    terminal_distance_km: float,
) -> TrajectoryMetrics:
    """由 J2000 目标与追踪器状态计算相对轨迹指标。

    Args:
        tracker_states_j2000: 追踪器状态，J2000，km 与 km/s，形状 ``(n, 6)``。
        target_states_j2000: 目标状态，J2000，km 与 km/s，形状 ``(n, 6)``。
        sample_ets: 采样历元，SPICE ET 秒，形状 ``(n,)``。
        moon_positions_j2000: 月球位置，J2000，km，形状 ``(n, 3)``。
        sun_positions_j2000: 太阳位置，J2000，km，形状 ``(n, 3)``。
        flyaround_start_et: 绕飞段起点，SPICE ET 秒。
        flyaround_end_et: 绕飞段终点，SPICE ET 秒。
        corridor_scan_deg: 走廊半角扫描，度。
        keep_out_km: 禁入球半径，km。
        terminal_distance_km: 终端相对距离，km。

    Returns:
        :class:`TrajectoryMetrics`。

    Raises:
        ValueError: 状态或参考位置形状不一致。
    """
    tracker = np.asarray(tracker_states_j2000, dtype=float)
    target = np.asarray(target_states_j2000, dtype=float)
    moon = np.asarray(moon_positions_j2000, dtype=float)
    sun = np.asarray(sun_positions_j2000, dtype=float)
    if tracker.shape != target.shape or tracker.ndim != 2 or tracker.shape[1] != 6:
        raise ValueError(
            f"目标与追踪器状态形状须一致且为 (n, 6)，得到 {target.shape} 与 {tracker.shape}"
        )
    if moon.shape != (tracker.shape[0], 3) or sun.shape != (tracker.shape[0], 3):
        raise ValueError("天体位置形状须为 (n, 3)")
    return geometric_metrics(
        tracker[:, :3] - target[:, :3],
        target[:, :3] - moon,
        target[:, :3] - sun,
        sample_ets,
        flyaround_start_et=flyaround_start_et,
        flyaround_end_et=flyaround_end_et,
        corridor_scan_deg=corridor_scan_deg,
        keep_out_km=keep_out_km,
        terminal_distance_km=terminal_distance_km,
    )


class _FrameMatrixCache:
    """缓存会合系与 J2000 的 6x6 线性部分。"""

    def __init__(self, frame: SynodicFrame) -> None:
        self.frame = frame
        self._forward: dict[float, FloatArray] = {}
        self._inverse: dict[float, FloatArray] = {}

    def to_j2000_matrix(self, et: float) -> FloatArray:
        key = float(et)
        matrix = self._forward.get(key)
        if matrix is None:
            matrix = self.frame.to_j2000_matrix(key)
            self._forward[key] = matrix
        return matrix

    def from_j2000_matrix(self, et: float) -> FloatArray:
        key = float(et)
        matrix = self._inverse.get(key)
        if matrix is None:
            matrix = self.frame.from_j2000_matrix(key)
            self._inverse[key] = matrix
        return matrix


def build_nominal_plan(
    dynamics: CR3BPDynamics,
    seed: QuasiDroSeed,
    model: MissionModel,
) -> NominalPlan:
    """按任务模型构造 CR3BP 标称计划。

    Args:
        dynamics: 地月 CR3BP 动力学。
        seed: 拟 DRO 种子。
        model: 任务模型。

    Returns:
        :class:`NominalPlan`。

    Raises:
        RuntimeError: 两脉冲转移未收敛。
    """
    model.validate()
    period = float(seed.period_tu)
    t1 = float(model.approach_periods) * period
    t2 = t1 + float(model.flyaround_periods) * period
    t3 = t2 + float(model.departure_periods) * period
    times = np.array([0.0, t1, t2, t3], dtype=float)
    orbit_end = t3 + 0.01 * period
    points = max(int(round((orbit_end / period) * model.sample_points_per_period)) + 1, 3)
    orbit = _build_target_orbit(dynamics, seed, orbit_end, points)
    design = _design_flyaround(dynamics, orbit, seed, model, t1, t2)
    plan = _build_impulse_plan(orbit, dynamics, seed, design, model, times)
    # 末端脉冲方案不含第四脉冲。``_build_impulse_plan`` 的终端相对状态是脉冲后
    # 状态，减去第四脉冲得到同一历元的脉冲前状态。
    terminal_pulse = np.asarray(plan.dvs_synodic[-1], dtype=float)
    nominal_terminal_synodic = np.asarray(
        plan.nominal_terminal_relative_synodic, dtype=float
    ).copy()
    nominal_terminal_synodic[3:] -= terminal_pulse
    relative = RelativeDynamics(TargetOrbit(orbit), dynamics)
    position_lvlh, velocity_lvlh = relative.to_lvlh(
        nominal_terminal_synodic, t3, LVLHReference.SECONDARY
    )
    characteristic_length = float(dynamics.system.characteristic_length)
    time_unit = float(dynamics.system.characteristic_time)
    scale = np.array([characteristic_length] * 3 + [characteristic_length / time_unit] * 3)
    nominal_terminal_lvlh = np.concatenate([position_lvlh, velocity_lvlh]) * scale
    return NominalPlan(
        model=model,
        orbit=orbit,
        design=design,
        plan=plan,
        times=times,
        t1=t1,
        t2=t2,
        t3=t3,
        nominal_terminal_synodic=nominal_terminal_synodic,
        nominal_terminal_lvlh=nominal_terminal_lvlh,
        open_loop_dv_m_s=float(np.sum(plan.phase_dv_m_s[:3])),
    )


def _metric_time_grid(
    et0: float,
    et_end: float,
    periods: float,
    samples_per_period: int,
    fine_ets: FloatArray,
) -> FloatArray:
    """构造均匀指标采样与细网格边界的并集。

    传播器的 t_eval 预处理会把极近的时间点合并。ET 秒在 1e9 量级时双精度
    分辨率为 1e-7 量级，因此相邻采样至少留 1e-3 s 间隔，避免目标与追踪器
    两侧的采样数不一致。并集末点固定为窗口终点。
    """
    points = max(int(round(float(periods) * samples_per_period)) + 1, 2)
    uniform = np.linspace(float(et0), float(et_end), points)
    grid = np.unique(np.concatenate([uniform, np.asarray(fine_ets, dtype=float)]))
    minimum_gap = 1e-3
    kept = [float(grid[0])]
    for index in range(1, grid.shape[0]):
        value = float(grid[index])
        if value - kept[-1] >= minimum_gap:
            kept.append(value)
        elif index == grid.shape[0] - 1:
            kept[-1] = value
    return np.asarray(kept, dtype=float)


def build_target_grid(
    model: Any,
    frame: SynodicFrame,
    target_initial_j2000: npt.ArrayLike,
    *,
    periods: float,
    period_tu: float,
    samples_per_period: int,
    max_steps: int = _MAX_STEPS,
) -> TargetGrid:
    """传播高保真目标在细网格上的状态与相对 STM，并采样指标历元。

    Args:
        model: 高保真力模型，STM 路径须可用。
        frame: 会合系与 J2000 的帧适配器。
        target_initial_j2000: 目标初始 J2000 状态，形状 ``(6,)``。
        periods: 任务窗口长度，单位频闪周期。
        period_tu: 频闪周期，TU。
        samples_per_period: 指标采样密度，每周期点数。
        max_steps: 单段最大积分步数。

    Returns:
        :class:`TargetGrid`。

    Raises:
        ValueError: 初始状态形状不符。
    """
    initial = np.asarray(target_initial_j2000, dtype=float)
    if initial.shape != (6,):
        raise ValueError(f"目标初始状态形状须为 (6,)，得到 {initial.shape}")
    started = time.perf_counter()
    n_fine = int(round(float(periods) * FINE_SEGMENTS_PER_PERIOD))
    fine_tu = segment_boundaries(periods, FINE_SEGMENTS_PER_PERIOD, period_tu)
    et0 = float(frame.et0)
    time_unit = float(frame.time_unit)
    fine_ets = et0 + fine_tu * time_unit
    metric_ets = _metric_time_grid(
        et0,
        float(fine_ets[-1]),
        periods,
        samples_per_period,
        fine_ets,
    )
    cache = _FrameMatrixCache(frame)

    fine_states = np.empty((n_fine + 1, 6))
    fine_states[0] = initial
    fine_stms = np.empty((n_fine, 6, 6))
    state = initial
    for index in range(n_fine):
        start_et = float(fine_ets[index])
        end_et = float(fine_ets[index + 1])
        result = model.propagate(
            state,
            (start_et, end_et),
            t_eval=[end_et],
            with_stm=True,
            max_steps=int(max_steps),
        )
        fine_states[index + 1] = np.asarray(result["states"], dtype=float)[-1]
        phi_j2000 = np.asarray(result["stm"], dtype=float)[-1]
        fine_stms[index] = (
            cache.from_j2000_matrix(end_et) @ phi_j2000 @ cache.to_j2000_matrix(start_et)
        )
        state = fine_states[index + 1]

    metric_result = model.propagate(
        initial,
        (et0, float(fine_ets[-1])),
        t_eval=metric_ets[1:],
        max_steps=int(max_steps),
    )
    metric_states = np.vstack([initial[None, :], np.asarray(metric_result["states"], dtype=float)])
    if metric_states.shape[0] != metric_ets.shape[0]:
        raise RuntimeError(
            f"目标指标采样数 {metric_states.shape[0]} 与历元数 {metric_ets.shape[0]} 不一致"
        )
    return TargetGrid(
        fine_tu=fine_tu,
        fine_ets=fine_ets,
        fine_states=fine_states,
        fine_stms=fine_stms,
        metric_ets=metric_ets,
        metric_states=metric_states,
        elapsed_s=time.perf_counter() - started,
    )


def _fill_metric_state(
    states: FloatArray,
    filled: npt.NDArray[np.bool_],
    metric_ets: FloatArray,
    et: float,
    state: npt.ArrayLike,
    *,
    tolerance_s: float = 1e-3,
) -> None:
    """把同一历元的状态写入指标网格，历元不在网格内则忽略。"""
    index = int(np.argmin(np.abs(metric_ets - float(et))))
    if abs(float(metric_ets[index]) - float(et)) <= tolerance_s:
        states[index] = np.asarray(state, dtype=float)
        filled[index] = True


def correction_increment(
    law: str,
    stm: npt.ArrayLike,
    relative_state: npt.ArrayLike,
    nominal_terminal_state: npt.ArrayLike,
    nominal_increment: npt.ArrayLike | None = None,
    *,
    position_weight: float = DEFAULT_POSITION_WEIGHT,
) -> tuple[FloatArray, FloatArray, float]:
    """按修正律给出段首脉冲。

    ``position`` 用相对 STM 做终端位置打靶。``velocity`` 只把段首速度差
    清零，位置差留给下一段，属于简单的全状态速度反馈。``state`` 对终端
    六维状态做加权最小二乘，位置行权重由 ``position_weight`` 给出。

    Args:
        law: 修正律名称，取 ``position``、``velocity`` 或 ``state``。
        stm: 段相对 STM，形状 ``(6, 6)``。
        relative_state: 段首实测相对状态，形状 ``(6,)``。
        nominal_terminal_state: 段末 CR3BP 标称相对状态，形状 ``(6,)``。
        nominal_increment: 段首标称脉冲，形状 ``(3,)``。
        position_weight: ``state`` 律中位置行相对速度行的权重。

    Returns:
        ``(dv, predicted_terminal, position_residual)``。``velocity`` 律的
        位置残差是未打靶的线性预测位置差。

    Raises:
        ValueError: 修正律未知或输入形状不符。
    """
    if law == "position":
        return solve_terminal_position_increment(
            stm, relative_state, nominal_terminal_state, nominal_increment
        )
    if law not in ("velocity", "state"):
        raise ValueError(f"未知修正律 {law!r}，可选 {'、'.join(CORRECTION_LAWS)}")
    matrix = np.asarray(stm, dtype=float)
    state = np.asarray(relative_state, dtype=float)
    target = np.asarray(nominal_terminal_state, dtype=float)
    if matrix.shape != (6, 6) or state.shape != (6,) or target.shape != (6,):
        raise ValueError("修正律输入形状不符")
    increment = (
        np.zeros(3) if nominal_increment is None else np.asarray(nominal_increment, dtype=float)
    )
    if increment.shape != (3,):
        raise ValueError(f"nominal_increment 形状须为 (3,)，得到 {increment.shape}")
    if law == "velocity":
        dv = target[3:] - (state[3:] + increment)
    else:
        if position_weight <= 0.0:
            raise ValueError(f"位置权重须为正，当前 {position_weight}")
        post_impulse = state + np.concatenate([np.zeros(3), increment])
        predicted = matrix @ post_impulse
        weights = np.array([position_weight] * 3 + [1.0] * 3)
        weighted_matrix = matrix[:, 3:] * weights[:, None]
        weighted_rhs = (target - predicted) * weights
        dv = np.linalg.lstsq(weighted_matrix, weighted_rhs, rcond=None)[0]
    predicted = matrix @ (state + np.concatenate([np.zeros(3), increment + dv]))
    residual = float(np.linalg.norm(predicted[:3] - target[:3]))
    return dv, predicted, residual


def run_case(
    model: Any,
    frame: SynodicFrame,
    target_grid: TargetGrid,
    nominal_plan: NominalPlan,
    dynamics: CR3BPDynamics,
    seed: QuasiDroSeed,
    *,
    force_subset: str,
    segments_per_period: int,
    corrected: bool,
    law: str = "position",
    position_weight: float = DEFAULT_POSITION_WEIGHT,
    max_steps: int = _MAX_STEPS,
) -> CaseResult:
    """在一个力模型与振幅下执行逐段修正或开环传播。

    Args:
        model: 高保真力模型。
        frame: 会合系与 J2000 的帧适配器。
        target_grid: 高保真目标网格。
        nominal_plan: CR3BP 标称计划。
        dynamics: 地月 CR3BP 动力学。
        seed: 拟 DRO 种子。
        force_subset: 力项子集名称。
        segments_per_period: 每周期修正段数。
        corrected: 是否施加逐段修正。``False`` 时只施加标称脉冲。
        law: 修正律名称，取 ``position``、``velocity`` 或 ``state``。
        position_weight: ``state`` 律的位置行权重。
        max_steps: 单段最大积分步数。

    Returns:
        :class:`CaseResult`。

    Raises:
        ValueError: 段数不整除细网格。
        RuntimeError: 采样数不一致。
    """
    if FINE_SEGMENTS_PER_PERIOD % int(segments_per_period) != 0:
        raise ValueError(
            f"每周期段数须整除细网格 {FINE_SEGMENTS_PER_PERIOD}，当前 {segments_per_period}"
        )
    if corrected and law not in CORRECTION_LAWS:
        raise ValueError(f"未知修正律 {law!r}，可选 {'、'.join(CORRECTION_LAWS)}")
    if corrected and position_weight <= 0.0:
        raise ValueError(f"位置权重须为正，当前 {position_weight}")
    started = time.perf_counter()
    period_tu = float(seed.period_tu)
    characteristic_length = float(dynamics.system.characteristic_length)
    time_unit = float(dynamics.system.characteristic_time)
    cache = _FrameMatrixCache(frame)
    periods = float(nominal_plan.model.periods)
    coarse_tu = segment_boundaries(periods, int(segments_per_period), period_tu)
    et0 = float(frame.et0)
    coarse_ets = et0 + coarse_tu * time_unit
    tolerance = _TIME_TOL * period_tu
    for nominal_time in nominal_plan.plan.times:
        distance = float(np.min(np.abs(coarse_tu - float(nominal_time))))
        if distance > tolerance:
            raise ValueError(
                f"标称脉冲时刻 {nominal_time:.6f} TU 不在段边界上，"
                f"最近边界差 {distance:.3e} TU。请让段数整除周期结构"
            )
    nominal_states = replay_nominal_relative_states(
        dynamics,
        seed.section_synodic,
        nominal_plan.plan,
        coarse_tu,
        tolerance=tolerance,
        exclude_terminal_pulse=True,
    )

    tracker = frame.to_j2000(np.asarray(nominal_plan.plan.start_state_synodic, dtype=float), et0)
    metric_ets = target_grid.metric_ets
    tracker_metric = np.full((metric_ets.shape[0], 6), np.nan)
    metric_filled = np.zeros(metric_ets.shape[0], dtype=bool)
    records: list[SegmentRecord] = []
    correction_cost = 0.0
    phase_cost = {"approach": 0.0, "flyaround": 0.0, "departure": 0.0}
    total_cost = 0.0
    stms: list[FloatArray] = []
    fine_ratio = FINE_SEGMENTS_PER_PERIOD // int(segments_per_period)
    n_coarse = coarse_tu.shape[0] - 1

    for index in range(n_coarse):
        fine_start = index * fine_ratio
        fine_end = (index + 1) * fine_ratio
        stm = compose_segment_stms(target_grid.fine_stms[fine_start:fine_end])
        stms.append(stm)
        start_et = float(coarse_ets[index])
        end_et = float(coarse_ets[index + 1])
        target_state = target_grid.fine_states[fine_start]
        relative = cache.from_j2000_matrix(start_et) @ (tracker - target_state)
        nominal_increment = nominal_velocity_increment(
            nominal_plan.plan.times,
            nominal_plan.plan.dvs_synodic,
            float(coarse_tu[index]),
            tolerance=tolerance,
        )
        nominal_cost = impulse_cost_m_s(nominal_increment, characteristic_length, time_unit)
        if corrected:
            correction, _, _ = correction_increment(
                law,
                stm,
                relative,
                nominal_states[index + 1],
                nominal_increment,
                position_weight=position_weight,
            )
        else:
            correction = np.zeros(3)
        combined = nominal_increment + correction
        combined_cost = impulse_cost_m_s(combined, characteristic_length, time_unit)
        correction_value = impulse_cost_m_s(correction, characteristic_length, time_unit)
        correction_cost += correction_value
        phase = segment_phase(float(coarse_tu[index]), nominal_plan.t1, nominal_plan.t2, tolerance)
        phase_cost[phase] += correction_value
        total_cost += combined_cost
        post_nominal = relative.copy()
        post_nominal[3:] += nominal_increment
        error = post_nominal - nominal_states[index]
        position_error_km = float(np.linalg.norm(error[:3])) * characteristic_length
        velocity_error_m_s = (
            float(np.linalg.norm(error[3:])) * characteristic_length / time_unit * 1000.0
        )
        records.append(
            SegmentRecord(
                index=index,
                start_tu=float(coarse_tu[index]),
                nominal_dv_m_s=nominal_cost,
                correction_dv_m_s=correction_value,
                combined_dv_m_s=combined_cost,
                position_error_km=position_error_km,
                velocity_error_m_s=velocity_error_m_s,
                stm_norm=float(np.linalg.norm(stm, 2)),
                phase=phase,
            )
        )
        tracker[3:] += cache.to_j2000_matrix(start_et)[3:, 3:] @ combined
        _fill_metric_state(tracker_metric, metric_filled, metric_ets, start_et, tracker)
        inner = metric_ets[(metric_ets > start_et) & (metric_ets < end_et)]
        if inner.size == 0:
            inner = np.array([end_et])
        result = model.propagate(
            tracker,
            (start_et, end_et),
            t_eval=inner,
            max_steps=int(max_steps),
        )
        states = np.asarray(result["states"], dtype=float)
        times = np.asarray(result["time"], dtype=float)
        for et_value, state in zip(times, states, strict=True):
            _fill_metric_state(tracker_metric, metric_filled, metric_ets, float(et_value), state)
        tracker = states[-1].copy()

    terminal_et = float(coarse_ets[-1])
    # 末端脉冲方案不含第四脉冲。末段在段首由修正律打靶终端位置，任务在
    # 最后一段传播结束时终止，开环路径同样不施加第四脉冲。
    terminal_state = tracker.copy()
    _fill_metric_state(tracker_metric, metric_filled, metric_ets, terminal_et, terminal_state)
    if not np.all(metric_filled):
        missing = int(np.count_nonzero(~metric_filled))
        raise RuntimeError(f"指标网格有 {missing} 个历元未填充")

    terminal_relative = cache.from_j2000_matrix(terminal_et) @ (
        terminal_state - target_grid.fine_states[-1]
    )
    relative = RelativeDynamics(TargetOrbit(nominal_plan.orbit), dynamics)
    position_lvlh, velocity_lvlh = relative.to_lvlh(
        terminal_relative, float(nominal_plan.t3), LVLHReference.SECONDARY
    )
    scale = np.array([characteristic_length] * 3 + [characteristic_length / time_unit] * 3)
    terminal_lvlh = np.concatenate([position_lvlh, velocity_lvlh]) * scale
    terminal_error = terminal_lvlh - nominal_plan.nominal_terminal_lvlh
    terminal_distance_km = float(np.linalg.norm(terminal_relative[:3]) * characteristic_length)

    moon_positions = np.array(
        [
            np.asarray(spice_state, dtype=float)[:3]
            for spice_state in (
                frame.system.spice.get_body_state("MOON", float(et), "J2000", "EARTH")
                for et in target_grid.metric_ets
            )
        ]
    )
    sun_positions = np.array(
        [
            np.asarray(spice_state, dtype=float)[:3]
            for spice_state in (
                frame.system.spice.get_body_state("SUN", float(et), "J2000", "EARTH")
                for et in target_grid.metric_ets
            )
        ]
    )
    metrics = trajectory_metrics(
        tracker_metric,
        target_grid.metric_states,
        target_grid.metric_ets,
        moon_positions,
        sun_positions,
        flyaround_start_et=et0 + nominal_plan.t1 * time_unit,
        flyaround_end_et=et0 + nominal_plan.t2 * time_unit,
        corridor_scan_deg=nominal_plan.model.corridor_scan_deg,
        keep_out_km=nominal_plan.model.keep_out_km,
        terminal_distance_km=terminal_distance_km,
    )
    max_segment, mean_segment, max_period, mean_period = segment_amplification_summary(
        stms, int(segments_per_period)
    )
    terminal_position_error_km = float(np.linalg.norm(terminal_error[:3]))
    terminal_velocity_error_m_s = float(np.linalg.norm(terminal_error[3:]) * 1000.0)
    open_loop_dv = float(nominal_plan.open_loop_dv_m_s)
    increase = total_cost / open_loop_dv - 1.0 if open_loop_dv > 0.0 else math.inf
    return CaseResult(
        config=CaseConfig(
            force_subset=force_subset,
            inplane_km=float(nominal_plan.model.inplane_km),
            normal_km=float(nominal_plan.model.normal_km),
            segments_per_period=int(segments_per_period),
            corrected=bool(corrected),
            law=str(law) if corrected else "none",
        ),
        segments=tuple(records),
        total_dv_m_s=float(total_cost),
        correction_dv_m_s=float(correction_cost),
        approach_correction_dv_m_s=float(phase_cost["approach"]),
        flyaround_correction_dv_m_s=float(phase_cost["flyaround"]),
        departure_correction_dv_m_s=float(phase_cost["departure"]),
        open_loop_dv_m_s=open_loop_dv,
        dv_increase_ratio=float(increase),
        terminal_position_error_km=terminal_position_error_km,
        terminal_velocity_error_m_s=terminal_velocity_error_m_s,
        terminal_error_lvlh=terminal_error,
        terminal_relative_lvlh=terminal_lvlh,
        metrics=metrics,
        max_segment_stm_norm=max_segment,
        mean_segment_stm_norm=mean_segment,
        max_period_stm_norm=max_period,
        mean_period_stm_norm=mean_period,
        meets_position=terminal_position_error_km <= POSITION_THRESHOLD_KM,
        meets_dv_increase=increase <= DV_INCREASE_THRESHOLD,
        meets_keep_out=metrics.keep_out_violation_fraction <= KEEP_OUT_VIOLATION_THRESHOLD,
        elapsed_s=time.perf_counter() - started,
    )


def _build_model(
    subset: str,
    spice: SPICEManager,
    *,
    earth_degree: int,
    moon_degree: int,
    max_step: float,
) -> Any:
    """按子集构造高保真力模型。"""
    if subset == "full":
        return build_reference_model(
            spice,
            earth_degree=int(earth_degree),
            moon_degree=int(moon_degree),
            srp_area=5.0,
            srp_mass=500.0,
            srp_cr=1.5,
            rtol=1e-12,
            atol=1e-12,
            max_step=float(max_step),
        )
    if subset == "point_mass":
        earth = 0
        moon = 0
    elif subset == "earth_non_spherical":
        earth = int(earth_degree)
        moon = 0
    elif subset == "moon_non_spherical":
        earth = int(earth_degree)
        moon = int(moon_degree)
    else:
        raise ValueError(f"未知力项子集 {subset!r}")
    return build_force_model(
        spice,
        earth_degree=earth,
        moon_degree=moon,
        include_sun=True,
        extra_third_bodies=("VENUS", "JUPITER"),
        earth_tide=False,
        moon_tide=False,
        srp_area=None,
        rtol=1e-12,
        atol=1e-12,
        max_step=float(max_step),
    )


def _law_description(results: Sequence[CaseResult]) -> str:
    """按本批结果实际使用的修正律生成说明。"""
    laws = sorted({result.config.law for result in results if result.config.corrected})
    if not laws:
        return "本批没有逐段修正算例，修正律未评估。"
    if len(laws) == 1:
        head = f"修正律为{CORRECTION_LAW_DESCRIPTIONS[laws[0]]}。"
    else:
        parts = [f"{law} 为{CORRECTION_LAW_DESCRIPTIONS[law]}" for law in laws]
        head = "本批混用修正律，" + "。".join(parts) + "。"
    return (
        head + "单脉冲不改变段首位置。总速度增量按每个脉冲历元标称与修正合矢量的"
        "范数求和，开环基准取同振幅 CR3BP 标称计划不含第四脉冲的前三脉冲之和。"
    )


def _terminal_scheme_description(results: Sequence[CaseResult]) -> str:
    """按本批实际修正律生成末端脉冲方案说明。"""
    law_text = {
        "position": ("修正算例的终端位置由最后一段段首修正打靶，终端速度是修正律作用后的自由结果"),
        "velocity": ("修正算例的末段只把段首速度拉回标称，终端位置与速度都不再由最后一段保证"),
        "state": (
            "修正算例的末段做加权最小二乘，终端位置不保证命中，终端状态是修正律作用后的自由结果"
        ),
    }
    laws = sorted({result.config.law for result in results if result.config.corrected})
    head = "末端脉冲方案不含标称计划第四脉冲。任务在末段传播结束时终止。"
    tail = "开环基准与修正算例都不施加第四脉冲。"
    if not laws:
        return head + "本批没有逐段修正算例，末端脉冲方案只作用于开环基准。" + tail
    if len(laws) == 1:
        body = law_text[laws[0]] + "。"
    else:
        parts = [f"{law} 为{law_text[law]}" for law in laws]
        body = "本批混用修正律，" + "。".join(parts) + "。"
    return head + body + tail


def _format_ratio(value: float) -> str:
    """把增加比例格式化为百分数。"""
    if not math.isfinite(value):
        return "inf"
    return f"{value * 100.0:+.4f}%"


def _format_markdown(
    seed: QuasiDroSeed,
    dynamics: CR3BPDynamics,
    monodromy_norm: float,
    lower_bound: int,
    results: Sequence[CaseResult],
    *,
    epoch: str,
    periods: float,
    approach_periods: float,
    departure_periods: float,
    earth_degree: int,
    moon_degree: int,
    sample_points_per_period: int,
    total_elapsed_s: float,
) -> str:
    """生成结果 Markdown。"""
    period_days = float(seed.period_tu) * float(dynamics.system.characteristic_time) / 86400.0
    flyaround_periods = float(periods) - float(approach_periods) - float(departure_periods)
    lines = ["# 高保真逐段修正频率评估（#963）", ""]
    lines.append(f"- 历元：{epoch} UTC")
    lines.append(
        f"- 目标：拟 DRO 成员，{seed.grid} 点，法向振幅 {seed.amplitude:.6g}，"
        f"频闪周期 {seed.period_tu:.9f} TU，约 {period_days:.4f} d"
    )
    amplitude_pairs = sorted(
        {(result.config.inplane_km, result.config.normal_km) for result in results}
    )
    if amplitude_pairs:
        amplitude_text = "、".join(
            f"面内 {inplane:g} km、法向 {normal:g} km" for inplane, normal in amplitude_pairs
        )
    else:
        amplitude_text = "绕飞振幅未记录"
    lines.append(
        f"- 任务窗口：{periods:g} 个频闪周期，接近 {approach_periods:g}、"
        f"绕飞 {flyaround_periods:g}、撤离 {departure_periods:g}，"
        f"{amplitude_text}，禁入球 {DEFAULT_KEEP_OUT_KM:g} km"
    )
    lines.append(
        f"- 力模型阶次：全模型为地球 {earth_degree} 阶、月球 {moon_degree} 阶，"
        "含固体潮、炮弹光压与地月圆锥阴影。质点基准取地球点质量与月球第三体，"
        "加地球非球形取地球球谐与月球第三体，加月球非球形取地球与月球球谐"
    )
    lines.append(f"- 指标采样：每周期 {sample_points_per_period} 点，并补 42 段每周期细网格边界")
    lines.append(f"- 脚本总耗时：{total_elapsed_s:.1f} s")
    lines.append("")
    lines.append("## 段数下限")
    lines.append("")
    lines.append("| 项目 | 取值 |")
    lines.append("| --- | --- |")
    lines.append(f"| CR3BP 单周期 STM 2 范数 | {monodromy_norm:.6e} |")
    lines.append(f"| log10 单周期 STM 范数 | {math.log10(monodromy_norm):.6f} |")
    lines.append(f"| 每段允许放大 | {ALLOWED_SEGMENT_AMPLIFICATION:g} |")
    lines.append(f"| 每周期段数下限 | {lower_bound} |")
    lines.append(f"| 参考量级 3e6 对应下限 | {segment_lower_bound(REFERENCE_MONODROMY_NORM):d} |")
    lines.append("")
    lines.append("## 算例结果")
    lines.append("")
    header = [
        "力项子集",
        "面内 km",
        "法向 km",
        "段每周期",
        "修正",
        "终端 dr km",
        "终端 dv m/s",
        "总 dv m/s",
        "修正 dv m/s",
        "接近修正 dv",
        "绕飞修正 dv",
        "撤离修正 dv",
        "相对开环增加",
        "禁入球违约",
        "绕飞违约",
        "绕飞最大 km",
        "60 度径向",
        "绕飞 60 度径向",
        "段放大最大",
        "周期放大最大",
        "判定",
        "耗时 s",
    ]
    lines.append("| " + " | ".join(header) + " |")
    lines.append("| " + " | ".join(["---"] * len(header)) + " |")
    for result in results:
        config = result.config
        metrics = result.metrics
        verdict = (
            "满足"
            if result.meets_position and result.meets_dv_increase and result.meets_keep_out
            else "不满足"
        )
        lines.append(
            "| "
            + " | ".join(
                [
                    FORCE_SUBSET_LABELS.get(config.force_subset, config.force_subset),
                    f"{config.inplane_km:g}",
                    f"{config.normal_km:g}",
                    str(config.segments_per_period),
                    (
                        "开环"
                        if not config.corrected
                        else {
                            "position": "逐段位置",
                            "velocity": "逐段速度",
                            "state": "逐段全状态",
                        }.get(config.law, config.law)
                    ),
                    f"{result.terminal_position_error_km:.6f}",
                    f"{result.terminal_velocity_error_m_s:.6f}",
                    f"{result.total_dv_m_s:.6f}",
                    f"{result.correction_dv_m_s:.6f}",
                    f"{result.approach_correction_dv_m_s:.6f}",
                    f"{result.flyaround_correction_dv_m_s:.6f}",
                    f"{result.departure_correction_dv_m_s:.6f}",
                    _format_ratio(result.dv_increase_ratio),
                    f"{metrics.keep_out_violation_fraction:.6f}",
                    f"{metrics.flyaround_keep_out_violation_fraction:.6f}",
                    f"{metrics.flyaround_max_distance_km:.6f}",
                    f"{metrics.visibility_radial.get(60.0, math.nan):.4f}",
                    f"{metrics.flyaround_visibility_radial.get(60.0, math.nan):.4f}",
                    f"{result.max_segment_stm_norm:.4f}",
                    f"{result.max_period_stm_norm:.4e}",
                    verdict,
                    f"{result.elapsed_s:.1f}",
                ]
            )
            + " |"
        )
    lines.append("")
    lines.append("## 判读")
    lines.append("")
    corrected_all = [result for result in results if result.config.corrected]
    full_corrected = [result for result in corrected_all if result.config.force_subset == "full"]
    if full_corrected:
        meeting = [
            result
            for result in full_corrected
            if result.meets_position and result.meets_dv_increase and result.meets_keep_out
        ]
        if meeting:
            counts = sorted({result.config.segments_per_period for result in meeting})
            lines.append(
                "全模型下满足终端位置 100 m、速度增量增加不超过 10% 与禁入球违约"
                f"不超过 5% 的段数为 {'、'.join(str(value) for value in counts)}。"
            )
        else:
            lines.append("全模型下没有算例同时满足三项阈值。")
        position_ok = all(result.meets_position for result in full_corrected)
        keep_out_ok = all(result.meets_keep_out for result in full_corrected)
        dv_ok = any(result.meets_dv_increase for result in full_corrected)
        lines.append(
            f"全模型逐段算例的终端位置阈值{'全部满足' if position_ok else '未全部满足'}，"
            f"禁入球阈值{'全部满足' if keep_out_ok else '未全部满足'}，"
            f"速度增量阈值{'至少一个算例满足' if dv_ok else '没有一个算例满足'}。"
        )
        for result in full_corrected:
            lines.append(
                f"全模型、面内 {result.config.inplane_km:g} km、每周期 "
                f"{result.config.segments_per_period} 段：终端位置误差 "
                f"{result.terminal_position_error_km:.6f} km，终端速度误差 "
                f"{result.terminal_velocity_error_m_s:.6f} m/s，总速度增量 "
                f"{result.total_dv_m_s:.6f} m/s，相对开环增加 "
                f"{_format_ratio(result.dv_increase_ratio)}，禁入球违约 "
                f"{result.metrics.keep_out_violation_fraction:.6f}。"
                f"修正脉冲按阶段为接近 {result.approach_correction_dv_m_s:.6f}、"
                f"绕飞 {result.flyaround_correction_dv_m_s:.6f}、"
                f"撤离 {result.departure_correction_dv_m_s:.6f} m/s。"
            )
        largest = max(full_corrected, key=lambda item: item.correction_dv_m_s)
        lines.append(
            f"修正速度增量最大的全模型算例为每周期 "
            f"{largest.config.segments_per_period} 段，其中接近 "
            f"{largest.approach_correction_dv_m_s:.6f}、绕飞 "
            f"{largest.flyaround_correction_dv_m_s:.6f}、撤离 "
            f"{largest.departure_correction_dv_m_s:.6f} m/s。"
        )
    else:
        lines.append("本批结果没有全模型逐段修正算例，未评估全模型的三项阈值。")
    lines.append(_law_description(corrected_all))
    lines.append(_terminal_scheme_description(corrected_all))
    lines.append(
        "段放大是高保真相对 STM 的 2 范数，周期放大是同周期内各段 STM 依次"
        "相乘后的 2 范数。段数下限按单周期 STM 范数与每段允许 10 倍放大给出。"
    )
    reference_lower = segment_lower_bound(REFERENCE_MONODROMY_NORM)
    lines.append(
        f"本种子实测 CR3BP 单周期 STM 2 范数为 {monodromy_norm:.4e}，"
        f"按每段 10 倍放大给出 {lower_bound} 段下限。高保真拟 DRO 研究记录的 3e6 参考量级"
        f"按同一公式给 {reference_lower} 段参考下限，本表同时列出两种取值的下限。"
    )
    if full_corrected:
        base_amplitude = min(result.config.inplane_km for result in full_corrected)
        baseline_full = [
            result
            for result in full_corrected
            if abs(result.config.inplane_km - base_amplitude) < 1e-12
        ]
    else:
        base_amplitude = math.nan
        baseline_full = []
    if baseline_full:
        parts: list[str] = []
        flyaround_norms: list[tuple[int, float]] = []
        max_norms: list[tuple[int, float, SegmentRecord]] = []
        for result in sorted(baseline_full, key=lambda item: item.config.segments_per_period):
            flyaround_max = max(
                (segment.stm_norm for segment in result.segments if segment.phase == "flyaround"),
                default=math.nan,
            )
            approach_max = max(
                (segment.stm_norm for segment in result.segments if segment.phase == "approach"),
                default=math.nan,
            )
            top = max(result.segments, key=lambda segment: segment.stm_norm)
            parts.append(
                f"{result.config.segments_per_period} 段时接近段最大 {approach_max:.4f}、"
                f"绕飞段最大 {flyaround_max:.4f}"
            )
            flyaround_norms.append((result.config.segments_per_period, flyaround_max))
            max_norms.append((result.config.segments_per_period, top.stm_norm, top))
        lines.append(
            f"面内 {base_amplitude:g} km 全模型实测段放大按阶段如下。" + "。".join(parts) + "。"
        )
        max_top = max(max_norms, key=lambda item: item[1])
        phase_label = PHASE_LABELS.get(max_top[2].phase, max_top[2].phase)
        if len(max_norms) >= 2:
            increasing = all(
                max_norms[index][1] < max_norms[index + 1][1] for index in range(len(max_norms) - 1)
            )
            trend = "，随网格变细反而增大" if increasing else "，随网格变细并非单调增大"
        else:
            trend = ""
        lines.append(
            f"最大段放大出现在{phase_label} t 约 {max_top[2].start_tu:.2f} TU"
            f"{trend}，不宜单独作为频率判据。"
        )
        finite_norms = [(count, value) for count, value in flyaround_norms if math.isfinite(value)]
        below = [count for count, value in finite_norms if value < ALLOWED_SEGMENT_AMPLIFICATION]
        above = [count for count, value in finite_norms if value >= ALLOWED_SEGMENT_AMPLIFICATION]
        if not finite_norms:
            lines.append("本批没有绕飞段 STM 记录，段放大判据未评估。")
        elif below and not above:
            lines.append(
                "绕飞段最大段放大在 "
                + "、".join(str(value) for value in below)
                + f" 段时均低于 {ALLOWED_SEGMENT_AMPLIFICATION:g}，"
                "绕飞段的段数下限可由该项直接对照。"
            )
        elif below and above:
            lines.append(
                "绕飞段最大段放大在 "
                + "、".join(str(value) for value in below)
                + f" 段时低于 {ALLOWED_SEGMENT_AMPLIFICATION:g}，在 "
                + "、".join(str(value) for value in above)
                + " 段时不低于该值。"
            )
        else:
            lines.append(
                f"绕飞段最大段放大在所有测试段数下均不低于 {ALLOWED_SEGMENT_AMPLIFICATION:g}。"
            )
        flyaround_span = float(periods) - float(approach_periods) - float(departure_periods)
        if flyaround_span > 0.0:
            per_period = [
                result.flyaround_correction_dv_m_s / flyaround_span for result in baseline_full
            ]
            if len(per_period) == 1 or max(per_period) - min(per_period) <= 1e-12:
                per_period_text = f"{per_period[0]:.5f} m/s"
            else:
                per_period_text = f"{min(per_period):.5f} 至 {max(per_period):.5f} m/s"
        else:
            per_period_text = "未计算"
        largest = max(baseline_full, key=lambda item: item.correction_dv_m_s)
        transfer = largest.approach_correction_dv_m_s + largest.departure_correction_dv_m_s
        dominant = "接近与撤离转移" if transfer > largest.flyaround_correction_dv_m_s else "绕飞段"
        lines.append(
            f"面内 {base_amplitude:g} km 全模型算例的修正速度增量主要来自{dominant}，"
            f"绕飞段每周期修正为 {per_period_text}。"
        )
        tested_counts = sorted({result.config.segments_per_period for result in baseline_full})
        if meeting:
            lines.append(
                "提高修正频率在 "
                + "、".join(
                    str(value)
                    for value in sorted({result.config.segments_per_period for result in meeting})
                )
                + " 段时满足三项阈值。"
            )
        elif len(tested_counts) >= 2:
            lines.append(
                "仅提高修正频率不能把总速度增量压到开环 CR3BP 的 1.1 倍以内，"
                "需要把标称计划与绕飞放到高保真相对动力学下重新设计。"
            )
        else:
            lines.append(
                f"本批只测试了 {tested_counts[0]} 段每周期，总速度增量已超过开环"
                " CR3BP 的 1.1 倍，本批数据不足以判断提高频率能否满足预算。"
            )
    lines.append(
        f"限制：单历元 {epoch}、{seed.grid} 点种子、地球 {earth_degree} 阶、"
        f"月球 {moon_degree} 阶、无相对论、无差分光压与无导航执行误差。"
        "SPICE 长算例留在脚本，不进入默认 pytest。"
    )
    lines.append("")
    return "\n".join(lines)


def _json_payload(
    seed: QuasiDroSeed,
    monodromy_norm: float,
    lower_bound: int,
    results: Sequence[CaseResult],
    config: dict[str, Any],
) -> dict[str, Any]:
    """组装可写入 JSON 的结果。"""
    return {
        "config": config,
        "seed": {
            "section_synodic": seed.section_synodic.tolist(),
            "period_tu": seed.period_tu,
            "rotation_number": seed.rotation_number,
            "amplitude": seed.amplitude,
            "grid": seed.grid,
        },
        "stm_bound": {
            "monodromy_norm": monodromy_norm,
            "log10_norm": math.log10(monodromy_norm),
            "allowed_segment_amplification": ALLOWED_SEGMENT_AMPLIFICATION,
            "lower_bound": lower_bound,
            "reference_monodromy_norm": REFERENCE_MONODROMY_NORM,
            "reference_lower_bound": segment_lower_bound(REFERENCE_MONODROMY_NORM),
        },
        "thresholds": {
            "position_km": POSITION_THRESHOLD_KM,
            "dv_increase_ratio": DV_INCREASE_THRESHOLD,
            "keep_out_violation_fraction": KEEP_OUT_VIOLATION_THRESHOLD,
        },
        "terminal_scheme": dict(TERMINAL_SCHEME),
        "results": [_case_payload(result) for result in results],
    }


def _case_payload(result: CaseResult) -> dict[str, Any]:
    """把一个算例转成 JSON 可序列化字典。"""
    config = result.config
    metrics = result.metrics
    return {
        "config": asdict(config),
        "segments": [asdict(record) for record in result.segments],
        "total_dv_m_s": result.total_dv_m_s,
        "correction_dv_m_s": result.correction_dv_m_s,
        "approach_correction_dv_m_s": result.approach_correction_dv_m_s,
        "flyaround_correction_dv_m_s": result.flyaround_correction_dv_m_s,
        "departure_correction_dv_m_s": result.departure_correction_dv_m_s,
        "open_loop_dv_m_s": result.open_loop_dv_m_s,
        "dv_increase_ratio": result.dv_increase_ratio,
        "terminal_position_error_km": result.terminal_position_error_km,
        "terminal_velocity_error_m_s": result.terminal_velocity_error_m_s,
        "terminal_error_lvlh": result.terminal_error_lvlh.tolist(),
        "terminal_relative_lvlh": result.terminal_relative_lvlh.tolist(),
        "metrics": {
            "min_distance_km": metrics.min_distance_km,
            "keep_out_violation_fraction": metrics.keep_out_violation_fraction,
            "flyaround_min_distance_km": metrics.flyaround_min_distance_km,
            "flyaround_max_distance_km": metrics.flyaround_max_distance_km,
            "flyaround_keep_out_violation_fraction": (
                metrics.flyaround_keep_out_violation_fraction
            ),
            "visibility_radial": {str(k): v for k, v in metrics.visibility_radial.items()},
            "visibility_antisun": {str(k): v for k, v in metrics.visibility_antisun.items()},
            "flyaround_visibility_radial": {
                str(k): v for k, v in metrics.flyaround_visibility_radial.items()
            },
            "terminal_distance_km": metrics.terminal_distance_km,
        },
        "max_segment_stm_norm": result.max_segment_stm_norm,
        "mean_segment_stm_norm": result.mean_segment_stm_norm,
        "max_period_stm_norm": result.max_period_stm_norm,
        "mean_period_stm_norm": result.mean_period_stm_norm,
        "meets_position": result.meets_position,
        "meets_dv_increase": result.meets_dv_increase,
        "meets_keep_out": result.meets_keep_out,
        "elapsed_s": result.elapsed_s,
    }


#: 合并时必须一致的 seed 字段。
_MERGE_SEED_KEYS = ("period_tu", "rotation_number", "amplitude", "grid")

#: 合并时必须一致的 config 字段。各份结果之间允许不同的是力项子集、
#: 振幅、段数、开环开关与耗时。
_MERGE_CONFIG_KEYS = (
    "epoch",
    "periods",
    "approach_periods",
    "departure_periods",
    "earth_degree",
    "moon_degree",
    "samples_per_period",
    "law",
    "position_weight",
    "fine_segments_per_period",
    "max_step",
    "terminal_pulse",
)


def _validate_merge_payloads(payloads: Sequence[dict[str, Any]]) -> None:
    """校验合并输入的末端脉冲方案、种子与关键配置一致。

    旧版四脉冲结果没有 ``terminal_scheme``，其开环基准与当前脉冲方案不同，
    必须拒绝，不能原样拼进新表。

    Args:
        payloads: 各结果 JSON 的字典列表。

    Raises:
        ValueError: 输入为空、缺少字段、末端脉冲方案不是当前版本，或种子、
            关键配置与 STM 下限不一致。
    """
    if not payloads:
        raise ValueError("合并输入不能为空")
    first = payloads[0]
    if "terminal_scheme" not in first:
        raise ValueError(
            "合并输入缺少末端脉冲方案字段 terminal_scheme，可能是旧版四脉冲结果，请用当前脚本重跑"
        )
    for key in ("seed", "config", "results", "stm_bound"):
        if key not in first:
            raise ValueError(f"合并输入缺少 {key} 字段，可能是旧版结果，请用当前脚本重跑")
    first_seed = first["seed"]
    first_config = first["config"]
    for index, payload in enumerate(payloads, start=1):
        protocol = payload.get("terminal_scheme")
        if protocol != TERMINAL_SCHEME:
            raise ValueError(
                f"第 {index} 个合并输入的末端脉冲方案与当前脚本不一致，"
                "可能是旧版四脉冲结果，请用当前脚本重跑"
            )
        seed = payload.get("seed")
        config = payload.get("config")
        if seed is None or config is None or "stm_bound" not in payload:
            raise ValueError(f"第 {index} 个合并输入缺少 seed、config 或 stm_bound 字段")
        for key in _MERGE_SEED_KEYS:
            if key not in seed or key not in first_seed:
                raise ValueError(f"合并输入 seed.{key} 缺失")
            left = float(seed[key])
            right = float(first_seed[key])
            if not math.isclose(left, right, rel_tol=0.0, abs_tol=1e-15):
                raise ValueError(f"合并输入 seed.{key} 不一致：{right!r} 与 {left!r}")
        section = np.asarray(seed.get("section_synodic"), dtype=float)
        first_section = np.asarray(first_seed.get("section_synodic"), dtype=float)
        if section.shape != first_section.shape or not np.allclose(
            section, first_section, rtol=0.0, atol=1e-15
        ):
            raise ValueError("合并输入 seed.section_synodic 不一致")
        for key in _MERGE_CONFIG_KEYS:
            if key not in config or key not in first_config:
                raise ValueError(f"合并输入 config.{key} 缺失，可能是旧版结果")
            left = config[key]
            right = first_config[key]
            if isinstance(left, float) or isinstance(right, float):
                same = math.isclose(float(left), float(right), rel_tol=0.0, abs_tol=1e-15)
            else:
                same = left == right
            if not same:
                raise ValueError(f"合并输入 config.{key} 不一致：{right!r} 与 {left!r}")
        bound = payload["stm_bound"]
        first_bound = first["stm_bound"]
        same_bound = math.isclose(
            float(bound["monodromy_norm"]),
            float(first_bound["monodromy_norm"]),
            rel_tol=1e-12,
            abs_tol=0.0,
        ) and int(bound["lower_bound"]) == int(first_bound["lower_bound"])
        if not same_bound:
            raise ValueError("合并输入 stm_bound 不一致")


def _case_from_payload(payload: dict[str, Any]) -> CaseResult:
    """从 JSON 结果字典重建算例结果，供合并多个子集输出。"""
    config = CaseConfig(**payload["config"])
    segments = tuple(
        SegmentRecord(
            index=int(item["index"]),
            start_tu=float(item["start_tu"]),
            nominal_dv_m_s=float(item["nominal_dv_m_s"]),
            correction_dv_m_s=float(item["correction_dv_m_s"]),
            combined_dv_m_s=float(item["combined_dv_m_s"]),
            position_error_km=float(item["position_error_km"]),
            velocity_error_m_s=float(item["velocity_error_m_s"]),
            stm_norm=float(item["stm_norm"]),
            phase=str(item.get("phase", "")),
        )
        for item in payload["segments"]
    )
    metrics_payload = payload["metrics"]
    metrics = TrajectoryMetrics(
        min_distance_km=float(metrics_payload["min_distance_km"]),
        keep_out_violation_fraction=float(metrics_payload["keep_out_violation_fraction"]),
        flyaround_min_distance_km=float(metrics_payload["flyaround_min_distance_km"]),
        flyaround_max_distance_km=float(metrics_payload["flyaround_max_distance_km"]),
        flyaround_keep_out_violation_fraction=float(
            metrics_payload["flyaround_keep_out_violation_fraction"]
        ),
        visibility_radial={
            float(key): float(value) for key, value in metrics_payload["visibility_radial"].items()
        },
        visibility_antisun={
            float(key): float(value) for key, value in metrics_payload["visibility_antisun"].items()
        },
        flyaround_visibility_radial={
            float(key): float(value)
            for key, value in metrics_payload["flyaround_visibility_radial"].items()
        },
        terminal_distance_km=float(metrics_payload["terminal_distance_km"]),
    )
    return CaseResult(
        config=config,
        segments=segments,
        total_dv_m_s=float(payload["total_dv_m_s"]),
        correction_dv_m_s=float(payload["correction_dv_m_s"]),
        approach_correction_dv_m_s=float(payload.get("approach_correction_dv_m_s", 0.0)),
        flyaround_correction_dv_m_s=float(payload.get("flyaround_correction_dv_m_s", 0.0)),
        departure_correction_dv_m_s=float(payload.get("departure_correction_dv_m_s", 0.0)),
        open_loop_dv_m_s=float(payload["open_loop_dv_m_s"]),
        dv_increase_ratio=float(payload["dv_increase_ratio"]),
        terminal_position_error_km=float(payload["terminal_position_error_km"]),
        terminal_velocity_error_m_s=float(payload["terminal_velocity_error_m_s"]),
        terminal_error_lvlh=np.asarray(payload["terminal_error_lvlh"], dtype=float),
        terminal_relative_lvlh=np.asarray(payload["terminal_relative_lvlh"], dtype=float),
        metrics=metrics,
        max_segment_stm_norm=float(payload["max_segment_stm_norm"]),
        mean_segment_stm_norm=float(payload["mean_segment_stm_norm"]),
        max_period_stm_norm=float(payload["max_period_stm_norm"]),
        mean_period_stm_norm=float(payload["mean_period_stm_norm"]),
        meets_position=bool(payload["meets_position"]),
        meets_dv_increase=bool(payload["meets_dv_increase"]),
        meets_keep_out=bool(payload["meets_keep_out"]),
        elapsed_s=float(payload["elapsed_s"]),
    )


def _parse_list(value: str, cast: Any) -> tuple[Any, ...]:
    """解析逗号分隔列表。"""
    items = tuple(cast(item.strip()) for item in value.split(",") if item.strip())
    if not items:
        raise ValueError("列表不能为空")
    return items


def _parse_subsets(value: str) -> tuple[str, ...]:
    """解析力项子集列表并校验名称。"""
    subsets = _parse_list(value, str)
    unknown = [subset for subset in subsets if subset not in FORCE_SUBSETS]
    if unknown:
        raise ValueError(f"未知力项子集 {'、'.join(unknown)}，可选 {'、'.join(FORCE_SUBSETS)}")
    return subsets


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epoch", default=DEFAULT_EPOCH, help="起始历元 UTC")
    parser.add_argument(
        "--seed-json",
        default=None,
        help="读取种子状态的 JSON 路径，可为结果 JSON 或只含 seed 字段的 JSON",
    )
    parser.add_argument("--output", default=None, help="Markdown 输出路径")
    parser.add_argument("--json", default=None, help="JSON 输出路径")
    parser.add_argument("--quick", action="store_true", help="用 2 个周期与低阶重力场做冒烟")
    parser.add_argument("--periods", type=float, default=None, help="任务窗口周期数")
    parser.add_argument(
        "--segments",
        default=None,
        help="逗号分隔的每周期段数，须整除 42",
    )
    parser.add_argument(
        "--amplitudes",
        default=None,
        help="逗号分隔的绕飞面内振幅 km，法向按 0.4 倍同步",
    )
    parser.add_argument(
        "--subsets",
        default=None,
        help="逗号分隔的力项子集，可选 " + "、".join(FORCE_SUBSETS),
    )
    parser.add_argument("--earth-degree", type=int, default=None)
    parser.add_argument("--moon-degree", type=int, default=None)
    parser.add_argument("--max-step", type=float, default=DEFAULT_MAX_STEP)
    parser.add_argument(
        "--samples-per-period",
        type=int,
        default=DEFAULT_SAMPLE_POINTS_PER_PERIOD,
        help="指标采样密度，每周期点数",
    )
    parser.add_argument(
        "--open-loop",
        action="store_true",
        help="额外给出不做修正的开环对照行",
    )
    parser.add_argument(
        "--merge",
        default=None,
        help="逗号分隔的结果 JSON 路径，合并为一张 Markdown 表",
    )
    parser.add_argument(
        "--law",
        choices=CORRECTION_LAWS,
        default="position",
        help="逐段修正律：position 为终端位置打靶，velocity 为速度反馈，state 为全状态最小二乘",
    )
    parser.add_argument(
        "--position-weight",
        type=float,
        default=DEFAULT_POSITION_WEIGHT,
        help="state 修正律中位置行相对速度行的权重",
    )
    args = parser.parse_args(argv)

    if args.quick:
        periods = QUICK_PERIODS if args.periods is None else args.periods
        segments = QUICK_SEGMENTS
        amplitudes = QUICK_INPLANE_KM
        subsets = ("full",)
        earth_degree = QUICK_EARTH_DEGREE if args.earth_degree is None else args.earth_degree
        moon_degree = QUICK_MOON_DEGREE if args.moon_degree is None else args.moon_degree
        samples_per_period = min(args.samples_per_period, QUICK_SAMPLE_POINTS_PER_PERIOD)
    else:
        periods = DEFAULT_PERIODS if args.periods is None else args.periods
        segments = DEFAULT_SEGMENTS
        amplitudes = DEFAULT_INPLANE_SCAN_KM
        subsets = FORCE_SUBSETS
        earth_degree = DEFAULT_EARTH_DEGREE if args.earth_degree is None else args.earth_degree
        moon_degree = DEFAULT_MOON_DEGREE if args.moon_degree is None else args.moon_degree
        samples_per_period = args.samples_per_period
    try:
        if args.segments is not None:
            segments = _parse_list(args.segments, int)
        if args.amplitudes is not None:
            amplitudes = _parse_list(args.amplitudes, float)
        if args.subsets is not None:
            subsets = _parse_subsets(args.subsets)
    except ValueError as error:
        parser.error(str(error))
    for value in segments:
        if value < 1 or FINE_SEGMENTS_PER_PERIOD % value != 0:
            parser.error(f"每周期段数须整除 {FINE_SEGMENTS_PER_PERIOD}，当前 {value}")
    if periods <= 0.0:
        parser.error("周期数须为正")
    if any(value <= 0.0 for value in amplitudes):
        parser.error("振幅须为正")
    if samples_per_period < 1:
        parser.error("每周期采样点数须为正")

    if args.merge:
        merge_paths = [Path(item.strip()) for item in args.merge.split(",") if item.strip()]
        if not merge_paths:
            parser.error("--merge 不能为空")
        payloads = [json.loads(path.read_text(encoding="utf-8")) for path in merge_paths]
        try:
            _validate_merge_payloads(payloads)
        except ValueError as error:
            parser.error(str(error))
        seed_payload = payloads[0]["seed"]
        seed = QuasiDroSeed(
            section_synodic=np.asarray(seed_payload["section_synodic"], dtype=float),
            period_tu=float(seed_payload["period_tu"]),
            rotation_number=float(seed_payload["rotation_number"]),
            amplitude=float(seed_payload["amplitude"]),
            grid=int(seed_payload["grid"]),
        )
        merged_results = [
            _case_from_payload(item) for payload in payloads for item in payload["results"]
        ]
        merged_config = dict(payloads[0]["config"])
        merged_config["merged_from"] = [str(path) for path in merge_paths]
        monodromy_norm = float(payloads[0]["stm_bound"]["monodromy_norm"])
        lower_bound = int(payloads[0]["stm_bound"]["lower_bound"])
        text = _format_markdown(
            seed,
            CR3BPDynamics(earth_moon_system()),
            monodromy_norm,
            lower_bound,
            merged_results,
            epoch=str(merged_config.get("epoch", DEFAULT_EPOCH)),
            periods=float(merged_config.get("periods", DEFAULT_PERIODS)),
            approach_periods=float(merged_config.get("approach_periods", 1.0)),
            departure_periods=float(merged_config.get("departure_periods", 1.0)),
            earth_degree=int(merged_config.get("earth_degree", DEFAULT_EARTH_DEGREE)),
            moon_degree=int(merged_config.get("moon_degree", DEFAULT_MOON_DEGREE)),
            sample_points_per_period=int(
                merged_config.get("samples_per_period", DEFAULT_SAMPLE_POINTS_PER_PERIOD)
            ),
            total_elapsed_s=float(
                sum(payload["config"].get("total_elapsed_s", 0.0) for payload in payloads)
            ),
        )
        if args.output:
            output = Path(args.output)
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_text(text + "\n", encoding="utf-8")
            print(f"写入 {output}")
        else:
            print(text)
        return 0

    started = time.perf_counter()
    spice = SPICEManager()
    load_design_kernels(spice)
    dynamics = CR3BPDynamics(earth_moon_system())
    if args.seed_json:
        seed_payload = json.loads(Path(args.seed_json).read_text(encoding="utf-8"))
        seed_payload = seed_payload.get("seed", seed_payload)
        seed = QuasiDroSeed(
            section_synodic=np.asarray(seed_payload["section_synodic"], dtype=float),
            period_tu=float(seed_payload["period_tu"]),
            rotation_number=float(seed_payload["rotation_number"]),
            amplitude=float(seed_payload["amplitude"]),
            grid=int(seed_payload["grid"]),
        )
    else:
        seed = (
            build_quasi_dro_seed(grid=QUICK_GRID, amplitude=QUICK_AMPLITUDE)
            if args.quick
            else build_quasi_dro_seed()
        )
    synodic = SynodicJ2000System(dynamics.system, spice)
    et0 = float(spice.utc_to_et(args.epoch))
    frame = SynodicFrame.from_system(synodic, et0)
    monodromy_norm = cr3bp_monodromy_norm(dynamics, seed.section_synodic, seed.period_tu)
    lower_bound = segment_lower_bound(monodromy_norm)

    approach_periods = 1.0
    departure_periods = 1.0
    plans: dict[float, NominalPlan] = {}
    for inplane in amplitudes:
        model = MissionModel(
            epoch=args.epoch,
            periods=float(periods),
            approach_periods=approach_periods,
            departure_periods=departure_periods,
            inplane_km=float(inplane),
            normal_km=float(inplane) * NORMAL_TO_INPLANE_RATIO,
            keep_out_km=DEFAULT_KEEP_OUT_KM,
            approach_km=DEFAULT_APPROACH_KM,
            departure_km=DEFAULT_DEPARTURE_KM,
            earth_degree=int(earth_degree),
            moon_degree=int(moon_degree),
            max_step=float(args.max_step),
            sample_points_per_period=int(samples_per_period),
        )
        model.validate()
        plans[float(inplane)] = build_nominal_plan(dynamics, seed, model)

    target_initial = frame.to_j2000(seed.section_synodic, et0)
    results: list[CaseResult] = []
    for subset in subsets:
        high_fidelity = _build_model(
            subset,
            spice,
            earth_degree=int(earth_degree),
            moon_degree=int(moon_degree),
            max_step=float(args.max_step),
        )
        target_grid = build_target_grid(
            high_fidelity,
            frame,
            target_initial,
            periods=float(periods),
            period_tu=float(seed.period_tu),
            samples_per_period=int(samples_per_period),
        )
        for inplane in amplitudes:
            plan = plans[float(inplane)]
            if args.open_loop:
                results.append(
                    run_case(
                        high_fidelity,
                        frame,
                        target_grid,
                        plan,
                        dynamics,
                        seed,
                        force_subset=subset,
                        segments_per_period=1,
                        corrected=False,
                        law="none",
                        max_steps=_MAX_STEPS,
                    )
                )
            for segment_count in segments:
                results.append(
                    run_case(
                        high_fidelity,
                        frame,
                        target_grid,
                        plan,
                        dynamics,
                        seed,
                        force_subset=subset,
                        segments_per_period=int(segment_count),
                        corrected=True,
                        law=args.law,
                        position_weight=float(args.position_weight),
                        max_steps=_MAX_STEPS,
                    )
                )
        print(
            f"完成 {FORCE_SUBSET_LABELS.get(subset, subset)}，"
            f"目标网格 {target_grid.elapsed_s:.1f} s，累计 {time.perf_counter() - started:.1f} s"
        )

    total_elapsed = time.perf_counter() - started
    config = {
        "epoch": args.epoch,
        "periods": float(periods),
        "approach_periods": float(approach_periods),
        "departure_periods": float(departure_periods),
        "segments_per_period": [int(value) for value in segments],
        "inplane_km": [float(value) for value in amplitudes],
        "normal_km": [float(value) * NORMAL_TO_INPLANE_RATIO for value in amplitudes],
        "force_subsets": list(subsets),
        "earth_degree": int(earth_degree),
        "moon_degree": int(moon_degree),
        "max_step": float(args.max_step),
        "samples_per_period": int(samples_per_period),
        "open_loop": bool(args.open_loop),
        "law": str(args.law),
        "position_weight": float(args.position_weight),
        "terminal_pulse": False,
        "fine_segments_per_period": FINE_SEGMENTS_PER_PERIOD,
        "total_elapsed_s": total_elapsed,
    }
    text = _format_markdown(
        seed,
        dynamics,
        monodromy_norm,
        lower_bound,
        results,
        epoch=args.epoch,
        periods=float(periods),
        approach_periods=approach_periods,
        departure_periods=departure_periods,
        earth_degree=int(earth_degree),
        moon_degree=int(moon_degree),
        sample_points_per_period=int(samples_per_period),
        total_elapsed_s=total_elapsed,
    )
    if args.output:
        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(text + "\n", encoding="utf-8")
        print(f"写入 {output}")
    else:
        print(text)
    if args.json:
        json_path = Path(args.json)
        json_path.parent.mkdir(parents=True, exist_ok=True)
        json_path.write_text(
            json.dumps(
                _json_payload(seed, monodromy_norm, lower_bound, results, config),
                ensure_ascii=False,
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        print(f"写入 {json_path}")
    corrected = [result for result in results if result.config.corrected]
    meets_all = any(
        result.meets_position and result.meets_dv_increase and result.meets_keep_out
        for result in corrected
    )
    return 0 if meets_all else 1


if __name__ == "__main__":
    sys.exit(main())
