#!/usr/bin/env python
"""拟 DRO 抵近观测任务模型与 CR3BP 标称开环（#961）。

本脚本定义 #951 研究使用的抵近观测任务模型，用 CR3BP 相对动力学构造一条
标称计划，再把同一计划放到地心 J2000 全模型下开环传播十个频闪周期，
给出终端相对状态偏差、速度增量、禁入球违约与观测走廊可见比例。

任务模型
--------

目标取 #954 的 2:1 地月拟 DRO 成员，即 33 点、法向振幅 0.0255 的环面在
截面相位 1.5 pi 的状态。目标周期为环面频闪周期，约 3.397136 TU，即
14.7520 d。观测窗口取 10 个频闪周期，其中接近 1 个周期、绕飞 8 个周期、
撤离 1 个周期。绕飞尺度取面内 1 km、法向 0.4 km，禁入球半径 0.1 km。
接近从目标当地径向 10 km 处出发，撤离到当地径向 50 km 处。观测走廊
定义为目标到追踪器的视线与目标当地径向的夹角，基准半角 60 度，扫描
30、45、60、75 度。

标称计划
--------

绕飞用目标轨迹自身的一周期单值矩阵构造。拟 DRO 目标不是周期轨道，但
它在一个频闪周期上的单值矩阵六个特征值都在单位圆上，可分为三对复模态。
按目标月心 LVLH 系的位置分量把其中一对判为面内模态、一对判为法向模态，
第三对是环面的流方向，不参与绕飞。对每一对用与
:mod:`e2m2e.algorithm.proximity.floquet_modes` 相同的周期化公式构造模态基，
模态相位每周期推进 alpha。漂移系数取零时绕飞在 CR3BP 线性模型内有界，
但拟 DRO 目标不是周期轨道，绕飞不要求一周期闭合，长时间的有界性由
CR3BP 绝对复飞单独检查。

模态振幅与相位按观测走廊与最小距离求解。相位在二维网格上扫描，每个
相位对用两维迭代把最大面内距离缩放到 1 km、最大法向距离缩放到 0.4 km，
选满足最小相对距离不小于两倍禁入球半径且基准走廊可见比例最高的组合。
接近与撤离各用两脉冲：先求命中下一节点位置所需的段初速度，再把到达
速度补到绕飞入点或终端停泊位置所需速度。脉冲在会合系无量纲单位下给出，汇总
时按 LU/TU 换算成 m/s。

高保真开环
----------

把 CR3BP 标称计划的初始目标状态与追踪器状态映射到地心 J2000，用 #954
的力模型同时传播十个周期。脉冲按标称时刻把会合系速度增量经
:class:`~scripts.research.high_fidelity_relative.SynodicFrame` 的线性部分
换到 J2000 后施加，不做任何闭环修正。终端相对状态在高保真传播结束后
换回会合系，再在 CR3BP 标称目标的月心 LVLH 系下与标称终端比较。力模型
默认为 EGM96 地球 10 阶、GRGM900C 月球 60 阶、月球与地球固体潮、太阳、
金星、木星、炮弹光压 5 m2、500 kg、Cr 1.5 与地月圆锥阴影。#948 已测得
月球 10、20、60 阶在 DRO 距离上的差异低于双精度分辨率，60 阶足够，
360 阶只作为可选项。

用法
----

    .venv/bin/python scripts/research/proximity_mission_model.py \\
        --output /tmp/mission.md --json /tmp/mission.json

``--quick`` 用 9 点 0.001 振幅的拟 DRO 成员、2 个周期与低阶重力场做冒烟。
``--seed-json`` 可读取先前运行的种子状态，避免重复构造环面。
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

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from e2m2e.algorithm.coordinate.standard_dynamic_axes import lvlh_basis  # noqa: E402
from e2m2e.algorithm.coordinate.synodic_j2000 import SynodicJ2000System  # noqa: E402
from e2m2e.algorithm.design.design_orbit import load_design_kernels  # noqa: E402
from e2m2e.algorithm.dynamics import CR3BPDynamics  # noqa: E402
from e2m2e.algorithm.family.orbits.walk import earth_moon_system  # noqa: E402
from e2m2e.algorithm.proximity.multi_impulse import multi_impulse_relative  # noqa: E402
from e2m2e.algorithm.proximity.relative_dynamics import (  # noqa: E402
    RelativeDynamics,
    TargetOrbit,
)
from e2m2e.data.kernels.manager import SPICEManager  # noqa: E402
from e2m2e.data.templates.enums import LVLHReference  # noqa: E402
from e2m2e.data.types.orbit import Orbit  # noqa: E402
from e2m2e.status import ConvergenceState  # noqa: E402
from scripts.research.high_fidelity_reference import (  # noqa: E402
    QuasiDroSeed,
    build_quasi_dro_seed,
    build_reference_model,
)
from scripts.research.high_fidelity_relative import SynodicFrame  # noqa: E402

__all__ = [
    "FlyaroundDesign",
    "HighFidelityResult",
    "ImpulsePlan",
    "MissionModel",
    "MissionResult",
    "RelativeMetrics",
    "classify_modal_pairs",
    "evaluate_success",
    "flyaround_positions",
    "keep_out_violation_fraction",
    "los_angles",
    "modal_basis_from_stm",
    "select_flyaround_phases",
    "solve_flyaround_amplitudes",
    "solve_transfer",
    "synodic_velocity_increment_to_j2000",
    "visibility_fraction",
]

FloatArray = npt.NDArray[np.floating]

#: 默认历元，单位 UTC。
DEFAULT_EPOCH = "2026-01-01T00:00:00"

#: 任务窗口，单位为频闪周期。
DEFAULT_PERIODS = 10.0
DEFAULT_APPROACH_PERIODS = 1.0
DEFAULT_DEPARTURE_PERIODS = 1.0

#: 绕飞与安全几何，单位 km。
DEFAULT_INPLANE_KM = 1.0
DEFAULT_NORMAL_KM = 0.4
DEFAULT_KEEP_OUT_KM = 0.1
DEFAULT_APPROACH_KM = 10.0
DEFAULT_DEPARTURE_KM = 50.0

#: 设计要求最小相对距离不小于禁入球半径的该倍数。
DEFAULT_KEEP_OUT_MARGIN = 2.0

#: 观测走廊半角，单位度。
DEFAULT_CORRIDOR_DEG = 60.0
DEFAULT_CORRIDOR_SCAN_DEG = (30.0, 45.0, 60.0, 75.0)

#: 力模型默认值。
DEFAULT_EARTH_DEGREE = 10
DEFAULT_MOON_DEGREE = 60
DEFAULT_SRP_AREA = 5.0
DEFAULT_SRP_MASS = 500.0
DEFAULT_SRP_CR = 1.5
DEFAULT_MAX_STEP = 1800.0

#: 采样密度。
DEFAULT_SAMPLE_POINTS_PER_PERIOD = 400
DEFAULT_MODAL_GRID_POINTS = 401
DEFAULT_PHASE_SCAN_POINTS = 24

#: 快速模式参数。
QUICK_GRID = 9
QUICK_AMPLITUDE = 0.001
QUICK_PERIODS = 2.0
QUICK_APPROACH_PERIODS = 0.5
QUICK_DEPARTURE_PERIODS = 0.5
QUICK_SAMPLE_POINTS_PER_PERIOD = 100
QUICK_MODAL_GRID_POINTS = 101
QUICK_PHASE_SCAN_POINTS = 8
QUICK_EARTH_DEGREE = 2
QUICK_MOON_DEGREE = 10

#: 复乘子的虚部阈值，低于此值视为实乘子。
_IMAG_TOL = 1e-7

#: 复乘子的单位模容差，与 floquet_modes 的判据一致。
_UNIT_MODULUS_TOL = 1e-3

#: 模态基与包络计算的数值下限。
_MODE_CONTENT_TOL = 1e-12

#: 包络求解的迭代次数与相对收敛容差。两对模态存在弱交叉耦合，固定点迭代
#: 线性收敛，40 次足够把相对误差压到 1e-6 以下。
_ENVELOPE_ITERATIONS = 40
_ENVELOPE_TOL = 1e-6

#: 任务成功判据。绕飞包络允许 10% 的复飞偏差，终端停泊位置允许 1 km，
#: 终端速度允许 1 m/s。
FLYAROUND_ENVELOPE_REL_TOL = 0.1
TERMINAL_POSITION_TOL_KM = 1.0
TERMINAL_VELOCITY_TOL_M_S = 1.0

#: 全模型分段时间传播的积分步数上限。
_MAX_STEPS = 200_000


@dataclass(frozen=True)
class MissionModel:
    """抵近观测任务模型。

    Attributes:
        epoch: 起始历元，UTC 字符串。
        periods: 观测窗口总长，单位频闪周期。
        approach_periods: 接近段时长，单位频闪周期。
        departure_periods: 撤离段时长，单位频闪周期。
        inplane_km: 绕飞面内最大距离，km。
        normal_km: 绕飞法向最大距离，km。
        keep_out_km: 禁入球半径，km。
        approach_km: 接近出发点距目标的距离，km，沿目标当地径向。
        departure_km: 撤离终点距目标的距离，km，沿目标当地径向。
        corridor_deg: 基准观测走廊半角，度。
        corridor_scan_deg: 走廊半角扫描，度。
        keep_out_margin: 设计要求的最小距离相对禁入球半径的倍数。
        earth_degree: 地球球谐阶次。
        moon_degree: 月球球谐阶次。
        srp_area: 光压迎风面积，m2。
        srp_mass: 光压模型质量，kg。
        srp_cr: 光压反射系数。
        max_step: 最大积分步长，s。
        sample_points_per_period: 指标采样密度，每周期点数。
        modal_grid_points: 绕飞模态网格点数，覆盖一个周期。
        phase_scan_points: 相位扫描每维点数。
    """

    epoch: str = DEFAULT_EPOCH
    periods: float = DEFAULT_PERIODS
    approach_periods: float = DEFAULT_APPROACH_PERIODS
    departure_periods: float = DEFAULT_DEPARTURE_PERIODS
    inplane_km: float = DEFAULT_INPLANE_KM
    normal_km: float = DEFAULT_NORMAL_KM
    keep_out_km: float = DEFAULT_KEEP_OUT_KM
    approach_km: float = DEFAULT_APPROACH_KM
    departure_km: float = DEFAULT_DEPARTURE_KM
    corridor_deg: float = DEFAULT_CORRIDOR_DEG
    corridor_scan_deg: tuple[float, ...] = DEFAULT_CORRIDOR_SCAN_DEG
    keep_out_margin: float = DEFAULT_KEEP_OUT_MARGIN
    earth_degree: int = DEFAULT_EARTH_DEGREE
    moon_degree: int = DEFAULT_MOON_DEGREE
    srp_area: float = DEFAULT_SRP_AREA
    srp_mass: float = DEFAULT_SRP_MASS
    srp_cr: float = DEFAULT_SRP_CR
    max_step: float = DEFAULT_MAX_STEP
    sample_points_per_period: int = DEFAULT_SAMPLE_POINTS_PER_PERIOD
    modal_grid_points: int = DEFAULT_MODAL_GRID_POINTS
    phase_scan_points: int = DEFAULT_PHASE_SCAN_POINTS

    @property
    def flyaround_periods(self) -> float:
        """绕飞段时长，单位频闪周期。"""
        return self.periods - self.approach_periods - self.departure_periods

    @property
    def minimum_distance_km(self) -> float:
        """设计要求的最小相对距离，km。"""
        return self.keep_out_margin * self.keep_out_km

    def validate(self) -> None:
        """校验模型参数。

        Raises:
            ValueError: 周期分配非正、几何量非正或走廊半角非法。
        """
        if self.periods <= 0.0:
            raise ValueError(f"观测窗口须为正，当前 {self.periods}")
        if self.approach_periods <= 0.0 or self.departure_periods <= 0.0:
            raise ValueError("接近与撤离时长须为正")
        if self.flyaround_periods <= 0.0:
            raise ValueError(
                f"绕飞时长须为正，当前 {self.flyaround_periods}，请让接近与撤离之和小于观测窗口"
            )
        for name in (
            "inplane_km",
            "normal_km",
            "keep_out_km",
            "approach_km",
            "departure_km",
            "keep_out_margin",
        ):
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0.0:
                raise ValueError(f"{name} 须为正有限数，当前 {value}")
        if self.approach_km <= self.inplane_km or self.departure_km <= self.inplane_km:
            raise ValueError("接近与撤离距离须大于绕飞面内尺度")
        if not 0.0 < self.corridor_deg < 180.0:
            raise ValueError(f"走廊半角须在 (0, 180) 度内，当前 {self.corridor_deg}")
        if any(not 0.0 < float(value) < 180.0 for value in self.corridor_scan_deg):
            raise ValueError("走廊扫描半角须在 (0, 180) 度内")
        scan_values = [float(value) for value in self.corridor_scan_deg]
        if len(set(scan_values)) != len(scan_values):
            raise ValueError("走廊扫描半角不得重复")


@dataclass(frozen=True)
class ModalPair:
    """一周期单值矩阵的一对共轭复模态。

    Attributes:
        alpha: 每周期转角，rad。
        eigenvalue: 辐角为正的复特征值。
        a: 复特征向量实部，形状 ``(6,)``。
        b: 复特征向量虚部，形状 ``(6,)``。
        radial: 在目标 LVLH 系中的径向位置内容。
        along: 沿轨位置内容。
        normal: 法向位置内容。
    """

    alpha: float
    eigenvalue: complex
    a: FloatArray
    b: FloatArray
    radial: float
    along: float
    normal: float


@dataclass(frozen=True)
class FlyaroundDesign:
    """CR3BP 有界绕飞设计结果。

    Attributes:
        phase_in: 面内模态相位，rad。
        phase_out: 法向模态相位，rad。
        amplitude_in: 面内模态振幅，CR3BP 无量纲。
        amplitude_out: 法向模态振幅，CR3BP 无量纲。
        inplane_pair: 选中的面内模态。
        normal_pair: 选中的法向模态。
        pair_angles_deg: 全部复模态的每周期转角，度。
        entry_state_synodic: 绕飞入点的会合系相对状态，形状 ``(6,)``。
        exit_state_synodic: 绕飞出点的会合系相对状态，形状 ``(6,)``。
        entry_lvlh_km: 绕飞入点在目标 LVLH 系的位置，km。
        exit_lvlh_km: 绕飞出点在目标 LVLH 系的位置，km。
        max_inplane_km: 线性模型在绕飞窗口内最大面内距离，km。
        max_normal_km: 线性模型在绕飞窗口内最大法向距离，km。
        window_max_distance_km: 线性模型在绕飞窗口内最大相对距离，km。
        min_distance_km: 线性模型在绕飞窗口内最小相对距离，km。
        visibility: 各走廊半角下的绕飞可见比例，键为半角（度）。
        scan_min_distance_km: 相位扫描中的最大最小距离设计值，km。
        scan_visibility: 该设计在基准半角下的绕飞可见比例。
    """

    phase_in: float
    phase_out: float
    amplitude_in: float
    amplitude_out: float
    inplane_pair: ModalPair
    normal_pair: ModalPair
    pair_angles_deg: tuple[float, ...]
    entry_state_synodic: FloatArray
    exit_state_synodic: FloatArray
    entry_lvlh_km: FloatArray
    exit_lvlh_km: FloatArray
    max_inplane_km: float
    max_normal_km: float
    window_max_distance_km: float
    min_distance_km: float
    visibility: dict[float, float]
    scan_min_distance_km: float
    scan_visibility: float


@dataclass(frozen=True)
class TransferSolution:
    """两脉冲转移解。

    Attributes:
        status: 求解状态。
        departure_dv: 出发点脉冲，会合系无量纲速度。
        arrival_dv: 到达点脉冲，会合系无量纲速度。
        post_impulse_velocity: 出发点脉冲后的相对速度。
        arrival_velocity: 到达点脉冲前的相对速度。
        total_dv: 两脉冲范数之和，会合系无量纲速度。
        message: 说明。
    """

    status: ConvergenceState
    departure_dv: FloatArray
    arrival_dv: FloatArray
    post_impulse_velocity: FloatArray
    arrival_velocity: FloatArray
    total_dv: float
    message: str


@dataclass(frozen=True)
class ImpulsePlan:
    """CR3BP 标称脉冲计划。

    Attributes:
        times: 脉冲时刻，TU，形状 ``(4,)``。
        dvs_synodic: 各脉冲的会合系速度增量，形状 ``(4, 3)``。
        phase_dv_m_s: 接近出发、绕飞入点、绕飞出点与撤离到达的脉冲大小，
            m/s，形状 ``(4,)``。
        total_dv_m_s: 总速度增量，m/s。
        start_position_synodic: 出发点相对位置，会合系无量纲。
        start_state_synodic: 出发点追踪器绝对状态，会合系无量纲。
        target_states_synodic: 各脉冲时刻的目标绝对状态，形状 ``(4, 6)``。
        tracker_states_synodic: 各脉冲时刻的追踪器绝对状态，形状 ``(4, 6)``，
            节点时刻取脉冲后状态。
        nominal_terminal_relative_synodic: 末脉冲后的标称相对状态，形状 ``(6,)``。
    """

    times: FloatArray
    dvs_synodic: FloatArray
    phase_dv_m_s: FloatArray
    total_dv_m_s: float
    start_position_synodic: FloatArray
    start_state_synodic: FloatArray
    target_states_synodic: FloatArray
    tracker_states_synodic: FloatArray
    nominal_terminal_relative_synodic: FloatArray


@dataclass(frozen=True)
class RelativeMetrics:
    """相对轨迹的几何与安全指标。

    Attributes:
        min_distance_km: 最小相对距离，km。
        keep_out_violation_fraction: 相对距离小于禁入球半径的采样比例。
        visibility_radial: 各走廊半角下相对目标当地径向的可见比例。
        visibility_antisun: 各走廊半角下相对反太阳方向的可见比例。
        flyaround_min_distance_km: 绕飞段最小相对距离，km。
        flyaround_max_distance_km: 绕飞段最大相对距离，km。
        flyaround_max_inplane_km: 绕飞段最大面内距离，km。
        flyaround_max_normal_km: 绕飞段最大法向距离，km。
        flyaround_keep_out_violation_fraction: 绕飞段禁入球阈值比。
        flyaround_visibility_radial: 绕飞段各走廊半角下的径向可见比例。
        terminal_relative_lvlh: 终端相对状态，目标 LVLH 系，位置 km，
            速度 km/s，形状 ``(6,)``。
        terminal_distance_km: 终端相对距离，km。
        terminal_velocity_m_s: 终端相对速度大小，m/s。
    """

    min_distance_km: float
    keep_out_violation_fraction: float
    visibility_radial: dict[float, float]
    visibility_antisun: dict[float, float]
    flyaround_min_distance_km: float
    flyaround_max_distance_km: float
    flyaround_max_inplane_km: float
    flyaround_max_normal_km: float
    flyaround_keep_out_violation_fraction: float
    flyaround_visibility_radial: dict[float, float]
    terminal_relative_lvlh: FloatArray
    terminal_distance_km: float
    terminal_velocity_m_s: float


@dataclass(frozen=True)
class HighFidelityResult:
    """全模型开环传播结果。

    Attributes:
        metrics: 高保真相对轨迹指标。
        terminal_target_drift_km: 终端目标绝对位置相对 CR3BP 标称的偏差，km。
        terminal_relative_error_position_km: 终端相对位置偏离标称计划的偏差，km。
        terminal_relative_error_velocity_m_s: 终端相对速度偏离标称计划的偏差，m/s。
        terminal_relative_error_lvlh: 终端相对状态偏差，目标 LVLH 系，
            位置 km，速度 km/s，形状 ``(6,)``。
        segment_end_ets: 各段终点 SPICE ET 秒，形状 ``(4,)``。
        elapsed_s: 全模型传播耗时，s。
    """

    metrics: RelativeMetrics
    terminal_target_drift_km: float
    terminal_relative_error_position_km: float
    terminal_relative_error_velocity_m_s: float
    terminal_relative_error_lvlh: FloatArray
    segment_end_ets: FloatArray
    elapsed_s: float


@dataclass(frozen=True)
class MissionResult:
    """任务模型与标称开环的完整结果。

    Attributes:
        model: 任务模型。
        seed: 拟 DRO 种子。
        et0: 起始 SPICE ET 秒。
        period_tu: 频闪周期，TU。
        time_unit_s: 一个 TU 的秒数。
        characteristic_length_km: 会合系特征长度，km。
        design: 绕飞设计。
        plan: 脉冲计划。
        cr3bp_metrics: CR3BP 标称相对轨迹指标。
        high_fidelity: 全模型结果。
        nominal_terminal_relative_lvlh: CR3BP 标称终端相对状态，目标 LVLH 系，
            位置 km，速度 km/s，形状 ``(6,)``。
        corridor_scan: 走廊扫描行，每行包含半角、标称与高保真可见比例。
        runtime_s: 脚本总耗时，s。
        design_ok: 线性绕飞设计是否满足任务约束。
        nominal_ok: CR3BP 实际复飞是否满足任务约束。
    """

    model: MissionModel
    seed: QuasiDroSeed
    et0: float
    period_tu: float
    time_unit_s: float
    characteristic_length_km: float
    design: FlyaroundDesign
    plan: ImpulsePlan
    cr3bp_metrics: RelativeMetrics
    high_fidelity: HighFidelityResult
    nominal_terminal_relative_lvlh: FloatArray
    corridor_scan: tuple[dict[str, float], ...]
    runtime_s: float
    design_ok: bool
    nominal_ok: bool


def _canonical_pair(vector: npt.ArrayLike) -> tuple[FloatArray, FloatArray]:
    """把复特征向量单位化并把最大模分量旋为正实。"""
    complex_vector = np.asarray(vector, dtype=complex)
    complex_vector = complex_vector / float(np.linalg.norm(complex_vector))
    pivot = int(np.argmax(np.abs(complex_vector)))
    complex_vector = complex_vector * np.exp(-1j * np.angle(complex_vector[pivot]))
    return np.real(complex_vector).copy(), np.imag(complex_vector).copy()


def _lvlh_contents(
    vector_a: npt.ArrayLike, vector_b: npt.ArrayLike, rotation: npt.ArrayLike
) -> tuple[float, float, float]:
    """返回一对实虚向量在目标 LVLH 系中的径向、沿轨与法向位置内容。"""
    position_a = np.asarray(rotation, dtype=float).T @ np.asarray(vector_a, dtype=float)[:3]
    position_b = np.asarray(rotation, dtype=float).T @ np.asarray(vector_b, dtype=float)[:3]
    radial = float(np.hypot(position_a[0], position_b[0]))
    along = float(np.hypot(position_a[1], position_b[1]))
    normal = float(np.hypot(position_a[2], position_b[2]))
    return radial, along, normal


def classify_modal_pairs(
    monodromy: npt.ArrayLike,
    rotation: npt.ArrayLike,
    *,
    imag_tol: float = _IMAG_TOL,
    modulus_tol: float = _UNIT_MODULUS_TOL,
) -> tuple[ModalPair, ModalPair, tuple[ModalPair, ...]]:
    """把一周期单值矩阵的复模态按目标 LVLH 位置内容分类。

    复模态按每周期转角升序排列。法向位置内容最大的一对判为法向模态，
    其余复模态中径向位置内容最大的一对判为面内模态。第三对通常是环面的
    流方向，不参与绕飞。偏离单位圆的复乘子不是有界模态，构造成员时
    确定性报错。

    Args:
        monodromy: 一周期单值矩阵，形状 ``(6, 6)``。
        rotation: 目标 LVLH 旋转矩阵，形状 ``(3, 3)``，列为径向、沿轨、法向。
        imag_tol: 判为复模态的最小虚部。
        modulus_tol: 复乘子模相对 1 的容差。

    Returns:
        ``(inplane, normal, all_pairs)``。``all_pairs`` 按转角升序。

    Raises:
        ValueError: 复乘子偏离单位圆，或单值矩阵中没有至少两对单位模复模态。
    """
    matrix = np.asarray(monodromy, dtype=float)
    if matrix.shape != (6, 6):
        raise ValueError(f"monodromy 形状须为 (6, 6)，得到 {matrix.shape}")
    rotation = np.asarray(rotation, dtype=float)
    if rotation.shape != (3, 3):
        raise ValueError(f"rotation 形状须为 (3, 3)，得到 {rotation.shape}")

    eigenvalues, eigenvectors = np.linalg.eig(matrix)
    pairs: list[ModalPair] = []
    for index in range(6):
        eigenvalue = complex(eigenvalues[index])
        if eigenvalue.imag <= imag_tol:
            continue
        modulus = abs(eigenvalue)
        if abs(modulus - 1.0) > modulus_tol:
            raise ValueError(
                f"复模态 {eigenvalue:.6f} 的模 {modulus:.6f} 偏离单位圆，超出容差 {modulus_tol:.1e}"
            )
        a, b = _canonical_pair(eigenvectors[:, index])
        radial, along, normal = _lvlh_contents(a, b, rotation)
        pairs.append(
            ModalPair(
                alpha=float(np.angle(eigenvalue)),
                eigenvalue=eigenvalue,
                a=a,
                b=b,
                radial=radial,
                along=along,
                normal=normal,
            )
        )
    pairs.sort(key=lambda pair: pair.alpha)
    if len(pairs) < 2:
        raise ValueError(f"单位模复模态不足两对，当前 {len(pairs)} 对")

    normal_pair = max(pairs, key=lambda pair: pair.normal)
    remaining = [pair for pair in pairs if pair is not normal_pair]
    inplane_pair = max(remaining, key=lambda pair: pair.radial)
    return inplane_pair, normal_pair, tuple(pairs)


def modal_basis_from_stm(
    stm: npt.ArrayLike,
    elapsed: npt.ArrayLike,
    alpha: float,
    pair: tuple[npt.ArrayLike, npt.ArrayLike],
    period: float,
) -> tuple[FloatArray, FloatArray]:
    """按周期化公式构造一对模态在一个周期内的采样。

    Args:
        stm: 从相位原点到各采样时刻的状态转移矩阵，形状 ``(n, 6, 6)``。
        elapsed: 相对相位原点的时长，TU，形状 ``(n,)``。
        alpha: 每周期转角，rad。
        pair: 复特征向量的实部与虚部，各形状 ``(6,)``。
        period: 频闪周期，TU。

    Returns:
        ``(u, v)``，各形状 ``(n, 6)``。初值为 ``(a, b)``。
    """
    matrix = np.asarray(stm, dtype=float)
    elapsed = np.asarray(elapsed, dtype=float)
    a = np.asarray(pair[0], dtype=float)
    b = np.asarray(pair[1], dtype=float)
    theta = float(alpha) * elapsed / float(period)
    phi_a = np.einsum("nij,j->ni", matrix, a)
    phi_b = np.einsum("nij,j->ni", matrix, b)
    cos = np.cos(theta)[:, None]
    sin = np.sin(theta)[:, None]
    return cos * phi_a + sin * phi_b, -sin * phi_a + cos * phi_b


def _interp_periodic(
    grid: npt.ArrayLike,
    values: npt.ArrayLike,
    times: npt.ArrayLike,
    period: float,
) -> FloatArray:
    """在等间距周期网格内线性插值，时间对周期取模。"""
    grid = np.asarray(grid, dtype=float)
    values = np.asarray(values, dtype=float)
    times = np.array(np.mod(np.asarray(times, dtype=float), float(period)), dtype=float)
    step = float(grid[1] - grid[0])
    index = np.clip((times / step).astype(int), 0, grid.shape[0] - 2)
    fraction = (times - grid[index]) / step
    return (1.0 - fraction)[:, None] * values[index] + fraction[:, None] * values[index + 1]


def flyaround_positions(
    positions_in: tuple[npt.ArrayLike, npt.ArrayLike],
    positions_out: tuple[npt.ArrayLike, npt.ArrayLike],
    modal_grid: npt.ArrayLike,
    period: float,
    times: npt.ArrayLike,
    *,
    alpha_in: float,
    alpha_out: float,
    phase_in: float,
    phase_out: float,
    amplitude_in: float,
    amplitude_out: float,
) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray]:
    """计算绕飞窗口内两对模态的目标 LVLH 位置。

    模态基是周期 ``period`` 的函数，模态相位按 ``alpha * elapsed / period``
    推进。相对状态为
    ``A[cos(theta - phi) u(tau) - sin(theta - phi) v(tau)]``，其中
    ``tau = elapsed mod period``。固定相位系数的写法不是线性解，会高估
    绕飞的有界性。

    Args:
        positions_in: 面内模态 ``u`` 与 ``v`` 在模态网格上的 LVLH 位置，km。
        positions_out: 法向模态 ``u`` 与 ``v`` 在模态网格上的 LVLH 位置，km。
        modal_grid: 模态网格，覆盖 ``[0, period]``，等间距。
        period: 频闪周期，TU。
        times: 绕飞窗口内的相对时刻，TU，从绕飞入点起算。
        alpha_in: 面内模态每周期转角，rad。
        alpha_out: 法向模态每周期转角，rad。
        phase_in: 面内模态初相，rad。
        phase_out: 法向模态初相，rad。
        amplitude_in: 面内模态振幅，CR3BP 无量纲。
        amplitude_out: 法向模态振幅，CR3BP 无量纲。

    Returns:
        ``(planar, normal, distance, position)``。前三个各形状 ``(n,)``，
        ``position`` 形状 ``(n, 3)``，单位 km。
    """
    theta_in = float(alpha_in) * np.asarray(times, dtype=float) / float(period)
    theta_out = float(alpha_out) * np.asarray(times, dtype=float) / float(period)
    u_in = _interp_periodic(modal_grid, positions_in[0], times, period)
    v_in = _interp_periodic(modal_grid, positions_in[1], times, period)
    u_out = _interp_periodic(modal_grid, positions_out[0], times, period)
    v_out = _interp_periodic(modal_grid, positions_out[1], times, period)
    position = float(amplitude_in) * (
        np.cos(theta_in - float(phase_in))[:, None] * u_in
        - np.sin(theta_in - float(phase_in))[:, None] * v_in
    ) + float(amplitude_out) * (
        np.cos(theta_out - float(phase_out))[:, None] * u_out
        - np.sin(theta_out - float(phase_out))[:, None] * v_out
    )
    planar = np.hypot(position[:, 0], position[:, 1])
    normal = np.abs(position[:, 2])
    distance = np.linalg.norm(position, axis=1)
    return planar, normal, distance, position


def solve_flyaround_amplitudes(
    positions_in: tuple[npt.ArrayLike, npt.ArrayLike],
    positions_out: tuple[npt.ArrayLike, npt.ArrayLike],
    modal_grid: npt.ArrayLike,
    period: float,
    times: npt.ArrayLike,
    *,
    alpha_in: float,
    alpha_out: float,
    phase_in: float,
    phase_out: float,
    target_inplane: float,
    target_normal: float,
    iterations: int = _ENVELOPE_ITERATIONS,
    tolerance: float = _ENVELOPE_TOL,
) -> tuple[float, float]:
    """迭代求两对模态的振幅，使绕飞窗口包络命中目标尺度。

    Args:
        positions_in: 面内模态 LVLH 位置采样。
        positions_out: 法向模态 LVLH 位置采样。
        modal_grid: 模态网格，覆盖 ``[0, period]``。
        period: 频闪周期，TU。
        times: 绕飞窗口内的相对时刻，TU。
        alpha_in: 面内模态每周期转角，rad。
        alpha_out: 法向模态每周期转角，rad。
        phase_in: 面内相位，rad。
        phase_out: 法向相位，rad。
        target_inplane: 目标最大面内距离，km。
        target_normal: 目标最大法向距离，km。
        iterations: 迭代上限。
        tolerance: 相对收敛容差。

    Returns:
        ``(amplitude_in, amplitude_out)``。

    Raises:
        ValueError: 目标非正，或迭代未收敛。
    """
    if target_inplane <= 0.0 or target_normal <= 0.0:
        raise ValueError("目标面内与法向尺度须为正")
    if int(iterations) < 1:
        raise ValueError(f"迭代次数须为正，得到 {iterations}")
    planar_in, _, _, _ = flyaround_positions(
        positions_in,
        positions_out,
        modal_grid,
        period,
        times,
        alpha_in=alpha_in,
        alpha_out=alpha_out,
        phase_in=phase_in,
        phase_out=phase_out,
        amplitude_in=1.0,
        amplitude_out=0.0,
    )
    _, normal_out, _, _ = flyaround_positions(
        positions_in,
        positions_out,
        modal_grid,
        period,
        times,
        alpha_in=alpha_in,
        alpha_out=alpha_out,
        phase_in=phase_in,
        phase_out=phase_out,
        amplitude_in=0.0,
        amplitude_out=1.0,
    )
    amplitude_in = float(target_inplane) / max(float(planar_in.max()), _MODE_CONTENT_TOL)
    amplitude_out = float(target_normal) / max(float(normal_out.max()), _MODE_CONTENT_TOL)
    factor_in = math.inf
    factor_out = math.inf
    for _ in range(int(iterations)):
        planar, normal, _, _ = flyaround_positions(
            positions_in,
            positions_out,
            modal_grid,
            period,
            times,
            alpha_in=alpha_in,
            alpha_out=alpha_out,
            phase_in=phase_in,
            phase_out=phase_out,
            amplitude_in=amplitude_in,
            amplitude_out=amplitude_out,
        )
        achieved_in = float(planar.max())
        achieved_out = float(normal.max())
        if achieved_in <= 0.0 or achieved_out <= 0.0:
            raise ValueError("包络计算得到非正尺度")
        factor_in = float(target_inplane) / achieved_in
        factor_out = float(target_normal) / achieved_out
        amplitude_in *= factor_in
        amplitude_out *= factor_out
        if abs(factor_in - 1.0) <= tolerance and abs(factor_out - 1.0) <= tolerance:
            return amplitude_in, amplitude_out
    raise ValueError(
        f"模态振幅在 {iterations} 次迭代内未收敛，"
        f"面内因子 {factor_in:.3e}，法向因子 {factor_out:.3e}"
    )


def visibility_from_positions(
    positions: npt.ArrayLike,
    half_angles_deg: tuple[float, ...],
) -> dict[float, float]:
    """由目标 LVLH 位置采样计算相对径向的可见比例。

    Args:
        positions: LVLH 位置采样，形状 ``(n, 3)``。
        half_angles_deg: 走廊半角，度。

    Returns:
        各半角下的可见比例。

    Raises:
        ValueError: 形状不是 ``(n, 3)``，或存在零位置。
    """
    position = np.asarray(positions, dtype=float)
    if position.ndim != 2 or position.shape[1] != 3:
        raise ValueError(f"位置形状须为 (n, 3)，得到 {position.shape}")
    distances = np.linalg.norm(position, axis=1)
    if np.any(distances <= 0.0):
        raise ValueError("位置采样存在零矢量，无法定义视线")
    angles = np.degrees(np.arctan2(np.hypot(position[:, 1], position[:, 2]), position[:, 0]))
    return {float(half): float(np.mean(angles <= float(half))) for half in half_angles_deg}


def _scan_flyaround_phases(
    positions_in: tuple[npt.ArrayLike, npt.ArrayLike],
    positions_out: tuple[npt.ArrayLike, npt.ArrayLike],
    modal_grid: npt.ArrayLike,
    period: float,
    times: npt.ArrayLike,
    *,
    alpha_in: float,
    alpha_out: float,
    target_inplane: float,
    target_normal: float,
    corridor_deg: float,
    scan_points: int,
) -> list[tuple[float, float, float, float, float, float]]:
    """扫描相位对，返回每个可行候选的相位、振幅、最小距离与可见比例。"""
    if int(scan_points) < 2:
        raise ValueError(f"扫描点数至少为 2，得到 {scan_points}")
    phases = np.linspace(0.0, 2.0 * math.pi, int(scan_points), endpoint=False)
    records: list[tuple[float, float, float, float, float, float]] = []
    for phase_in in phases:
        for phase_out in phases:
            try:
                amplitude_in, amplitude_out = solve_flyaround_amplitudes(
                    positions_in,
                    positions_out,
                    modal_grid,
                    period,
                    times,
                    alpha_in=alpha_in,
                    alpha_out=alpha_out,
                    phase_in=float(phase_in),
                    phase_out=float(phase_out),
                    target_inplane=target_inplane,
                    target_normal=target_normal,
                )
            except ValueError:
                continue
            _, _, distance, position = flyaround_positions(
                positions_in,
                positions_out,
                modal_grid,
                period,
                times,
                alpha_in=alpha_in,
                alpha_out=alpha_out,
                phase_in=float(phase_in),
                phase_out=float(phase_out),
                amplitude_in=amplitude_in,
                amplitude_out=amplitude_out,
            )
            if not np.all(np.isfinite(distance)):
                continue
            angles = np.degrees(
                np.arctan2(np.hypot(position[:, 1], position[:, 2]), position[:, 0])
            )
            visibility = float(np.mean(angles <= float(corridor_deg)))
            records.append(
                (
                    float(phase_in),
                    float(phase_out),
                    amplitude_in,
                    amplitude_out,
                    float(distance.min()),
                    visibility,
                )
            )
    return records


def select_flyaround_phases(
    positions_in: tuple[npt.ArrayLike, npt.ArrayLike],
    positions_out: tuple[npt.ArrayLike, npt.ArrayLike],
    modal_grid: npt.ArrayLike,
    period: float,
    times: npt.ArrayLike,
    *,
    alpha_in: float,
    alpha_out: float,
    target_inplane: float,
    target_normal: float,
    keep_out_margin: float,
    corridor_deg: float,
    scan_points: int,
) -> tuple[float, float, float, float, float, float]:
    """扫描模态相位，按走廊可见比例与最小距离选择绕飞设计。

    选择规则是：在最小相对距离不小于 ``keep_out_margin`` 的候选相位对中，
    取基准走廊半角下绕飞可见比例最高者。返回的振幅已按目标包络求解。

    Args:
        positions_in: 面内模态 LVLH 位置采样。
        positions_out: 法向模态 LVLH 位置采样。
        modal_grid: 模态网格，覆盖 ``[0, period]``。
        period: 频闪周期，TU。
        times: 绕飞窗口内的相对时刻，TU。
        alpha_in: 面内模态每周期转角，rad。
        alpha_out: 法向模态每周期转角，rad。
        target_inplane: 目标最大面内距离，km。
        target_normal: 目标最大法向距离，km。
        keep_out_margin: 最小相对距离下限，km。
        corridor_deg: 基准走廊半角，度。
        scan_points: 每维扫描点数，至少 2。

    Returns:
        ``(phase_in, phase_out, amplitude_in, amplitude_out, min_distance,
        visibility)``。

    Raises:
        ValueError: 扫描点少于 2，或没有候选满足最小距离下限。
    """
    records = _scan_flyaround_phases(
        positions_in,
        positions_out,
        modal_grid,
        period,
        times,
        alpha_in=alpha_in,
        alpha_out=alpha_out,
        target_inplane=target_inplane,
        target_normal=target_normal,
        corridor_deg=corridor_deg,
        scan_points=scan_points,
    )
    feasible = [record for record in records if record[4] >= float(keep_out_margin)]
    if feasible:
        return max(feasible, key=lambda record: (record[5], record[4]))
    if records:
        best = max(records, key=lambda record: record[4])
        raise ValueError(
            f"没有相位组合满足最小距离 {keep_out_margin:.6g}，扫描内最大最小距离为 {best[4]:.6g}"
        )
    raise ValueError("相位扫描没有得到可行设计")


def max_min_distance_design(
    positions_in: tuple[npt.ArrayLike, npt.ArrayLike],
    positions_out: tuple[npt.ArrayLike, npt.ArrayLike],
    modal_grid: npt.ArrayLike,
    period: float,
    times: npt.ArrayLike,
    *,
    alpha_in: float,
    alpha_out: float,
    target_inplane: float,
    target_normal: float,
    corridor_deg: float,
    scan_points: int,
) -> tuple[float, float]:
    """扫描相位并返回最大最小距离设计的最小距离与基准可见比例。"""
    records = _scan_flyaround_phases(
        positions_in,
        positions_out,
        modal_grid,
        period,
        times,
        alpha_in=alpha_in,
        alpha_out=alpha_out,
        target_inplane=target_inplane,
        target_normal=target_normal,
        corridor_deg=corridor_deg,
        scan_points=scan_points,
    )
    if not records:
        return math.nan, math.nan
    best = max(records, key=lambda record: record[4])
    return best[4], best[5]


def los_angles(
    los_vectors: npt.ArrayLike,
    reference_vectors: npt.ArrayLike,
) -> FloatArray:
    """计算视线与参考方向的夹角。

    Args:
        los_vectors: 目标到追踪器的位置矢量，形状 ``(n, 3)``。
        reference_vectors: 参考方向矢量，形状 ``(n, 3)``，不必归一化。

    Returns:
        夹角，度，形状 ``(n,)``，范围 ``[0, 180]``。

    Raises:
        ValueError: 形状不匹配或存在零矢量。
    """
    los = np.asarray(los_vectors, dtype=float)
    reference = np.asarray(reference_vectors, dtype=float)
    if los.ndim != 2 or los.shape[1] != 3 or reference.shape != los.shape:
        raise ValueError(f"形状须为 (n, 3)，得到 {los.shape} 与 {reference.shape}")
    los_norm = np.linalg.norm(los, axis=1)
    reference_norm = np.linalg.norm(reference, axis=1)
    if np.any(los_norm <= 0.0) or np.any(reference_norm <= 0.0):
        raise ValueError("视线或参考方向存在零矢量")
    cosine = np.einsum("ij,ij->i", los, reference) / (los_norm * reference_norm)
    return np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))


def visibility_fraction(angles_deg: npt.ArrayLike, half_angle_deg: float) -> float:
    """返回夹角不超过走廊半角的采样比例，边界计入可见。

    Args:
        angles_deg: 夹角，度，形状 ``(n,)``。
        half_angle_deg: 走廊半角，度。

    Returns:
        可见比例，范围 ``[0, 1]``。

    Raises:
        ValueError: 半角不在 (0, 180) 度内。
    """
    if not 0.0 < float(half_angle_deg) < 180.0:
        raise ValueError(f"走廊半角须在 (0, 180) 度内，当前 {half_angle_deg}")
    angles = np.asarray(angles_deg, dtype=float)
    if angles.size == 0:
        raise ValueError("夹角数组不能为空")
    return float(np.mean(angles <= float(half_angle_deg)))


def keep_out_violation_fraction(distances_km: npt.ArrayLike, radius_km: float) -> float:
    """返回相对距离小于禁入球半径的采样比例，边界不计入违约。

    Args:
        distances_km: 相对距离，km，形状 ``(n,)``。
        radius_km: 禁入球半径，km，须为正。

    Returns:
        阈值比，范围 ``[0, 1]``。

    Raises:
        ValueError: 半径非正或距离数组为空。
    """
    if not math.isfinite(float(radius_km)) or float(radius_km) <= 0.0:
        raise ValueError(f"禁入球半径须为正有限数，当前 {radius_km}")
    distances = np.asarray(distances_km, dtype=float)
    if distances.size == 0:
        raise ValueError("距离数组不能为空")
    return float(np.mean(distances < float(radius_km)))


def synodic_velocity_increment_to_j2000(
    frame: SynodicFrame,
    et: float,
    dv_synodic: npt.ArrayLike,
) -> FloatArray:
    """把会合系速度增量换到地心 J2000。

    脉冲只改变速度，不改变位置，因此取会合系到 J2000 的 6x6 线性映射的
    速度块。

    Args:
        frame: 会合系与 J2000 的帧适配器。
        et: 脉冲历元，SPICE ET 秒。
        dv_synodic: 会合系速度增量，形状 ``(3,)``，无量纲。

    Returns:
        J2000 速度增量，形状 ``(3,)``，km/s。

    Raises:
        ValueError: 速度增量形状不是 ``(3,)``。
    """
    dv = np.asarray(dv_synodic, dtype=float)
    if dv.shape != (3,):
        raise ValueError(f"dv_synodic 形状须为 (3,)，得到 {dv.shape}")
    return frame.to_j2000_matrix(et)[3:, 3:] @ dv


def solve_transfer(
    orbit: Orbit,
    dynamics: CR3BPDynamics,
    start_position: npt.ArrayLike,
    start_velocity: npt.ArrayLike,
    end_position: npt.ArrayLike,
    end_velocity: npt.ArrayLike,
    t_start: float,
    t_end: float,
) -> TransferSolution:
    """用两脉冲线性转移连接两个相对位置并匹配末端速度。

    ``multi_impulse_relative`` 按位置节点解出段初速度，并在末端把相对
    速度清零。本函数把段初速度与给定始端速度之差作为出发脉冲，把给定
    末端速度与到达速度之差作为到达脉冲。

    Args:
        orbit: 目标轨道，覆盖 ``[t_start, t_end]``。
        dynamics: CR3BP 动力学。
        start_position: 出发点相对位置，会合系无量纲，形状 ``(3,)``。
        start_velocity: 出发点脉冲前相对速度，会合系无量纲，形状 ``(3,)``。
        end_position: 到达点相对位置，会合系无量纲，形状 ``(3,)``。
        end_velocity: 到达点脉冲后相对速度，会合系无量纲，形状 ``(3,)``。
        t_start: 出发时刻，TU。
        t_end: 到达时刻，TU。

    Returns:
        :class:`TransferSolution`。线性求解失败时状态如实返回。
    """
    start_position = np.asarray(start_position, dtype=float)
    start_velocity = np.asarray(start_velocity, dtype=float)
    end_position = np.asarray(end_position, dtype=float)
    end_velocity = np.asarray(end_velocity, dtype=float)
    solution = multi_impulse_relative(
        orbit,
        np.vstack([start_position, end_position]),
        np.array([float(t_start), float(t_end)]),
        dynamics,
    )
    if solution.status is not ConvergenceState.CONVERGED:
        return TransferSolution(
            status=solution.status,
            departure_dv=np.full(3, np.nan),
            arrival_dv=np.full(3, np.nan),
            post_impulse_velocity=np.full(3, np.nan),
            arrival_velocity=np.full(3, np.nan),
            total_dv=math.inf,
            message=solution.message,
        )
    post_impulse = np.asarray(solution.maneuvers[0].dv, dtype=float)
    arrival_velocity = -np.asarray(solution.maneuvers[1].dv, dtype=float)
    departure_dv = post_impulse - start_velocity
    arrival_dv = end_velocity - arrival_velocity
    total = float(np.linalg.norm(departure_dv) + np.linalg.norm(arrival_dv))
    return TransferSolution(
        status=ConvergenceState.CONVERGED,
        departure_dv=departure_dv,
        arrival_dv=arrival_dv,
        post_impulse_velocity=post_impulse,
        arrival_velocity=arrival_velocity,
        total_dv=total,
        message="两脉冲转移求解完成",
    )


def _load_seed(path: str | None) -> QuasiDroSeed:
    """从 JSON 读取种子状态，或按默认参数构造拟 DRO 成员。"""
    if path is None:
        return build_quasi_dro_seed()
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    return QuasiDroSeed(
        section_synodic=np.asarray(payload["section_synodic"], dtype=float),
        period_tu=float(payload["period_tu"]),
        rotation_number=float(payload["rotation_number"]),
        amplitude=float(payload["amplitude"]),
        grid=int(payload["grid"]),
    )


def _build_target_orbit(
    dynamics: CR3BPDynamics,
    seed: QuasiDroSeed,
    t_end: float,
    points: int,
) -> Orbit:
    """把目标种子的 CR3BP 轨迹重采样成等间距状态表。"""
    grid = np.linspace(0.0, float(t_end), int(points))
    result = dynamics.propagate(seed.section_synodic, (0.0, float(t_end)), t_eval=grid)
    orbit = Orbit(
        states=np.asarray(result["states"], dtype=float),
        times=grid,
        system=dynamics.system,
    )
    orbit.period = float(seed.period_tu)
    return orbit


def _design_flyaround(
    dynamics: CR3BPDynamics,
    orbit: Orbit,
    seed: QuasiDroSeed,
    model: MissionModel,
    t1: float,
    t2: float,
) -> FlyaroundDesign:
    """在绕飞入点构造一周期模态基并选择绕飞相位与振幅。

    模态基在一个频闪周期上构造，绕飞窗口内的模态相位按 ``alpha * elapsed /
    period`` 推进。固定相位系数的组合不是线性解，会把绕飞高估成严格周期。
    """
    characteristic_length = float(dynamics.system.characteristic_length)
    period = float(seed.period_tu)
    state_t1 = np.asarray(
        dynamics.propagate(seed.section_synodic, (0.0, t1), t_eval=[t1])["states"],
        dtype=float,
    )[-1]
    local_grid = np.linspace(0.0, period, int(model.modal_grid_points))
    result = dynamics.propagate(
        state_t1,
        (0.0, period),
        t_eval=local_grid,
        with_stm=True,
    )
    stm = np.asarray(result["stm"], dtype=float)
    monodromy = stm[-1]
    relative = RelativeDynamics(TargetOrbit(orbit), dynamics)
    rotation = relative.lvlh_rotation(t1, LVLHReference.SECONDARY)
    inplane, normal, pairs = classify_modal_pairs(monodromy, rotation)

    u_in, v_in = modal_basis_from_stm(
        stm, local_grid, inplane.alpha, (inplane.a, inplane.b), period
    )
    u_out, v_out = modal_basis_from_stm(stm, local_grid, normal.alpha, (normal.a, normal.b), period)

    rotations = np.array(
        [
            relative.lvlh_rotation(t1 + float(elapsed), LVLHReference.SECONDARY)
            for elapsed in local_grid
        ]
    )
    inverse = rotations.transpose(0, 2, 1)

    def to_lvlh_km(states: FloatArray) -> FloatArray:
        return np.einsum("nij,nj->ni", inverse, states[:, :3]) * characteristic_length

    u_in_lvlh = to_lvlh_km(u_in)
    v_in_lvlh = to_lvlh_km(v_in)
    u_out_lvlh = to_lvlh_km(u_out)
    v_out_lvlh = to_lvlh_km(v_out)

    fly_duration = float(model.flyaround_periods) * period
    scan_points = max(int(round(float(model.flyaround_periods) * 100.0)) + 1, 2)
    scan_times = np.linspace(0.0, fly_duration, scan_points)
    metric_points = max(
        int(round(float(model.flyaround_periods) * model.sample_points_per_period)) + 1, 2
    )
    metric_times = np.linspace(0.0, fly_duration, metric_points)

    phase_in, phase_out, amplitude_in, amplitude_out, _, _ = select_flyaround_phases(
        (u_in_lvlh, v_in_lvlh),
        (u_out_lvlh, v_out_lvlh),
        local_grid,
        period,
        scan_times,
        alpha_in=inplane.alpha,
        alpha_out=normal.alpha,
        target_inplane=model.inplane_km,
        target_normal=model.normal_km,
        keep_out_margin=model.minimum_distance_km,
        corridor_deg=model.corridor_deg,
        scan_points=model.phase_scan_points,
    )

    planar_lvlh, normal_lvlh, distance_lvlh, position_lvlh = flyaround_positions(
        (u_in_lvlh, v_in_lvlh),
        (u_out_lvlh, v_out_lvlh),
        local_grid,
        period,
        metric_times,
        alpha_in=inplane.alpha,
        alpha_out=normal.alpha,
        phase_in=phase_in,
        phase_out=phase_out,
        amplitude_in=amplitude_in,
        amplitude_out=amplitude_out,
    )
    visibility_all = visibility_from_positions(position_lvlh, model.corridor_scan_deg)

    # 入点与出点用完整 6 维特征向量，时间分别为 0 与绕飞窗口长度。
    entry_state = amplitude_in * (
        math.cos(-phase_in) * inplane.a - math.sin(-phase_in) * inplane.b
    ) + amplitude_out * (math.cos(-phase_out) * normal.a - math.sin(-phase_out) * normal.b)
    theta_in = inplane.alpha * float(model.flyaround_periods)
    theta_out = normal.alpha * float(model.flyaround_periods)
    exit_state = amplitude_in * (
        math.cos(theta_in - phase_in) * inplane.a - math.sin(theta_in - phase_in) * inplane.b
    ) + amplitude_out * (
        math.cos(theta_out - phase_out) * normal.a - math.sin(theta_out - phase_out) * normal.b
    )
    entry_lvlh, _ = relative.to_lvlh(entry_state, t1, LVLHReference.SECONDARY)
    exit_lvlh, _ = relative.to_lvlh(exit_state, t2, LVLHReference.SECONDARY)
    entry_lvlh_km = entry_lvlh * characteristic_length
    exit_lvlh_km = exit_lvlh * characteristic_length

    scan_min_distance, scan_visibility = max_min_distance_design(
        (u_in_lvlh, v_in_lvlh),
        (u_out_lvlh, v_out_lvlh),
        local_grid,
        period,
        scan_times,
        alpha_in=inplane.alpha,
        alpha_out=normal.alpha,
        target_inplane=model.inplane_km,
        target_normal=model.normal_km,
        corridor_deg=model.corridor_deg,
        scan_points=model.phase_scan_points,
    )

    return FlyaroundDesign(
        phase_in=phase_in,
        phase_out=phase_out,
        amplitude_in=amplitude_in,
        amplitude_out=amplitude_out,
        inplane_pair=inplane,
        normal_pair=normal,
        pair_angles_deg=tuple(math.degrees(pair.alpha) for pair in pairs),
        entry_state_synodic=np.asarray(entry_state, dtype=float),
        exit_state_synodic=np.asarray(exit_state, dtype=float),
        entry_lvlh_km=entry_lvlh_km,
        exit_lvlh_km=exit_lvlh_km,
        max_inplane_km=float(planar_lvlh.max()),
        max_normal_km=float(normal_lvlh.max()),
        window_max_distance_km=float(distance_lvlh.max()),
        min_distance_km=float(distance_lvlh.min()),
        visibility=visibility_all,
        scan_min_distance_km=float(scan_min_distance),
        scan_visibility=float(scan_visibility),
    )


def _target_states_at_times(
    dynamics: CR3BPDynamics,
    seed_state: npt.ArrayLike,
    times: npt.ArrayLike,
) -> FloatArray:
    """返回目标种子在各时刻的绝对状态。

    首节点直接取种子状态，不调用零跨度传播。其余节点从种子状态正向
    传播到对应时刻。
    """
    times = np.asarray(times, dtype=float)
    if times.ndim != 1 or times.size == 0:
        raise ValueError(f"times 须为一维非空数组，得到形状 {times.shape}")
    states = np.empty((times.shape[0], 6))
    states[0] = np.asarray(seed_state, dtype=float)
    for index in range(1, times.shape[0]):
        epoch = float(times[index])
        states[index] = np.asarray(
            dynamics.propagate(
                seed_state,
                (float(times[0]), epoch),
                t_eval=[epoch],
            )["states"],
            dtype=float,
        )[-1]
    return states


def _build_impulse_plan(
    orbit: Orbit,
    dynamics: CR3BPDynamics,
    seed: QuasiDroSeed,
    design: FlyaroundDesign,
    model: MissionModel,
    times: FloatArray,
) -> ImpulsePlan:
    """构造接近、绕飞与撤离的四脉冲标称计划并复飞 CR3BP。"""
    t0, t1, t2, t3 = (float(value) for value in times)
    relative = RelativeDynamics(TargetOrbit(orbit), dynamics)
    rotation_start = relative.lvlh_rotation(t0, LVLHReference.SECONDARY)
    rotation_end = relative.lvlh_rotation(t3, LVLHReference.SECONDARY)
    characteristic_length = float(dynamics.system.characteristic_length)
    time_unit = float(dynamics.system.characteristic_time)
    start_position = rotation_start @ np.array(
        [float(model.approach_km) / characteristic_length, 0.0, 0.0]
    )
    end_position = rotation_end @ np.array(
        [float(model.departure_km) / characteristic_length, 0.0, 0.0]
    )
    fly_entry_position = np.asarray(design.entry_state_synodic[:3], dtype=float)
    fly_entry_velocity = np.asarray(design.entry_state_synodic[3:], dtype=float)
    fly_exit_position = np.asarray(design.exit_state_synodic[:3], dtype=float)
    fly_exit_velocity = np.asarray(design.exit_state_synodic[3:], dtype=float)

    approach = solve_transfer(
        orbit,
        dynamics,
        start_position,
        np.zeros(3),
        fly_entry_position,
        fly_entry_velocity,
        t0,
        t1,
    )
    departure = solve_transfer(
        orbit,
        dynamics,
        fly_exit_position,
        fly_exit_velocity,
        end_position,
        np.zeros(3),
        t2,
        t3,
    )
    if approach.status is not ConvergenceState.CONVERGED:
        raise RuntimeError(f"接近转移未收敛：{approach.message}")
    if departure.status is not ConvergenceState.CONVERGED:
        raise RuntimeError(f"撤离转移未收敛：{departure.message}")

    dvs = np.vstack(
        [
            approach.departure_dv,
            approach.arrival_dv,
            departure.departure_dv,
            departure.arrival_dv,
        ]
    )
    phase_dv_m_s = np.array([np.linalg.norm(dv) for dv in dvs]) * (
        characteristic_length / time_unit * 1000.0
    )

    target_states = _target_states_at_times(dynamics, seed.section_synodic, times)
    start_state = target_states[0] + np.concatenate([start_position, np.zeros(3)])
    tracker_states = _replay_cr3bp_impulses(dynamics, start_state, dvs, times)
    terminal_relative = tracker_states[-1] - target_states[-1]
    return ImpulsePlan(
        times=times,
        dvs_synodic=dvs,
        phase_dv_m_s=phase_dv_m_s,
        total_dv_m_s=float(phase_dv_m_s.sum()),
        start_position_synodic=start_position,
        start_state_synodic=start_state,
        target_states_synodic=target_states,
        tracker_states_synodic=tracker_states,
        nominal_terminal_relative_synodic=terminal_relative,
    )


def _replay_cr3bp_impulses(
    dynamics: CR3BPDynamics,
    start_state: npt.ArrayLike,
    dvs: npt.ArrayLike,
    times: npt.ArrayLike,
) -> FloatArray:
    """在绝对 CR3BP 下按脉冲序列复飞，返回各脉冲时刻的脉冲后状态。"""
    state = np.asarray(start_state, dtype=float).copy()
    dvs = np.asarray(dvs, dtype=float)
    times = np.asarray(times, dtype=float)
    nodes = np.empty((times.shape[0], 6))
    for index in range(times.shape[0]):
        state[3:] += dvs[index]
        nodes[index] = state.copy()
        if index + 1 < times.shape[0]:
            state = np.asarray(
                dynamics.propagate(
                    state,
                    (float(times[index]), float(times[index + 1])),
                    t_eval=[float(times[index + 1])],
                )["states"],
                dtype=float,
            )[-1]
    return nodes


def _replay_segments_on_grid(
    dynamics: CR3BPDynamics,
    plan: ImpulsePlan,
    sample_times: FloatArray,
    impulse_times: FloatArray,
) -> FloatArray:
    """按脉冲分段时间推进，采样点取脉冲后状态。"""
    state = np.asarray(plan.start_state_synodic, dtype=float).copy()
    pieces: list[FloatArray] = []
    last = impulse_times.shape[0] - 1
    for index in range(last):
        state[3:] += plan.dvs_synodic[index]
        start = float(impulse_times[index])
        end = float(impulse_times[index + 1])
        pieces.append(state[None, :].copy())
        grid = sample_times[(sample_times > start) & (sample_times <= end)]
        if grid.size == 0 or grid[-1] != end:
            grid = np.append(grid, end)
        result = dynamics.propagate(state, (start, end), t_eval=grid)
        states = np.asarray(result["states"], dtype=float)
        if index == last - 1:
            pieces.append(states)
        else:
            # 段终点是下一段的脉冲前状态，下一段会以脉冲后状态补上同一历元。
            pieces.append(states[:-1])
        state = states[-1]
    tracker = np.vstack(pieces)
    tracker[-1, 3:] += plan.dvs_synodic[-1]
    return tracker


def _propagate_tracker_segments(
    model: Any,
    initial_state: npt.ArrayLike,
    dvs_j2000: npt.ArrayLike,
    ets: npt.ArrayLike,
    sample_ets: npt.ArrayLike,
) -> tuple[FloatArray, FloatArray]:
    """按标称脉冲分段时间推进全模型追踪器。

    Returns:
        ``(tracker_states, terminal)``。``tracker_states`` 覆盖 ``sample_ets``，
        节点取脉冲后状态。``terminal`` 是末脉冲后的终端状态。
    """
    state = np.asarray(initial_state, dtype=float).copy()
    dvs = np.asarray(dvs_j2000, dtype=float)
    ets = np.asarray(ets, dtype=float)
    sample_ets = np.asarray(sample_ets, dtype=float)
    pieces: list[FloatArray] = []
    last = ets.shape[0] - 1
    for index in range(last):
        state[3:] += dvs[index]
        start = float(ets[index])
        end = float(ets[index + 1])
        pieces.append(state[None, :].copy())
        if index == last - 1:
            grid = sample_ets[(sample_ets > start) & (sample_ets <= end)]
        else:
            grid = sample_ets[(sample_ets > start) & (sample_ets < end)]
        if grid.size == 0:
            grid = np.array([end])
        result = model.propagate(state, (start, end), t_eval=grid, max_steps=_MAX_STEPS)
        states = np.asarray(result["states"], dtype=float)
        if index < last - 1:
            # ForceModel 自动把段终点补进 t_eval。非末段的终点是下一段的
            # 脉冲前状态，输出里去掉它，下一段会以脉冲后状态补上同一历元。
            pieces.append(states[:-1])
        else:
            pieces.append(states)
        state = states[-1]
    state[3:] += dvs[-1]
    tracker = np.vstack(pieces)
    return tracker, state


def _sample_grid(times: FloatArray, model: MissionModel, period: float) -> FloatArray:
    """按采样密度生成任务窗口内的等间距会合系时间网格，并保证含脉冲时刻。

    脉冲时刻先按容差吸附到最近的网格点，避免浮点尾差生成近重复采样。
    """
    total_periods = float(times[-1] - times[0]) / float(period)
    points = max(int(round(total_periods * model.sample_points_per_period)) + 1, 3)
    grid = np.linspace(float(times[0]), float(times[-1]), points)
    for value in np.asarray(times, dtype=float):
        index = int(np.argmin(np.abs(grid - value)))
        if abs(grid[index] - value) <= 1e-9 * float(period):
            grid[index] = float(value)
        else:
            grid = np.sort(np.append(grid, float(value)))
    return grid


def _relative_metrics(
    target_states: FloatArray,
    tracker_states: FloatArray,
    sample_times: FloatArray,
    model: MissionModel,
    *,
    characteristic_length_km: float,
    mu: float,
    t1: float,
    t2: float,
    terminal_relative_lvlh: FloatArray,
    terminal_distance_km: float,
    frame: SynodicFrame | None,
    spice: SPICEManager | None,
    coordinates: str,
) -> RelativeMetrics:
    """计算相对轨迹的距离、禁入球与走廊可见比例指标。

    ``coordinates`` 为 ``synodic`` 时状态是 CR3BP 会合系无量纲状态，
    为 ``j2000`` 时是地心 J2000 的 km 与 km/s。
    """
    if coordinates not in ("synodic", "j2000"):
        raise ValueError(f"coordinates 须为 synodic 或 j2000，得到 {coordinates!r}")
    target = np.asarray(target_states, dtype=float)
    tracker = np.asarray(tracker_states, dtype=float)
    if target.shape != tracker.shape:
        raise ValueError(f"目标与追踪器状态形状不一致：{target.shape} 与 {tracker.shape}")
    relative = tracker - target
    if coordinates == "synodic":
        scale = float(characteristic_length_km)
        distances_km = np.linalg.norm(relative[:, :3], axis=1) * scale
        moon = np.array([1.0 - float(mu), 0.0, 0.0])
        moon_positions = np.tile(moon, (target.shape[0], 1))
        radial = target[:, :3] - moon_positions
        los = relative[:, :3]
    else:
        scale = 1.0
        distances_km = np.linalg.norm(relative[:, :3], axis=1)
        if spice is None:
            raise ValueError("J2000 坐标的指标需要 SPICE 管理器")
        moon_positions = np.array(
            [spice.get_body_state("MOON", float(et), "J2000", "EARTH")[:3] for et in sample_times]
        )
        radial = target[:, :3] - moon_positions
        los = relative[:, :3]

    # 实际复飞的目标 LVLH 位置，用于把面内、法向包络与线性设计分开判定。
    lvlh_positions = np.empty((target.shape[0], 3))
    for index in range(target.shape[0]):
        rotation = lvlh_basis(
            target[index, :3] - moon_positions[index],
            target[index, 3:],
        )
        lvlh_positions[index] = rotation.T @ relative[index, :3]
    flyaround_planar_km = np.hypot(lvlh_positions[:, 0], lvlh_positions[:, 1]) * scale
    flyaround_normal_km = np.abs(lvlh_positions[:, 2]) * scale

    radial_angles = los_angles(los, radial)
    visibility_radial = {
        float(half): visibility_fraction(radial_angles, float(half))
        for half in model.corridor_scan_deg
    }
    visibility_antisun = _antisun_visibility(
        target, relative, sample_times, model, coordinates, frame, spice
    )
    flyaround_mask = (sample_times >= float(t1)) & (sample_times <= float(t2))
    if not np.any(flyaround_mask):
        flyaround_mask = np.ones_like(sample_times, dtype=bool)
    terminal_lvlh = np.asarray(terminal_relative_lvlh, dtype=float)
    return RelativeMetrics(
        min_distance_km=float(distances_km.min()),
        keep_out_violation_fraction=keep_out_violation_fraction(distances_km, model.keep_out_km),
        visibility_radial=visibility_radial,
        visibility_antisun=visibility_antisun,
        flyaround_min_distance_km=float(distances_km[flyaround_mask].min()),
        flyaround_max_distance_km=float(distances_km[flyaround_mask].max()),
        flyaround_max_inplane_km=float(flyaround_planar_km[flyaround_mask].max()),
        flyaround_max_normal_km=float(flyaround_normal_km[flyaround_mask].max()),
        flyaround_keep_out_violation_fraction=keep_out_violation_fraction(
            distances_km[flyaround_mask], model.keep_out_km
        ),
        flyaround_visibility_radial={
            float(half): visibility_fraction(radial_angles[flyaround_mask], float(half))
            for half in model.corridor_scan_deg
        },
        terminal_relative_lvlh=terminal_lvlh,
        terminal_distance_km=float(terminal_distance_km),
        terminal_velocity_m_s=float(np.linalg.norm(terminal_lvlh[3:]) * 1000.0),
    )


def _antisun_visibility(
    target: FloatArray,
    relative: FloatArray,
    sample_times: FloatArray,
    model: MissionModel,
    coordinates: str,
    frame: SynodicFrame | None,
    spice: SPICEManager | None,
) -> dict[float, float]:
    """计算相对反太阳方向的可见比例，无法取得太阳方向时返回空字典。

    会合系分支的 ``sample_times`` 单位是 TU，``SynodicFrame`` 与 SPICE
    查询要求 ET 秒，必须先经 ``frame.et`` 换算。
    """
    if spice is None:
        return {}
    if coordinates == "synodic":
        if frame is None:
            return {}
        epochs = [frame.et(float(value)) for value in sample_times]
        target_j2000 = np.array(
            [frame.to_j2000(state, float(et)) for state, et in zip(target, epochs, strict=True)]
        )
        los_j2000 = np.array(
            [
                frame.to_j2000_matrix(float(et))[:3, :3] @ rel[:3]
                for rel, et in zip(relative, epochs, strict=True)
            ]
        )
    else:
        epochs = [float(value) for value in sample_times]
        target_j2000 = target
        los_j2000 = relative[:, :3]
    sun_positions = np.array(
        [spice.get_body_state("SUN", float(et), "J2000", "EARTH")[:3] for et in epochs]
    )
    antisun = target_j2000[:, :3] - sun_positions
    angles = los_angles(los_j2000, antisun)
    return {
        float(half): visibility_fraction(angles, float(half)) for half in model.corridor_scan_deg
    }


def evaluate_success(
    model: MissionModel,
    design: FlyaroundDesign,
    cr3bp_metrics: RelativeMetrics,
    plan: ImpulsePlan,
) -> tuple[bool, bool]:
    """分别判断线性设计与 CR3BP 实际复飞是否满足任务模型。

    线性设计判据只看设计包络、设计最小距离与脉冲有限性。CR3BP 复飞判据
    使用实际复飞的面内与法向包络、最小距离、位于当地径向 50 km 的终端
    停泊位置、终端横向偏差与终端速度，禁入球阈值比必须为零。两个判据分开
    报告，退出码使用复飞判据。

    Args:
        model: 任务模型。
        design: 线性绕飞设计。
        cr3bp_metrics: CR3BP 实际复飞指标。
        plan: 脉冲计划。

    Returns:
        ``(design_ok, nominal_ok)``。``design_ok`` 表示线性设计达标，
        ``nominal_ok`` 表示 CR3BP 实际复飞达标。
    """
    envelope_tol = FLYAROUND_ENVELOPE_REL_TOL
    finite_impulses = bool(np.all(np.isfinite(plan.dvs_synodic)))
    design_ok = (
        abs(design.max_inplane_km - model.inplane_km) <= envelope_tol * model.inplane_km
        and abs(design.max_normal_km - model.normal_km) <= envelope_tol * model.normal_km
        and design.min_distance_km >= model.minimum_distance_km
        and finite_impulses
    )
    flyaround_ok = (
        cr3bp_metrics.flyaround_max_inplane_km <= model.inplane_km * (1.0 + envelope_tol)
        and cr3bp_metrics.flyaround_max_normal_km <= model.normal_km * (1.0 + envelope_tol)
        and cr3bp_metrics.flyaround_min_distance_km >= model.minimum_distance_km
    )
    terminal_lvlh = np.asarray(cr3bp_metrics.terminal_relative_lvlh, dtype=float)
    terminal_radial_error = abs(float(terminal_lvlh[0]) - model.departure_km)
    terminal_transverse_km = float(np.linalg.norm(terminal_lvlh[1:3]))
    terminal_ok = (
        terminal_radial_error <= TERMINAL_POSITION_TOL_KM
        and terminal_transverse_km <= TERMINAL_POSITION_TOL_KM
        and cr3bp_metrics.terminal_velocity_m_s <= TERMINAL_VELOCITY_TOL_M_S
    )
    nominal_ok = (
        flyaround_ok
        and terminal_ok
        and cr3bp_metrics.keep_out_violation_fraction == 0.0
        and finite_impulses
    )
    return bool(design_ok), bool(nominal_ok)


def run_mission(model: MissionModel, seed: QuasiDroSeed, spice: SPICEManager) -> MissionResult:
    """执行任务模型、标称计划与全模型开环传播。"""
    started = time.perf_counter()
    model.validate()
    dynamics = CR3BPDynamics(earth_moon_system())
    characteristic_length = float(dynamics.system.characteristic_length)
    time_unit = float(dynamics.system.characteristic_time)
    mu = float(dynamics.system.mu)
    period = float(seed.period_tu)
    t0 = 0.0
    t1 = float(model.approach_periods) * period
    t2 = t1 + float(model.flyaround_periods) * period
    t3 = t2 + float(model.departure_periods) * period
    times = np.array([t0, t1, t2, t3], dtype=float)

    # LVLH 旋转率的中心差分要查询 t3 之后一个微小步长，目标轨道留出余量。
    orbit_end = t3 + 0.01 * period
    target_points = max(int(round((orbit_end / period) * model.sample_points_per_period)) + 1, 3)
    orbit = _build_target_orbit(dynamics, seed, orbit_end, target_points)
    design = _design_flyaround(dynamics, orbit, seed, model, t1, t2)
    plan = _build_impulse_plan(orbit, dynamics, seed, design, model, times)
    sample_times = _sample_grid(times, model, period)
    target_states = np.asarray(
        dynamics.propagate(seed.section_synodic, (t0, t3), t_eval=sample_times)["states"],
        dtype=float,
    )
    tracker_states = _replay_segments_on_grid(dynamics, plan, sample_times, times)
    if tracker_states.shape[0] != sample_times.shape[0]:
        raise RuntimeError(
            f"CR3BP 采样状态数 {tracker_states.shape[0]} 与时间网格 {sample_times.shape[0]} 不一致"
        )
    relative = RelativeDynamics(TargetOrbit(orbit), dynamics)
    nominal_position_lvlh, nominal_velocity_lvlh = relative.to_lvlh(
        plan.nominal_terminal_relative_synodic, t3, LVLHReference.SECONDARY
    )
    lvlh_scale = np.array([characteristic_length] * 3 + [characteristic_length / time_unit] * 3)
    nominal_terminal_lvlh_km = (
        np.concatenate([nominal_position_lvlh, nominal_velocity_lvlh]) * lvlh_scale
    )
    nominal_terminal_km = float(
        np.linalg.norm(plan.nominal_terminal_relative_synodic[:3]) * characteristic_length
    )

    synodic = SynodicJ2000System(dynamics.system, spice)
    et0 = float(spice.utc_to_et(model.epoch))
    frame = SynodicFrame.from_system(synodic, et0)
    cr3bp_metrics = _relative_metrics(
        target_states,
        tracker_states,
        sample_times,
        model,
        characteristic_length_km=characteristic_length,
        mu=mu,
        t1=t1,
        t2=t2,
        terminal_relative_lvlh=nominal_terminal_lvlh_km,
        terminal_distance_km=nominal_terminal_km,
        frame=frame,
        spice=spice,
        coordinates="synodic",
    )

    ets = np.array([et0 + float(t) * float(frame.time_unit) for t in times])
    sample_ets = np.array([et0 + float(t) * float(frame.time_unit) for t in sample_times])
    target_j2000_initial = frame.to_j2000(seed.section_synodic, et0)
    full_started = time.perf_counter()
    full_model = build_reference_model(
        spice,
        earth_degree=model.earth_degree,
        moon_degree=model.moon_degree,
        srp_area=model.srp_area,
        srp_mass=model.srp_mass,
        srp_cr=model.srp_cr,
        rtol=1e-12,
        atol=1e-12,
        max_step=model.max_step,
    )
    target_result = full_model.propagate(
        target_j2000_initial,
        (float(ets[0]), float(ets[-1])),
        t_eval=sample_ets,
        max_steps=_MAX_STEPS,
    )
    target_hf = np.asarray(target_result["states"], dtype=float)
    tracker_initial = frame.to_j2000(plan.start_state_synodic, et0)
    dvs_j2000 = np.array(
        [
            synodic_velocity_increment_to_j2000(frame, float(et), dv)
            for et, dv in zip(ets, plan.dvs_synodic, strict=True)
        ]
    )
    tracker_hf, terminal_hf = _propagate_tracker_segments(
        full_model, tracker_initial, dvs_j2000, ets, sample_ets
    )
    if tracker_hf.shape[0] != sample_ets.shape[0] or target_hf.shape[0] != sample_ets.shape[0]:
        raise RuntimeError(
            f"全模型采样数不一致：目标 {target_hf.shape[0]}，追踪器 {tracker_hf.shape[0]}，"
            f"时间网格 {sample_ets.shape[0]}"
        )
    full_elapsed = time.perf_counter() - full_started

    terminal_relative_j2000 = terminal_hf - target_hf[-1]
    terminal_synodic = frame.from_j2000_matrix(float(ets[-1])) @ terminal_relative_j2000
    terminal_position_lvlh, terminal_velocity_lvlh = relative.to_lvlh(
        terminal_synodic, t3, LVLHReference.SECONDARY
    )
    terminal_lvlh_km = np.concatenate([terminal_position_lvlh, terminal_velocity_lvlh]) * lvlh_scale
    terminal_km = float(np.linalg.norm(terminal_synodic[:3]) * characteristic_length)
    hf_metrics = _relative_metrics(
        target_hf,
        tracker_hf,
        sample_ets,
        model,
        characteristic_length_km=characteristic_length,
        mu=mu,
        t1=float(ets[0] + t1 * frame.time_unit),
        t2=float(ets[0] + t2 * frame.time_unit),
        terminal_relative_lvlh=terminal_lvlh_km,
        terminal_distance_km=terminal_km,
        frame=None,
        spice=spice,
        coordinates="j2000",
    )
    target_nominal_terminal = frame.to_j2000(
        np.asarray(
            dynamics.propagate(seed.section_synodic, (t0, t3), t_eval=[t3])["states"],
            dtype=float,
        )[-1],
        float(ets[-1]),
    )
    target_drift = float(np.linalg.norm(target_hf[-1, :3] - target_nominal_terminal[:3]))
    error_lvlh = terminal_lvlh_km - nominal_terminal_lvlh_km
    high_fidelity = HighFidelityResult(
        metrics=hf_metrics,
        terminal_target_drift_km=target_drift,
        terminal_relative_error_position_km=float(np.linalg.norm(error_lvlh[:3])),
        terminal_relative_error_velocity_m_s=float(np.linalg.norm(error_lvlh[3:]) * 1000.0),
        terminal_relative_error_lvlh=error_lvlh,
        segment_end_ets=ets,
        elapsed_s=float(full_elapsed),
    )

    corridor_scan = tuple(
        {
            "half_angle_deg": float(half),
            "nominal_visibility_radial": cr3bp_metrics.visibility_radial[float(half)],
            "nominal_visibility_antisun": cr3bp_metrics.visibility_antisun.get(
                float(half), math.nan
            ),
            "high_fidelity_visibility_radial": hf_metrics.visibility_radial[float(half)],
            "high_fidelity_visibility_antisun": hf_metrics.visibility_antisun.get(
                float(half), math.nan
            ),
        }
        for half in model.corridor_scan_deg
    )
    design_ok, nominal_ok = evaluate_success(model, design, cr3bp_metrics, plan)
    return MissionResult(
        model=model,
        seed=seed,
        et0=et0,
        period_tu=period,
        time_unit_s=time_unit,
        characteristic_length_km=characteristic_length,
        design=design,
        plan=plan,
        cr3bp_metrics=cr3bp_metrics,
        high_fidelity=high_fidelity,
        nominal_terminal_relative_lvlh=nominal_terminal_lvlh_km,
        corridor_scan=corridor_scan,
        runtime_s=time.perf_counter() - started,
        design_ok=design_ok,
        nominal_ok=nominal_ok,
    )


def _markdown(result: MissionResult) -> str:
    """生成研究结果 Markdown。"""
    model = result.model
    design = result.design
    plan = result.plan
    cr3bp = result.cr3bp_metrics
    hf = result.high_fidelity
    hf_metrics = hf.metrics
    lines = ["# 拟 DRO 抵近观测任务模型与 CR3BP 标称开环（#961）", ""]
    lines.append(f"- 历元：{model.epoch} UTC，et0 = {result.et0:.3f} s")
    lines.append(
        f"- 目标：拟 DRO 成员，{result.seed.grid} 点，法向振幅 {result.seed.amplitude:.6g}，"
        f"周期 {result.period_tu:.9f} TU"
    )
    lines.append(
        f"- 力模型：EGM96 地球 {model.earth_degree} 阶，GRGM900C 月球 {model.moon_degree} 阶，"
        f"月球与地球固体潮，太阳、金星、木星，光压 {model.srp_area:g} m2、"
        f"{model.srp_mass:g} kg、Cr {model.srp_cr:g}，地月圆锥阴影"
    )
    lines.append(f"- 脚本总耗时：{result.runtime_s:.1f} s，其中全模型传播 {hf.elapsed_s:.1f} s")
    lines.append("")
    lines.append("## 任务模型")
    lines.append("")
    lines.append("| 项目 | 取值 | 说明 |")
    lines.append("| --- | --- | --- |")
    window_days = model.periods * result.period_tu * result.time_unit_s / 86400.0
    lines.append(f"| 观测窗口 | {model.periods:g} 个频闪周期 | 约 {window_days:.2f} d |")
    lines.append(
        f"| 接近段 | {model.approach_periods:g} 个周期 | "
        f"从目标当地径向 {model.approach_km:g} km 出发，初始相对速度为零 |"
    )
    lines.append(
        f"| 绕飞段 | {model.flyaround_periods:g} 个周期 | "
        f"面内最大 {model.inplane_km:g} km，法向最大 {model.normal_km:g} km |"
    )
    lines.append(
        f"| 撤离段 | {model.departure_periods:g} 个周期 | "
        f"到目标当地径向 {model.departure_km:g} km 停泊 |"
    )
    lines.append(f"| 禁入球 | {model.keep_out_km:g} km | 相对距离小于该值记为违约 |")
    lines.append(
        f"| 设计最小距离 | {model.minimum_distance_km:g} km | "
        f"禁入球半径的 {model.keep_out_margin:g} 倍 |"
    )
    lines.append(
        f"| 观测走廊 | {model.corridor_deg:g} 度 | 视线与目标当地径向夹角，扫描 "
        + "、".join(f"{value:g}" for value in model.corridor_scan_deg)
        + " 度 |"
    )
    lines.append(f"| 采样密度 | 每周期 {model.sample_points_per_period} 点 | 指标按采样比例统计 |")
    lines.append("")
    lines.append("## 绕飞设计")
    lines.append("")
    lines.append("| 项目 | 取值 |")
    lines.append("| --- | --- |")
    lines.append(
        "| 复模态每周期转角 | "
        + "、".join(f"{angle:.6f}" for angle in design.pair_angles_deg)
        + " 度 |"
    )
    lines.append(f"| 面内模态转角 | {math.degrees(design.inplane_pair.alpha):.6f} 度 |")
    lines.append(f"| 法向模态转角 | {math.degrees(design.normal_pair.alpha):.6f} 度 |")
    lines.append(f"| 面内模态相位 | {design.phase_in:.6f} rad |")
    lines.append(f"| 法向模态相位 | {design.phase_out:.6f} rad |")
    lines.append(f"| 面内模态振幅 | {design.amplitude_in:.6e} DU |")
    lines.append(f"| 法向模态振幅 | {design.amplitude_out:.6e} DU |")
    lines.append(f"| 最大面内距离 | {design.max_inplane_km:.6f} km |")
    lines.append(f"| 最大法向距离 | {design.max_normal_km:.6f} km |")
    lines.append(f"| 线性绕飞最大距离 | {design.window_max_distance_km:.6f} km |")
    lines.append(f"| 线性绕飞最小距离 | {design.min_distance_km:.6f} km |")
    lines.append(
        f"| 入点 LVLH 位置 | [{design.entry_lvlh_km[0]:.6f}, {design.entry_lvlh_km[1]:.6f}, "
        f"{design.entry_lvlh_km[2]:.6f}] km |"
    )
    lines.append(
        f"| 出点 LVLH 位置 | [{design.exit_lvlh_km[0]:.6f}, {design.exit_lvlh_km[1]:.6f}, "
        f"{design.exit_lvlh_km[2]:.6f}] km |"
    )
    lines.append(
        f"| 最大最小距离对照 | {design.scan_min_distance_km:.6f} km，"
        f"基准走廊可见比例 {design.scan_visibility:.4f} |"
    )
    lines.append("")
    lines.append(
        "| 走廊半角 度 | 绕飞设计径向 | 标称全程径向 | 标称全程反太阳 | "
        "高保真全程径向 | 高保真全程反太阳 |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- |")
    for half in model.corridor_scan_deg:
        lines.append(
            f"| {half:g} | {design.visibility[float(half)]:.4f} | "
            f"{cr3bp.visibility_radial[float(half)]:.4f} | "
            f"{cr3bp.visibility_antisun.get(float(half), math.nan):.4f} | "
            f"{hf_metrics.visibility_radial[float(half)]:.4f} | "
            f"{hf_metrics.visibility_antisun.get(float(half), math.nan):.4f} |"
        )
    lines.append("")
    lines.append("## 脉冲计划")
    lines.append("")
    lines.append("| 序号 | 时刻 TU | 阶段 | 速度增量 m/s |")
    lines.append("| --- | --- | --- | --- |")
    phases = ("接近出发", "绕飞入点", "绕飞出点", "撤离到达")
    for index, (t, dv) in enumerate(zip(plan.times, plan.phase_dv_m_s, strict=True)):
        lines.append(f"| {index + 1} | {t:.6f} | {phases[index]} | {dv:.6f} |")
    lines.append(f"| 合计 |  |  | {plan.total_dv_m_s:.6f} |")
    lines.append("")
    lines.append("## CR3BP 标称与高保真开环")
    lines.append("")
    lines.append("| 指标 | CR3BP 标称 | 高保真开环 | 偏差 |")
    lines.append("| --- | --- | --- | --- |")
    nominal_position = float(np.linalg.norm(result.nominal_terminal_relative_lvlh[:3]))
    nominal_velocity = float(np.linalg.norm(result.nominal_terminal_relative_lvlh[3:])) * 1000.0
    hf_position = float(np.linalg.norm(hf_metrics.terminal_relative_lvlh[:3]))
    hf_velocity = float(np.linalg.norm(hf_metrics.terminal_relative_lvlh[3:])) * 1000.0
    lines.append(
        f"| 终端相对位置 km | {nominal_position:.6f} | {hf_position:.6f} | "
        f"{hf.terminal_relative_error_position_km:.6f} |"
    )
    lines.append(
        f"| 终端相对速度 m/s | {nominal_velocity:.6f} | {hf_velocity:.6f} | "
        f"{hf.terminal_relative_error_velocity_m_s:.6f} |"
    )
    lines.append(
        f"| 全程最小距离 km | {cr3bp.min_distance_km:.6f} | {hf_metrics.min_distance_km:.6f} | "
        f"{hf_metrics.min_distance_km - cr3bp.min_distance_km:+.6f} |"
    )
    lines.append(
        f"| 绕飞段最大距离 km | {cr3bp.flyaround_max_distance_km:.6f} | "
        f"{hf_metrics.flyaround_max_distance_km:.6f} | "
        f"{hf_metrics.flyaround_max_distance_km - cr3bp.flyaround_max_distance_km:+.6f} |"
    )
    lines.append(
        f"| 禁入球阈值比 | {cr3bp.keep_out_violation_fraction:.6f} | "
        f"{hf_metrics.keep_out_violation_fraction:.6f} | "
        f"{hf_metrics.keep_out_violation_fraction - cr3bp.keep_out_violation_fraction:+.6f} |"
    )
    lines.append(
        f"| 终端目标绝对漂移 km | 0 | {hf.terminal_target_drift_km:.6f} | "
        f"{hf.terminal_target_drift_km:.6f} |"
    )
    lines.append("")
    lines.append(
        f"终端相对状态在 CR3BP 标称目标的月心 LVLH 系下比较。偏差向量为 "
        f"[{hf.terminal_relative_error_lvlh[0]:.6f}, "
        f"{hf.terminal_relative_error_lvlh[1]:.6f}, "
        f"{hf.terminal_relative_error_lvlh[2]:.6f}] km 与 "
        f"[{hf.terminal_relative_error_lvlh[3] * 1000.0:.6f}, "
        f"{hf.terminal_relative_error_lvlh[4] * 1000.0:.6f}, "
        f"{hf.terminal_relative_error_lvlh[5] * 1000.0:.6f}] m/s。"
    )
    lines.append("")
    lines.append("## 判定")
    lines.append("")
    lines.append("| 判据 | 阈值 | 线性设计 | CR3BP 复飞 |")
    lines.append("| --- | --- | --- | --- |")
    inplane_limit_km = model.inplane_km * (1.0 + FLYAROUND_ENVELOPE_REL_TOL)
    normal_limit_km = model.normal_km * (1.0 + FLYAROUND_ENVELOPE_REL_TOL)
    lines.append(
        f"| 绕飞最大面内距离 km | 不超过 {inplane_limit_km:.3f} | "
        f"{design.max_inplane_km:.6f} | {cr3bp.flyaround_max_inplane_km:.6f} |"
    )
    lines.append(
        f"| 绕飞最大法向距离 km | 不超过 {normal_limit_km:.3f} | "
        f"{design.max_normal_km:.6f} | {cr3bp.flyaround_max_normal_km:.6f} |"
    )
    lines.append(
        f"| 绕飞最小距离 km | 不小于 {model.minimum_distance_km:.3f} | "
        f"{design.min_distance_km:.6f} | {cr3bp.flyaround_min_distance_km:.6f} |"
    )
    terminal_lvlh = np.asarray(cr3bp.terminal_relative_lvlh, dtype=float)
    terminal_transverse_km = float(np.linalg.norm(terminal_lvlh[1:3]))
    lines.append(
        f"| 终端径向距离 km | {model.departure_km:.3f} 加减 {TERMINAL_POSITION_TOL_KM:.3f} | "
        f"{model.departure_km:.6f} | {terminal_lvlh[0]:.6f} |"
    )
    lines.append(
        f"| 终端横向距离 km | 不超过 {TERMINAL_POSITION_TOL_KM:.3f} | 0 | "
        f"{terminal_transverse_km:.6f} |"
    )
    lines.append(
        f"| 终端速度 m/s | 不超过 {TERMINAL_VELOCITY_TOL_M_S:.3f} | 0 | "
        f"{cr3bp.terminal_velocity_m_s:.6f} |"
    )
    lines.append(f"| 禁入球阈值比 | 0 | 0 | {cr3bp.keep_out_violation_fraction:.6f} |")
    lines.append(
        f"| 结论 |  | {'达标' if result.design_ok else '未达标'} | "
        f"{'达标' if result.nominal_ok else '未达标'} |"
    )
    lines.append("")
    lines.append(
        "线性设计判据只看设计包络、设计最小距离与脉冲有限性。CR3BP 复飞判据"
        "使用实际复飞的面内与法向包络、最小距离、终端当地径向 50 km 停泊"
        "位置、终端横向偏差与终端速度。退出码使用 CR3BP 复飞判据。"
    )
    lines.append("")
    lines.append("## 判读")
    lines.append("")
    lines.append(
        "绕飞用目标轨迹自身的一周期单值矩阵构造。拟 DRO 目标不是周期轨道，"
        "但其单值矩阵的复模态在单位圆上，模态基在一个频闪周期上周期，"
        "模态相位每周期推进 alpha，漂移系数取零使线性模型内的绕飞有界。"
        "相位按基准走廊可见比例最高且最小距离不小于两倍禁入球半径选择，"
        "振幅按面内 1 km 与法向 0.4 km 求解。"
    )
    lines.append(
        "CR3BP 标称的全程最小距离与禁入球阈值比由绝对 CR3BP 复飞给出，"
        "高保真列由全模型开环传播给出。高保真开环不施加任何中途修正，"
        "脉冲按标称时刻与标称会合系速度增量施加。"
    )
    lines.append(
        "CR3BP 绝对复飞的绕飞段最大距离可能与线性设计包络不同，差异来自"
        "拟 DRO 目标不是周期轨道，一周期模态基在长弧上只是近似有界。"
        "高保真开环在十周期上失去观测几何时，高保真可见比例只作完整性报告，"
        "不代表任务维持了观测走廊。"
    )
    if not result.nominal_ok:
        lines.append("CR3BP 标称设计未满足包络或最小距离约束，结果原样列出。")
    lines.append("")
    return "\n".join(lines)


def _json_payload(result: MissionResult) -> dict[str, Any]:
    """组装可写入 JSON 的结果。"""
    design = result.design
    plan = result.plan
    hf = result.high_fidelity
    return {
        "config": asdict(result.model),
        "seed": {
            "section_synodic": result.seed.section_synodic.tolist(),
            "period_tu": result.seed.period_tu,
            "rotation_number": result.seed.rotation_number,
            "amplitude": result.seed.amplitude,
            "grid": result.seed.grid,
        },
        "et0": result.et0,
        "period_tu": result.period_tu,
        "time_unit_s": result.time_unit_s,
        "characteristic_length_km": result.characteristic_length_km,
        "design": {
            "phase_in": design.phase_in,
            "phase_out": design.phase_out,
            "amplitude_in": design.amplitude_in,
            "amplitude_out": design.amplitude_out,
            "pair_angles_deg": list(design.pair_angles_deg),
            "inplane_alpha_deg": math.degrees(design.inplane_pair.alpha),
            "normal_alpha_deg": math.degrees(design.normal_pair.alpha),
            "entry_state_synodic": design.entry_state_synodic.tolist(),
            "exit_state_synodic": design.exit_state_synodic.tolist(),
            "entry_lvlh_km": design.entry_lvlh_km.tolist(),
            "exit_lvlh_km": design.exit_lvlh_km.tolist(),
            "max_inplane_km": design.max_inplane_km,
            "max_normal_km": design.max_normal_km,
            "window_max_distance_km": design.window_max_distance_km,
            "min_distance_km": design.min_distance_km,
            "visibility": {str(key): value for key, value in design.visibility.items()},
            "scan_min_distance_km": design.scan_min_distance_km,
            "scan_visibility": design.scan_visibility,
        },
        "plan": {
            "times_tu": plan.times.tolist(),
            "dvs_synodic": plan.dvs_synodic.tolist(),
            "phase_dv_m_s": plan.phase_dv_m_s.tolist(),
            "total_dv_m_s": plan.total_dv_m_s,
            "nominal_terminal_relative_synodic": plan.nominal_terminal_relative_synodic.tolist(),
        },
        "cr3bp_metrics": _metrics_payload(result.cr3bp_metrics),
        "nominal_terminal_relative_lvlh": result.nominal_terminal_relative_lvlh.tolist(),
        "high_fidelity": {
            "metrics": _metrics_payload(hf.metrics),
            "terminal_target_drift_km": hf.terminal_target_drift_km,
            "terminal_relative_error_position_km": hf.terminal_relative_error_position_km,
            "terminal_relative_error_velocity_m_s": hf.terminal_relative_error_velocity_m_s,
            "terminal_relative_error_lvlh": hf.terminal_relative_error_lvlh.tolist(),
            "segment_end_ets": hf.segment_end_ets.tolist(),
            "elapsed_s": hf.elapsed_s,
        },
        "corridor_scan": list(result.corridor_scan),
        "runtime_s": result.runtime_s,
        "design_ok": result.design_ok,
        "nominal_ok": result.nominal_ok,
    }


def _metrics_payload(metrics: RelativeMetrics) -> dict[str, Any]:
    """把相对指标转成 JSON 可序列化字典。"""
    return {
        "min_distance_km": metrics.min_distance_km,
        "keep_out_violation_fraction": metrics.keep_out_violation_fraction,
        "visibility_radial": {str(key): value for key, value in metrics.visibility_radial.items()},
        "visibility_antisun": {
            str(key): value for key, value in metrics.visibility_antisun.items()
        },
        "flyaround_min_distance_km": metrics.flyaround_min_distance_km,
        "flyaround_max_distance_km": metrics.flyaround_max_distance_km,
        "flyaround_max_inplane_km": metrics.flyaround_max_inplane_km,
        "flyaround_max_normal_km": metrics.flyaround_max_normal_km,
        "flyaround_keep_out_violation_fraction": metrics.flyaround_keep_out_violation_fraction,
        "flyaround_visibility_radial": {
            str(key): value for key, value in metrics.flyaround_visibility_radial.items()
        },
        "terminal_relative_lvlh": metrics.terminal_relative_lvlh.tolist(),
        "terminal_distance_km": metrics.terminal_distance_km,
        "terminal_velocity_m_s": metrics.terminal_velocity_m_s,
    }


def _parse_angles(value: str) -> tuple[float, ...]:
    """解析逗号分隔的走廊半角。"""
    angles = tuple(float(item.strip()) for item in value.split(",") if item.strip())
    if not angles:
        raise ValueError("走廊扫描半角不能为空")
    return angles


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epoch", default=DEFAULT_EPOCH, help="起始历元 UTC")
    parser.add_argument("--output", default=None, help="Markdown 输出路径")
    parser.add_argument("--json", default=None, help="JSON 输出路径")
    parser.add_argument("--quick", action="store_true", help="用 2 个周期与低阶重力场做冒烟")
    parser.add_argument("--seed-json", default=None, help="读取种子状态的 JSON 路径")
    parser.add_argument("--periods", type=float, default=None, help="观测窗口周期数")
    parser.add_argument("--inplane-km", type=float, default=DEFAULT_INPLANE_KM)
    parser.add_argument("--normal-km", type=float, default=DEFAULT_NORMAL_KM)
    parser.add_argument("--keep-out-km", type=float, default=DEFAULT_KEEP_OUT_KM)
    parser.add_argument("--approach-km", type=float, default=DEFAULT_APPROACH_KM)
    parser.add_argument("--departure-km", type=float, default=DEFAULT_DEPARTURE_KM)
    parser.add_argument("--corridor-deg", type=float, default=DEFAULT_CORRIDOR_DEG)
    parser.add_argument(
        "--corridor-scan",
        default=",".join(str(value) for value in DEFAULT_CORRIDOR_SCAN_DEG),
        help="逗号分隔的走廊扫描半角",
    )
    parser.add_argument("--earth-degree", type=int, default=None)
    parser.add_argument("--moon-degree", type=int, default=None)
    parser.add_argument("--max-step", type=float, default=DEFAULT_MAX_STEP)
    args = parser.parse_args(argv)

    try:
        corridor_scan = _parse_angles(args.corridor_scan)
    except ValueError as error:
        parser.error(str(error))

    if args.quick:
        model = MissionModel(
            epoch=args.epoch,
            periods=QUICK_PERIODS if args.periods is None else args.periods,
            approach_periods=QUICK_APPROACH_PERIODS,
            departure_periods=QUICK_DEPARTURE_PERIODS,
            inplane_km=args.inplane_km,
            normal_km=args.normal_km,
            keep_out_km=args.keep_out_km,
            approach_km=args.approach_km,
            departure_km=args.departure_km,
            corridor_deg=args.corridor_deg,
            corridor_scan_deg=corridor_scan,
            earth_degree=QUICK_EARTH_DEGREE if args.earth_degree is None else args.earth_degree,
            moon_degree=QUICK_MOON_DEGREE if args.moon_degree is None else args.moon_degree,
            max_step=args.max_step,
            sample_points_per_period=QUICK_SAMPLE_POINTS_PER_PERIOD,
            modal_grid_points=QUICK_MODAL_GRID_POINTS,
            phase_scan_points=QUICK_PHASE_SCAN_POINTS,
        )
        seed = (
            build_quasi_dro_seed(grid=QUICK_GRID, amplitude=QUICK_AMPLITUDE)
            if args.seed_json is None
            else _load_seed(args.seed_json)
        )
    else:
        model = MissionModel(
            epoch=args.epoch,
            periods=DEFAULT_PERIODS if args.periods is None else args.periods,
            inplane_km=args.inplane_km,
            normal_km=args.normal_km,
            keep_out_km=args.keep_out_km,
            approach_km=args.approach_km,
            departure_km=args.departure_km,
            corridor_deg=args.corridor_deg,
            corridor_scan_deg=corridor_scan,
            earth_degree=DEFAULT_EARTH_DEGREE if args.earth_degree is None else args.earth_degree,
            moon_degree=DEFAULT_MOON_DEGREE if args.moon_degree is None else args.moon_degree,
            max_step=args.max_step,
        )
        seed = _load_seed(args.seed_json)
    try:
        model.validate()
    except ValueError as error:
        parser.error(str(error))

    spice = SPICEManager()
    load_design_kernels(spice)
    result = run_mission(model, seed, spice)
    text = _markdown(result)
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
            json.dumps(_json_payload(result), ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8",
        )
        print(f"写入 {json_path}")
    return 0 if result.nominal_ok else 1


if __name__ == "__main__":
    sys.exit(main())
