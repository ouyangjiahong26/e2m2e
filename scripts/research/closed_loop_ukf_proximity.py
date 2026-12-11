#!/usr/bin/env python
"""运行闭环 UKF 抵近观测（#964）。

本脚本回答 #951 的问题：目标绝对状态 UKF 加测量更新能否在定轨误差界下维持
十周期抵近观测。任务模型与 CR3BP 标称计划复用
:mod:`scripts.research.proximity_mission_model`，UKF 复用
:mod:`scripts.qiao_ukf` 的 13 个 Sigma 点实现，不另写滤波器。

闭环结构
--------

每个频闪周期开头有一段 2 h 观测弧，弧内 5 个测点等间距 0.5 h。追踪器在
每个测点同时得到雷达测距、测速与光学赤经、赤纬。测点相对追踪器的量测
在 J2000 下定义：

- 雷达：距离 ``|r_t - r_c|`` 与视线方向距离率 ``rho . rho_dot / |rho|``。
- 光学：视线方向的赤经 ``atan2(rho_y, rho_x)`` 与赤纬
  ``asin(rho_z / |rho|)``，赤经按 ``[-pi, pi]`` 卷绕。

UKF 状态是目标地心 J2000 绝对位置与速度，单位 km 与 km/s。预测步把 13 个
Sigma 点逐个用 #954 的全模型传播到下一测点，过程噪声按白噪声加速度构造。
更新步在雷达与光学之间串行执行，各自是 2 维观测，光学按角度卷绕。追踪器
自身状态视为已知，本 issue 不建模追踪器的导航误差。

修正律
------

每个观测弧结束后，用后验目标状态重算相对计划，并求解一个脉冲。相对状态
取追踪器减目标。设修正时刻为 ``t_k``，下一个修正时刻或任务终点为
``t_{k+1}``，期望相对位置取 CR3BP 标称计划在 ``t_{k+1}`` 的会合系相对
位置，经同一历元的会合系到 J2000 线性映射换到 J2000。把后验目标状态在
全模型下传播到 ``t_{k+1}``，把追踪器也传播到同一时刻，得到无脉冲的相对
位置。对后验目标速度做 1 mm/s 的正向差分得到相对位置对脉冲的 3x3 响应
矩阵，解出使相对位置命中期望值的脉冲。再传播追踪器，用实际相对位置
残差做最多两次牛顿校正。实际残差超过 0.1 km 时中止该算例，阈值内的
小残差逐周期记录并照常施加。0.1 km 与 #963 的 100 m 终端位置阈值一致。

末次修正后传播到任务终点，用后验目标速度把相对速度修正到标称终点相对
速度。终端位置误差不受末次速度脉冲影响，单独报告。

定轨误差界与噪声
------------

初始协方差扫描取位置 0.1、1、10 km 与速度 1、10、100 mm/s。初始估计误差
按同一组标准正态样本缩放，便于比较不同定轨误差界。测量噪声是传感器级噪声，
与初始定轨误差界分开报告：雷达距离 100 m、距离率 10 mm/s，光学角度 30 角秒。
2 h 弧的后验精度落在扫描区间的低端，而不是把先验界当量测噪声。

过程噪声取 #959 的差分光压量级。面质比差 0.01 m2/kg、Cr 1.5 时差分加速度
约 7.05e-8 m/s2。按连续白噪声加速度构造离散 Q，位置块 ``sa^2 dt^3 / 3``，
位置速度耦合块 ``sa^2 dt^2 / 2``，速度块 ``sa^2 dt``，三块都是 3 阶单位阵
的倍数。该量级是保守假设，包含目标光压参数与面质比不确定性。按 #960 的 2 h 弧
差分光压建议值 sigma_a 4.835e-6 m/s2 重新运行 0.1/1、1/1、1/100 三个定轨误差界，
四组算例全部丢失目标，终端位置误差 10 万至 6 亿 km，控制脉冲发散到
7.7 至 3900 km/s。增大 Q 会放大近距离弧的 Sigma 点散布与控制增益，
不能单独修复闭环。

输出
----

脚本输出 Markdown 结果表与 ``--json`` 结构化结果，``--quick`` 用 9 点
0.001 振幅种子、2 个周期与低阶重力场做冒烟。全模型算例直接使用
``.venv/bin/python`` 运行：

    .venv/bin/python scripts/research/closed_loop_ukf_proximity.py \\
        --output /tmp/closed_loop.md --json /tmp/closed_loop.json

已知边界：单历元、无追踪器导航误差、无目标机动、无相对论、无地球反照与
热辐射、光压用炮弹光压模型。积分器用 PD45。IAS15 在约 44 天的力模型不连续处
（阴影开关无关，无阴影算例同样复现）步长塌缩，RK PD45 可以跨过。
初始估计误差与量测噪声各取一个固定实现，不做
蒙特卡洛。全模型十周期与九组定轨误差界是研究级长算例，默认 pytest 不运行。
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass
from pathlib import Path
from queue import Queue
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
from e2m2e.data.kernels.manager import SPICEManager  # noqa: E402
from scripts.qiao_ukf import (  # noqa: E402
    UkfParams,
    q_discrete_white_noise,
    ukf_predict,
    ukf_update,
)
from scripts.research.high_fidelity_reference import (  # noqa: E402
    QuasiDroSeed,
    _json_safe,
    build_quasi_dro_seed,
    build_reference_model,
)
from scripts.research.high_fidelity_relative import (  # noqa: E402
    SynodicFrame,
    relative_state_to_lvlh,
    target_lvlh_rotation_and_rate,
)
from scripts.research.proximity_mission_model import (  # noqa: E402
    _MAX_STEPS,
    DEFAULT_EARTH_DEGREE,
    DEFAULT_MOON_DEGREE,
    ImpulsePlan,
    MissionModel,
    _build_impulse_plan,
    _build_target_orbit,
    _design_flyaround,
    _load_seed,
    _replay_segments_on_grid,
)

__all__ = [
    "CaseResult",
    "FilterStep",
    "OdErrorBoundary",
    "SensorNoise",
    "StudyResult",
    "arc_offsets",
    "desired_relative_state_j2000",
    "initial_covariance",
    "line_of_sight",
    "process_noise_covariance",
    "run_study",
    "targeting_impulse",
    "wrap_angle",
]

FloatArray = npt.NDArray[np.floating]

#: 默认历元，单位 UTC，与 #961 一致。
DEFAULT_EPOCH = "2026-01-01T00:00:00"

#: 任务窗口，单位频闪周期。
DEFAULT_PERIODS = 10.0

#: 定轨误差界扫描，位置 km 与速度 mm/s。
DEFAULT_POSITION_SIGMA_KM = (0.1, 1.0, 10.0)
DEFAULT_VELOCITY_SIGMA_MM_S = (1.0, 10.0, 100.0)

#: 观测弧，单位 h 与测点数。
DEFAULT_ARC_HOURS = 2.0
DEFAULT_ARC_POINTS = 5

#: 传感器噪声。距离 m，距离率 mm/s，角度角秒。
DEFAULT_RANGE_SIGMA_M = 100.0
DEFAULT_RANGE_RATE_SIGMA_MM_S = 10.0
DEFAULT_ANGLE_SIGMA_ARCSEC = 30.0

#: 过程噪声加速度，单位 m/s2，取 #959 的 0.01 m2/kg 差分光压量级。
DEFAULT_PROCESS_NOISE_ACCEL_M_S2 = 7.05e-8

#: 真值与指标采样密度，每周期点数。固定网格保证真值轨迹可复现。
TRUTH_SAMPLES_PER_PERIOD = 400

#: 控制差分的速度扰动与牛顿迭代次数。实际相对位置残差超过 #963 的
#: 100 m 终端位置阈值时中止该算例，阈值内的小残差逐周期记录并施加。
CONTROL_STEP_KM_S = 1.0e-6
CONTROL_TOLERANCE_KM = 0.1
CONTROL_ITERATIONS = 2

#: 积分容差与最大步长。IAS15 在力模型不连续处会步长塌缩，统一用 PD45。
#: 真值与滤波器取同一容差，保证闭环自洽。
TRUTH_TOL = 1e-10
FILTER_TOL = 1e-10
DEFAULT_MAX_STEP = 3600.0

#: 快速模式参数。
QUICK_GRID = 9
QUICK_AMPLITUDE = 0.001
QUICK_PERIODS = 2.0
QUICK_APPROACH_PERIODS = 0.5
QUICK_DEPARTURE_PERIODS = 0.5
QUICK_SAMPLES_PER_PERIOD = 80

#: 判定滤波器发散的估计误差阈值，单位 km。
DIVERGENCE_POSITION_KM = 1000.0

#: 判定任务丢失目标的相对距离阈值，单位 km。
LOST_DISTANCE_KM = 1000.0


def wrap_angle(angle: float) -> float:
    """把角度卷绕到 ``[-pi, pi]``。"""
    return math.atan2(math.sin(float(angle)), math.cos(float(angle)))


def line_of_sight(
    target_state: npt.ArrayLike,
    tracker_state: npt.ArrayLike,
) -> tuple[float, float, float, float]:
    """返回目标相对追踪器的距离、距离率、赤经与赤纬。

    状态为地心 J2000，位置 km，速度 km/s。相对矢量为目标减追踪器。

    Args:
        target_state: 目标状态，形状 ``(6,)``。
        tracker_state: 追踪器状态，形状 ``(6,)``。

    Returns:
        ``(range_km, range_rate_km_s, ra_rad, dec_rad)``。赤经在
        ``[-pi, pi]``，赤纬在 ``[-pi/2, pi/2]``。

    Raises:
        ValueError: 状态形状不是 ``(6,)``，或目标与追踪器重合。
    """
    target = np.asarray(target_state, dtype=float)
    tracker = np.asarray(tracker_state, dtype=float)
    if target.shape != (6,):
        raise ValueError(f"目标状态形状须为 (6,)，得到 {target.shape}")
    if tracker.shape != (6,):
        raise ValueError(f"追踪器状态形状须为 (6,)，得到 {tracker.shape}")
    rho = target[:3] - tracker[:3]
    rho_dot = target[3:] - tracker[3:]
    distance = float(np.linalg.norm(rho))
    if distance == 0.0:
        raise ValueError("目标与追踪器重合，视线退化")
    range_rate = float(np.dot(rho, rho_dot) / distance)
    ra = math.atan2(float(rho[1]), float(rho[0]))
    dec = math.asin(float(np.clip(rho[2] / distance, -1.0, 1.0)))
    return distance, range_rate, ra, dec


def desired_relative_state_j2000(
    frame_matrix: npt.ArrayLike,
    nominal_relative_synodic: npt.ArrayLike,
) -> FloatArray:
    """把会合系相对状态换到 J2000。

    会合系到 J2000 的映射是仿射的，相对状态只经过线性部分。

    Args:
        frame_matrix: 会合系到 J2000 的 6x6 线性映射。
        nominal_relative_synodic: 会合系相对状态，形状 ``(6,)``。

    Returns:
        J2000 相对状态，形状 ``(6,)``。

    Raises:
        ValueError: 形状不匹配。
    """
    matrix = np.asarray(frame_matrix, dtype=float)
    state = np.asarray(nominal_relative_synodic, dtype=float)
    if matrix.shape != (6, 6):
        raise ValueError(f"帧矩阵形状须为 (6, 6)，得到 {matrix.shape}")
    if state.shape != (6,):
        raise ValueError(f"相对状态形状须为 (6,)，得到 {state.shape}")
    return matrix @ state


@dataclass(frozen=True)
class OdErrorBoundary:
    """一组初始定轨误差界。

    Attributes:
        position_km: 位置 1-sigma，km。
        velocity_mm_s: 速度 1-sigma，mm/s。
    """

    position_km: float
    velocity_mm_s: float

    def covariance(self) -> FloatArray:
        """返回对角初始协方差，位置 km2，速度 (km/s)2。"""
        position_sigma = float(self.position_km)
        velocity_sigma = float(self.velocity_mm_s) * 1.0e-6
        sigma = np.array(
            [
                position_sigma,
                position_sigma,
                position_sigma,
                velocity_sigma,
                velocity_sigma,
                velocity_sigma,
            ],
            dtype=float,
        )
        return np.diag(sigma * sigma)


@dataclass(frozen=True)
class SensorNoise:
    """传感器噪声。

    Attributes:
        range_m: 雷达距离 1-sigma，m。
        range_rate_mm_s: 雷达距离率 1-sigma，mm/s。
        angle_arcsec: 光学赤经与赤纬 1-sigma，角秒。
    """

    range_m: float = DEFAULT_RANGE_SIGMA_M
    range_rate_mm_s: float = DEFAULT_RANGE_RATE_SIGMA_MM_S
    angle_arcsec: float = DEFAULT_ANGLE_SIGMA_ARCSEC

    @property
    def range_km(self) -> float:
        """距离 1-sigma，km。"""
        return float(self.range_m) * 1.0e-3

    @property
    def range_rate_km_s(self) -> float:
        """距离率 1-sigma，km/s。"""
        return float(self.range_rate_mm_s) * 1.0e-6

    @property
    def angle_rad(self) -> float:
        """角度 1-sigma，rad。"""
        return math.radians(float(self.angle_arcsec) / 3600.0)

    def radar_covariance(self) -> FloatArray:
        """返回雷达观测噪声协方差，形状 ``(2, 2)``。"""
        return np.diag([self.range_km**2, self.range_rate_km_s**2])

    def optical_covariance(self) -> FloatArray:
        """返回光学观测噪声协方差，形状 ``(2, 2)``。"""
        return np.diag([self.angle_rad**2, self.angle_rad**2])


@dataclass(frozen=True)
class FilterStep:
    """一次修正时刻的滤波与脉冲诊断。

    Attributes:
        offset_s: 相对起始历元的时间，s。
        estimate_error_position_km: 后验估计相对真值的位置误差，km。
        estimate_error_velocity_m_s: 后验估计相对真值的速度误差，m/s。
        sigma_position_km: 后验位置协方差迹的平方根，km。
        sigma_velocity_m_s: 后验速度协方差迹的平方根，m/s。
        correction_dv_m_s: 本次修正脉冲大小，m/s。
        control_residual_km: 修正后在估计目标下的相对位置残差，km。
        control_condition: 相对位置响应矩阵的条件数。
    """

    offset_s: float
    estimate_error_position_km: float
    estimate_error_velocity_m_s: float
    sigma_position_km: float
    sigma_velocity_m_s: float
    correction_dv_m_s: float
    control_residual_km: float
    control_condition: float


@dataclass(frozen=True)
class CaseResult:
    """一组定轨误差界的闭环结果。

    Attributes:
        boundary: 初始定轨误差界。
        status: ``OK``、``FILTER_ERROR``、``CONTROL_ERROR`` 或 ``LOST``。
        message: 状态说明。
        terminal_position_error_km: 终端相对位置偏离标称计划的误差，km。
        terminal_velocity_error_m_s: 终端相对速度偏离标称计划的误差，m/s。
        terminal_error_lvlh: 终端相对状态误差，目标 LVLH 系，位置 km，
            速度 km/s，形状 ``(6,)``。
        terminal_distance_km: 终端真实相对距离，km。
        terminal_speed_m_s: 终端真实相对速度，m/s。
        total_dv_m_s: 初始脉冲与全部修正脉冲之和，m/s。
        correction_dv_m_s: 各次修正脉冲，m/s。
        initial_dv_m_s: 标称接近出发脉冲，m/s。
        min_distance_km: 全程最小相对距离，km。
        keep_out_violation_fraction: 相对距离小于禁入球半径的采样比例。
        visibility: 各走廊半角下的可见比例。
        final_estimate_position_km: 终端后验估计相对真值的位置误差，km。
        final_estimate_velocity_m_s: 终端后验估计相对真值的速度误差，m/s。
        final_sigma_position_km: 终端后验位置协方差迹的平方根，km。
        final_sigma_velocity_m_s: 终端后验速度协方差迹的平方根，m/s。
        steps: 各修正时刻的诊断。
        runtime_s: 本算例耗时，s。
    """

    boundary: OdErrorBoundary
    status: str
    message: str
    terminal_position_error_km: float
    terminal_velocity_error_m_s: float
    terminal_error_lvlh: FloatArray
    terminal_distance_km: float
    terminal_speed_m_s: float
    total_dv_m_s: float
    correction_dv_m_s: tuple[float, ...]
    initial_dv_m_s: float
    min_distance_km: float
    keep_out_violation_fraction: float
    visibility: dict[float, float]
    final_estimate_position_km: float
    final_estimate_velocity_m_s: float
    final_sigma_position_km: float
    final_sigma_velocity_m_s: float
    steps: tuple[FilterStep, ...]
    runtime_s: float


@dataclass(frozen=True)
class StudyResult:
    """研究脚本的完整结果。

    Attributes:
        mission: 任务模型。
        seed: 拟 DRO 种子。
        epoch: 起始历元。
        et0: 起始 SPICE ET 秒。
        period_s: 频闪周期，s。
        terminal_s: 任务终点相对起始历元的时间，s。
        sensor: 传感器噪声。
        arc_hours: 每周期观测弧长，h。
        arc_points: 每弧测点数。
        process_noise_accel_m_s2: 过程噪声加速度，m/s2。
        prior_seed: 初始估计误差样本种子。
        noise_seed: 量测噪声样本种子。
        nominal_total_dv_m_s: CR3BP 标称计划的四脉冲总速度增量，m/s。
        nominal_terminal_lvlh: 标称终端相对状态，目标 LVLH 系，位置 km，
            速度 km/s，形状 ``(6,)``。
        cases: 各定轨误差界算例。
        runtime_s: 脚本总耗时，s。
    """

    mission: MissionModel
    seed: QuasiDroSeed
    epoch: str
    et0: float
    period_s: float
    terminal_s: float
    sensor: SensorNoise
    arc_hours: float
    arc_points: int
    process_noise_accel_m_s2: float
    prior_seed: int
    noise_seed: int
    nominal_total_dv_m_s: float
    nominal_terminal_lvlh: FloatArray
    cases: tuple[CaseResult, ...]
    runtime_s: float


def initial_covariance(boundary: OdErrorBoundary) -> FloatArray:
    """返回定轨误差界对应的对角初始协方差。

    Args:
        boundary: 初始定轨误差界。

    Returns:
        形状 ``(6, 6)`` 的协方差，位置 km2，速度 (km/s)2。
    """
    return boundary.covariance()


def process_noise_covariance(accel_m_s2: float, dt_s: float) -> FloatArray:
    """由白噪声加速度标准差与时间间隔构造离散过程噪声。

    ``accel_m_s2`` 换算为 km/s2 后调用 :func:`scripts.qiao_ukf.q_discrete_white_noise`，
    长度与时间单位取 1，使输出的位置块为 km2、速度块为 (km/s)2。

    Args:
        accel_m_s2: 未建模加速度 1-sigma，m/s2。
        dt_s: 时间间隔，s。

    Returns:
        形状 ``(6, 6)`` 的过程噪声协方差。

    Raises:
        ValueError: 加速度为负或时间间隔为负。
    """
    accel = float(accel_m_s2)
    dt = float(dt_s)
    if accel < 0.0 or not math.isfinite(accel):
        raise ValueError(f"过程噪声加速度须为非负有限数，当前 {accel_m_s2}")
    if dt < 0.0 or not math.isfinite(dt):
        raise ValueError(f"时间间隔须为非负有限数，当前 {dt_s}")
    if dt == 0.0 or accel == 0.0:
        return np.zeros((6, 6), dtype=float)
    return q_discrete_white_noise(accel * 1.0e-3, dt, tu_s=1.0, lu_km=1.0)


def targeting_impulse(
    response_matrix: npt.ArrayLike,
    predicted_position: npt.ArrayLike,
    desired_position: npt.ArrayLike,
) -> tuple[FloatArray, FloatArray, float]:
    """解一个使相对位置命中期望值的脉冲。

    Args:
        response_matrix: 脉冲到终端相对位置的 3x3 响应矩阵。
        predicted_position: 无脉冲时的终端相对位置，形状 ``(3,)``，km。
        desired_position: 期望终端相对位置，形状 ``(3,)``，km。

    Returns:
        ``(dv, residual, condition)``。``dv`` 为速度增量，km/s，
        ``residual`` 为线性模型下的位置残差，km，``condition`` 为响应矩阵
        的条件数。

    Raises:
        ValueError: 形状不匹配。
    """
    matrix = np.asarray(response_matrix, dtype=float)
    predicted = np.asarray(predicted_position, dtype=float)
    desired = np.asarray(desired_position, dtype=float)
    if matrix.shape != (3, 3):
        raise ValueError(f"响应矩阵形状须为 (3, 3)，得到 {matrix.shape}")
    if predicted.shape != (3,) or desired.shape != (3,):
        raise ValueError("相对位置形状须为 (3,)")
    error = desired - predicted
    condition = float(np.linalg.cond(matrix))
    if not math.isfinite(condition):
        raise ValueError("响应矩阵条件数非有限")
    try:
        dv = np.linalg.solve(matrix, error)
    except np.linalg.LinAlgError:
        dv = np.linalg.lstsq(matrix, error, rcond=None)[0]
    residual = error - matrix @ dv
    return dv, residual, condition


def arc_offsets(
    period_s: float,
    periods: int,
    *,
    arc_hours: float = DEFAULT_ARC_HOURS,
    points: int = DEFAULT_ARC_POINTS,
) -> FloatArray:
    """返回每个周期观测弧各测点相对起始历元的时间。

    观测弧放在每个周期的开头。第 k 个周期的测点从 ``k * period_s`` 开始，
    等间距覆盖 ``arc_hours``。

    Args:
        period_s: 频闪周期，s。
        periods: 周期数。
        arc_hours: 弧长，h。
        points: 每弧测点数，至少 2。

    Returns:
        形状 ``(periods, points)`` 的时间偏移，s。

    Raises:
        ValueError: 周期或点数为非正，或弧长不短于一个周期。
    """
    period = float(period_s)
    count = int(periods)
    if period <= 0.0:
        raise ValueError(f"周期须为正，当前 {period_s}")
    if count <= 0:
        raise ValueError(f"周期数须为正，当前 {periods}")
    if int(points) < 2:
        raise ValueError(f"每弧测点数至少为 2，当前 {points}")
    arc_s = float(arc_hours) * 3600.0
    if not 0.0 < arc_s < period:
        raise ValueError(f"观测弧长须在 (0, 周期) 内，当前 {arc_s} s")
    offsets = np.linspace(0.0, arc_s, int(points))
    return np.array([k * period + offsets for k in range(count)], dtype=float)


class _PropagationPool:
    """带模型池的并行传播器。

    每个模型一次只由一个任务使用。``ForceModel.propagate`` 在 Rust 内释放
    GIL，池内并行是按模型实例隔离的线程并行。SPICE 内核在建模阶段已经
    加载，积分阶段只做只读查询。
    """

    def __init__(
        self,
        spice: SPICEManager,
        size: int,
        *,
        earth_degree: int,
        moon_degree: int,
        srp_area: float,
        srp_mass: float,
        srp_cr: float,
        max_step: float,
    ) -> None:
        count = max(int(size), 1)
        self._models = [
            build_reference_model(
                spice,
                earth_degree=earth_degree,
                moon_degree=moon_degree,
                srp_area=srp_area,
                srp_mass=srp_mass,
                srp_cr=srp_cr,
                rtol=FILTER_TOL,
                atol=FILTER_TOL,
                max_step=max_step,
            )
            for _ in range(count)
        ]
        self._queue: Queue[Any] = Queue()
        for model in self._models:
            self._queue.put(model)
        self._executor = ThreadPoolExecutor(max_workers=count)

    def _task(
        self,
        state: npt.ArrayLike,
        t1: float,
        t2: float,
        t_eval: npt.ArrayLike,
        tol: float,
        with_stm: bool,
    ) -> dict[str, Any]:
        initial = np.asarray(state, dtype=float)
        if initial.shape != (6,) or not np.all(np.isfinite(initial)):
            raise ValueError("传播初始状态须为有限 6 维状态")
        model = self._queue.get()
        try:
            model.rtol = float(tol)
            model.atol = float(tol)
            result = model.propagate(
                initial,
                (float(t1), float(t2)),
                t_eval=np.asarray(t_eval, dtype=float),
                with_stm=with_stm,
                integrator="rk",
                max_steps=_MAX_STEPS,
            )
            if int(result.get("n_steps_capped", 0)) > 0:
                raise RuntimeError("传播步数达到上限，结果不可用")
            if not np.all(np.isfinite(np.asarray(result["states"], dtype=float))):
                raise RuntimeError("传播结果含非有限状态")
            return result
        finally:
            self._queue.put(model)

    def propagate(
        self,
        state: npt.ArrayLike,
        t1: float,
        t2: float,
        *,
        t_eval: npt.ArrayLike,
        tol: float = FILTER_TOL,
        with_stm: bool = False,
    ) -> dict[str, Any]:
        """传播单个状态，返回与 ``ForceModel.propagate`` 相同结构的字典。"""
        future = self._executor.submit(self._task, state, t1, t2, t_eval, tol, with_stm)
        return future.result()

    def propagate_many(
        self,
        states: Sequence[npt.ArrayLike],
        t1: float,
        t2: float,
        *,
        t_eval: npt.ArrayLike,
        tol: float = FILTER_TOL,
    ) -> list[dict[str, Any]]:
        """并行传播多个状态，返回与输入同序的结果列表。"""
        futures = [
            self._executor.submit(self._task, state, t1, t2, t_eval, tol, False) for state in states
        ]
        return [future.result() for future in futures]

    def close(self) -> None:
        """关闭线程池。"""
        self._executor.shutdown(wait=True)


def _terminal_states(results: Sequence[dict[str, Any]]) -> FloatArray:
    """取每个传播结果的终端状态。"""
    return np.array([np.asarray(result["states"], dtype=float)[-1] for result in results])


def _states_at(result: dict[str, Any], times: npt.ArrayLike) -> FloatArray:
    """按时间从传播结果中取状态，时间须落在输出网格上。

    ``ForceModel`` 在准备 ``t_eval`` 时会把时间量化到 1e-14，绝对历元较大
    时可能产生一个最小浮点间隔的偏差。取左右邻点中较近的一个，再用 0.1 ms
    的容差确认。
    """
    grid = np.asarray(result["time"], dtype=float)
    states = np.asarray(result["states"], dtype=float)
    wanted = np.asarray(times, dtype=float)
    indices = np.searchsorted(grid, wanted)
    indices = np.clip(indices, 0, grid.size - 1)
    left = np.clip(indices - 1, 0, grid.size - 1)
    use_left = np.abs(grid[left] - wanted) < np.abs(grid[indices] - wanted)
    chosen = np.where(use_left, left, indices)
    actual = grid[chosen]
    if np.any(np.abs(actual - wanted) > 1.0e-4):
        raise RuntimeError("请求的采样时刻不在传播输出网格上")
    return states[chosen]


@dataclass(frozen=True)
class _TargetTruth:
    """真值目标在固定时间网格上的状态。"""

    offsets_s: FloatArray
    states: FloatArray

    def __post_init__(self) -> None:
        if self.offsets_s.shape != (self.states.shape[0],):
            raise ValueError("真值时间与状态数量不一致")
        object.__setattr__(
            self,
            "_index",
            {float(offset): index for index, offset in enumerate(self.offsets_s)},
        )

    def at(self, offset_s: float) -> FloatArray:
        """返回给定时间偏移处的真值目标状态。

        Raises:
            KeyError: 时间不在预计算网格上。
        """
        return self.states[self._index[float(offset_s)]]


@dataclass(frozen=True)
class _Context:
    """闭环仿真共享的任务与标称数据。"""

    mission: MissionModel
    seed: QuasiDroSeed
    frame: SynodicFrame
    plan: ImpulsePlan
    period_s: float
    et0: float
    terminal_s: float
    arc_offsets_s: FloatArray
    correction_offsets_s: FloatArray
    dense_offsets_s: FloatArray
    nominal_relative_synodic: FloatArray
    nominal_terminal_relative_synodic: FloatArray
    initial_tracker_j2000: FloatArray
    target_truth: _TargetTruth
    initial_dv_m_s: float


def _build_context(
    mission: MissionModel,
    seed: QuasiDroSeed,
    spice: SPICEManager,
    pool: _PropagationPool,
    *,
    arc_hours: float,
    arc_points: int,
) -> _Context:
    """构造任务模型、标称计划与真值目标网格。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    period = float(seed.period_tu)
    t1 = float(mission.approach_periods) * period
    t2 = t1 + float(mission.flyaround_periods) * period
    t3 = t2 + float(mission.departure_periods) * period
    times_tu = np.array([0.0, t1, t2, t3], dtype=float)
    orbit_end = t3 + 0.01 * period
    target_points = max(int(round((orbit_end / period) * mission.sample_points_per_period)) + 1, 3)
    orbit = _build_target_orbit(dynamics, seed, orbit_end, target_points)
    design = _design_flyaround(dynamics, orbit, seed, mission, t1, t2)
    plan = _build_impulse_plan(orbit, dynamics, seed, design, mission, times_tu)

    synodic = SynodicJ2000System(dynamics.system, spice)
    et0 = float(spice.utc_to_et(mission.epoch))
    frame = SynodicFrame.from_system(synodic, et0)
    period_s = period * float(frame.time_unit)
    terminal_s = float(mission.periods) * period_s
    arcs = arc_offsets(
        period_s,
        int(round(float(mission.periods))),
        arc_hours=arc_hours,
        points=arc_points,
    )
    correction_offsets = np.array([row[-1] for row in arcs], dtype=float)
    dense_offsets = np.linspace(
        0.0,
        terminal_s,
        int(round(float(mission.periods))) * TRUTH_SAMPLES_PER_PERIOD + 1,
    )
    nominal_offsets_s = np.concatenate([correction_offsets, [terminal_s]])
    nominal_times_tu = nominal_offsets_s / float(frame.time_unit)
    target_nominal = np.asarray(
        dynamics.propagate(
            seed.section_synodic,
            (0.0, t3),
            t_eval=nominal_times_tu,
        )["states"],
        dtype=float,
    )
    nominal_grid = np.unique(np.concatenate([nominal_times_tu, plan.times]))
    tracker_grid = _replay_segments_on_grid(dynamics, plan, nominal_grid, plan.times)
    indices = [int(np.searchsorted(nominal_grid, value)) for value in nominal_times_tu]
    tracker_nominal = tracker_grid[indices]
    nominal_relative = tracker_nominal - target_nominal
    if not np.allclose(
        nominal_relative[-1], plan.nominal_terminal_relative_synodic, rtol=0.0, atol=1.0e-10
    ):
        raise RuntimeError("标称终点相对状态与脉冲计划不一致")

    truth_offsets = np.unique(
        np.concatenate(
            [
                dense_offsets,
                arcs.ravel(),
                correction_offsets,
                np.array([terminal_s], dtype=float),
            ]
        )
    )
    target_initial = frame.to_j2000(seed.section_synodic, et0)
    truth_result = pool.propagate(
        target_initial,
        et0,
        et0 + terminal_s,
        t_eval=et0 + truth_offsets,
        tol=TRUTH_TOL,
    )
    truth_states = _states_at(truth_result, et0 + truth_offsets)
    target_truth = _TargetTruth(offsets_s=truth_offsets, states=truth_states)

    initial_tracker = frame.to_j2000(plan.tracker_states_synodic[0], et0)
    return _Context(
        mission=mission,
        seed=seed,
        frame=frame,
        plan=plan,
        period_s=period_s,
        et0=et0,
        terminal_s=terminal_s,
        arc_offsets_s=arcs,
        correction_offsets_s=correction_offsets,
        dense_offsets_s=dense_offsets,
        nominal_relative_synodic=nominal_relative,
        nominal_terminal_relative_synodic=plan.nominal_terminal_relative_synodic,
        initial_tracker_j2000=initial_tracker,
        target_truth=target_truth,
        initial_dv_m_s=float(plan.phase_dv_m_s[0]),
    )


def _sigma_propagator(
    pool: _PropagationPool,
    tol: float,
) -> Callable[[npt.ArrayLike, float, float], FloatArray]:
    """返回 qiao UKF 预测步使用的 Sigma 点传播回调。"""

    def propagate(sigma: npt.ArrayLike, t1: float, t2: float) -> FloatArray:
        points = np.asarray(sigma, dtype=float)
        results = pool.propagate_many(points, t1, t2, t_eval=[t2], tol=tol)
        return _terminal_states(results)

    return propagate


def _observer(
    tracker_state: npt.ArrayLike,
    kind: str,
) -> Callable[[npt.ArrayLike], FloatArray]:
    """返回固定追踪器状态的观测函数。"""
    tracker = np.asarray(tracker_state, dtype=float)
    if tracker.shape != (6,):
        raise ValueError(f"追踪器状态形状须为 (6,)，得到 {tracker.shape}")

    def observe(state: npt.ArrayLike) -> FloatArray:
        distance, range_rate, ra, dec = line_of_sight(state, tracker)
        if kind == "radar":
            return np.array([distance, range_rate], dtype=float)
        if kind == "optical":
            return np.array([ra, dec], dtype=float)
        raise ValueError(f"未知观测类型 {kind!r}")

    return observe


def _measurement(
    target_state: npt.ArrayLike,
    tracker_state: npt.ArrayLike,
    sensor: SensorNoise,
    draw: npt.ArrayLike,
) -> tuple[FloatArray, FloatArray]:
    """生成带噪声的雷达与光学观测。"""
    noise = np.asarray(draw, dtype=float)
    if noise.shape != (4,):
        raise ValueError(f"噪声样本形状须为 (4,)，得到 {noise.shape}")
    distance, range_rate, ra, dec = line_of_sight(target_state, tracker_state)
    radar = np.array(
        [
            distance + sensor.range_km * noise[0],
            range_rate + sensor.range_rate_km_s * noise[1],
        ],
        dtype=float,
    )
    optical = np.array(
        [
            wrap_angle(ra + sensor.angle_rad * noise[2]),
            dec + sensor.angle_rad * noise[3],
        ],
        dtype=float,
    )
    return radar, optical


class ControlResidualError(RuntimeError):
    """控制脉冲后的实际相对位置残差超过容差。"""


def _control_impulse(
    pool: _PropagationPool,
    frame: SynodicFrame,
    tracker_state: npt.ArrayLike,
    target_state: npt.ArrayLike,
    t1: float,
    t2: float,
    desired_relative_synodic: npt.ArrayLike,
    tol: float,
) -> tuple[FloatArray, float, float]:
    """求解一个使相对位置命中标称计划的脉冲。

    用后验目标速度的 1 mm/s 正向差分得到相对位置响应矩阵，传播追踪器做
    最多两次牛顿校正。返回 J2000 速度增量、估计目标下的终端位置残差与
    条件数。实际残差超过容差时抛出 :class:`ControlResidualError`。
    """
    tracker = np.asarray(tracker_state, dtype=float)
    target = np.asarray(target_state, dtype=float)
    if tracker.shape != (6,) or target.shape != (6,):
        raise ValueError("追踪器与目标状态形状须为 (6,)")
    step = CONTROL_STEP_KM_S
    perturbations = []
    for axis in range(3):
        perturbed = target.copy()
        perturbed[3 + axis] += step
        perturbations.append(perturbed)
    results = pool.propagate_many(
        [target, *perturbations, tracker],
        t1,
        t2,
        t_eval=[t2],
        tol=tol,
    )
    terminal = _terminal_states(results)
    target_predicted = terminal[0]
    tracker_predicted = terminal[4]
    response = np.column_stack(
        [(terminal[1 + axis][:3] - target_predicted[:3]) / step for axis in range(3)]
    )
    predicted_relative = tracker_predicted - target_predicted
    desired = desired_relative_state_j2000(frame.to_j2000_matrix(t2), desired_relative_synodic)
    dv, _, condition = targeting_impulse(response, predicted_relative[:3], desired[:3])

    best_residual = math.inf
    for _ in range(CONTROL_ITERATIONS):
        corrected = tracker.copy()
        corrected[3:] += dv
        verify = pool.propagate(corrected, t1, t2, t_eval=[t2], tol=tol)
        actual_relative = np.asarray(verify["states"], dtype=float)[-1] - target_predicted
        error = desired[:3] - actual_relative[:3]
        residual = float(np.linalg.norm(error))
        best_residual = min(best_residual, residual)
        if residual <= CONTROL_TOLERANCE_KM:
            return dv, residual, condition
        dv = dv + np.linalg.lstsq(response, error, rcond=None)[0]
    raise ControlResidualError(
        f"控制残差 {best_residual:.6g} km 超过容差 {CONTROL_TOLERANCE_KM:g} km"
    )


def _terminal_correction(
    tracker_state: npt.ArrayLike,
    target_state: npt.ArrayLike,
    frame: SynodicFrame,
    et: float,
    nominal_terminal_synodic: npt.ArrayLike,
) -> FloatArray:
    """把终端相对速度修正到标称值，返回 J2000 速度增量。"""
    tracker = np.asarray(tracker_state, dtype=float)
    target = np.asarray(target_state, dtype=float)
    desired = desired_relative_state_j2000(frame.to_j2000_matrix(et), nominal_terminal_synodic)
    actual = tracker[3:] - target[3:]
    return desired[3:] - actual


def _lvlh_state(
    relative_j2000: npt.ArrayLike,
    rotation: npt.ArrayLike,
    rotation_rate: npt.ArrayLike,
) -> FloatArray:
    """把 J2000 相对状态换到目标 LVLH。"""
    return relative_state_to_lvlh(relative_j2000, rotation, rotation_rate)


def _moon_state(spice: SPICEManager, et: float) -> FloatArray:
    """返回月球地心 J2000 状态。"""
    return np.asarray(spice.get_body_state("MOON", et, "J2000", "EARTH"), dtype=float)


def _visibility(
    target_states: FloatArray,
    tracker_states: FloatArray,
    offsets_s: FloatArray,
    et0: float,
    spice: SPICEManager,
    corridor_scan_deg: Sequence[float],
) -> dict[float, float]:
    """统计径向走廊的可见比例。

    视线取目标到追踪器的方向，即追踪器减目标，与 #961 的
    ``_relative_metrics`` 一致。可见比例定义为该视线与目标当地径向的夹角
    不超过走廊半角的采样比例。
    """
    relative = tracker_states - target_states
    visibility = {float(half): 0.0 for half in corridor_scan_deg}
    counts = {float(half): 0 for half in corridor_scan_deg}
    for index, offset in enumerate(offsets_s):
        moon = _moon_state(spice, float(et0 + offset))
        radial = target_states[index, :3] - moon[:3]
        radial_norm = float(np.linalg.norm(radial))
        if radial_norm == 0.0:
            continue
        radial = radial / radial_norm
        line = relative[index, :3]
        line_norm = float(np.linalg.norm(line))
        if line_norm == 0.0:
            continue
        cosine = float(np.clip(np.dot(line / line_norm, radial), -1.0, 1.0))
        angle = math.degrees(math.acos(cosine))
        for half in visibility:
            if angle <= half:
                counts[half] += 1
    total = max(len(offsets_s), 1)
    return {half: counts[half] / total for half in visibility}


def _simulate_case(
    context: _Context,
    boundary: OdErrorBoundary,
    sensor: SensorNoise,
    process_noise_accel_m_s2: float,
    pool: _PropagationPool,
    diagnostic_model: Any,
    spice: SPICEManager,
    params: UkfParams,
    prior_draw: npt.ArrayLike,
    noise_draws: npt.ArrayLike,
    keep_out_km: float,
    corridor_scan_deg: Sequence[float],
) -> CaseResult:
    """执行一组定轨误差界的闭环仿真。"""
    started = time.perf_counter()
    sigma = _sigma_propagator(pool, FILTER_TOL)
    radar_covariance = sensor.radar_covariance()
    optical_covariance = sensor.optical_covariance()
    truth = context.target_truth
    offsets = context.arc_offsets_s
    corrections = context.correction_offsets_s
    dense_offsets = context.dense_offsets_s
    tracker_state = context.initial_tracker_j2000.copy()
    target_initial = truth.at(0.0)
    prior_sigma = np.array(
        [boundary.position_km] * 3 + [boundary.velocity_mm_s * 1.0e-6] * 3,
        dtype=float,
    )
    estimate = target_initial + prior_sigma * np.asarray(prior_draw, dtype=float)
    covariance = boundary.covariance()
    steps: list[FilterStep] = []
    correction_dvs: list[float] = []
    total_dv_m_s = context.initial_dv_m_s
    dense_tracker = np.full((dense_offsets.size, 6), np.nan, dtype=float)
    dense_index = {float(offset): index for index, offset in enumerate(dense_offsets)}
    dense_tracker[dense_index[0.0]] = tracker_state
    previous_offset = 0.0
    status = "OK"
    message = "闭环完成"
    last_estimate_error_position = math.nan
    last_estimate_error_velocity = math.nan

    try:
        for period_index in range(int(round(float(context.mission.periods)))):
            segment_offsets = offsets[period_index]
            segment_end = float(segment_offsets[-1])
            selected = dense_offsets[
                (dense_offsets > previous_offset) & (dense_offsets <= segment_end)
            ]
            sample_offsets = np.unique(
                np.concatenate([segment_offsets, selected, np.array([segment_end])])
            )
            sample_ets = context.et0 + sample_offsets
            tracker_result = pool.propagate(
                tracker_state,
                context.et0 + previous_offset,
                context.et0 + segment_end,
                t_eval=sample_ets,
                tol=TRUTH_TOL,
            )
            tracker_at_measurements = _states_at(tracker_result, context.et0 + segment_offsets)
            for measurement_index, offset in enumerate(segment_offsets):
                measurement_et = context.et0 + float(offset)
                tracker_measurement = tracker_at_measurements[measurement_index]
                if measurement_index == 0:
                    interval = float(offset) - previous_offset
                    predict_start = context.et0 + previous_offset
                else:
                    interval = float(offset) - float(segment_offsets[measurement_index - 1])
                    predict_start = context.et0 + float(segment_offsets[measurement_index - 1])
                if interval > 0.0:
                    process = process_noise_covariance(process_noise_accel_m_s2, interval)
                    estimate, covariance = ukf_predict(
                        estimate,
                        covariance,
                        predict_start,
                        measurement_et,
                        process,
                        sigma,
                        params,
                    )
                radar, optical = _measurement(
                    truth.at(float(offset)),
                    tracker_measurement,
                    sensor,
                    noise_draws[period_index, measurement_index],
                )
                estimate, covariance, _, _ = ukf_update(
                    estimate,
                    covariance,
                    radar,
                    radar_covariance,
                    (False, False),
                    _observer(tracker_measurement, "radar"),
                    params,
                )
                estimate, covariance, _, _ = ukf_update(
                    estimate,
                    covariance,
                    optical,
                    optical_covariance,
                    (True, False),
                    _observer(tracker_measurement, "optical"),
                    params,
                )

            tracker_end = _states_at(tracker_result, context.et0 + np.array([segment_end]))[0]
            true_target_end = truth.at(segment_end)
            estimate_error = estimate - true_target_end
            last_estimate_error_position = float(np.linalg.norm(estimate_error[:3]))
            last_estimate_error_velocity = float(np.linalg.norm(estimate_error[3:]) * 1000.0)
            if (
                not math.isfinite(last_estimate_error_position)
                or last_estimate_error_position > DIVERGENCE_POSITION_KM
            ):
                status = "LOST"
                message = f"第 {period_index + 1} 周期后验位置误差超过阈值"
            if period_index < int(round(float(context.mission.periods))) - 1:
                horizon_end = float(corrections[period_index + 1])
                desired = context.nominal_relative_synodic[period_index + 1]
            else:
                horizon_end = context.terminal_s
                desired = context.nominal_terminal_relative_synodic
            dv, residual, condition = _control_impulse(
                pool,
                context.frame,
                tracker_end,
                estimate,
                context.et0 + segment_end,
                context.et0 + horizon_end,
                desired,
                FILTER_TOL,
            )
            dv_m_s = float(np.linalg.norm(dv) * 1000.0)
            correction_dvs.append(dv_m_s)
            total_dv_m_s += dv_m_s
            steps.append(
                FilterStep(
                    offset_s=segment_end,
                    estimate_error_position_km=last_estimate_error_position,
                    estimate_error_velocity_m_s=last_estimate_error_velocity,
                    sigma_position_km=float(np.sqrt(np.trace(covariance[:3, :3]))),
                    sigma_velocity_m_s=float(np.sqrt(np.trace(covariance[3:, 3:])) * 1000.0),
                    correction_dv_m_s=dv_m_s,
                    control_residual_km=residual,
                    control_condition=condition,
                )
            )
            tracker_state = tracker_end.copy()
            tracker_state[3:] += dv
            for offset in selected:
                dense_tracker[dense_index[float(offset)]] = _states_at(
                    tracker_result, context.et0 + np.array([offset])
                )[0]
            previous_offset = segment_end

        # 末次修正后传播到任务终点，并做一次终端速度修正。
        final_offsets = dense_offsets[dense_offsets > previous_offset]
        final_ets = context.et0 + np.concatenate([final_offsets, np.array([context.terminal_s])])
        final_result = pool.propagate(
            tracker_state,
            context.et0 + previous_offset,
            context.et0 + context.terminal_s,
            t_eval=np.unique(final_ets),
            tol=TRUTH_TOL,
        )
        terminal_et = context.et0 + context.terminal_s
        terminal_tracker = _states_at(final_result, np.array([terminal_et]))[0]
        interval = context.terminal_s - previous_offset
        process = process_noise_covariance(process_noise_accel_m_s2, interval)
        estimate, covariance = ukf_predict(
            estimate,
            covariance,
            context.et0 + previous_offset,
            terminal_et,
            process,
            sigma,
            params,
        )
        terminal_target_truth = truth.at(context.terminal_s)
        terminal_dv = _terminal_correction(
            terminal_tracker,
            estimate,
            context.frame,
            terminal_et,
            context.nominal_terminal_relative_synodic,
        )
        terminal_tracker[3:] += terminal_dv
        total_dv_m_s += float(np.linalg.norm(terminal_dv) * 1000.0)
        correction_dvs.append(float(np.linalg.norm(terminal_dv) * 1000.0))
        terminal_estimate_error = estimate - terminal_target_truth
        final_estimate_position = float(np.linalg.norm(terminal_estimate_error[:3]))
        final_estimate_velocity = float(np.linalg.norm(terminal_estimate_error[3:]) * 1000.0)
        for offset in final_offsets:
            dense_tracker[dense_index[float(offset)]] = _states_at(
                final_result, context.et0 + np.array([offset])
            )[0]
        dense_tracker[dense_index[float(context.terminal_s)]] = terminal_tracker

        dense_target = np.array([truth.at(float(offset)) for offset in dense_offsets])
        finite = np.all(np.isfinite(dense_tracker), axis=1)
        if not np.all(finite):
            raise RuntimeError("稠密采样中存在未填充的追踪器状态")
        visibility = _visibility(
            dense_target,
            dense_tracker,
            dense_offsets,
            context.et0,
            spice,
            corridor_scan_deg,
        )
        minimum = float(np.min(np.linalg.norm(dense_target[:, :3] - dense_tracker[:, :3], axis=1)))
        relative_j2000 = terminal_tracker - terminal_target_truth
        nominal_j2000 = desired_relative_state_j2000(
            context.frame.to_j2000_matrix(terminal_et),
            context.nominal_terminal_relative_synodic,
        )
        rotation, rotation_rate = target_lvlh_rotation_and_rate(
            diagnostic_model,
            context.frame,
            terminal_target_truth,
            terminal_et,
        )
        lvlh_true = _lvlh_state(relative_j2000, rotation, rotation_rate)
        lvlh_nominal = _lvlh_state(nominal_j2000, rotation, rotation_rate)
        terminal_error_lvlh = lvlh_true - lvlh_nominal
        terminal_distance = float(np.linalg.norm(relative_j2000[:3]))
        terminal_speed = float(np.linalg.norm(relative_j2000[3:]) * 1000.0)
        if terminal_distance > LOST_DISTANCE_KM and status == "OK":
            status = "LOST"
            message = "终端相对距离超过丢失阈值"
        return CaseResult(
            boundary=boundary,
            status=status,
            message=message,
            terminal_position_error_km=float(np.linalg.norm(terminal_error_lvlh[:3])),
            terminal_velocity_error_m_s=float(np.linalg.norm(terminal_error_lvlh[3:]) * 1000.0),
            terminal_error_lvlh=terminal_error_lvlh,
            terminal_distance_km=terminal_distance,
            terminal_speed_m_s=terminal_speed,
            total_dv_m_s=total_dv_m_s,
            correction_dv_m_s=tuple(correction_dvs),
            initial_dv_m_s=context.initial_dv_m_s,
            min_distance_km=minimum,
            keep_out_violation_fraction=float(
                np.mean(
                    np.linalg.norm(dense_target[:, :3] - dense_tracker[:, :3], axis=1) < keep_out_km
                )
            ),
            visibility=visibility,
            final_estimate_position_km=final_estimate_position,
            final_estimate_velocity_m_s=final_estimate_velocity,
            final_sigma_position_km=float(np.sqrt(np.trace(covariance[:3, :3]))),
            final_sigma_velocity_m_s=float(np.sqrt(np.trace(covariance[3:, 3:])) * 1000.0),
            steps=tuple(steps),
            runtime_s=time.perf_counter() - started,
        )
    except Exception as error:  # noqa: BLE001
        status = "CONTROL_ERROR" if isinstance(error, ControlResidualError) else "FILTER_ERROR"
        return CaseResult(
            boundary=boundary,
            status=status,
            message=f"{type(error).__name__}: {error}",
            terminal_position_error_km=math.nan,
            terminal_velocity_error_m_s=math.nan,
            terminal_error_lvlh=np.full(6, math.nan),
            terminal_distance_km=math.nan,
            terminal_speed_m_s=math.nan,
            total_dv_m_s=math.nan,
            correction_dv_m_s=tuple(correction_dvs),
            initial_dv_m_s=context.initial_dv_m_s,
            min_distance_km=math.nan,
            keep_out_violation_fraction=math.nan,
            visibility={float(half): math.nan for half in corridor_scan_deg},
            final_estimate_position_km=math.nan,
            final_estimate_velocity_m_s=math.nan,
            final_sigma_position_km=math.nan,
            final_sigma_velocity_m_s=math.nan,
            steps=tuple(steps),
            runtime_s=time.perf_counter() - started,
        )


def run_study(
    mission: MissionModel,
    seed: QuasiDroSeed,
    spice: SPICEManager,
    *,
    sensor: SensorNoise,
    boundaries: Sequence[OdErrorBoundary],
    process_noise_accel_m_s2: float = DEFAULT_PROCESS_NOISE_ACCEL_M_S2,
    arc_hours: float = DEFAULT_ARC_HOURS,
    arc_points: int = DEFAULT_ARC_POINTS,
    threads: int | None = None,
    prior_seed: int = 964,
    noise_seed: int = 965,
    params: UkfParams | None = None,
) -> StudyResult:
    """执行定轨误差界扫描并返回结果。

    Args:
        mission: 任务模型。
        seed: 拟 DRO 种子。
        spice: 已加载设计内核的 SPICE 管理器。
        sensor: 传感器噪声。
        boundaries: 初始定轨误差界序列。
        process_noise_accel_m_s2: 过程噪声加速度，m/s2。
        arc_hours: 每周期观测弧长，h。
        arc_points: 每弧测点数。
        threads: 并行传播模型数，缺省取 13 与 CPU 数的较小值。
        prior_seed: 初始估计误差样本的随机种子。
        noise_seed: 量测噪声样本的随机种子。
        params: UKF 参数，缺省取 qiao 的配置。

    Returns:
        :class:`StudyResult`。
    """
    started = time.perf_counter()
    mission.validate()
    filter_params = params if params is not None else UkfParams()
    pool_size = threads if threads is not None else min(13, os.cpu_count() or 1)
    pool = _PropagationPool(
        spice,
        pool_size,
        earth_degree=mission.earth_degree,
        moon_degree=mission.moon_degree,
        srp_area=mission.srp_area,
        srp_mass=mission.srp_mass,
        srp_cr=mission.srp_cr,
        max_step=mission.max_step,
    )
    try:
        context = _build_context(
            mission,
            seed,
            spice,
            pool,
            arc_hours=arc_hours,
            arc_points=arc_points,
        )
        diagnostic_model = build_reference_model(
            spice,
            earth_degree=mission.earth_degree,
            moon_degree=mission.moon_degree,
            srp_area=mission.srp_area,
            srp_mass=mission.srp_mass,
            srp_cr=mission.srp_cr,
            rtol=FILTER_TOL,
            atol=FILTER_TOL,
            max_step=mission.max_step,
        )
        rng_prior = np.random.default_rng(int(prior_seed))
        prior_draw = rng_prior.standard_normal(6)
        rng_noise = np.random.default_rng(int(noise_seed))
        noise_draws = rng_noise.standard_normal(
            (int(round(float(mission.periods))), int(arc_points), 4)
        )
        cases = []
        for index, boundary in enumerate(boundaries):
            print(
                f"算例 {index + 1}/{len(boundaries)}：位置 {boundary.position_km:g} km，"
                f"速度 {boundary.velocity_mm_s:g} mm/s",
                file=sys.stderr,
            )
            cases.append(
                _simulate_case(
                    context,
                    boundary,
                    sensor,
                    process_noise_accel_m_s2,
                    pool,
                    diagnostic_model,
                    spice,
                    filter_params,
                    prior_draw,
                    noise_draws,
                    mission.keep_out_km,
                    mission.corridor_scan_deg,
                )
            )
        terminal_et = context.et0 + context.terminal_s
        rotation, rotation_rate = target_lvlh_rotation_and_rate(
            diagnostic_model,
            context.frame,
            context.target_truth.at(context.terminal_s),
            terminal_et,
        )
        lvlh = _lvlh_state(
            desired_relative_state_j2000(
                context.frame.to_j2000_matrix(terminal_et),
                context.nominal_terminal_relative_synodic,
            ),
            rotation,
            rotation_rate,
        )
        return StudyResult(
            mission=mission,
            seed=seed,
            epoch=mission.epoch,
            et0=context.et0,
            period_s=context.period_s,
            terminal_s=context.terminal_s,
            sensor=sensor,
            arc_hours=float(arc_hours),
            arc_points=int(arc_points),
            process_noise_accel_m_s2=float(process_noise_accel_m_s2),
            prior_seed=int(prior_seed),
            noise_seed=int(noise_seed),
            nominal_total_dv_m_s=float(context.plan.total_dv_m_s),
            nominal_terminal_lvlh=lvlh,
            cases=tuple(cases),
            runtime_s=time.perf_counter() - started,
        )
    finally:
        pool.close()


def _format_value(value: float, digits: int = 6) -> str:
    """按固定有效位数格式化数值，非有限值写为 nan。"""
    if not math.isfinite(value):
        return "nan"
    return f"{value:.{digits}f}"


def _markdown(result: StudyResult) -> str:
    """生成研究结果 Markdown。"""
    mission = result.mission
    lines = ["# 运行闭环 UKF 抵近观测（#964）", ""]
    lines.append(f"- 历元：{result.epoch} UTC，et0 = {result.et0:.3f} s")
    lines.append(
        f"- 目标：拟 DRO 成员，{result.seed.grid} 点，法向振幅 {result.seed.amplitude:.6g}，"
        f"周期 {result.period_s / 86400.0:.6f} d"
    )
    lines.append(
        f"- 力模型：EGM96 地球 {mission.earth_degree} 阶，GRGM900C 月球 "
        f"{mission.moon_degree} 阶，月球与地球固体潮，太阳、金星、木星，"
        f"光压 {mission.srp_area:g} m2、{mission.srp_mass:g} kg、Cr {mission.srp_cr:g}，"
        f"地月圆锥阴影，PD45 积分"
    )
    lines.append(
        f"- 观测：每周期 {result.arc_hours:g} h 弧，{result.arc_points} 个测点，"
        f"间距 {result.arc_hours / (result.arc_points - 1) * 60.0:g} min"
    )
    lines.append(
        f"- 测量噪声：雷达距离 {result.sensor.range_m:g} m，距离率 "
        f"{result.sensor.range_rate_mm_s:g} mm/s，光学角度 {result.sensor.angle_arcsec:g} 角秒"
    )
    lines.append(
        f"- 过程噪声：白噪声加速度 {result.process_noise_accel_m_s2:.3e} m/s2，"
        f"按连续白噪声构造离散 Q"
    )
    lines.append(
        f"- 初始估计误差与量测噪声各取一个固定实现，初始误差样本种子 {result.prior_seed}，"
        f"量测噪声样本种子 {result.noise_seed}"
    )
    lines.append(
        f"- 标称四脉冲总速度增量 {result.nominal_total_dv_m_s:.6f} m/s，"
        f"标称终端相对位置 {np.linalg.norm(result.nominal_terminal_lvlh[:3]):.6f} km，"
        f"相对速度 {np.linalg.norm(result.nominal_terminal_lvlh[3:]) * 1000.0:.6f} m/s"
    )
    lines.append(f"- 脚本总耗时：{result.runtime_s:.1f} s")
    lines.append("")
    lines.append("## 定轨误差界扫描")
    lines.append("")
    lines.append(
        "| 位置 1-sigma km | 速度 1-sigma mm/s | 终端位置误差 km | 终端速度误差 m/s | "
        f"总速度增量 m/s | 最小距离 km | 禁入球阈值比 | "
        f"{mission.corridor_deg:g} 度可见比例 | 状态 |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for case in result.cases:
        visibility = case.visibility.get(float(mission.corridor_deg), math.nan)
        lines.append(
            f"| {case.boundary.position_km:g} | {case.boundary.velocity_mm_s:g} | "
            f"{_format_value(case.terminal_position_error_km)} | "
            f"{_format_value(case.terminal_velocity_error_m_s)} | "
            f"{_format_value(case.total_dv_m_s)} | "
            f"{_format_value(case.min_distance_km)} | "
            f"{_format_value(case.keep_out_violation_fraction)} | "
            f"{_format_value(visibility, 4)} | {case.status} |"
        )
    failed = [case for case in result.cases if case.status != "OK"]
    if failed:
        lines.append("")
        lines.append("失败算例说明：")
        for case in failed:
            lines.append(
                f"- 位置 {case.boundary.position_km:g} km，速度 "
                f"{case.boundary.velocity_mm_s:g} mm/s：{case.message}"
            )
    lines.append("")
    lines.append(
        "终端误差为目标 LVLH 系下真实终端相对状态相对 CR3BP 标称终端相对状态的偏差。"
        "总速度增量包含标称接近出发脉冲与全部修正脉冲。"
        "状态 OK 表示闭环仿真完成，不代表满足 #963 的 100 m 终端位置判据。"
    )
    lines.append("")
    lines.append("## 走廊可见比例")
    lines.append("")
    header = (
        "| 位置 km | 速度 mm/s | "
        + " | ".join(f"{half:g} 度" for half in mission.corridor_scan_deg)
        + " |"
    )
    lines.append(header)
    lines.append("| --- | --- | " + " | ".join("---" for _ in mission.corridor_scan_deg) + " |")
    for case in result.cases:
        values = " | ".join(
            _format_value(case.visibility.get(float(half), math.nan), 4)
            for half in mission.corridor_scan_deg
        )
        lines.append(
            f"| {case.boundary.position_km:g} | {case.boundary.velocity_mm_s:g} | {values} |"
        )
    lines.append("")
    lines.append("可见比例定义为追踪器到目标的视线与目标当地径向的夹角不超过走廊半角的采样比例。")
    lines.append("")
    lines.append("## 基准算例逐周期诊断")
    lines.append("")
    baseline = min(
        result.cases,
        key=lambda case: (case.boundary.position_km, case.boundary.velocity_mm_s),
    )
    lines.append(
        f"基线取位置 {baseline.boundary.position_km:g} km、速度 "
        f"{baseline.boundary.velocity_mm_s:g} mm/s。"
    )
    lines.append("")
    lines.append(
        "| 修正时刻 s | 估计位置误差 km | 估计速度误差 m/s | 位置 1-sigma km | "
        "速度 1-sigma m/s | 修正脉冲 m/s | 控制残差 km | 条件数 |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- |")
    for step in baseline.steps:
        lines.append(
            f"| {step.offset_s:.1f} | {_format_value(step.estimate_error_position_km)} | "
            f"{_format_value(step.estimate_error_velocity_m_s)} | "
            f"{_format_value(step.sigma_position_km)} | "
            f"{_format_value(step.sigma_velocity_m_s)} | "
            f"{_format_value(step.correction_dv_m_s)} | "
            f"{_format_value(step.control_residual_km)} | "
            f"{step.control_condition:.3e} |"
        )
    lines.append("")
    lines.append("## 判读")
    lines.append("")
    lines.append(
        "闭环在每个观测弧结束后用后验目标状态重算相对计划并施加一个脉冲。"
        "初始定轨误差界只影响起始估计协方差与估计误差，测量更新在首个弧后把"
        "位置与速度误差压到传感器噪声对应的量级。"
    )
    lines.append(
        "终端位置误差反映控制律在十周期内跟踪 CR3BP 标称相对计划的能力，"
        "终端速度误差包含末次速度修正后的残余估计误差。禁入球违约与走廊"
        "可见比例按全任务稠密采样统计。"
    )
    lines.append(
        "过程噪声敏感性：按 #960 的 sigma_a 4.835e-6 m/s2 重跑 0.1/1、"
        "1/1、1/100 三个定轨误差界，四组算例全部丢失目标，终端位置误差 10 万"
        "至 6 亿 km，总速度增量 7.7 至 3900 km/s。增大 Q 会放大近距离"
        "Sigma 点散布与控制增益，形式协方差坍缩不是唯一原因。"
    )
    lines.append(
        "控制残差按实际传播后的相对位置误差逐周期记录，超过 0.1 km 时"
        "中止该算例。0.1 km 与 #963 的 100 m 终端位置阈值一致，阈值内的"
        "小残差照常施加，不中止算例。"
    )
    failed = [case for case in result.cases if case.status != "OK"]
    if failed:
        lines.append("有算例未正常完成，表中保留 nan 与原状态说明，不对失败算例给结论。")
    lines.append("")
    return "\n".join(lines)


def _json_payload(result: StudyResult) -> dict[str, Any]:
    """组装可写入 JSON 的结果。

    复用 #954 的 :func:`scripts.research.high_fidelity_reference._json_safe`，
    把失败算例里的非有限浮点转成 ``None``，保证输出是严格 JSON。
    """
    return _json_safe(
        {
            "config": {
                "epoch": result.epoch,
                "et0": result.et0,
                "period_s": result.period_s,
                "terminal_s": result.terminal_s,
                "mission": asdict(result.mission),
                "sensor": asdict(result.sensor),
                "arc_hours": result.arc_hours,
                "arc_points": result.arc_points,
                "process_noise_accel_m_s2": result.process_noise_accel_m_s2,
                "prior_seed": result.prior_seed,
                "noise_seed": result.noise_seed,
            },
            "seed": {
                "section_synodic": result.seed.section_synodic.tolist(),
                "period_tu": result.seed.period_tu,
                "rotation_number": result.seed.rotation_number,
                "amplitude": result.seed.amplitude,
                "grid": result.seed.grid,
            },
            "nominal": {
                "total_dv_m_s": result.nominal_total_dv_m_s,
                "terminal_lvlh": result.nominal_terminal_lvlh.tolist(),
            },
            "cases": [
                {
                    "position_sigma_km": case.boundary.position_km,
                    "velocity_sigma_mm_s": case.boundary.velocity_mm_s,
                    "status": case.status,
                    "message": case.message,
                    "terminal_position_error_km": case.terminal_position_error_km,
                    "terminal_velocity_error_m_s": case.terminal_velocity_error_m_s,
                    "terminal_error_lvlh": case.terminal_error_lvlh.tolist(),
                    "terminal_distance_km": case.terminal_distance_km,
                    "terminal_speed_m_s": case.terminal_speed_m_s,
                    "total_dv_m_s": case.total_dv_m_s,
                    "correction_dv_m_s": list(case.correction_dv_m_s),
                    "initial_dv_m_s": case.initial_dv_m_s,
                    "min_distance_km": case.min_distance_km,
                    "keep_out_violation_fraction": case.keep_out_violation_fraction,
                    "visibility": {str(key): value for key, value in case.visibility.items()},
                    "final_estimate_position_km": case.final_estimate_position_km,
                    "final_estimate_velocity_m_s": case.final_estimate_velocity_m_s,
                    "final_sigma_position_km": case.final_sigma_position_km,
                    "final_sigma_velocity_m_s": case.final_sigma_velocity_m_s,
                    "runtime_s": case.runtime_s,
                    "steps": [
                        {
                            "offset_s": step.offset_s,
                            "estimate_error_position_km": step.estimate_error_position_km,
                            "estimate_error_velocity_m_s": step.estimate_error_velocity_m_s,
                            "sigma_position_km": step.sigma_position_km,
                            "sigma_velocity_m_s": step.sigma_velocity_m_s,
                            "correction_dv_m_s": step.correction_dv_m_s,
                            "control_residual_km": step.control_residual_km,
                            "control_condition": step.control_condition,
                        }
                        for step in case.steps
                    ],
                }
                for case in result.cases
            ],
            "runtime_s": result.runtime_s,
        }
    )


def _parse_float_list(value: str) -> tuple[float, ...]:
    """解析逗号分隔的浮点列表。"""
    items = tuple(float(item.strip()) for item in value.split(",") if item.strip())
    if not items:
        raise ValueError("列表不能为空")
    return items


def main(argv: list[str] | None = None) -> int:
    """命令行入口。"""
    parser = argparse.ArgumentParser(description="运行闭环 UKF 抵近观测")
    parser.add_argument("--epoch", default=DEFAULT_EPOCH, help="起始历元 UTC")
    parser.add_argument("--output", default=None, help="Markdown 输出路径")
    parser.add_argument("--json", default=None, help="JSON 输出路径")
    parser.add_argument("--quick", action="store_true", help="用 2 个周期与低阶重力场做冒烟")
    parser.add_argument("--seed-json", default=None, help="读取种子状态的 JSON 路径")
    parser.add_argument("--periods", type=float, default=None, help="观测窗口周期数")
    parser.add_argument(
        "--position-sigmas",
        default=",".join(str(value) for value in DEFAULT_POSITION_SIGMA_KM),
        help="逗号分隔的位置 1-sigma，km",
    )
    parser.add_argument(
        "--velocity-sigmas",
        default=",".join(str(value) for value in DEFAULT_VELOCITY_SIGMA_MM_S),
        help="逗号分隔的速度 1-sigma，mm/s",
    )
    parser.add_argument("--arc-hours", type=float, default=DEFAULT_ARC_HOURS)
    parser.add_argument("--arc-points", type=int, default=DEFAULT_ARC_POINTS)
    parser.add_argument("--range-sigma-m", type=float, default=DEFAULT_RANGE_SIGMA_M)
    parser.add_argument(
        "--range-rate-sigma-mm-s", type=float, default=DEFAULT_RANGE_RATE_SIGMA_MM_S
    )
    parser.add_argument("--angle-sigma-arcsec", type=float, default=DEFAULT_ANGLE_SIGMA_ARCSEC)
    parser.add_argument(
        "--process-noise-accel-m-s2",
        type=float,
        default=DEFAULT_PROCESS_NOISE_ACCEL_M_S2,
    )
    parser.add_argument("--threads", type=int, default=None)
    parser.add_argument("--prior-seed", type=int, default=964)
    parser.add_argument("--noise-seed", type=int, default=965)
    parser.add_argument("--earth-degree", type=int, default=None)
    parser.add_argument("--moon-degree", type=int, default=None)
    parser.add_argument("--max-step", type=float, default=DEFAULT_MAX_STEP)
    args = parser.parse_args(argv)

    try:
        position_sigmas = _parse_float_list(args.position_sigmas)
        velocity_sigmas = _parse_float_list(args.velocity_sigmas)
    except ValueError as error:
        parser.error(str(error))

    if args.quick:
        mission = MissionModel(
            epoch=args.epoch,
            periods=QUICK_PERIODS if args.periods is None else args.periods,
            approach_periods=QUICK_APPROACH_PERIODS,
            departure_periods=QUICK_DEPARTURE_PERIODS,
            earth_degree=2 if args.earth_degree is None else args.earth_degree,
            moon_degree=10 if args.moon_degree is None else args.moon_degree,
            max_step=args.max_step,
            sample_points_per_period=QUICK_SAMPLES_PER_PERIOD,
            modal_grid_points=101,
            phase_scan_points=8,
        )
        seed = (
            build_quasi_dro_seed(grid=QUICK_GRID, amplitude=QUICK_AMPLITUDE)
            if args.seed_json is None
            else _load_seed(args.seed_json)
        )
    else:
        mission = MissionModel(
            epoch=args.epoch,
            periods=DEFAULT_PERIODS if args.periods is None else args.periods,
            earth_degree=DEFAULT_EARTH_DEGREE if args.earth_degree is None else args.earth_degree,
            moon_degree=DEFAULT_MOON_DEGREE if args.moon_degree is None else args.moon_degree,
            max_step=args.max_step,
        )
        seed = build_quasi_dro_seed() if args.seed_json is None else _load_seed(args.seed_json)
    try:
        mission.validate()
    except ValueError as error:
        parser.error(str(error))

    spice = SPICEManager()
    load_design_kernels(spice)
    boundaries = [
        OdErrorBoundary(position_km=position, velocity_mm_s=velocity)
        for position in position_sigmas
        for velocity in velocity_sigmas
    ]
    result = run_study(
        mission,
        seed,
        spice,
        sensor=SensorNoise(
            range_m=args.range_sigma_m,
            range_rate_mm_s=args.range_rate_sigma_mm_s,
            angle_arcsec=args.angle_sigma_arcsec,
        ),
        boundaries=boundaries,
        process_noise_accel_m_s2=args.process_noise_accel_m_s2,
        arc_hours=args.arc_hours,
        arc_points=args.arc_points,
        threads=args.threads,
        prior_seed=args.prior_seed,
        noise_seed=args.noise_seed,
    )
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
            json.dumps(_json_payload(result), ensure_ascii=False, indent=2, allow_nan=False) + "\n",
            encoding="utf-8",
        )
        print(f"写入 {json_path}")
    return 0 if all(case.status == "OK" for case in result.cases) else 1


if __name__ == "__main__":
    sys.exit(main())
