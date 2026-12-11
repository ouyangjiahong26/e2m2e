#!/usr/bin/env python
"""差分光压与过程噪声标定（#960）。

目标与追踪器面质比不同、Cr 不同或光照份额不同时，差分光压是两者相对运动
里唯一不受引力共同项抵消的确定性加速度。本脚本在同一拟 DRO 开环轨迹上
扫描面质比差、Cr 差、初始间隔与阴影开关，给出 ``t0`` 差分加速度、一周期与
十周期相对漂移，并把差分加速度沿观测弧积分成速度增量，换算成连续白噪声
过程噪声与每弧段速度脉冲。

绝对光压与差分光压分开记录。绝对光压是单个航天器受到的太阳辐射压，目标
A/m 0.01 m2/kg、Cr 1.5 时约 7e-8 m/s2。差分光压是目标与追踪器光压加速度
之差，只由两者等效系数 ``Cr A/m`` 的差决定，可能比绝对光压小一个量级以上，
也可能因 Cr 差而接近绝对光压。结果表不把两者混写。

参考轨迹
========

参考轨迹取 #954 决定 A 的 33 点、0.0255 法向振幅、截面相位 1.5 pi 拟 DRO
种子，历元 2026-01-01T00:00:00 UTC，地心 J2000 全模型开环传播。一周期用
地球 10 阶、月球 360 阶，十周期用地球 10 阶、月球 10 阶，结果表与 JSON 都
记录实际阶次。一周期按高保真频闪周期计，本历元约 1160099 s。

算例设计
========

目标固定为 A/m 0.01 m2/kg、Cr 1.5。追踪器 A/m 0.02 m2/kg，Cr 取
``1.5 + Delta Cr``，Delta Cr 扫描 0、0.3、0.5。初始间隔沿目标相对月球的径向取
0.1、1、10 km，相对速度为零。阴影开与关作为控制变量，开启时使用地球与
月球圆锥阴影。默认扫描在 Delta Cr 为 0 时扫三个初始间隔，在间隔 1 km 时扫三个
Delta Cr，``--full-cr-cross`` 改为完整交叉。十周期只跑 1 km 与 Delta Cr 0 的组合，阴影
开与关各一组。

基准间隔的算例传播三条轨迹。目标轨迹使用目标光压参数。对照追踪器与目标
使用相同光压参数，只差初始间隔。失配追踪器使用追踪器光压参数。失配相对
状态减去对照相对状态，得到只由差分光压引起的相对位置与相对速度差。这个
差消去了共同引力项与初始间隔带来的潮汐相对运动。其他初始间隔只传播目标
与失配追踪器两条轨迹，结果表给出总相对漂移，差分光压归因只在基准间隔
给出。十周期组同样在 1 km 基准间隔保留对照轨迹。

差分加速度
==========

炮弹光压加速度为

    a = flux P_ref (AU / r_sun)^2 Cr (A / m) D

``D`` 是太阳到航天器的单位向量。同一时刻同一位置的两条炮弹轨迹，差分
加速度为

    Delta a = flux P_ref (AU / r_sun)^2 [Cr_t (A/m)_t - Cr_g (A/m)_g] D

其中下标 t 是追踪器，g 是目标。``t0`` 差分加速度用各自初始状态的光压
对象逐点计算，单位换算为 m/s2。结果表同时给出光照份额、日心距、等效系数差
与解析全光照幅值，便于核对。

过程噪声换算
============

连续白噪声加速度的离散等效过程噪声有两种常用写法。第一种把 q 当成功率
谱密度，单位 m2/s3，一个时间步 Delta t 内每个轴的速度方差为 q Delta t。第二种把
每弧段速度增量当脉冲，脉冲协方差为 Q = Delta v^2，单位 m2/s2。

本脚本对两种写法都给出数值。若 Delta v 是三维矢量增量的模，各向同性假设下
每轴速度方差为 Delta v^2 / 3，于是

    q = Delta v^2 / (3 Delta t)
    Q_axis = Delta v^2 / 3
    Q_total = Delta v^2

若把 Delta v 当作单轴一维增量，则 q = Delta v^2 / Delta t，Q_axis = Delta v^2。仓库
``scripts/qiao_ukf.py`` 的 ``q_discrete_white_noise`` 把输入称为未建模
加速度标准差，速度块为 ``sa^2 Delta t``，对应 q = sa^2。因此结果表把
``sigma_a = sqrt(q)`` 与 q 并列，单位都是 m/s2 与 m2/s3。

速度增量按 2 h 观测弧与一个频闪周期分别积分。积分对象是目标轨迹上逐点
计算的差分加速度，追踪器状态按与目标同位置线性化，光照份额也按同位置
计算。这个近似在 10 km 间隔内成立，阴影边界附近会低估光照份额差。过程噪声
建议把差分光压当作未建模加速度，用 q 覆盖一个弧段内的速度增量，属于保守的
取法，不是统计噪声估计。

与现有 1e-10 m/s2 的对比
========================

仓库现有过程噪声量级写作 1e-10 m/s2。本脚本按三种解释比较。第一种按
``qiao_ukf`` 的定义把 1e-10 当作 ``sa``，即 q = 1e-20 m2/s3，比较
``Delta v / sqrt(3 Delta t)`` 与 1e-10。第二种把 1e-10 当作每弧段恒定的加速度
不确定度，比较 ``Delta v / Delta t`` 与 1e-10。第三种把该数字直接当作 q，此时
单位应为 m2/s3，比较 ``Delta v / sqrt(3 q Delta t)`` 与 1。任一比值大于 1，现有
量级在该解释下就不自洽。判据与数字在结果表的对比节给出。

限制
====

- 单历元结果，不外推到其他季节或太阳方向。
- 只含炮弹光压，不含 ECOM、姿态、热再辐射、地球反照与 TSI 变化。
- 阴影使用圆锥本影与半影模型，未含光行时、地球扁率与临边昏暗。
- 差分加速度的弧段积分按同位置线性化，不重新传播追踪器。
- 十周期月球 10 阶是降阶模型，结果表逐行标注。
- 一周期按高保真频闪周期计，#948 与 #976 预算表按 CR3BP 周期 14.752 d
  计，绝对数值不可逐项对照。
- 6D 编译传播只有 rtol 单容差，``atol`` 不参与误差控制。

用法
====

    .venv/bin/python scripts/research/differential_srp_noise.py \\
        --output /tmp/differential_srp.md --json /tmp/differential_srp.json

``--quick`` 用 2 阶地球与月球、1 km 间隔、Delta Cr 0、一个周期做冒烟。
"""

from __future__ import annotations

import argparse
import json
import math
import multiprocessing
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

# 单进程内固定数值库线程数，按轨迹并行时避免超订。
for _variable in (
    "RAYON_NUM_THREADS",
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ.setdefault(_variable, "1")

import numpy as np  # noqa: E402
import numpy.typing as npt  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from e2m2e.algorithm.coordinate.synodic_j2000 import SynodicJ2000System  # noqa: E402
from e2m2e.algorithm.design.design_orbit import load_design_kernels  # noqa: E402
from e2m2e.algorithm.dynamics import CR3BPDynamics  # noqa: E402
from e2m2e.algorithm.family.orbits.walk import earth_moon_system  # noqa: E402
from e2m2e.data.constants import AU_KM, SOLAR_PRESSURE_1AU  # noqa: E402
from e2m2e.data.kernels.manager import SPICEManager  # noqa: E402
from scripts.research.high_fidelity_reference import (  # noqa: E402
    _synodic_frame,
    build_quasi_dro_seed,
    build_reference_model,
)
from scripts.research.srp_model_matrix import (  # noqa: E402
    CaseSpec,
    _period_seconds,
    _seed_j2000,
    _tracker_state,
    build_case_force,
    cannonball_acceleration_si,
)

__all__ = [
    "DEFAULT_CR_DELTAS",
    "DEFAULT_SEPARATIONS_KM",
    "EXISTING_PROCESS_NOISE_M_S2",
    "TrajectorySpec",
    "cannonball_differential_acceleration_si",
    "dense_offsets",
    "differential_coefficient",
    "effective_coefficient",
    "existing_noise_comparison",
    "integrate_delta_v",
    "main",
    "process_noise_from_delta_v",
]
FloatArray = npt.NDArray[np.floating]

#: 默认历元，单位 UTC。
DEFAULT_EPOCH = "2026-01-01T00:00:00"

#: 目标与追踪器的面质比，单位 m2/kg。
DEFAULT_TARGET_AREA_TO_MASS = 0.01
DEFAULT_TRACKER_AREA_TO_MASS = 0.02

#: 目标反射系数与追踪器相对目标的 Cr 差扫描。
DEFAULT_TARGET_CR = 1.5
DEFAULT_CR_DELTAS: tuple[float, ...] = (0.0, 0.3, 0.5)

#: 初始间隔扫描，单位 km。
DEFAULT_SEPARATIONS_KM: tuple[float, ...] = (0.1, 1.0, 10.0)

#: 阴影控制变量使用的遮挡体。空元组表示全光照。
DEFAULT_SHADOW_BODIES: tuple[str, ...] = ("EARTH", "MOON")

#: 一周期与十周期的球谐阶次。
DEFAULT_EARTH_DEGREE = 10
DEFAULT_MOON_DEGREE_1P = 360
DEFAULT_MOON_DEGREE_10P = 10

#: 十周期传播的周期数。
DEFAULT_TEN_PERIODS = 10

#: 观测弧与采样步长，单位 s。
DEFAULT_OBSERVATION_ARC_S = 7200.0
DEFAULT_ARC_SAMPLE_S = 300.0
DEFAULT_PERIOD_SAMPLE_S = 1800.0

#: 传播容差与积分步长上限。
DEFAULT_RTOL = 1e-12
DEFAULT_MAX_STEP = 1800.0
DEFAULT_MAX_STEPS = 400_000

#: 现有过程噪声量级，单位 m/s2。
EXISTING_PROCESS_NOISE_M_S2 = 1e-10


@dataclass(frozen=True)
class TrajectorySpec:
    """一条待传播轨迹的配置。

    Attributes:
        key: 结果索引使用的稳定标识。
        role: 取 target、control 或 tracker。
        shadow_bodies: 遮挡体列表，空元组表示全光照。
        area_to_mass: 面质比，单位 m2/kg。
        cr: 反射系数。
        separation_km: 相对目标沿月球径向的初始间隔，单位 km。
        periods: 传播周期数。
        earth_degree: 地球球谐阶次。
        moon_degree: 月球球谐阶次。
        dense: 是否输出差分加速度积分需要的密集状态。
    """

    key: str
    role: str
    shadow_bodies: tuple[str, ...]
    area_to_mass: float
    cr: float
    separation_km: float
    periods: int
    earth_degree: int
    moon_degree: int
    dense: bool


def effective_coefficient(area_to_mass: float, cr: float) -> float:
    """返回炮弹光压的等效系数 ``Cr A/m``，单位 m2/kg。"""
    area = float(area_to_mass)
    coefficient = float(cr)
    if not math.isfinite(area) or area < 0.0:
        raise ValueError(f"area_to_mass 须为非负有限值，当前 {area}")
    if not math.isfinite(coefficient) or coefficient < 0.0:
        raise ValueError(f"cr 须为非负有限值，当前 {coefficient}")
    return coefficient * area


def differential_coefficient(
    target_area_to_mass: float,
    target_cr: float,
    tracker_area_to_mass: float,
    tracker_cr: float,
) -> float:
    """返回追踪器减目标的等效系数差，单位 m2/kg。"""
    return effective_coefficient(tracker_area_to_mass, tracker_cr) - effective_coefficient(
        target_area_to_mass, target_cr
    )


def cannonball_differential_acceleration_si(
    direction: npt.ArrayLike,
    r_sun_km: float,
    target_area_to_mass: float,
    target_cr: float,
    tracker_area_to_mass: float,
    tracker_cr: float,
    *,
    flux: float = 1.0,
) -> FloatArray:
    """按炮弹公式计算追踪器减目标的差分光压加速度，单位 m/s2。

    Args:
        direction: 太阳到航天器的单位向量。
        r_sun_km: 航天器到太阳的距离，单位 km。
        target_area_to_mass: 目标面质比，单位 m2/kg。
        target_cr: 目标反射系数。
        tracker_area_to_mass: 追踪器面质比，单位 m2/kg。
        tracker_cr: 追踪器反射系数。
        flux: 阴影光照份额，全光照为 1。

    Returns:
        差分加速度矢量，形状 ``(3,)``，单位 m/s2。

    Raises:
        ValueError: 方向或距离不合法，或面质比与 Cr 为负。
    """
    target = cannonball_acceleration_si(
        direction,
        r_sun_km,
        target_area_to_mass,
        target_cr,
        flux=flux,
    )
    tracker = cannonball_acceleration_si(
        direction,
        r_sun_km,
        tracker_area_to_mass,
        tracker_cr,
        flux=flux,
    )
    return tracker - target


def integrate_delta_v(
    times_s: npt.ArrayLike,
    accelerations_m_s2: npt.ArrayLike,
) -> dict[str, Any]:
    """按梯形法积分差分加速度，返回速度增量。

    Args:
        times_s: 相对初始时刻的时间，单位 s，形状 ``(n,)``。
        accelerations_m_s2: 差分加速度，形状 ``(n, 3)``，单位 m/s2。

    Returns:
        含 ``vector_m_s``、``norm_m_s``、``scalar_m_s`` 与 ``rms_m_s2`` 的
        字典。``vector_m_s`` 是矢量积分，``scalar_m_s`` 是逐点模长的积分。

    Raises:
        ValueError: 输入形状不一致或采样点少于两个。
    """
    times = np.asarray(times_s, dtype=np.float64)
    accelerations = np.asarray(accelerations_m_s2, dtype=np.float64)
    if times.ndim != 1:
        raise ValueError(f"times_s 须为一维数组，当前形状 {times.shape}")
    if accelerations.ndim != 2 or accelerations.shape[1] != 3:
        raise ValueError(f"accelerations_m_s2 形状须为 (n, 3)，当前 {accelerations.shape}")
    if accelerations.shape[0] != times.size:
        raise ValueError("times_s 与 accelerations_m_s2 的采样数不一致")
    if times.size < 2:
        raise ValueError("至少需要两个采样点")
    if np.any(np.diff(times) <= 0.0):
        raise ValueError("times_s 须严格递增")
    vector = np.trapezoid(accelerations, times, axis=0)
    norms = np.linalg.norm(accelerations, axis=1)
    scalar = float(np.trapezoid(norms, times))
    duration = float(times[-1] - times[0])
    rms = float(math.sqrt(float(np.trapezoid(norms * norms, times)) / duration))
    return {
        "vector_m_s": vector.tolist(),
        "norm_m_s": float(np.linalg.norm(vector)),
        "scalar_m_s": scalar,
        "rms_m_s2": rms,
        "duration_s": duration,
    }


def process_noise_from_delta_v(
    delta_v_m_s: float,
    duration_s: float,
    *,
    dimensions: int = 3,
) -> dict[str, Any]:
    """把速度增量换算成连续白噪声 q 与每弧段脉冲 Q。

    三维矢量增量的模为 ``delta_v_m_s`` 时，各向同性假设下每轴速度方差为
    ``delta_v^2 / dimensions``。连续白噪声的速度方差为 q Delta t，脉冲协方差
    为 Q = Delta v^2。函数同时给出把 Delta v 当单轴增量时的结果，便于与只给一维
    速度增量的文献对照。

    Args:
        delta_v_m_s: 速度增量的模，单位 m/s。
        duration_s: 观测弧时长，单位 s。
        dimensions: 速度增量覆盖的维数，默认 3。

    Returns:
        含 q、sigma_a 与 Q 的字典，单位分别为 m2/s3、m/s2 与 m2/s2。

    Raises:
        ValueError: 速度增量或时长为负，或维数不是正整数。
    """
    delta_v = float(delta_v_m_s)
    duration = float(duration_s)
    count = int(dimensions)
    if not math.isfinite(delta_v) or delta_v < 0.0:
        raise ValueError(f"delta_v_m_s 须为非负有限值，当前 {delta_v}")
    if not math.isfinite(duration) or duration <= 0.0:
        raise ValueError(f"duration_s 须为正有限值，当前 {duration}")
    if count < 1:
        raise ValueError(f"dimensions 须为正整数，当前 {count}")
    variance = delta_v * delta_v
    q_axis = variance / (count * duration)
    q_single = variance / duration
    q_pulse_axis = variance / count
    return {
        "delta_v_m_s": delta_v,
        "duration_s": duration,
        "dimensions": count,
        "q_axis_m2_s3": q_axis,
        "sigma_a_axis_m_s2": math.sqrt(q_axis),
        "q_single_axis_m2_s3": q_single,
        "sigma_a_single_axis_m_s2": math.sqrt(q_single),
        "q_pulse_axis_m2_s2": q_pulse_axis,
        "q_pulse_total_m2_s2": variance,
    }


def existing_noise_comparison(
    delta_v_m_s: float,
    duration_s: float,
    *,
    existing_m_s2: float = EXISTING_PROCESS_NOISE_M_S2,
    dimensions: int = 3,
) -> dict[str, Any]:
    """把差分光压速度增量与现有过程噪声量级比较。

    第一种解释按 ``qiao_ukf`` 的定义把 ``existing_m_s2`` 当作 ``sa``，
    即过程噪声 PSD 为 ``sa^2``，三维速度增量的标准差为
    ``sa sqrt(dimensions duration)``。第二种解释把它当作观测弧内恒定的
    加速度不确定度，速度增量为 ``sa duration``。第三种解释把该数字
    直接当作 q，此时单位应为 m2/s3，三维速度增量的标准差为
    ``sqrt(dimensions q duration)``。

    Args:
        delta_v_m_s: 差分光压速度增量的模，单位 m/s。
        duration_s: 观测弧时长，单位 s。
        existing_m_s2: 现有过程噪声量级，单位 m/s2。
        dimensions: 速度增量覆盖的维数，默认 3。

    Returns:
        三种解释下的预测速度增量、比值与所需量级。
    """
    comparison = process_noise_from_delta_v(delta_v_m_s, duration_s, dimensions=dimensions)
    existing = float(existing_m_s2)
    if not math.isfinite(existing) or existing <= 0.0:
        raise ValueError(f"existing_m_s2 须为正有限值，当前 {existing}")
    sqrt_psd_velocity = existing * math.sqrt(comparison["dimensions"] * comparison["duration_s"])
    constant_velocity = existing * comparison["duration_s"]
    q_direct_velocity = math.sqrt(comparison["dimensions"] * existing * comparison["duration_s"])
    return {
        "existing_m_s2": existing,
        "sqrt_psd_velocity_m_s": sqrt_psd_velocity,
        "sqrt_psd_ratio": comparison["delta_v_m_s"] / sqrt_psd_velocity,
        "constant_acceleration_velocity_m_s": constant_velocity,
        "constant_acceleration_ratio": comparison["delta_v_m_s"] / constant_velocity,
        "q_direct_velocity_m_s": q_direct_velocity,
        "q_direct_ratio": comparison["delta_v_m_s"] / q_direct_velocity,
        "required_sqrt_psd_m_s2": comparison["sigma_a_axis_m_s2"],
        "required_constant_acceleration_m_s2": comparison["delta_v_m_s"] / comparison["duration_s"],
        "consistent_as_sqrt_psd": comparison["delta_v_m_s"] <= sqrt_psd_velocity,
        "consistent_as_constant_acceleration": comparison["delta_v_m_s"] <= constant_velocity,
        "consistent_as_q_direct": comparison["delta_v_m_s"] <= q_direct_velocity,
    }


def dense_offsets(
    period_s: float,
    *,
    arc_s: float = DEFAULT_OBSERVATION_ARC_S,
    arc_sample_s: float = DEFAULT_ARC_SAMPLE_S,
    period_sample_s: float = DEFAULT_PERIOD_SAMPLE_S,
) -> FloatArray:
    """返回一个周期内的密集采样相对时刻，单位 s。

    前 ``arc_s`` 用 ``arc_sample_s`` 加密，其余部分用 ``period_sample_s``
    采样，起点与终点都包含。

    Args:
        period_s: 一个周期的时长，单位 s。
        arc_s: 加密弧时长，单位 s。
        arc_sample_s: 加密弧采样步长，单位 s。
        period_sample_s: 全周期采样步长，单位 s。

    Returns:
        严格递增的相对时刻数组。

    Raises:
        ValueError: 时长或步长非正。
    """
    period = float(period_s)
    arc = float(arc_s)
    arc_step = float(arc_sample_s)
    period_step = float(period_sample_s)
    for name, value in (
        ("period_s", period),
        ("arc_s", arc),
        ("arc_sample_s", arc_step),
        ("period_sample_s", period_step),
    ):
        if not math.isfinite(value) or value <= 0.0:
            raise ValueError(f"{name} 须为正有限值，当前 {value}")
    arc_end = min(arc, period)
    arc_times = np.arange(0.0, arc_end, arc_step, dtype=np.float64)
    arc_times = np.append(arc_times, arc_end)
    period_times = np.arange(0.0, period, period_step, dtype=np.float64)
    offsets = np.unique(np.concatenate((arc_times, period_times, np.array([period]))))
    return offsets


def _build_cannonball_force(
    area_to_mass: float,
    cr: float,
    shadow_bodies: tuple[str, ...],
) -> Any:
    """构造炮弹光压对象，复用光压矩阵的算例构造路径。"""
    case = CaseSpec(
        key="differential",
        label="差分光压",
        family="differential",
        kind="cannonball",
        area_to_mass=float(area_to_mass),
        cr=float(cr),
        shadow_bodies=tuple(shadow_bodies),
    )
    return build_case_force(case)


def _shadow_flux(
    shadow_bodies: tuple[str, ...],
    model: Any,
    et: float,
    state: npt.ArrayLike,
) -> float:
    """返回给定状态的阴影光照份额，全光照为 1。"""
    if not shadow_bodies:
        return 1.0
    from e2m2e.algorithm.forces import ConicalShadowModel

    shadow = ConicalShadowModel(list(shadow_bodies))
    value = float(shadow.flux_factor(float(et), np.asarray(state, dtype=float), model.system))
    return min(1.0, max(0.0, value))


def _run_trajectory(payload: dict[str, Any]) -> dict[str, Any]:
    """子进程入口：构造力模型并传播一条轨迹。"""
    for variable in (
        "RAYON_NUM_THREADS",
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
    ):
        os.environ.setdefault(variable, "1")
    started = time.perf_counter()
    spec = TrajectorySpec(**payload["spec"])
    spice = SPICEManager()
    load_design_kernels(spice)
    et0 = float(payload["et0"])
    period_s = float(payload["period_s"])
    seed = np.asarray(payload["seed_j2000"], dtype=np.float64)
    initial = (
        _tracker_state(spice, seed, et0, spec.separation_km) if spec.separation_km > 0.0 else seed
    )
    model = build_reference_model(
        spice,
        earth_degree=spec.earth_degree,
        moon_degree=spec.moon_degree,
        srp_area=None,
        rtol=float(payload["rtol"]),
        max_step=float(payload["max_step"]),
    )
    force = _build_cannonball_force(spec.area_to_mass, spec.cr, spec.shadow_bodies)
    model.add_force(force, name="DifferentialSrp")
    end = et0 + spec.periods * period_s
    if spec.dense:
        if spec.periods != 1:
            raise ValueError("密集输出只支持一个周期")
        offsets = dense_offsets(
            period_s,
            arc_s=float(payload["arc_s"]),
            arc_sample_s=float(payload["arc_sample_s"]),
            period_sample_s=float(payload["period_sample_s"]),
        )
        t_eval = et0 + offsets
    else:
        t_eval = np.array([end], dtype=np.float64)
    result = model.propagate(
        initial,
        (et0, end),
        t_eval=t_eval,
        initial_step=float(payload["max_step"]),
        max_steps=int(payload["max_steps"]),
    )
    states = np.asarray(result["states"], dtype=np.float64)
    times = np.asarray(result["time"], dtype=np.float64) - et0
    return {
        "key": spec.key,
        "spec": asdict(spec),
        "states": states.tolist(),
        "times_s": times.tolist(),
        "terminal": states[-1].tolist(),
        "flux_t0": _shadow_flux(spec.shadow_bodies, model, et0, initial),
        "elapsed_s": time.perf_counter() - started,
    }


def _t0_rows(
    spice: SPICEManager,
    et0: float,
    seed_j2000: FloatArray,
    args: argparse.Namespace,
) -> list[dict[str, Any]]:
    """计算各算例在初始时刻的确定性差分加速度。"""
    sun = np.asarray(spice.get_body_state("SUN", et0, "J2000", "EARTH"), dtype=float)[:3]
    r_sun_km = float(np.linalg.norm(seed_j2000[:3] - sun))
    full_sun_scale = SOLAR_PRESSURE_1AU * (AU_KM / r_sun_km) ** 2
    rows: list[dict[str, Any]] = []
    for shadow_bodies in ((), DEFAULT_SHADOW_BODIES):
        target_force = _build_cannonball_force(
            args.target_area_to_mass,
            args.target_cr,
            shadow_bodies,
        )
        target_acceleration = (
            np.asarray(target_force.compute_acceleration(et0, seed_j2000), dtype=float) * 1000.0
        )
        target_flux = _flux_from_acceleration(
            target_acceleration,
            full_sun_scale,
            args.target_area_to_mass,
            args.target_cr,
        )
        for delta_cr in args.cr_deltas:
            tracker_cr = args.target_cr + float(delta_cr)
            tracker_force = _build_cannonball_force(
                args.tracker_area_to_mass,
                tracker_cr,
                shadow_bodies,
            )
            coefficient = differential_coefficient(
                args.target_area_to_mass,
                args.target_cr,
                args.tracker_area_to_mass,
                tracker_cr,
            )
            norms: list[float] = []
            fluxes: list[float] = []
            vectors: list[FloatArray] = []
            for separation_km in args.separations_km:
                tracker_state = _tracker_state(spice, seed_j2000, et0, separation_km)
                tracker_acceleration = (
                    np.asarray(
                        tracker_force.compute_acceleration(et0, tracker_state),
                        dtype=float,
                    )
                    * 1000.0
                )
                difference = tracker_acceleration - target_acceleration
                norms.append(float(np.linalg.norm(difference)))
                fluxes.append(
                    _flux_from_acceleration(
                        tracker_acceleration,
                        full_sun_scale,
                        args.tracker_area_to_mass,
                        tracker_cr,
                    )
                )
                vectors.append(difference)
            nominal_index = min(
                range(len(args.separations_km)),
                key=lambda index: abs(args.separations_km[index] - 1.0),
            )
            analytic = full_sun_scale * abs(coefficient) * target_flux
            rows.append(
                {
                    "shadow": "on" if shadow_bodies else "off",
                    "shadow_bodies": list(shadow_bodies),
                    "target_area_to_mass": float(args.target_area_to_mass),
                    "target_cr": float(args.target_cr),
                    "tracker_area_to_mass": float(args.tracker_area_to_mass),
                    "tracker_cr": float(tracker_cr),
                    "delta_cr": float(delta_cr),
                    "target_coefficient": effective_coefficient(
                        args.target_area_to_mass,
                        args.target_cr,
                    ),
                    "tracker_coefficient": effective_coefficient(
                        args.tracker_area_to_mass,
                        tracker_cr,
                    ),
                    "coefficient_difference": coefficient,
                    "r_sun_km": r_sun_km,
                    "target_flux_t0": target_flux,
                    "tracker_flux_t0": fluxes[nominal_index],
                    "target_acceleration_norm_m_s2": float(np.linalg.norm(target_acceleration)),
                    "tracker_acceleration_norm_m_s2": float(
                        np.linalg.norm(vectors[nominal_index] + target_acceleration)
                    ),
                    "differential_acceleration_m_s2": vectors[nominal_index].tolist(),
                    "differential_acceleration_norm_m_s2": norms[nominal_index],
                    "differential_acceleration_analytic_m_s2": analytic,
                    "separation_spread_m_s2": max(norms) - min(norms),
                    "separation_km": float(args.separations_km[nominal_index]),
                }
            )
    return rows


def _flux_from_acceleration(
    acceleration_m_s2: FloatArray,
    full_sun_scale: float,
    area_to_mass: float,
    cr: float,
) -> float:
    """由光压加速度模长反算阴影光照份额。"""
    denominator = full_sun_scale * area_to_mass * cr
    if denominator <= 0.0:
        return 0.0
    value = float(np.linalg.norm(acceleration_m_s2)) / denominator
    return min(1.0, max(0.0, value))


def _build_specs(args: argparse.Namespace, period_s: float) -> list[TrajectorySpec]:
    """按扫描设置构造全部轨迹配置。

    一周期与十周期的对照轨迹都取 ``_baseline_separation`` 指定的基准间隔。
    """
    specs: list[TrajectorySpec] = []
    shadows = ((), DEFAULT_SHADOW_BODIES)
    baseline_separation = _baseline_separation(args.separations_km)
    baseline_tag = _separation_tag(baseline_separation)
    for shadow_bodies in shadows:
        tag = "on" if shadow_bodies else "off"
        specs.append(
            TrajectorySpec(
                key=f"target_1p_{tag}",
                role="target",
                shadow_bodies=shadow_bodies,
                area_to_mass=float(args.target_area_to_mass),
                cr=float(args.target_cr),
                separation_km=0.0,
                periods=1,
                earth_degree=int(args.earth_degree),
                moon_degree=int(args.moon_degree),
                dense=True,
            )
        )
        specs.append(
            TrajectorySpec(
                key=f"control_1p_{baseline_tag}_{tag}",
                role="control",
                shadow_bodies=shadow_bodies,
                area_to_mass=float(args.target_area_to_mass),
                cr=float(args.target_cr),
                separation_km=float(baseline_separation),
                periods=1,
                earth_degree=int(args.earth_degree),
                moon_degree=int(args.moon_degree),
                dense=False,
            )
        )
        for separation_km, delta_cr in _one_period_pairs(args):
            specs.append(
                TrajectorySpec(
                    key=(
                        f"tracker_1p_{_separation_tag(separation_km)}_{tag}"
                        f"_dcr{_delta_tag(delta_cr)}"
                    ),
                    role="tracker",
                    shadow_bodies=shadow_bodies,
                    area_to_mass=float(args.tracker_area_to_mass),
                    cr=float(args.target_cr) + float(delta_cr),
                    separation_km=float(separation_km),
                    periods=1,
                    earth_degree=int(args.earth_degree),
                    moon_degree=int(args.moon_degree),
                    dense=False,
                )
            )
        if not args.skip_ten_period:
            specs.append(
                TrajectorySpec(
                    key=f"target_10p_{tag}",
                    role="target",
                    shadow_bodies=shadow_bodies,
                    area_to_mass=float(args.target_area_to_mass),
                    cr=float(args.target_cr),
                    separation_km=0.0,
                    periods=int(args.ten_periods),
                    earth_degree=int(args.ten_earth_degree),
                    moon_degree=int(args.ten_moon_degree),
                    dense=False,
                )
            )
            specs.append(
                TrajectorySpec(
                    key=f"control_10p_{baseline_tag}_{tag}",
                    role="control",
                    shadow_bodies=shadow_bodies,
                    area_to_mass=float(args.target_area_to_mass),
                    cr=float(args.target_cr),
                    separation_km=float(baseline_separation),
                    periods=int(args.ten_periods),
                    earth_degree=int(args.ten_earth_degree),
                    moon_degree=int(args.ten_moon_degree),
                    dense=False,
                )
            )
            specs.append(
                TrajectorySpec(
                    key=f"tracker_10p_{baseline_tag}_{tag}_dcr0",
                    role="tracker",
                    shadow_bodies=shadow_bodies,
                    area_to_mass=float(args.tracker_area_to_mass),
                    cr=float(args.target_cr),
                    separation_km=float(baseline_separation),
                    periods=int(args.ten_periods),
                    earth_degree=int(args.ten_earth_degree),
                    moon_degree=int(args.ten_moon_degree),
                    dense=False,
                )
            )
    if period_s <= 0.0:
        raise ValueError("周期须为正")
    return specs


def _baseline_separation(separations_km: list[float]) -> float:
    """返回最接近 1 km 的扫描间隔，作为基准算例。"""
    return float(min(separations_km, key=lambda value: abs(float(value) - 1.0)))


def _one_period_pairs(args: argparse.Namespace) -> list[tuple[float, float]]:
    """返回一周期扫描的间隔与 Cr 差组合。"""
    if args.full_cr_cross:
        return [
            (float(separation_km), float(delta_cr))
            for separation_km in args.separations_km
            for delta_cr in args.cr_deltas
        ]
    pairs = [(float(separation_km), 0.0) for separation_km in args.separations_km]
    baseline_separation = _baseline_separation(args.separations_km)
    for delta_cr in args.cr_deltas:
        if float(delta_cr) == 0.0:
            continue
        pairs.append((baseline_separation, float(delta_cr)))
    return pairs


def _separation_tag(separation_km: float) -> str:
    """把间隔转成稳定的键片段。"""
    return f"{float(separation_km):g}".replace(".", "p")


def _delta_tag(delta_cr: float) -> str:
    """把 Cr 差转成稳定的键片段。"""
    return f"{float(delta_cr):g}".replace(".", "p")


def _run_specs(
    specs: list[TrajectorySpec],
    common: dict[str, Any],
    jobs: int,
) -> dict[str, dict[str, Any]]:
    """并行传播全部轨迹并按 key 索引。"""
    payloads = [{"spec": asdict(spec), **common} for spec in specs]
    if jobs == 1 or len(payloads) == 1:
        results = [_run_trajectory(payload) for payload in payloads]
    else:
        # 父进程已加载 SPICE 内核，fork 会让子进程共享 DAF 文件偏移。
        # 用 spawn 保证每个子进程独立打开内核文件。
        context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=jobs, mp_context=context) as executor:
            results = list(executor.map(_run_trajectory, payloads))
    return {result["key"]: result for result in results}


def _relative_metrics(
    target_terminal: npt.ArrayLike,
    tracker_terminal: npt.ArrayLike,
    control_terminal: npt.ArrayLike | None,
    separation_km: float,
) -> dict[str, float | None]:
    """计算失配相对状态与对照相对状态。

    没有同参数对照轨迹时，对照字段与差分光压归因字段返回 ``None``。
    """
    target = np.asarray(target_terminal, dtype=float)
    tracker = np.asarray(tracker_terminal, dtype=float)
    relative_position = tracker[:3] - target[:3]
    relative_velocity = tracker[3:6] - target[3:6]
    metrics: dict[str, float | None] = {
        "relative_position_km": float(np.linalg.norm(relative_position)),
        "relative_velocity_m_s": float(np.linalg.norm(relative_velocity)) * 1000.0,
        "separation_change_km": float(np.linalg.norm(relative_position)) - float(separation_km),
        "control_relative_position_km": None,
        "control_relative_velocity_m_s": None,
        "srp_induced_position_km": None,
        "srp_induced_velocity_m_s": None,
    }
    if control_terminal is None:
        return metrics
    control = np.asarray(control_terminal, dtype=float)
    control_position = control[:3] - target[:3]
    control_velocity = control[3:6] - target[3:6]
    metrics["control_relative_position_km"] = float(np.linalg.norm(control_position))
    metrics["control_relative_velocity_m_s"] = float(np.linalg.norm(control_velocity)) * 1000.0
    metrics["srp_induced_position_km"] = float(np.linalg.norm(relative_position - control_position))
    metrics["srp_induced_velocity_m_s"] = (
        float(np.linalg.norm(relative_velocity - control_velocity)) * 1000.0
    )
    return metrics


def _level_rows(
    results: dict[str, dict[str, Any]],
    args: argparse.Namespace,
    *,
    periods: int,
    level: str,
) -> list[dict[str, Any]]:
    """汇总一周期或十周期的相对漂移表。"""
    rows: list[dict[str, Any]] = []
    baseline_separation = _baseline_separation(args.separations_km)
    baseline_tag = _separation_tag(baseline_separation)
    for shadow_bodies in ((), DEFAULT_SHADOW_BODIES):
        tag = "on" if shadow_bodies else "off"
        if level == "one_period":
            target_key = f"target_1p_{tag}"
            pairs = _one_period_pairs(args)
        else:
            target_key = f"target_10p_{tag}"
            pairs = [(baseline_separation, 0.0)]
        target_terminal = np.asarray(results[target_key]["terminal"], dtype=float)
        for separation_km, delta_cr in pairs:
            separation_tag = _separation_tag(separation_km)
            if level == "one_period":
                tracker_key = f"tracker_1p_{separation_tag}_{tag}_dcr{_delta_tag(delta_cr)}"
                control_key = f"control_1p_{separation_tag}_{tag}"
            else:
                tracker_key = f"tracker_10p_{baseline_tag}_{tag}_dcr0"
                control_key = f"control_10p_{baseline_tag}_{tag}"
            if tracker_key not in results:
                raise KeyError(f"结果缺少轨迹 {tracker_key}")
            tracker_terminal = np.asarray(results[tracker_key]["terminal"], dtype=float)
            control_terminal = (
                np.asarray(results[control_key]["terminal"], dtype=float)
                if control_key in results
                else None
            )
            metrics = _relative_metrics(
                target_terminal,
                tracker_terminal,
                control_terminal,
                separation_km,
            )
            rows.append(
                {
                    "level": level,
                    "periods": int(periods),
                    "shadow": tag,
                    "shadow_bodies": list(shadow_bodies),
                    "separation_km": float(separation_km),
                    "delta_cr": float(delta_cr),
                    "tracker_cr": float(args.target_cr) + float(delta_cr),
                    "target_key": target_key,
                    "tracker_key": tracker_key,
                    "control_key": control_key if control_terminal is not None else None,
                    "target_terminal": target_terminal.tolist(),
                    "tracker_terminal": tracker_terminal.tolist(),
                    "control_terminal": control_terminal.tolist()
                    if control_terminal is not None
                    else None,
                    **metrics,
                }
            )
    return rows


def _differential_samples(
    et0: float,
    times_s: npt.ArrayLike,
    states: npt.ArrayLike,
    target_force: Any,
    tracker_force: Any,
) -> FloatArray:
    """沿目标轨迹逐点计算同位置差分加速度，单位 m/s2。"""
    times = np.asarray(times_s, dtype=float)
    state_array = np.asarray(states, dtype=float)
    if times.shape != (state_array.shape[0],):
        raise ValueError("times_s 与 states 的采样数不一致")
    accelerations = np.empty((times.size, 3), dtype=float)
    for index, (offset, state) in enumerate(zip(times, state_array, strict=True)):
        et = float(et0) + float(offset)
        target = np.asarray(target_force.compute_acceleration(et, state), dtype=float)
        tracker = np.asarray(tracker_force.compute_acceleration(et, state), dtype=float)
        accelerations[index] = (tracker - target) * 1000.0
    return accelerations


def _noise_rows(
    results: dict[str, dict[str, Any]],
    args: argparse.Namespace,
    et0: float,
) -> list[dict[str, Any]]:
    """积分差分加速度并给出过程噪声换算表。"""
    rows: list[dict[str, Any]] = []
    target_coefficient = effective_coefficient(
        args.target_area_to_mass,
        args.target_cr,
    )
    for shadow_bodies in ((), DEFAULT_SHADOW_BODIES):
        tag = "on" if shadow_bodies else "off"
        target_result = results[f"target_1p_{tag}"]
        times = np.asarray(target_result["times_s"], dtype=float)
        states = np.asarray(target_result["states"], dtype=float)
        target_force = _build_cannonball_force(
            args.target_area_to_mass,
            args.target_cr,
            shadow_bodies,
        )
        arc_mask = times <= float(args.observation_arc_s) + 1e-9
        for delta_cr in args.cr_deltas:
            tracker_cr = float(args.target_cr) + float(delta_cr)
            coefficient = differential_coefficient(
                args.target_area_to_mass,
                args.target_cr,
                args.tracker_area_to_mass,
                tracker_cr,
            )
            tracker_force = _build_cannonball_force(
                args.tracker_area_to_mass,
                tracker_cr,
                shadow_bodies,
            )
            accelerations = _differential_samples(
                et0,
                times,
                states,
                target_force,
                tracker_force,
            )
            windows = {
                "2h": (times[arc_mask], accelerations[arc_mask]),
                "period": (times, accelerations),
            }
            for window_name, (window_times, window_accelerations) in windows.items():
                integral = integrate_delta_v(window_times, window_accelerations)
                noise = process_noise_from_delta_v(integral["norm_m_s"], integral["duration_s"])
                comparison = existing_noise_comparison(
                    integral["norm_m_s"],
                    integral["duration_s"],
                    existing_m_s2=args.existing_process_noise,
                )
                rows.append(
                    {
                        "shadow": tag,
                        "shadow_bodies": list(shadow_bodies),
                        "window": window_name,
                        "delta_cr": float(delta_cr),
                        "tracker_cr": tracker_cr,
                        "coefficient_difference": coefficient,
                        "target_coefficient": target_coefficient,
                        "duration_s": integral["duration_s"],
                        "delta_v_vector_m_s": integral["vector_m_s"],
                        "delta_v_norm_m_s": integral["norm_m_s"],
                        "delta_v_scalar_m_s": integral["scalar_m_s"],
                        "acceleration_rms_m_s2": integral["rms_m_s2"],
                        "q_axis_m2_s3": noise["q_axis_m2_s3"],
                        "sigma_a_axis_m_s2": noise["sigma_a_axis_m_s2"],
                        "q_single_axis_m2_s3": noise["q_single_axis_m2_s3"],
                        "q_pulse_axis_m2_s2": noise["q_pulse_axis_m2_s2"],
                        "q_pulse_total_m2_s2": noise["q_pulse_total_m2_s2"],
                        "existing": comparison,
                    }
                )
    return rows


def _recommendation(rows: list[dict[str, Any]], existing: float) -> dict[str, Any]:
    """按 2 h 观测弧给出过程噪声建议值与区间。

    下界与上界取当前扫描全部有效 2 h 算例的最小与最大 q，并记录实际使用的
    阴影与 Delta Cr 取值。基准算例优先取阴影开启的 Delta Cr 0.3 算例，扫描不含
    该算例时取最接近 0.3 的阴影开启算例。
    """
    arc_rows = [row for row in rows if row["window"] == "2h"]
    if not arc_rows:
        return {"available": False}
    shadow_on = [row for row in arc_rows if row["shadow"] == "on"]
    nominal_candidates = shadow_on or arc_rows
    nominal_row = min(
        nominal_candidates,
        key=lambda row: (abs(float(row["delta_cr"]) - 0.3), row["q_axis_m2_s3"]),
    )
    lower_row = min(arc_rows, key=lambda row: row["q_axis_m2_s3"])
    upper_row = max(arc_rows, key=lambda row: row["q_axis_m2_s3"])
    period_rows = [
        row
        for row in rows
        if row["window"] == "period"
        and row["shadow"] == nominal_row["shadow"]
        and row["delta_cr"] == nominal_row["delta_cr"]
    ]
    period_row = period_rows[0] if period_rows else None
    amplitude_low = 0.7
    amplitude_high = 1.3
    return {
        "available": True,
        "window": "2h",
        "lower": {
            "q_axis_m2_s3": lower_row["q_axis_m2_s3"] * amplitude_low**2,
            "scan_min_q_axis_m2_s3": lower_row["q_axis_m2_s3"],
            "sigma_a_axis_m_s2": lower_row["sigma_a_axis_m_s2"] * amplitude_low,
            "shadow": lower_row["shadow"],
            "delta_cr": lower_row["delta_cr"],
            "selection": "scan_min",
        },
        "nominal": {
            "q_axis_m2_s3": nominal_row["q_axis_m2_s3"],
            "sigma_a_axis_m_s2": nominal_row["sigma_a_axis_m_s2"],
            "shadow": nominal_row["shadow"],
            "delta_cr": nominal_row["delta_cr"],
            "selection": "closest_to_delta_cr_0.3",
        },
        "upper": {
            "q_axis_m2_s3": upper_row["q_axis_m2_s3"] * amplitude_high**2,
            "scan_max_q_axis_m2_s3": upper_row["q_axis_m2_s3"],
            "sigma_a_axis_m_s2": upper_row["sigma_a_axis_m_s2"] * amplitude_high,
            "shadow": upper_row["shadow"],
            "delta_cr": upper_row["delta_cr"],
            "selection": "scan_max",
        },
        "amplitude_uncertainty": [amplitude_low, amplitude_high],
        "existing_m_s2": float(existing),
        "existing_ratio_sqrt_psd": nominal_row["existing"]["sqrt_psd_ratio"],
        "existing_ratio_constant": nominal_row["existing"]["constant_acceleration_ratio"],
        "existing_ratio_q_direct": nominal_row["existing"]["q_direct_ratio"],
        "consistent_as_sqrt_psd": nominal_row["existing"]["consistent_as_sqrt_psd"],
        "consistent_as_constant_acceleration": nominal_row["existing"][
            "consistent_as_constant_acceleration"
        ],
        "consistent_as_q_direct": nominal_row["existing"]["consistent_as_q_direct"],
        "period_delta_v_norm_m_s": period_row["delta_v_norm_m_s"] if period_row else None,
        "period_q_axis_m2_s3": period_row["q_axis_m2_s3"] if period_row else None,
        "period_ratio_q_direct": period_row["existing"]["q_direct_ratio"] if period_row else None,
        "period_consistent_as_q_direct": period_row["existing"]["consistent_as_q_direct"]
        if period_row
        else None,
    }


def _config_payload(
    args: argparse.Namespace,
    seed: Any,
    et0: float,
    period_s: float,
    elapsed: float,
) -> dict[str, Any]:
    """组装 JSON 与结果表共用的配置字段。"""
    return {
        "epoch": str(args.epoch),
        "et0": float(et0),
        "period_s": float(period_s),
        "period_days": float(period_s) / 86400.0,
        "grid": int(seed.grid),
        "amplitude": float(seed.amplitude),
        "rotation_number": float(seed.rotation_number),
        "period_tu": float(seed.period_tu),
        "target_area_to_mass": float(args.target_area_to_mass),
        "tracker_area_to_mass": float(args.tracker_area_to_mass),
        "target_cr": float(args.target_cr),
        "cr_deltas": [float(value) for value in args.cr_deltas],
        "separations_km": [float(value) for value in args.separations_km],
        "baseline_separation_km": float(_baseline_separation(args.separations_km)),
        "shadow_bodies": list(DEFAULT_SHADOW_BODIES),
        "earth_degree": int(args.earth_degree),
        "moon_degree": int(args.moon_degree),
        "ten_earth_degree": int(args.ten_earth_degree),
        "ten_moon_degree": int(args.ten_moon_degree),
        "ten_periods": int(args.ten_periods),
        "full_cr_cross": bool(args.full_cr_cross),
        "observation_arc_s": float(args.observation_arc_s),
        "arc_sample_s": float(args.arc_sample_s),
        "period_sample_s": float(args.period_sample_s),
        "rtol": float(args.rtol),
        "atol_applied": False,
        "max_step": float(args.max_step),
        "max_steps": int(args.max_steps),
        "existing_process_noise_m_s2": float(args.existing_process_noise),
        "solar_pressure_1au_n_m2": float(SOLAR_PRESSURE_1AU),
        "au_km": float(AU_KM),
        "jobs": int(args.jobs),
        "quick": bool(args.quick),
        "wall_elapsed_s": float(elapsed),
    }


def run_study(args: argparse.Namespace) -> dict[str, Any]:
    """运行差分光压扫描并返回配置、结果表与过程噪声建议。"""
    started = time.perf_counter()
    seed = build_quasi_dro_seed()
    spice = SPICEManager()
    load_design_kernels(spice)
    et0 = float(spice.utc_to_et(str(args.epoch)))
    dynamics = CR3BPDynamics(earth_moon_system())
    synodic = SynodicJ2000System(dynamics.system, spice)
    frame = _synodic_frame(synodic, et0)
    period_s = _period_seconds(frame, dynamics, float(seed.period_tu))
    seed_j2000 = _seed_j2000(frame, seed.section_synodic, et0)
    t0_rows = _t0_rows(spice, et0, seed_j2000, args)
    specs = _build_specs(args, period_s)
    common = {
        "et0": et0,
        "period_s": period_s,
        "seed_j2000": np.asarray(seed_j2000, dtype=float).tolist(),
        "rtol": float(args.rtol),
        "max_step": float(args.max_step),
        "max_steps": int(args.max_steps),
        "arc_s": float(args.observation_arc_s),
        "arc_sample_s": float(args.arc_sample_s),
        "period_sample_s": float(args.period_sample_s),
    }
    results = _run_specs(specs, common, max(1, int(args.jobs)))
    one_period = _level_rows(results, args, periods=1, level="one_period")
    ten_period = (
        []
        if args.skip_ten_period
        else _level_rows(results, args, periods=int(args.ten_periods), level="ten_period")
    )
    noise_rows = _noise_rows(results, args, et0)
    recommendation = _recommendation(noise_rows, args.existing_process_noise)
    elapsed = time.perf_counter() - started
    config = _config_payload(args, seed, et0, period_s, elapsed)
    return {
        "config": config,
        "model_notes": _model_notes_markdown(config),
        "t0": t0_rows,
        "one_period": one_period,
        "ten_period": ten_period,
        "noise": {
            "observation_arc_s": float(args.observation_arc_s),
            "rows": noise_rows,
            "recommendation": recommendation,
        },
        "elapsed": {
            "wall_s": elapsed,
            "jobs": int(args.jobs),
            "trajectories": len(specs),
        },
    }


def _model_notes_markdown(config: dict[str, Any]) -> list[str]:
    """返回结果表开头的模型说明行。"""
    ten_periods = int(config["ten_periods"])
    ten_text = "十周期" if ten_periods == 10 else f"{ten_periods} 周期"
    return [
        "常数取仓库力路径的 `SOLAR_PRESSURE_1AU = 4.559821e-6 N/m2`，",
        "由参考辐照度 1367 W/m2 除以光速派生。",
        "太阳辐照度不随太阳活动、日心纬度与光谱变化。",
        "",
        "参考轨迹为 33 点、0.0255 法向振幅、截面相位 1.5 pi 的拟 DRO 种子，",
        "2026-01-01T00:00:00 UTC 历元，地心 J2000 全模型开环传播。",
        f"一周期用地球 {config['earth_degree']} 阶、月球 {config['moon_degree']} 阶，"
        f"{ten_text}用地球 {config['ten_earth_degree']} 阶、月球"
        f" {config['ten_moon_degree']} 阶。",
        "",
        f"目标固定 A/m {config['target_area_to_mass']:g} m2/kg、"
        f"Cr {config['target_cr']:g}。追踪器 A/m"
        f" {config['tracker_area_to_mass']:g} m2/kg，Cr 取"
        f" {config['target_cr']:g} 加 Delta Cr。初始间隔沿目标相对月球的"
        "径向，相对速度为零。",
        "阴影开启时使用地球与月球圆锥阴影，关闭时光照份额恒为 1。",
        "",
        "差分加速度是追踪器减目标的炮弹光压加速度之差。",
        "过程噪声换算同时给出连续白噪声 PSD q 与每弧段脉冲 Q。",
        "三维速度增量按各向同性假设换算每轴量，单轴量另列。",
    ]


def _fmt(value: float | None, digits: int = 6) -> str:
    """格式化普通浮点数，缺失值显示为短横线。"""
    if value is None:
        return "-"
    if not math.isfinite(float(value)):
        return "nan"
    return f"{float(value):.{digits}f}"


def _fmt_sci(value: float | None, digits: int = 6) -> str:
    """格式化科学计数法浮点数，缺失值显示为短横线。"""
    if value is None:
        return "-"
    if not math.isfinite(float(value)):
        return "nan"
    return f"{float(value):.{digits}e}"


def _table_line(cells: list[str]) -> str:
    """返回一行 Markdown 表格。"""
    return "| " + " | ".join(cells) + " |"


def _shadow_effect_identical(rows: list[dict[str, Any]]) -> bool:
    """判断同一间隔与同一 Cr 差下，阴影开与关的结果是否在打印精度内相同。"""
    keyed = {(row["separation_km"], row["delta_cr"], row["shadow"]): row for row in rows}
    compared = False
    for (separation_km, delta_cr, shadow), row in keyed.items():
        if shadow != "on":
            continue
        other = keyed.get((separation_km, delta_cr, "off"))
        if other is None:
            continue
        compared = True
        if not math.isclose(
            row["relative_position_km"],
            other["relative_position_km"],
            rel_tol=1e-9,
            abs_tol=1e-9,
        ):
            return False
    return compared


def _nominal_level_row(
    rows: list[dict[str, Any]],
    separation_km: float,
) -> dict[str, Any] | None:
    """返回指定基准间隔、Delta Cr 0、阴影开的名义行。"""
    target = float(separation_km)
    for row in rows:
        if (
            abs(float(row["separation_km"]) - target) < 1e-12
            and abs(float(row["delta_cr"])) < 1e-15
            and row["shadow"] == "on"
        ):
            return row
    return None


def format_markdown(payload: dict[str, Any]) -> str:
    """把研究结果格式化为 Markdown。"""
    config = payload["config"]
    ten_periods = int(config["ten_periods"])
    ten_period_text = "十周期" if ten_periods == 10 else f"{ten_periods} 周期"
    baseline_separation = config.get("baseline_separation_km")
    if baseline_separation is None:
        baseline_separation = _baseline_separation(
            [float(value) for value in config["separations_km"]]
        )
    baseline_separation = float(baseline_separation)
    lines: list[str] = []
    lines.append("# 差分光压与过程噪声标定（#960）")
    lines.append("")
    lines.append("## 结论")
    lines.append("")
    t0_rows = payload["t0"]
    nominal_t0 = [
        row for row in t0_rows if row["shadow"] == "on" and abs(row["delta_cr"] - 0.0) < 1e-15
    ]
    if nominal_t0:
        row = nominal_t0[0]
        differential = row["differential_acceleration_norm_m_s2"]
        absolute = row["target_acceleration_norm_m_s2"]
        prefix = (
            f"目标 A/m {config['target_area_to_mass']:g} m2/kg、"
            f"追踪器 {config['tracker_area_to_mass']:g} m2/kg、"
            f"两者 Cr {config['target_cr']:g} 时，"
            f"t0 差分光压加速度为 {_fmt_sci(differential)} m/s2"
        )
        if absolute > 0.0 and math.isfinite(float(absolute)):
            ratio = differential / absolute
            lines.append(
                prefix + f"，约为绝对光压 {_fmt_sci(absolute)} m/s2 的 {_fmt(ratio, 3)} 倍。"
            )
            if abs(ratio - 1.0) < 1e-6:
                lines.append(
                    "此时追踪器 A/m 是目标的两倍且 Cr 相同，差分加速度在数值上等于目标的绝对光压。"
                )
        else:
            lines.append(prefix + "，目标绝对光压为零，不计算与绝对光压的比值。")
    delta_values = [float(value) for value in config["cr_deltas"]]
    if delta_values:
        max_delta_cr = max(delta_values)
        max_rows = [
            row
            for row in t0_rows
            if row["shadow"] == "on" and abs(float(row["delta_cr"]) - max_delta_cr) < 1e-15
        ]
        if max_rows:
            maximum = max_rows[0]["differential_acceleration_norm_m_s2"]
            if max_delta_cr == 0.0:
                lines.append(
                    f"本次扫描最大 Delta Cr 为 0，t0 差分加速度为 {_fmt_sci(maximum)} m/s2。"
                )
            else:
                lines.append(
                    f"Delta Cr {max_delta_cr:g} 时 t0 差分加速度为 {_fmt_sci(maximum)} m/s2。"
                )
    one_nominal = _nominal_level_row(payload["one_period"], baseline_separation)
    if one_nominal is not None:
        lines.append(
            f"{baseline_separation:g} km 基准算例、Delta Cr 0、阴影开时，一周期相对位置"
            f" {_fmt(one_nominal['relative_position_km'], 3)} km，"
            f"相对速度 {_fmt(one_nominal['relative_velocity_m_s'], 3)} m/s，"
            f"差分光压归因位置 {_fmt(one_nominal['srp_induced_position_km'], 3)} km，"
            f"速度 {_fmt(one_nominal['srp_induced_velocity_m_s'], 3)} m/s。"
        )
    ten_nominal = _nominal_level_row(payload["ten_period"], baseline_separation)
    if ten_nominal is not None:
        lines.append(
            f"{ten_period_text}相对位置"
            f" {_fmt(ten_nominal['relative_position_km'], 3)} km，"
            f"相对速度 {_fmt(ten_nominal['relative_velocity_m_s'], 3)} m/s，"
            f"差分光压归因位置 {_fmt(ten_nominal['srp_induced_position_km'], 3)} km，"
            f"速度 {_fmt(ten_nominal['srp_induced_velocity_m_s'], 3)} m/s。"
        )
    recommendation = payload["noise"]["recommendation"]
    if recommendation.get("available"):
        lines.append(
            "按 2 h 观测弧，建议连续白噪声 "
            f"q = {_fmt_sci(recommendation['nominal']['q_axis_m2_s3'])} m2/s3，"
            f"即 sigma_a = {_fmt_sci(recommendation['nominal']['sigma_a_axis_m_s2'])} m/s2，"
            f"区间为 q {_fmt_sci(recommendation['lower']['q_axis_m2_s3'])} 到"
            f" {_fmt_sci(recommendation['upper']['q_axis_m2_s3'])} m2/s3。"
            f"基准算例取阴影 {recommendation['nominal']['shadow']}、"
            f"Delta Cr {recommendation['nominal']['delta_cr']:g}。"
        )
        consistent = (
            recommendation["consistent_as_sqrt_psd"]
            and recommendation["consistent_as_constant_acceleration"]
        )
        existing = _fmt_sci(recommendation["existing_m_s2"])
        if consistent:
            lines.append(f"现有 {existing} m/s2 的过程噪声可以覆盖差分光压速度增量。")
        else:
            ratio_psd = _fmt(recommendation["existing_ratio_sqrt_psd"], 1)
            ratio_constant = _fmt(recommendation["existing_ratio_constant"], 1)
            lines.append(
                f"现有 {existing} m/s2 的过程噪声不能覆盖差分光压速度增量。"
                f"按 sqrt PSD 的解释，所需量级是现有的 {ratio_psd} 倍。"
                f"按恒定加速度的解释，所需量级是现有的 {ratio_constant} 倍。"
            )
            if recommendation["consistent_as_q_direct"]:
                if recommendation["period_consistent_as_q_direct"]:
                    lines.append(
                        "若该数字实际是 q，单位应为 m2/s3，则 2 h 弧与整周期"
                        "都能覆盖，现有量级在 q 的解释下自洽。"
                    )
                else:
                    period_ratio = _fmt(recommendation["period_ratio_q_direct"], 2)
                    lines.append(
                        "若该数字实际是 q，单位应为 m2/s3，则 2 h 弧可以覆盖，"
                        f"整周期所需 q 是现有的 {period_ratio} 倍。"
                    )
            else:
                q_ratio = _fmt(recommendation["existing_ratio_q_direct"], 2)
                lines.append(
                    "即使把该数字直接当作 q，单位应为 m2/s3，2 h 弧也不足，"
                    f"所需 q 是现有的 {q_ratio} 倍。"
                )
    lines.append("")
    lines.append("## 定义")
    lines.append("")
    lines.extend(_model_notes_markdown(config))
    lines.append("")
    lines.append("### 配置")
    lines.append("")
    lines.append(_table_line(["项", "值"]))
    lines.append(_table_line(["---", "---"]))
    for name, value in (
        ("历元", config["epoch"]),
        ("一周期", f"{_fmt(config['period_s'], 3)} s 或 {_fmt(config['period_days'], 6)} d"),
        ("一周期阶次", f"地球 {config['earth_degree']}，月球 {config['moon_degree']}"),
        (
            "长弧阶次",
            f"地球 {config['ten_earth_degree']}，月球 {config['ten_moon_degree']}",
        ),
        ("目标 A/m", f"{config['target_area_to_mass']} m2/kg"),
        ("追踪器 A/m", f"{config['tracker_area_to_mass']} m2/kg"),
        ("目标 Cr", f"{config['target_cr']}"),
        ("Delta Cr 扫描", ", ".join(f"{value:g}" for value in config["cr_deltas"])),
        (
            "初始间隔",
            ", ".join(f"{value:g}" for value in config["separations_km"]) + " km",
        ),
        ("基准间隔", f"{baseline_separation:g} km"),
        ("观测弧", f"{_fmt(config['observation_arc_s'], 0)} s"),
        ("传播容差", f"rtol {_fmt_sci(config['rtol'])}"),
        ("最大步长", f"{_fmt(config['max_step'], 0)} s"),
        ("并行进程", f"{config['jobs']}"),
        ("墙钟时间", f"{_fmt(config['wall_elapsed_s'], 1)} s"),
    ):
        lines.append(_table_line([name, str(value)]))
    lines.append("")
    lines.append(
        "复现命令为 `.venv/bin/python scripts/research/differential_srp_noise.py "
        "--output <markdown> --json <json>`，加 `--quick` 可做低阶冒烟。"
    )
    lines.append("")
    lines.append("## t0 确定性差分加速度")
    lines.append("")
    separation_text = "、".join(f"{value:g}" for value in config["separations_km"])
    lines.append(
        "数值为目标轨道初始状态处的追踪器减目标光压加速度，单位 m/s2。"
        f"分离散布是 {separation_text} km 各初始间隔之间的最大值减最小值。"
    )
    if t0_rows:
        r_sun_au = t0_rows[0]["r_sun_km"] / config["au_km"]
        lines.append(f"本历元日心距为 {_fmt(r_sun_au, 6)} AU，表中数值已按平方反比换算到该距离。")
    lines.append(
        "绝对光压列是目标单个航天器的光压加速度，差分光压列是追踪器减目标，两者不是同一个量。"
    )
    lines.append("")
    lines.append(
        _table_line(
            [
                "Delta Cr",
                "追踪器 Cr",
                "Delta (Cr A/m) m2/kg",
                "阴影",
                "目标光照份额",
                "差分加速度 m/s2",
                "分离散布 m/s2",
                "绝对光压 m/s2",
            ]
        )
    )
    lines.append(_table_line(["---"] * 8))
    for row in t0_rows:
        lines.append(
            _table_line(
                [
                    f"{row['delta_cr']:g}",
                    f"{row['tracker_cr']:g}",
                    _fmt(row["coefficient_difference"], 6),
                    row["shadow"],
                    _fmt(row["target_flux_t0"], 6),
                    _fmt_sci(row["differential_acceleration_norm_m_s2"]),
                    _fmt_sci(row["separation_spread_m_s2"]),
                    _fmt_sci(row["target_acceleration_norm_m_s2"]),
                ]
            )
        )
    lines.append("")
    lines.append("## 一周期相对漂移")
    lines.append("")
    lines.append(
        "相对位置与相对速度是末时刻追踪器减目标的状态模长。"
        "间隔变化是末时刻相对距离减初始间隔。"
        "差分光压位置与速度是失配相对状态减同参数对照相对状态后的模长，"
        "消去共同引力项。对照轨迹只在基准间隔传播，其他间隔的差分光压列"
        "显示短横线。其他间隔的归因可按 "
        f"{baseline_separation:g} km 基准算例平移，依据是 t0 差分加速度的"
        "分离散布远小于加速度本身。"
    )
    lines.append("")
    lines.extend(_format_level_table(payload["one_period"]))
    if _shadow_effect_identical(payload["one_period"]):
        lines.append("")
        lines.append("本历元一周期内阴影开与关数值相同，说明该弧段未进入阴影。")
    lines.append("")
    lines.append(f"## {ten_period_text}相对漂移")
    lines.append("")
    if payload["ten_period"]:
        lines.append(
            f"{ten_period_text}用地球 {config['ten_earth_degree']} 阶、月球"
            f" {config['ten_moon_degree']} 阶降阶模型，间隔"
            f" {baseline_separation:g} km，Delta Cr 0。"
            "差分光压归因的处理方式与一周期表相同，是失配轨迹与同参数对照轨迹的"
            "相对状态差，模长可以大于总相对距离。"
        )
        lines.append("")
        lines.extend(_format_level_table(payload["ten_period"]))
    else:
        lines.append(f"本次运行跳过{ten_period_text}。")
    lines.append("")
    lines.append("## 每弧段速度增量与过程噪声")
    lines.append("")
    lines.append(
        "Delta v 矢量是差分加速度沿目标轨迹的矢量积分，Delta v 标量是逐点模长的积分。"
        "q 是连续白噪声加速度 PSD，sigma_a 是 sqrt(q)，两者按三维各向同性"
        "把矢量模折算到每轴。每弧段脉冲总量 Q_total = Delta v^2，表中 Q 每轴是"
        "各向同性折算后的对角元。这里把差分光压当作未建模加速度，用 q 覆盖"
        "一个弧段内的速度增量，属于保守的取法，不是统计噪声估计。"
    )
    lines.append("")
    lines.append(
        _table_line(
            [
                "窗口",
                "Delta Cr",
                "阴影",
                "时长 s",
                "Delta v 矢量 m/s",
                "Delta v 标量 m/s",
                "q m2/s3",
                "sigma_a m/s2",
                "Q 每轴 m2/s2",
            ]
        )
    )
    lines.append(_table_line(["---"] * 9))
    for row in payload["noise"]["rows"]:
        lines.append(
            _table_line(
                [
                    row["window"],
                    f"{row['delta_cr']:g}",
                    row["shadow"],
                    _fmt(row["duration_s"], 0),
                    _fmt_sci(row["delta_v_norm_m_s"]),
                    _fmt_sci(row["delta_v_scalar_m_s"]),
                    _fmt_sci(row["q_axis_m2_s3"]),
                    _fmt_sci(row["sigma_a_axis_m_s2"]),
                    _fmt_sci(row["q_pulse_axis_m2_s2"]),
                ]
            )
        )
    lines.append("")
    lines.append("## 与现有过程噪声的对比")
    lines.append("")
    if recommendation.get("available"):
        lines.append(_table_line(["项", "数值", "说明"]))
        lines.append(_table_line(["---", "---", "---"]))
        lines.append(
            _table_line(
                [
                    "建议 q 每轴",
                    _fmt_sci(recommendation["nominal"]["q_axis_m2_s3"]) + " m2/s3",
                    f"2 h 弧，阴影 {recommendation['nominal']['shadow']}，"
                    f"Delta Cr {recommendation['nominal']['delta_cr']:g}",
                ]
            )
        )
        lines.append(
            _table_line(
                [
                    "建议 sigma_a",
                    _fmt_sci(recommendation["nominal"]["sigma_a_axis_m_s2"]) + " m/s2",
                    "按 q = sigma_a^2 换算",
                ]
            )
        )
        lines.append(
            _table_line(
                [
                    "建议区间",
                    f"{_fmt_sci(recommendation['lower']['q_axis_m2_s3'])} 到"
                    f" {_fmt_sci(recommendation['upper']['q_axis_m2_s3'])} m2/s3",
                    "下界取阴影 "
                    f"{recommendation['lower']['shadow']}、Delta Cr"
                    f" {recommendation['lower']['delta_cr']:g}，上界取阴影"
                    f" {recommendation['upper']['shadow']}、Delta Cr"
                    f" {recommendation['upper']['delta_cr']:g}，另加加速度幅值"
                    " 0.7 到 1.3 倍不确定度",
                ]
            )
        )
        lines.append(
            _table_line(
                [
                    "现有量级",
                    _fmt_sci(recommendation["existing_m_s2"]) + " m/s2",
                    "按 sqrt PSD 的解释，q = 1e-20 m2/s3",
                ]
            )
        )
        lines.append(
            _table_line(
                [
                    "sqrt PSD 比值",
                    _fmt(recommendation["existing_ratio_sqrt_psd"], 1),
                    "差分光压 Delta v 除以现有量级预测的 3D 速度标准差",
                ]
            )
        )
        lines.append(
            _table_line(
                [
                    "恒定加速度比值",
                    _fmt(recommendation["existing_ratio_constant"], 1),
                    "差分光压 Delta v 除以 1e-10 乘 2 h",
                ]
            )
        )
        lines.append(
            _table_line(
                [
                    "q 直接比值（2 h）",
                    _fmt(recommendation["existing_ratio_q_direct"], 2),
                    "把 1e-10 直接当作 q，单位应为 m2/s3",
                ]
            )
        )
        lines.append(
            _table_line(
                [
                    "q 直接比值（整周期）",
                    _fmt(recommendation["period_ratio_q_direct"], 2),
                    "同一解释下的整周期对比",
                ]
            )
        )
        consistent = (
            recommendation["consistent_as_sqrt_psd"]
            and recommendation["consistent_as_constant_acceleration"]
        )
        lines.append("")
        lines.append(
            "0.7 到 1.3 倍按等效系数标定与阴影光照份额误差的保守幅值取，"
            "不是统计置信区间。滤波更新间隔不是 2 h 时取噪声表对应窗口的 q，"
            "不按 2 h 值外推。"
        )
        lines.append("")
        if consistent:
            lines.append(
                "结论。按 sqrt PSD 与恒定加速度两种解释，现有过程噪声都覆盖"
                "差分光压速度增量，现有量级自洽。"
            )
        else:
            lines.append(
                "结论。按题面单位 m/s2 的两种解释，现有过程噪声都低于差分光压"
                "速度增量，现有量级不自洽，建议按上表提高。"
            )
            if recommendation["consistent_as_q_direct"]:
                if recommendation["period_consistent_as_q_direct"]:
                    lines.append(
                        "若该数字实际是 q，单位应为 m2/s3，则 2 h 弧与整周期"
                        "都能覆盖，现有量级在 q 的解释下自洽。"
                    )
                else:
                    period_ratio = _fmt(recommendation["period_ratio_q_direct"], 2)
                    lines.append(
                        "若该数字实际是 q，单位应为 m2/s3，则 2 h 弧可以覆盖，"
                        f"整周期仍不足，整周期所需 q 是现有的 {period_ratio} 倍。"
                    )
            else:
                q_ratio = _fmt(recommendation["existing_ratio_q_direct"], 2)
                lines.append(
                    "即使把该数字直接当作 q，单位应为 m2/s3，2 h 弧也不足，"
                    f"所需 q 是现有的 {q_ratio} 倍。"
                )
            lines.append(
                "若滤波器把每个航天器的光压分别建模，剩余残差可以按等效系数"
                "标定误差缩小，此时 q 应取表中名义值乘残差比例平方。"
            )
    lines.append("")
    lines.append("## 限制")
    lines.append("")
    lines.append("- 单历元结果，不外推到其他季节或太阳方向。")
    lines.append("- 只含炮弹光压，不含 ECOM、姿态、热再辐射、地球反照与 TSI 变化。")
    lines.append("- 阴影使用圆锥本影与半影模型，未含光行时、地球扁率与临边昏暗。")
    lines.append("- 差分加速度的弧段积分按同位置线性化，不重新传播追踪器。")
    lines.append(f"- 长弧月球 {config['ten_moon_degree']} 阶是降阶模型，结果表逐行标注。")
    lines.append(
        "- 一周期按高保真频闪周期计，#948 与 #976 预算表按 CR3BP 周期"
        " 14.752 d 计，绝对数值不可逐项对照。"
    )
    lines.append(
        "- 默认扫描的长弧相对距离对应 #959 的 5815.902 km。与 #976 的"
        " 19206.3 km 对照时注意成员差异，#976 为种子成员，本脚本为 33 点"
        " 0.0255 成员。"
    )
    lines.append("- 6D 编译传播只有 rtol 单容差，atol 不参与误差控制。")
    return "\n".join(lines)


def _format_level_table(rows: list[dict[str, Any]]) -> list[str]:
    """格式化一周期或十周期相对漂移表。"""
    lines = [
        _table_line(
            [
                "间隔 km",
                "Delta Cr",
                "阴影",
                "相对位置 km",
                "相对速度 m/s",
                "间隔变化 km",
                "差分光压位置 km",
                "差分光压速度 m/s",
            ]
        ),
        _table_line(["---"] * 8),
    ]
    for row in rows:
        lines.append(
            _table_line(
                [
                    f"{row['separation_km']:g}",
                    f"{row['delta_cr']:g}",
                    row["shadow"],
                    _fmt(row["relative_position_km"], 3),
                    _fmt(row["relative_velocity_m_s"], 3),
                    _fmt(row["separation_change_km"], 3),
                    _fmt(row["srp_induced_position_km"], 3),
                    _fmt(row["srp_induced_velocity_m_s"], 3),
                ]
            )
        )
    return lines


def _json_safe(value: Any) -> Any:
    """把 numpy 类型转成 JSON 可序列化对象。"""
    if isinstance(value, dict):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    return value


def _require_positive_finite(
    parser: argparse.ArgumentParser,
    name: str,
    value: float,
) -> None:
    """校验正有限参数。"""
    if not math.isfinite(float(value)) or float(value) <= 0.0:
        parser.error(f"{name} 须为正有限值，当前 {value}")


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """解析命令行参数并应用 quick 预设。"""
    parser = argparse.ArgumentParser(description="差分光压与过程噪声标定（#960）")
    parser.add_argument("--epoch", default=DEFAULT_EPOCH, help="UTC 历元")
    parser.add_argument("--target-area-to-mass", type=float, default=DEFAULT_TARGET_AREA_TO_MASS)
    parser.add_argument("--tracker-area-to-mass", type=float, default=DEFAULT_TRACKER_AREA_TO_MASS)
    parser.add_argument("--target-cr", type=float, default=DEFAULT_TARGET_CR)
    parser.add_argument(
        "--cr-deltas",
        type=float,
        nargs="+",
        default=list(DEFAULT_CR_DELTAS),
        help="追踪器相对目标的 Cr 差扫描",
    )
    parser.add_argument(
        "--separations-km",
        type=float,
        nargs="+",
        default=list(DEFAULT_SEPARATIONS_KM),
        help="初始间隔扫描，单位 km",
    )
    parser.add_argument("--earth-degree", type=int, default=DEFAULT_EARTH_DEGREE)
    parser.add_argument("--moon-degree", type=int, default=DEFAULT_MOON_DEGREE_1P)
    parser.add_argument("--ten-earth-degree", type=int, default=DEFAULT_EARTH_DEGREE)
    parser.add_argument("--ten-moon-degree", type=int, default=DEFAULT_MOON_DEGREE_10P)
    parser.add_argument("--ten-periods", type=int, default=DEFAULT_TEN_PERIODS)
    parser.add_argument(
        "--observation-arc",
        dest="observation_arc_s",
        type=float,
        default=DEFAULT_OBSERVATION_ARC_S,
    )
    parser.add_argument(
        "--arc-sample",
        dest="arc_sample_s",
        type=float,
        default=DEFAULT_ARC_SAMPLE_S,
    )
    parser.add_argument(
        "--period-sample",
        dest="period_sample_s",
        type=float,
        default=DEFAULT_PERIOD_SAMPLE_S,
    )
    parser.add_argument("--rtol", type=float, default=DEFAULT_RTOL)
    parser.add_argument("--max-step", type=float, default=DEFAULT_MAX_STEP)
    parser.add_argument("--max-steps", type=int, default=DEFAULT_MAX_STEPS)
    parser.add_argument(
        "--existing-process-noise",
        type=float,
        default=EXISTING_PROCESS_NOISE_M_S2,
        help="现有过程噪声量级，单位 m/s2",
    )
    parser.add_argument("--jobs", type=int, default=min(14, os.cpu_count() or 1))
    parser.add_argument(
        "--full-cr-cross",
        action="store_true",
        help="一周期跑满间隔与 Cr 差的交叉组合",
    )
    parser.add_argument("--skip-ten-period", action="store_true", help="跳过十周期传播")
    parser.add_argument("--quick", action="store_true", help="低阶单周期冒烟")
    parser.add_argument("--output", default=None, help="Markdown 输出路径")
    parser.add_argument("--json", default=None, help="JSON 输出路径")
    args = parser.parse_args(argv)
    for name, value in (
        ("target_area_to_mass", args.target_area_to_mass),
        ("tracker_area_to_mass", args.tracker_area_to_mass),
        ("observation_arc", args.observation_arc_s),
        ("arc_sample", args.arc_sample_s),
        ("period_sample", args.period_sample_s),
        ("rtol", args.rtol),
        ("max_step", args.max_step),
        ("existing_process_noise", args.existing_process_noise),
    ):
        _require_positive_finite(parser, name, value)
    if args.target_cr < 0.0 or not math.isfinite(args.target_cr):
        parser.error(f"target_cr 须为非负有限值，当前 {args.target_cr}")
    if any(value < 0.0 or not math.isfinite(value) for value in args.cr_deltas):
        parser.error("cr_deltas 须为非负有限值")
    if any(value <= 0.0 or not math.isfinite(value) for value in args.separations_km):
        parser.error("separations_km 须为正有限值")
    if args.earth_degree < 2 or args.moon_degree < 2:
        parser.error("earth_degree 与 moon_degree 须不小于 2")
    if args.ten_earth_degree < 2 or args.ten_moon_degree < 2:
        parser.error("ten_earth_degree 与 ten_moon_degree 须不小于 2")
    if args.ten_periods < 1:
        parser.error(f"ten_periods 须为正整数，当前 {args.ten_periods}")
    if args.max_steps < 1:
        parser.error(f"max_steps 须为正整数，当前 {args.max_steps}")
    if args.jobs < 1:
        parser.error(f"jobs 须为正整数，当前 {args.jobs}")
    if args.quick:
        args.separations_km = [1.0]
        args.cr_deltas = [0.0]
        args.earth_degree = min(args.earth_degree, 2)
        args.moon_degree = min(args.moon_degree, 2)
        args.ten_earth_degree = min(args.ten_earth_degree, 2)
        args.ten_moon_degree = min(args.ten_moon_degree, 2)
        args.ten_periods = 1
        args.max_step = max(args.max_step, 3600.0)
        args.arc_sample_s = max(args.arc_sample_s, 1800.0)
        args.period_sample_s = max(args.period_sample_s, 3600.0)
    return args


def main(argv: list[str] | None = None) -> int:
    """脚本入口。"""
    args = _parse_args(argv)
    payload = run_study(args)
    markdown = format_markdown(payload)
    if args.output:
        Path(args.output).write_text(markdown + "\n", encoding="utf-8")
    else:
        print(markdown)
    if args.json:
        Path(args.json).write_text(
            json.dumps(_json_safe(payload), ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
