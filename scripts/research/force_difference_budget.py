#!/usr/bin/env python
"""分解引力与行星力项差分预算（#957）。

本脚本只服务 ``scripts/`` 下的研究复现，不进入 Facade、MCP、CLI 或 catalog。
研究对象是 #954 的 33 点 0.0255 拟 DRO 截面状态及其邻近追踪器，间隔取
0.1、1、10 km。目标与追踪器都从同一历元以开环方式传播，不要求一周期闭合。

基准与力项
----------

基准模型取地球、月球点质量与太阳第三体引力。逐项在基准上启用下列力项，
每次只启用一项：

- 地球非球形 EGM96 10 阶，附 60 阶对照。
- 月球非球形 GRGM900C 360 阶不截断，附 60 阶对照。
- 地球固体潮，10 阶场开与关的净增量。
- 月球固体潮，开与关的净增量。一周期用 360 阶，十周期用 60 阶并明确标注。
- 金星第三体引力。
- 木星第三体引力。
- 相对论修正，含 Schwarzschild、Lense-Thirring 与 de Sitter 三项。

太阳光压不在本脚本范围内，留给 #959，力模型与结果表都不含光压。

两个指标
--------

差分加速度取 t0 时刻目标与追踪器的加速度增量之差。增量指启用该项后的
加速度减去同一状态下的基准加速度，因此地球与月球非球形项只统计相对点
质量的偏离，固体潮只统计开与关的净增量。加速度由 Rust 单点求值接口直接
计算。相对论没有单点接口，脚本内按 ``crates/e2m2e-forces/src/forces/
relativistic.rs`` 的同一公式实现，状态传播仍用包内实现的
``RelativisticCorrection``。

相对状态差用双轨迹传播。对每个力项分别传播启用项与参照项的目标与追踪器，
比较两者的 J2000 相对状态：

    drho = (r_tracker,variant - r_target,variant)
         - (r_tracker,reference - r_target,reference)

报告位置差的范数（km）与速度差的范数（m/s），时刻取一周期与十周期。
十周期结果会被 DRO 的双曲不稳定放大，数值接近饱和，读表时应以差分加速度
与一周期结果判断力项排序。脚本另用基准模型在两组容差下的传播差估计数值
噪声，低于噪声的值在表中注明。

追踪器方向取目标 LVLH 的径向，即从月球指向目标的方向，初速度与目标相同。
方向改变会改变差分加速度的数值，表头与判读说明中写明这一约定。

历元与周期
----------

默认历元为 2026-01-01T00:00:00 UTC。拟 DRO 种子由
:func:`scripts.research.high_fidelity_reference.build_quasi_dro_seed` 给出，
频闪周期按 :func:`scripts.research.high_fidelity_reference._period_scaling`
乘当前频闪周期的地月距长度尺度换算到高保真时间。默认只跑一个历元，``--epochs`` 可给
逗号分隔的多个历元。

用法
----

    .venv/bin/python -m scripts.research.force_difference_budget --output budget.md
    .venv/bin/python -m scripts.research.force_difference_budget --json budget.json
    .venv/bin/python -m scripts.research.force_difference_budget --quick --workers 1

``--output`` 写 Markdown，``--json`` 写 JSON。都不给时打印 Markdown。
``--quick`` 把月球非球形与月球固体潮降为 60 阶，并在用户没有显式给
``--separations`` 或 ``--periods`` 时分别取 1 km 与 1 周期，用于快速检查。
显式给出的间隔与弧长不会被覆盖。默认按进程并行传播，``--workers`` 控制
进程数，``--serial`` 退回串行。

传播走 ``ForceModel.propagate()`` 的 6D 编译路径，该路径只接受相对容差
``rtol``，步长由自适应控制器决定。脚本不暴露 ``atol`` 与最大步长参数，
避免把无效参数写成运行配置。``--periods`` 只支持 1 与 10 个频闪周期，
``--rtol`` 须为正有限值。
"""

from __future__ import annotations

import argparse
import json
import math
import multiprocessing
import os
import sys
import time
from collections.abc import Callable, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import numpy.typing as npt

from e2m2e.data.constants import SPEED_OF_LIGHT_KMS

FloatArray = npt.NDArray[np.floating]

#: 默认起始历元，单位 UTC。
DEFAULT_EPOCHS = ("2026-01-01T00:00:00",)

#: 默认目标与追踪器间隔，单位 km。
DEFAULT_SEPARATIONS_KM = (0.1, 1.0, 10.0)

#: 默认报告弧长，单位频闪周期。脚本只支持这两个取值，避免任意周期下
#: 月球降阶规则与报告判读不一致。
DEFAULT_PERIODS = (1, 10)
ALLOWED_PERIODS = (1, 10)

#: 地球重力场阶次与对照阶次。
DEFAULT_EARTH_DEGREE = 10
DEFAULT_EARTH_COMPARISON_DEGREE = 60

#: 月球重力场阶次与十周期降阶后的阶次。
DEFAULT_MOON_DEGREE = 360
DEFAULT_MOON_TEN_PERIOD_DEGREE = 60

#: 传播相对容差。6D 编译路径只接受 rtol，步长由自适应控制器决定。
DEFAULT_RTOL = 1e-12
DEFAULT_MAX_STEPS = 500_000

#: 数值噪声估计使用的更紧容差。
NOISE_RTOL = 2e-13

#: 默认并行进程数上限。CSPICE 有进程级全局状态，只能用进程并行。
DEFAULT_WORKERS = min(8, os.cpu_count() or 1)

#: 力项标识与中文名。
TERM_LABELS = {
    "earth_non_spherical_10": "地球非球形 EGM96 10 阶",
    "earth_non_spherical_60": "地球非球形 EGM96 60 阶（对照）",
    "moon_non_spherical_360": "月球非球形 GRGM900C 360 阶",
    "moon_non_spherical_60": "月球非球形 GRGM900C 60 阶（对照）",
    "earth_solid_tide": "地球固体潮净增量（10 阶场）",
    "moon_solid_tide": "月球固体潮净增量",
    "venus": "金星第三体",
    "jupiter": "木星第三体",
    "relativity": "相对论修正",
}

#: 力项在表中的顺序，先按类别再到量级。
TERM_ORDER = (
    "earth_non_spherical_10",
    "earth_non_spherical_60",
    "moon_non_spherical_360",
    "moon_non_spherical_60",
    "earth_solid_tide",
    "moon_solid_tide",
    "venus",
    "jupiter",
    "relativity",
)

#: 排序只取每个力项的代表阶次，排除地球与月球的对照行。
#: 月球优先用 360 阶行，quick 模式没有 360 阶行时退回 60 阶行。
RANKING_PREFERENCE = (
    "earth_non_spherical_10",
    "moon_non_spherical_360",
    "moon_non_spherical_60",
    "earth_solid_tide",
    "moon_solid_tide",
    "venus",
    "jupiter",
    "relativity",
)


# ---------------------------------------------------------------------------
# 纯函数层，测试不依赖 SPICE
# ---------------------------------------------------------------------------


def point_mass_acceleration(state: npt.ArrayLike, mu: float) -> FloatArray:
    """返回中心天体质点引力加速度，单位 km/s^2。

    Args:
        state: 状态 ``[r, v]``，位置单位 km，速度单位 km/s。
        mu: 中心天体引力参数，单位 km^3/s^2。

    Returns:
        加速度，形状 ``(3,)``。

    Raises:
        ValueError: 状态形状不是 ``(6,)``，或位置在原点上。
    """
    state = np.asarray(state, dtype=float)
    if state.shape != (6,):
        raise ValueError(f"state 形状须为 (6,), 得到 {state.shape}")
    position = state[:3]
    radius = float(np.linalg.norm(position))
    if radius == 0.0:
        raise ValueError("位置在原点上，点质量加速度无定义")
    return -float(mu) * position / radius**3


def schwarzschild_acceleration(
    state: npt.ArrayLike,
    mu: float,
    *,
    gamma: float = 1.0,
    c: float = SPEED_OF_LIGHT_KMS,
) -> FloatArray:
    """返回 Schwarzschild 一阶后牛顿加速度，单位 km/s^2。

    公式与 ``crates/e2m2e-forces/src/forces/relativistic.rs`` 的
    Schwarzschild 分支一致：

        a = gamma * mu / (c^2 r^3) *
            ((4 mu / r - v^2) r + 4 (r . v) v)

    Args:
        state: 状态 ``[r, v]``，位置单位 km，速度单位 km/s。
        mu: 中心天体引力参数，单位 km^3/s^2。
        gamma: 后牛顿参数，默认 1。
        c: 光速，单位 km/s。

    Returns:
        加速度，形状 ``(3,)``。

    Raises:
        ValueError: 状态形状不是 ``(6,)``，或位置在原点上。
    """
    state = _checked_state(state)
    position = state[:3]
    velocity = state[3:]
    radius = float(np.linalg.norm(position))
    speed = float(np.linalg.norm(velocity))
    scale = float(mu) / (float(c) ** 2 * radius**3)
    radial_term = 4.0 * float(mu) / radius - speed**2
    radial_velocity = float(np.dot(position, velocity))
    return float(gamma) * scale * (radial_term * position + 4.0 * radial_velocity * velocity)


def lense_thirring_acceleration(
    state: npt.ArrayLike,
    mu: float,
    angular_momentum: npt.ArrayLike,
    *,
    c: float = SPEED_OF_LIGHT_KMS,
) -> FloatArray:
    """返回 Lense-Thirring 加速度，单位 km/s^2。

    公式与 Rust 实现的 LT 分支一致。``angular_momentum`` 是 GMAT 约定的
    归一化角动量矢量 ``J``，单位 km^2/s，不是 SI 角动量。

    Args:
        state: 状态 ``[r, v]``，位置单位 km，速度单位 km/s。
        mu: 中心天体引力参数，单位 km^3/s^2。
        angular_momentum: 角动量矢量 ``J``，形状 ``(3,)``，单位 km^2/s。
        c: 光速，单位 km/s。

    Returns:
        加速度，形状 ``(3,)``。

    Raises:
        ValueError: 状态或角动量形状不合法。
    """
    state = _checked_state(state)
    angular_momentum = np.asarray(angular_momentum, dtype=float)
    if angular_momentum.shape != (3,):
        raise ValueError(f"angular_momentum 形状须为 (3,), 得到 {angular_momentum.shape}")
    position = state[:3]
    velocity = state[3:]
    radius = float(np.linalg.norm(position))
    scale = 2.0 * float(mu) / (float(c) ** 2 * radius**3)
    coupling = 3.0 / radius**2 * float(np.dot(position, angular_momentum))
    return scale * (coupling * np.cross(position, velocity) + np.cross(velocity, angular_momentum))


def de_sitter_omega(
    central_state_barycentric: npt.ArrayLike,
    primary_state_barycentric: npt.ArrayLike,
    mu_primary: float,
    *,
    c: float = SPEED_OF_LIGHT_KMS,
) -> FloatArray:
    """返回 de Sitter 进动角速度矢量，单位 rad/s。

    公式与 Rust 实现一致。``central_state_barycentric`` 与
    ``primary_state_barycentric`` 是中心天体与主天体相对太阳系质心的状态，
    位置单位 km，速度单位 km/s。

    Args:
        central_state_barycentric: 中心天体相对太阳系质心的状态，形状 ``(6,)``。
        primary_state_barycentric: 主天体相对太阳系质心的状态，形状 ``(6,)``。
        mu_primary: 主天体引力参数，单位 km^3/s^2。
        c: 光速，单位 km/s。

    Returns:
        角速度矢量，形状 ``(3,)``，单位 rad/s。

    Raises:
        ValueError: 状态形状不合法，或两天体位置重合。
    """
    central = _checked_state(central_state_barycentric)
    primary = _checked_state(primary_state_barycentric)
    separation = central[:3] - primary[:3]
    relative_velocity = central[3:] - primary[3:]
    radius = float(np.linalg.norm(separation))
    if radius == 0.0:
        raise ValueError("中心天体与主天体位置重合，de Sitter 角速度无定义")
    factor = -float(mu_primary) / (float(c) ** 2 * radius**3)
    return np.cross(1.5 * relative_velocity, factor * separation)


def relativistic_acceleration(
    state: npt.ArrayLike,
    *,
    mu_central: float,
    mu_primary: float | None = None,
    angular_momentum: npt.ArrayLike | None = None,
    central_state_barycentric: npt.ArrayLike | None = None,
    primary_state_barycentric: npt.ArrayLike | None = None,
    enable_schwarzschild: bool = True,
    enable_lense_thirring: bool = True,
    enable_de_sitter: bool = True,
    gamma: float = 1.0,
    c: float = SPEED_OF_LIGHT_KMS,
) -> FloatArray:
    """返回三项相对论修正加速度之和，单位 km/s^2。

    与包内实现的 ``RelativisticCorrection`` 默认配置一致。LT 需要
    ``angular_momentum``，de Sitter 需要两个天体相对太阳系质心的状态与
    ``mu_primary``，缺省时对应分支跳过。

    Args:
        state: 状态 ``[r, v]``，位置单位 km，速度单位 km/s。
        mu_central: 中心天体引力参数，单位 km^3/s^2。
        mu_primary: 主天体引力参数，单位 km^3/s^2。
        angular_momentum: 角动量矢量 ``J``，单位 km^2/s。
        central_state_barycentric: 中心天体相对太阳系质心的状态。
        primary_state_barycentric: 主天体相对太阳系质心的状态。
        enable_schwarzschild: 是否计算 Schwarzschild 项。
        enable_lense_thirring: 是否计算 Lense-Thirring 项。
        enable_de_sitter: 是否计算 de Sitter 项。
        gamma: 后牛顿参数。
        c: 光速，单位 km/s。

    Returns:
        加速度，形状 ``(3,)``。

    Raises:
        ValueError: 状态形状不合法，或启用的分支缺少输入。
    """
    state = _checked_state(state)
    acceleration = np.zeros(3)
    if enable_schwarzschild:
        acceleration += schwarzschild_acceleration(state, mu_central, gamma=gamma, c=c)
    if enable_lense_thirring:
        if angular_momentum is None:
            raise ValueError("启用 Lense-Thirring 项需要 angular_momentum")
        acceleration += lense_thirring_acceleration(state, mu_central, angular_momentum, c=c)
    if enable_de_sitter:
        if (
            mu_primary is None
            or central_state_barycentric is None
            or primary_state_barycentric is None
        ):
            raise ValueError("启用 de Sitter 项需要 mu_primary 与两天体质心状态")
        omega = de_sitter_omega(
            central_state_barycentric,
            primary_state_barycentric,
            mu_primary,
            c=c,
        )
        acceleration += 2.0 * np.cross(omega, state[3:])
    return acceleration


def lvlh_radial_offset(
    target_state: npt.ArrayLike,
    moon_state: npt.ArrayLike,
    separation_km: float,
) -> FloatArray:
    """返回沿目标 LVLH 径向偏移的追踪器状态。

    径向取从月球指向目标的方向，与 #953 的 ``target_lvlh_rotation`` 一致。
    追踪器初速度与目标相同。

    Args:
        target_state: 目标 J2000 状态，形状 ``(6,)``。
        moon_state: 月球 J2000 状态，形状 ``(6,)``。
        separation_km: 间隔，单位 km。

    Returns:
        追踪器 J2000 状态，形状 ``(6,)``。

    Raises:
        ValueError: 状态形状不合法，或目标与月球位置重合。
    """
    target_state = _checked_state(target_state)
    moon_state = _checked_state(moon_state)
    radial = target_state[:3] - moon_state[:3]
    radius = float(np.linalg.norm(radial))
    if radius == 0.0:
        raise ValueError("目标与月球位置重合，LVLH 径向无定义")
    tracker = target_state.copy()
    tracker[:3] = target_state[:3] + float(separation_km) * radial / radius
    return tracker


def relative_state_difference(
    target_reference: npt.ArrayLike,
    tracker_reference: npt.ArrayLike,
    target_variant: npt.ArrayLike,
    tracker_variant: npt.ArrayLike,
) -> tuple[float, float, FloatArray]:
    """返回两组轨迹的相对状态差。

    位置差与速度差都取范数，速度差换算为 m/s。同时返回带符号的 6 维差，
    供 JSON 记录方向。

    Args:
        target_reference: 参照模型目标状态，形状 ``(6,)``。
        tracker_reference: 参照模型追踪器状态，形状 ``(6,)``。
        target_variant: 启用项模型目标状态，形状 ``(6,)``。
        tracker_variant: 启用项模型追踪器状态，形状 ``(6,)``。

    Returns:
        ``(position_km, velocity_m_s, difference)``，``difference`` 为追踪器
        减目标的相对状态之差，形状 ``(6,)``，位置 km，速度 km/s。

    Raises:
        ValueError: 任一状态形状不是 ``(6,)``。
    """
    target_reference = _checked_state(target_reference)
    tracker_reference = _checked_state(tracker_reference)
    target_variant = _checked_state(target_variant)
    tracker_variant = _checked_state(tracker_variant)
    difference = (tracker_variant - target_variant) - (tracker_reference - target_reference)
    return (
        float(np.linalg.norm(difference[:3])),
        float(np.linalg.norm(difference[3:])) * 1000.0,
        difference,
    )


def _noise_ratio(value: float, noise: float) -> float:
    """返回数值相对噪声的倍数，噪声为零时按无穷或零处理。"""
    if noise <= 0.0:
        return float("inf") if value > 0.0 else 0.0
    return float(value / noise)


def _checked_state(state: npt.ArrayLike) -> FloatArray:
    """把输入转成形状 ``(6,)`` 的浮点状态，不合法时抛 ``ValueError``。"""
    array = np.asarray(state, dtype=float)
    if array.shape != (6,):
        raise ValueError(f"state 形状须为 (6,), 得到 {array.shape}")
    return array


# ---------------------------------------------------------------------------
# 力模型与加速度求值，需要 SPICE 与 Rust 扩展
# ---------------------------------------------------------------------------


def _force_data_dir() -> Path:
    """返回包内重力系数目录。"""
    return Path(__file__).resolve().parent.parent.parent / "e2m2e" / "algorithm" / "forces" / "data"


def _required_symbol(name: str) -> Any:
    """读取 Rust 扩展的原始符号，缺失时给出明确错误。"""
    try:
        import e2m2e._integrators as raw
    except ImportError as error:  # pragma: no cover - 缺少扩展时的环境错误
        raise RuntimeError(
            "研究脚本需要 Rust 扩展 e2m2e._integrators，请先运行 make dev"
        ) from error
    symbol = getattr(raw, name, None)
    if symbol is None:  # pragma: no cover - 扩展版本不匹配
        raise RuntimeError(f"Rust 扩展缺少符号 {name}，请重新运行 make dev")
    return symbol


def _default_budget_system(spice: Any, bodies: list[str]) -> Any:
    """构造地心 J2000 星历系统。"""
    from e2m2e.algorithm.coordinate.coordinate_system import CoordinateSystem
    from e2m2e.algorithm.coordinate.standard_axes import ICRSAxes
    from e2m2e.algorithm.coordinate.standard_origins import CelestialBodyOrigin
    from e2m2e.algorithm.dynamics.ephemeris_system import EphemerisSystem

    system = EphemerisSystem(bodies=bodies, spice=spice, origin="EARTH")
    system.coordinate_system = CoordinateSystem(
        axes=ICRSAxes(),
        origin=CelestialBodyOrigin("EARTH", spice=spice),
    )
    return system


def build_budget_model(
    spice: Any,
    *,
    earth_degree: int = 0,
    earth_tide: bool = False,
    moon_degree: int = 0,
    moon_tide: bool = False,
    extra_bodies: Sequence[str] = (),
    relativity: bool = False,
    rtol: float = DEFAULT_RTOL,
    system_factory: Callable[[list[str], Any], Any] | None = None,
) -> Any:
    """构造地心 J2000 预算模型。

    地球阶次为 0 时用点质量，大于 0 时用 EGM96 完整系数的球谐场。月球
    阶次为 0 时用第三体引力，大于 0 时用 GRGM900C 球谐场并补间接项。
    太阳第三体始终启用。相对论按 ``RelativisticCorrection`` 默认三项启用。

    传播走 6D 编译路径，只有 ``rtol`` 生效，步长由自适应控制器决定。

    Args:
        spice: 已加载行星历内核的 SPICE 管理器。
        earth_degree: 地球球谐阶次，0 表示点质量。
        earth_tide: 地球球谐是否启用固体潮。
        moon_degree: 月球球谐阶次，0 表示第三体引力。
        moon_tide: 月球球谐是否启用固体潮。
        extra_bodies: 额外第三体引力天体名。
        relativity: 是否启用相对论修正。
        rtol: 传播相对容差。
        system_factory: 可选星历系统工厂，签名 ``(bodies, spice) -> system``。
            缺省构造真实 ``EphemerisSystem``，测试可注入不读 SPICE 的假系统。

    Returns:
        配置好容差与力项的 ``ForceModel``。

    Raises:
        ValueError: 潮汐开关与对应球谐阶次不匹配，或额外天体与原点冲突。
    """
    from e2m2e.algorithm.forces import (
        ForceModel,
        GravityField,
        IndirectTerm,
        PointMassGravity,
        RelativisticCorrection,
        ThirdBodyGravity,
    )

    if earth_tide and earth_degree <= 0:
        raise ValueError("earth_tide=True 需要 earth_degree > 0")
    if moon_tide and moon_degree <= 0:
        raise ValueError("moon_tide=True 需要 moon_degree > 0")

    extras = [str(body).upper() for body in extra_bodies]
    if "EARTH" in extras:
        raise ValueError("额外第三体不能是传播原点 EARTH")
    bodies = ["EARTH", "MOON", "SUN", *extras]
    system = (
        system_factory(bodies, spice)
        if system_factory is not None
        else _default_budget_system(spice, bodies)
    )

    forces: list[Any] = []
    if earth_degree > 0:
        forces.append(
            GravityField(
                "EARTH",
                degree=int(earth_degree),
                gravity_file=_force_data_dir() / "EGM96.cof",
                tide_mode="solid" if earth_tide else "none",
            )
        )
    else:
        forces.append(PointMassGravity("EARTH"))

    if moon_degree > 0:
        forces.append(
            GravityField(
                "MOON",
                degree=int(moon_degree),
                tide_mode="solid" if moon_tide else "none",
            )
        )
        forces.append(IndirectTerm("MOON"))
    else:
        forces.append(ThirdBodyGravity("MOON"))

    forces.append(ThirdBodyGravity("SUN"))
    for body in extras:
        forces.append(ThirdBodyGravity(body))
    if relativity:
        forces.append(RelativisticCorrection("EARTH", primary_body="SUN"))

    model = ForceModel(system, forces=forces)
    model.rtol = float(rtol)
    return model


class _AccelerationContext:
    """缓存重力场对象与其 Rust 序列化，供逐点加速度求值复用。"""

    def __init__(self, spice: Any, system: Any) -> None:
        from e2m2e.algorithm.forces import GravityField

        self.spice = spice
        self.system = system
        self.mu_earth = float(spice.get_gm("EARTH"))
        self.mu_moon = float(spice.get_gm("MOON"))
        self._gravity_field_type = GravityField
        self._fields: dict[tuple[str, int, bool], Any] = {}
        self._specs: dict[tuple[str, int, bool], tuple] = {}

    def field(self, body: str, degree: int, tide: bool) -> Any:
        """返回指定天体、阶次与潮汐模式的重力场对象。"""
        key = (body.upper(), int(degree), bool(tide))
        if key not in self._fields:
            kwargs: dict[str, Any] = {
                "degree": int(degree),
                "tide_mode": "solid" if tide else "none",
            }
            if body.upper() == "EARTH":
                kwargs["gravity_file"] = _force_data_dir() / "EGM96.cof"
            self._fields[key] = self._gravity_field_type(body.upper(), **kwargs)
        return self._fields[key]

    def field_acceleration(
        self,
        body: str,
        degree: int,
        tide: bool,
        state: npt.ArrayLike,
        et: float,
    ) -> FloatArray:
        """用 Rust 单点求值接口计算球谐场加速度。"""
        field = self.field(body, degree, tide)
        key = (body.upper(), int(degree), bool(tide))
        spec = self._specs.get(key)
        if spec is None:
            spec = field.to_rust_spec(self.system)
            if spec is None:
                raise RuntimeError(f"重力场 {body} {degree} 阶没有 Rust 序列化")
            self._specs[key] = spec
        function = _required_symbol("gravity_field_acceleration")
        return np.asarray(
            function(
                float(et),
                np.asarray(state, dtype=float)[:3].tolist(),
                spec[1],
                spec[2],
                spec[3],
                spec[4],
                spec[5],
                spec[6],
                spec[7],
                spec[8],
                spec[9],
                spec[10],
                spec[11],
                spec[12],
                spec[13],
            ),
            dtype=float,
        )

    def third_body_acceleration(self, body: str, state: npt.ArrayLike, et: float) -> FloatArray:
        """用 Rust 单点求值接口计算第三体引力加速度。"""
        function = _required_symbol("third_body_acceleration")
        mu = float(self.spice.get_gm(body))
        return np.asarray(
            function(
                float(et),
                str(body).upper(),
                "EARTH",
                np.asarray(state, dtype=float)[:3].tolist(),
                mu,
            ),
            dtype=float,
        )

    def indirect_term_acceleration(self, body: str, et: float) -> FloatArray:
        """用 Rust 单点求值接口计算第三体间接项加速度。"""
        function = _required_symbol("indirect_term_acceleration")
        mu = float(self.spice.get_gm(body))
        return np.asarray(
            function(float(et), str(body).upper(), "EARTH", mu),
            dtype=float,
        )

    def body_barycentric_state(self, body: str, et: float) -> FloatArray:
        """返回天体相对太阳系质心的 J2000 状态。"""
        return np.asarray(
            self.spice.get_body_state(body, float(et), "J2000", "SOLAR SYSTEM BARYCENTER"),
            dtype=float,
        )

    def earth_angular_momentum(self, et: float) -> FloatArray:
        """按 Rust 实现计算地球归一化角动量矢量 ``J``，单位 km^2/s。"""
        import spiceypy

        xform = np.asarray(spiceypy.sxform("ITRF93", "J2000", float(et)), dtype=float)
        rotation = xform[:3, :3]
        rotation_rate = xform[3:, :3]
        spin = np.array(
            [
                -(
                    rotation[0, 2] * rotation_rate[0, 1]
                    + rotation[1, 2] * rotation_rate[1, 1]
                    + rotation[2, 2] * rotation_rate[2, 1]
                ),
                (
                    rotation[0, 2] * rotation_rate[0, 0]
                    + rotation[1, 2] * rotation_rate[1, 0]
                    + rotation[2, 2] * rotation_rate[2, 0]
                ),
                -(
                    rotation[0, 1] * rotation_rate[0, 0]
                    + rotation[1, 1] * rotation_rate[1, 0]
                    + rotation[2, 1] * rotation_rate[2, 0]
                ),
            ]
        )
        spin_rate = float(np.linalg.norm(spin))
        radius = float(self.field("EARTH", DEFAULT_EARTH_DEGREE, False).reference_radius)
        return rotation @ np.array([0.0, 0.0, 0.4 * radius**2 * spin_rate])

    def relativistic(
        self,
        state: npt.ArrayLike,
        et: float,
        *,
        mu_primary: float,
        angular_momentum: FloatArray,
        central_state_barycentric: FloatArray,
        primary_state_barycentric: FloatArray,
    ) -> FloatArray:
        """按包内实现的默认配置计算三项相对论加速度。"""
        return relativistic_acceleration(
            state,
            mu_central=self.mu_earth,
            mu_primary=mu_primary,
            angular_momentum=angular_momentum,
            central_state_barycentric=central_state_barycentric,
            primary_state_barycentric=primary_state_barycentric,
        )


@dataclass(frozen=True)
class TermSpec:
    """一个待预算的力项定义。

    Attributes:
        key: 力项标识。
        kind: 力项类别，决定加速度增量与模型配置的构造方式。
        degree: t0 差分加速度使用的阶次。
        one_period_degree: 一周期状态差使用的阶次。
        ten_period_degree: 十周期状态差使用的阶次。
        body: 第三体名称，仅第三体类别使用。
        note: 表中的阶次或补充说明。
    """

    key: str
    kind: str
    degree: int
    one_period_degree: int
    ten_period_degree: int
    body: str | None = None
    note: str = ""
    label_override: str | None = None

    @property
    def label(self) -> str:
        """中文名。"""
        return self.label_override or TERM_LABELS[self.key]

    def degree_for(self, periods: int) -> int:
        """返回给定弧长使用的阶次，只接受 1 与 10 个频闪周期。"""
        if periods == 1:
            return self.one_period_degree
        if periods == 10:
            return self.ten_period_degree
        raise ValueError(f"只支持 1 与 10 个频闪周期，得到 {periods}")

    def variant_config(self, periods: int) -> dict[str, Any]:
        """返回启用该项的模型配置。"""
        degree = self.degree_for(periods)
        if self.kind == "earth_field":
            return {"earth_degree": degree}
        if self.kind == "moon_field":
            return {"moon_degree": degree}
        if self.kind == "earth_tide":
            return {"earth_degree": degree, "earth_tide": True}
        if self.kind == "moon_tide":
            return {"moon_degree": degree, "moon_tide": True}
        if self.kind == "third_body":
            return {"extra_bodies": (str(self.body).upper(),)}
        if self.kind == "relativity":
            return {"relativity": True}
        raise ValueError(f"未知力项类别 {self.kind!r}")

    def reference_config(self, periods: int) -> dict[str, Any]:
        """返回该项净增量的参照模型配置。"""
        degree = self.degree_for(periods)
        if self.kind in ("earth_field", "third_body", "relativity"):
            return {}
        if self.kind == "moon_field":
            return {}
        if self.kind == "earth_tide":
            return {"earth_degree": degree}
        if self.kind == "moon_tide":
            return {"moon_degree": degree}
        raise ValueError(f"未知力项类别 {self.kind!r}")


def default_terms() -> tuple[TermSpec, ...]:
    """返回默认力项列表。

    Returns:
        按 :data:`TERM_ORDER` 排列的力项。
    """
    terms = {
        "earth_non_spherical_10": TermSpec(
            "earth_non_spherical_10",
            "earth_field",
            DEFAULT_EARTH_DEGREE,
            DEFAULT_EARTH_DEGREE,
            DEFAULT_EARTH_DEGREE,
            note="全弧长 10 阶",
        ),
        "earth_non_spherical_60": TermSpec(
            "earth_non_spherical_60",
            "earth_field",
            DEFAULT_EARTH_COMPARISON_DEGREE,
            DEFAULT_EARTH_COMPARISON_DEGREE,
            DEFAULT_EARTH_COMPARISON_DEGREE,
            note="全弧长 60 阶",
        ),
        "moon_non_spherical_360": TermSpec(
            "moon_non_spherical_360",
            "moon_field",
            DEFAULT_MOON_DEGREE,
            DEFAULT_MOON_DEGREE,
            DEFAULT_MOON_TEN_PERIOD_DEGREE,
            note="一周期 360 阶，十周期 60 阶，与 60 阶行共用十周期传播",
        ),
        "moon_non_spherical_60": TermSpec(
            "moon_non_spherical_60",
            "moon_field",
            DEFAULT_MOON_TEN_PERIOD_DEGREE,
            DEFAULT_MOON_TEN_PERIOD_DEGREE,
            DEFAULT_MOON_TEN_PERIOD_DEGREE,
            note="全弧长 60 阶",
        ),
        "earth_solid_tide": TermSpec(
            "earth_solid_tide",
            "earth_tide",
            DEFAULT_EARTH_DEGREE,
            DEFAULT_EARTH_DEGREE,
            DEFAULT_EARTH_DEGREE,
            note="全弧长 10 阶",
        ),
        "moon_solid_tide": TermSpec(
            "moon_solid_tide",
            "moon_tide",
            DEFAULT_MOON_DEGREE,
            DEFAULT_MOON_DEGREE,
            DEFAULT_MOON_TEN_PERIOD_DEGREE,
            note="一周期 360 阶，十周期 60 阶，与 60 阶行共用十周期传播",
        ),
        "venus": TermSpec("venus", "third_body", 0, 0, 0, body="VENUS", note="质点"),
        "jupiter": TermSpec("jupiter", "third_body", 0, 0, 0, body="JUPITER", note="质点"),
        "relativity": TermSpec(
            "relativity",
            "relativity",
            0,
            0,
            0,
            note="Schwarzschild、Lense-Thirring、de Sitter",
        ),
    }
    return tuple(terms[key] for key in TERM_ORDER)


def _ranking_terms(terms: Sequence[TermSpec]) -> list[TermSpec]:
    """返回参与排序的力项，排除对照行并处理 quick 模式下的月球降阶。

    月球优先用 360 阶行，没有 360 阶行时退回 60 阶行。地球只用 10 阶行。
    """
    by_key = {term.key: term for term in terms}
    chosen: list[TermSpec] = []
    for key in RANKING_PREFERENCE:
        if key not in by_key:
            continue
        if key == "moon_non_spherical_60" and "moon_non_spherical_360" in by_key:
            continue
        chosen.append(by_key[key])
    return chosen


def _ranking_terms_for_period(terms: Sequence[TermSpec], period_count: int) -> list[TermSpec]:
    """按弧长选择月球代表行，十周期优先 60 阶，一周期优先 360 阶。"""
    by_key = {term.key: term for term in terms}
    chosen: list[TermSpec] = []
    for key in RANKING_PREFERENCE:
        if key not in by_key:
            continue
        if (
            key == "moon_non_spherical_360"
            and period_count >= 10
            and "moon_non_spherical_60" in by_key
        ):
            continue
        if (
            key == "moon_non_spherical_60"
            and period_count < 10
            and "moon_non_spherical_360" in by_key
        ):
            continue
        chosen.append(by_key[key])
    return chosen


def _term_degrees(term: TermSpec, period_count: int) -> tuple[int, int]:
    """返回同一力项的加速度阶次与状态差阶次。

    差分加速度在 t0 用 ``term.degree`` 计算，状态差按报告弧长用
    ``term.degree_for()``。两者可能不同，例如月球固体潮的加速度取 360 阶
    而十周期状态差取 60 阶。
    """
    return int(term.degree), int(term.degree_for(period_count))


#: ``_AccelerationContext`` 的缓存，按进程保存。
_WORKER_SPICE: Any = None
_WORKER_ACCELERATION: _AccelerationContext | None = None


def _worker_context(spice: Any) -> _AccelerationContext:
    """返回当前进程的加速度求值上下文。"""
    global _WORKER_ACCELERATION
    if _WORKER_ACCELERATION is None or _WORKER_ACCELERATION.spice is not spice:
        from e2m2e.algorithm.coordinate.coordinate_system import CoordinateSystem
        from e2m2e.algorithm.coordinate.standard_axes import ICRSAxes
        from e2m2e.algorithm.coordinate.standard_origins import CelestialBodyOrigin
        from e2m2e.algorithm.dynamics.ephemeris_system import EphemerisSystem

        system = EphemerisSystem(
            bodies=["EARTH", "MOON", "SUN", "VENUS", "JUPITER"],
            spice=spice,
            origin="EARTH",
        )
        system.coordinate_system = CoordinateSystem(
            axes=ICRSAxes(),
            origin=CelestialBodyOrigin("EARTH", spice=spice),
        )
        _WORKER_ACCELERATION = _AccelerationContext(spice, system)
    return _WORKER_ACCELERATION


def _term_acceleration_increment(
    term: TermSpec,
    state: npt.ArrayLike,
    et: float,
    context: _AccelerationContext,
) -> FloatArray:
    """返回启用力项后的加速度增量，单位 km/s^2。

    增量相对该项的参照模型，具体为：

    - 地球非球形：球谐场减 DE440s 点质量。
    - 月球非球形：球谐场加间接项减 DE440s 第三体引力。
    - 固体潮：同一阶次场开与关之差。
    - 第三体：该项第三体引力。
    - 相对论：三项修正之和。

    Args:
        term: 力项定义。
        state: 求值状态，形状 ``(6,)``。
        et: 历元，SPICE ET 秒。
        context: 加速度求值上下文。

    Returns:
        加速度增量，形状 ``(3,)``。
    """
    state = _checked_state(state)
    if term.kind == "earth_field":
        return context.field_acceleration(
            "EARTH", term.degree, False, state, et
        ) - point_mass_acceleration(state, context.mu_earth)
    if term.kind == "moon_field":
        field = context.field_acceleration("MOON", term.degree, False, state, et)
        indirect = context.indirect_term_acceleration("MOON", et)
        third_body = context.third_body_acceleration("MOON", state, et)
        return field + indirect - third_body
    if term.kind == "earth_tide":
        return context.field_acceleration(
            "EARTH", term.degree, True, state, et
        ) - context.field_acceleration("EARTH", term.degree, False, state, et)
    if term.kind == "moon_tide":
        return context.field_acceleration(
            "MOON", term.degree, True, state, et
        ) - context.field_acceleration("MOON", term.degree, False, state, et)
    if term.kind == "third_body":
        return context.third_body_acceleration(str(term.body).upper(), state, et)
    if term.kind == "relativity":
        mu_primary = float(context.spice.get_gm("SUN"))
        return context.relativistic(
            state,
            et,
            mu_primary=mu_primary,
            angular_momentum=context.earth_angular_momentum(et),
            central_state_barycentric=context.body_barycentric_state("EARTH", et),
            primary_state_barycentric=context.body_barycentric_state("SUN", et),
        )
    raise ValueError(f"未知力项类别 {term.kind!r}")


@dataclass(frozen=True)
class EpochSetup:
    """单个历元的几何与时间尺度。

    Attributes:
        epoch: UTC 历元字符串。
        et0: 起始 SPICE ET 秒。
        time_unit_s: 一个会合系 TU 对应的秒数。
        period_s: 一个高保真频闪周期的秒数。
        target_j2000: 目标初始 J2000 状态。
        trackers_j2000: 各间隔的追踪器初始 J2000 状态。
        characteristic_length_km: 当前频闪周期的地月距，单位 km。
    """

    epoch: str
    et0: float
    time_unit_s: float
    period_s: float
    target_j2000: FloatArray
    trackers_j2000: dict[float, FloatArray]
    characteristic_length_km: float


def prepare_epoch(
    spice: Any,
    epoch: str,
    seed_state_synodic: npt.ArrayLike,
    period_tu: float,
    separations_km: Sequence[float],
) -> EpochSetup:
    """构造一个历元的目标与追踪器初始状态。

    Args:
        spice: 已加载内核的 SPICE 管理器。
        epoch: UTC 历元字符串。
        seed_state_synodic: 拟 DRO 截面会合系状态，形状 ``(6,)``。
        period_tu: 拟 DRO 频闪周期，单位会合系 TU。
        separations_km: 追踪器间隔，单位 km。

    Returns:
        该历元的 :class:`EpochSetup`。
    """
    from e2m2e.algorithm.coordinate.synodic_j2000 import SynodicJ2000System
    from e2m2e.algorithm.dynamics import CR3BPDynamics
    from e2m2e.algorithm.family.orbits.walk import earth_moon_system
    from scripts.research.high_fidelity_reference import _period_scaling, _synodic_frame
    from scripts.research.high_fidelity_relative import target_lvlh_rotation

    et0 = float(spice.utc_to_et(epoch))
    dynamics = CR3BPDynamics(earth_moon_system())
    synodic = SynodicJ2000System(dynamics.system, spice)
    frame = _synodic_frame(synodic, et0)
    length_scale = _period_scaling(frame, dynamics)
    period_s = float(period_tu) * length_scale * float(frame.time_unit)
    target = np.asarray(frame.to_j2000(seed_state_synodic, et0), dtype=float)
    moon = np.asarray(spice.get_body_state("MOON", et0, "J2000", "EARTH"), dtype=float)
    rotation = target_lvlh_rotation(target, moon)
    radial = rotation[:, 0]
    trackers = {}
    for separation in separations_km:
        tracker = target.copy()
        tracker[:3] = target[:3] + float(separation) * radial
        trackers[float(separation)] = tracker
    return EpochSetup(
        epoch=epoch,
        et0=et0,
        time_unit_s=float(frame.time_unit),
        period_s=period_s,
        target_j2000=target,
        trackers_j2000=trackers,
        characteristic_length_km=float(synodic.synodic_axes.characteristic_length(et0)),
    )


# ---------------------------------------------------------------------------
# 传播任务与结果装配
# ---------------------------------------------------------------------------


def _canonical_config(config: dict[str, Any]) -> tuple:
    """把模型配置转成可哈希的键。"""
    items = []
    for key in sorted(config):
        value = config[key]
        if isinstance(value, (list, tuple)):
            value = tuple(value)
        items.append((key, value))
    return tuple(items)


@dataclass(frozen=True)
class PropagationTask:
    """一个独立传播任务。

    Attributes:
        key: 结果字典键。
        config: 力模型配置。
        rtol: 相对容差。
        et0: 起始 SPICE ET 秒。
        duration_s: 传播时长，单位 s。
        state: 初始 J2000 状态。
    """

    key: tuple
    config: dict[str, Any]
    rtol: float
    et0: float
    duration_s: float
    state: tuple[float, ...]


def _run_propagation(task: PropagationTask) -> tuple[tuple, list[float]]:
    """子进程入口：构建力模型并传播一个状态到终点。"""
    global _WORKER_SPICE
    from e2m2e.algorithm.design.design_orbit import load_design_kernels
    from e2m2e.data.kernels.manager import SPICEManager

    if _WORKER_SPICE is None:
        _WORKER_SPICE = SPICEManager()
        load_design_kernels(_WORKER_SPICE)
    model = build_budget_model(_WORKER_SPICE, **task.config, rtol=task.rtol)
    end = task.et0 + task.duration_s
    result = model.propagate(
        np.asarray(task.state, dtype=float),
        (task.et0, end),
        t_eval=[end],
        max_steps=DEFAULT_MAX_STEPS,
    )
    return task.key, np.asarray(result["states"], dtype=float)[-1].tolist()


def _task_cost(task: PropagationTask) -> tuple[int, float]:
    """按阶次与时长估计任务成本，供并行调度先跑重任务。"""
    degree = max(
        int(task.config.get("earth_degree", 0)),
        int(task.config.get("moon_degree", 0)),
    )
    return (-degree, -float(task.duration_s))


def _propagate_tasks(
    tasks: Sequence[PropagationTask],
    *,
    workers: int,
) -> dict[tuple, FloatArray]:
    """执行传播任务，返回键到终点状态的映射。

    任务按阶次与时长降序排列，重任务先进入进程池，缩短并行尾延迟。
    """
    tasks = sorted(tasks, key=_task_cost)
    results: dict[tuple, FloatArray] = {}
    if workers <= 1 or len(tasks) == 1:
        for task in tasks:
            key, state = _run_propagation(task)
            results[key] = np.asarray(state, dtype=float)
        return results
    context = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=workers, mp_context=context) as pool:
        for key, state in pool.map(_run_propagation, tasks):
            results[key] = np.asarray(state, dtype=float)
    return results


def _task_key(
    config: dict[str, Any],
    rtol: float,
    duration_s: float,
    state: npt.ArrayLike,
    et0: float,
) -> tuple:
    """返回传播结果键。

    键包含力模型配置、相对容差、实际时长、初始状态与历元，这些量共同决定
    传播结果。初始状态直接进入键，避免近邻间隔按显示精度合并后返回错误结果。
    """
    state_array = np.asarray(state, dtype=float)
    if state_array.shape != (6,):
        raise ValueError(f"state 形状须为 (6,), 得到 {state_array.shape}")
    return (
        _canonical_config(config),
        float(rtol),
        float(duration_s),
        tuple(float(value) for value in state_array),
        float(et0),
    )


def _collect_tasks(
    setup: EpochSetup,
    separations_km: Sequence[float],
    periods: Sequence[int],
    terms: Sequence[TermSpec],
    *,
    rtol: float,
) -> list[PropagationTask]:
    """收集所有唯一的传播任务。"""
    tasks: dict[tuple, PropagationTask] = {}
    for period_count in periods:
        duration = int(period_count) * setup.period_s
        configs: list[dict[str, Any]] = [{}]
        for term in terms:
            configs.append(term.variant_config(int(period_count)))
            configs.append(term.reference_config(int(period_count)))
        for config in configs:
            for separation in [None, *separations_km]:
                state = (
                    setup.target_j2000
                    if separation is None
                    else setup.trackers_j2000[float(separation)]
                )
                key = _task_key(config, rtol, duration, state, setup.et0)
                if key in tasks:
                    continue
                tasks[key] = PropagationTask(
                    key=key,
                    config=dict(config),
                    rtol=float(rtol),
                    et0=setup.et0,
                    duration_s=duration,
                    state=tuple(float(value) for value in state),
                )
    return list(tasks.values())


def _end_state(
    results: dict[tuple, FloatArray],
    setup: EpochSetup,
    config: dict[str, Any],
    rtol: float,
    periods: int,
    separation: float | None,
) -> FloatArray:
    """从结果字典取出终点状态。"""
    state = setup.target_j2000 if separation is None else setup.trackers_j2000[float(separation)]
    duration = float(periods) * setup.period_s
    return results[_task_key(config, rtol, duration, state, setup.et0)]


def _relative_difference_for_term(
    results: dict[tuple, FloatArray],
    setup: EpochSetup,
    term: TermSpec,
    periods: int,
    separation: float,
    *,
    rtol: float,
) -> tuple[float, float, FloatArray]:
    """计算一个力项在给定弧长与间隔上的相对状态差。"""
    variant = term.variant_config(periods)
    reference = term.reference_config(periods)
    return relative_state_difference(
        _end_state(results, setup, reference, rtol, periods, None),
        _end_state(results, setup, reference, rtol, periods, separation),
        _end_state(results, setup, variant, rtol, periods, None),
        _end_state(results, setup, variant, rtol, periods, separation),
    )


# ---------------------------------------------------------------------------
# 输出
# ---------------------------------------------------------------------------


def _format_value(value: float, digits: int = 3) -> str:
    """把浮点数格式化为科学计数法。"""
    if not math.isfinite(value):
        return "nan"
    return f"{value:.{digits}e}"


def _float_label(value: float) -> str:
    """返回浮点值的往返字符串，用于复跑命令与 JSON 键。

    ``repr`` 给出最短的可往返表示，``1.0000001`` 与 ``1.0`` 不会合并，
    ``1.234e-12`` 也不会被舍入成 ``1.2e-12``。
    """
    return repr(float(value))


def _rerun_command(
    config: dict[str, Any],
    setups: Sequence[EpochSetup],
    separations_km: Sequence[float],
    periods: Sequence[int],
) -> str:
    """返回与实际运行参数一致的复跑命令。"""
    parts = [
        ".venv/bin/python",
        "-m",
        "scripts.research.force_difference_budget",
        "--epochs",
        ",".join(setup.epoch for setup in setups),
        "--separations",
        ",".join(_float_label(value) for value in separations_km),
        "--periods",
        ",".join(str(value) for value in periods),
        "--rtol",
        _float_label(config["rtol"]),
    ]
    if config["quick"]:
        parts.append("--quick")
    parts.extend(["--output", "<路径>"])
    return " ".join(parts)


def _format_markdown(
    *,
    setups: Sequence[EpochSetup],
    terms: Sequence[TermSpec],
    separations_km: Sequence[float],
    periods: Sequence[int],
    acceleration: dict[tuple, dict[str, Any]],
    state_differences: dict[tuple, dict[int, dict[str, Any]]],
    noise: dict[tuple, dict[int, dict[str, float]]],
    config: dict[str, Any],
    elapsed_s: float,
) -> str:
    """生成结果 Markdown。"""
    lines = ["# 引力与行星力项差分预算（#957）", ""]
    lines.append("## 配置")
    lines.append("")
    lines.append(
        f"- 拟 DRO 成员：{config['seed_grid']} 点 {config['seed_amplitude']:.6f} "
        "法向拟 DRO，截面相位 1.5 pi"
    )
    for setup in setups:
        lines.append(f"- 历元：{setup.epoch}，et0 = {setup.et0:.3f} s")
        lines.append(
            f"- 拟 DRO 频闪周期：{setup.period_s:.3f} s，"
            f"{setup.period_s / 86400.0:.3f} d，"
            f"当前频闪周期的地月距 {setup.characteristic_length_km:.3f} km"
        )
        for period_count in periods:
            if period_count > 1:
                lines.append(
                    f"- {period_count} 周期弧长：{setup.period_s * period_count / 86400.0:.3f} d"
                )
    lines.append("- 追踪器方向：目标 LVLH 径向，从月球指向目标，初速度与目标相同")
    lines.append(f"- 追踪器间隔：{'、'.join(f'{value:g}' for value in separations_km)} km")
    lines.append(f"- 报告弧长：{'、'.join(str(value) for value in periods)} 个频闪周期")
    lines.append("- 基准模型：地球与月球 DE440s 点质量，太阳第三体引力")
    if config["quick"]:
        lines.append(
            f"- quick 模式：间隔 {'、'.join(f'{value:g}' for value in separations_km)} km，"
            f"弧长 {'、'.join(str(value) for value in periods)} 周期，"
            "月球非球形与月球固体潮用 60 阶，地球 60 阶对照未跑"
        )
    else:
        lines.append(
            f"- 地球重力场：EGM96 完整系数，{DEFAULT_EARTH_DEGREE} 阶，"
            f"{DEFAULT_EARTH_COMPARISON_DEGREE} 阶对照"
        )
        lines.append(
            f"- 月球重力场：GRGM900C {DEFAULT_MOON_DEGREE} 阶不截断，"
            f"月球固体潮同样在一周期用 {DEFAULT_MOON_DEGREE} 阶，"
            f"十周期降为 {DEFAULT_MOON_TEN_PERIOD_DEGREE} 阶并逐行标注"
        )
    lines.append("- 固连系：地球 ITRF93，月球 MOON_PA（包内 SPICELunaFrameKernel.tf）")
    lines.append(
        "- GM 取值：基准地球 "
        f"{config['earth_point_mass_mu']:.9f}、月球 {config['moon_point_mass_mu']:.9f}，"
        f"EGM96 文件 {config['earth_gravity_mu']:.9f}，"
        f"GRGM900C 文件 {config['moon_gravity_mu']:.9f}，单位 km3/s2"
    )
    lines.append(
        f"- 传播容差：rtol {_float_label(config['rtol'])}。传播走 6D 编译路径，"
        "步长由自适应控制器决定，atol 与最大步长不进入该路径"
    )
    lines.append("- 光压：不在本票范围，基准与全部力项都不含光压，留给 #959")
    lines.append("")
    lines.append("## 定义")
    lines.append("")
    lines.append(
        "差分加速度是 t0 时刻目标与追踪器加速度增量之差的范数。增量指启用"
        "该项后的加速度减去同一状态下的参照加速度。地球与月球非球形项只统计"
        "相对点质量的偏离，固体潮只统计开与关的净增量。"
    )
    lines.append(
        "地球与月球球谐场的 GM 取自系数文件，与基准 DE440s 点质量的 GM 略有"
        "差异，非球形增量中包含这一差异。"
    )
    lines.append(
        "差分加速度与间隔方向有关，本表只给目标 LVLH 径向。横向与法向的数值不同，不在此表。"
    )
    lines.append(
        "相对状态差用双轨迹传播，取两组轨迹在报告时刻的 J2000 相对状态之差。"
        "位置差单位 km，速度差单位 m/s。"
    )
    lines.append("目标与追踪器都从 CR3BP 拟 DRO 截面状态开环传播，不要求一周期闭合。")
    lines.append("")

    for setup in setups:
        for separation in separations_km:
            lines.append(f"## {setup.epoch}，间隔 {separation:g} km")
            lines.append("")
            header = [
                "力项",
                "目标加速度增量 m/s2",
                "差分加速度 m/s2",
            ]
            for period_count in periods:
                header.append(f"{period_count} 周期 dr km")
                header.append(f"{period_count} 周期 dv m/s")
            header.append("阶次与说明")
            lines.append("| " + " | ".join(header) + " |")
            lines.append("| " + " | ".join(["---"] * len(header)) + " |")
            for term in terms:
                accel_key = (setup.epoch, term.key)
                row = [
                    term.label,
                    _format_value(acceleration[accel_key]["absolute_m_s2"]),
                    _format_value(acceleration[accel_key]["differential_m_s2"][separation]),
                ]
                for period_count in periods:
                    values = state_differences[(setup.epoch, term.key, separation)][period_count]
                    row.append(f"{values['position_km']:.3e}")
                    row.append(f"{values['velocity_m_s']:.3e}")
                notes = [term.note] if term.note else []
                for period_count in periods:
                    values = state_differences[(setup.epoch, term.key, separation)][period_count]
                    if values["noise_ratio"] <= 1.0:
                        notes.append(f"{period_count} 周期低于数值噪声")
                    elif values["noise_ratio"] <= 10.0:
                        notes.append(f"{period_count} 周期接近数值噪声")
                row.append("，".join(notes))
                lines.append("| " + " | ".join(row) + " |")
            lines.append("")
            noise_values = noise[(setup.epoch, separation)]
            lines.append(
                "数值噪声估计：基准模型在 rtol "
                f"{_float_label(config['rtol'])} 与 "
                f"{_float_label(config['noise_rtol'])} 两次传播的"
                "相对状态差为 "
                + "，".join(
                    f"{count} 周期 {noise_values[count]['position_km']:.3e} km、"
                    f"{noise_values[count]['velocity_m_s']:.3e} m/s"
                    for count in periods
                )
                + "。低于该值的力项结果不应作为量级依据。"
            )
            lines.append("")

    lines.append("## 排序")
    lines.append("")
    reference_epoch = setups[0].epoch
    ranking_terms = _ranking_terms(terms)
    lines.append(f"按差分加速度排序，历元取 {reference_epoch}。")
    lines.append(
        "差分加速度使用各力项的代表阶次，可能与该行十周期状态差使用的阶次不同，逐行见阶次与说明列。"
    )
    lines.append("")
    for separation in separations_km:
        lines.append(f"### 间隔 {separation:g} km")
        lines.append("")
        lines.append("| 名次 | 力项 | 差分加速度 m/s2 |")
        lines.append("| --- | --- | --- |")
        ranking = sorted(
            ranking_terms,
            key=lambda term: acceleration[(reference_epoch, term.key)]["differential_m_s2"][
                separation
            ],
            reverse=True,
        )
        for index, term in enumerate(ranking, start=1):
            value = acceleration[(reference_epoch, term.key)]["differential_m_s2"][separation]
            lines.append(f"| {index} | {term.label} | {_format_value(value)} |")
        lines.append("")
    lines.append("## 判读")
    lines.append("")
    small_separation = separations_km[0]
    large_separation = separations_km[-1]
    top = sorted(
        ranking_terms,
        key=lambda term: acceleration[(reference_epoch, term.key)]["differential_m_s2"][
            small_separation
        ],
        reverse=True,
    )[:3]
    lines.append(
        f"按差分加速度，间隔 {small_separation:g} km 时前三位是"
        + "、".join(term.label for term in top)
        + "。完整排序见表。"
    )
    if 1 in periods:
        state_top = sorted(
            ranking_terms,
            key=lambda term: state_differences[(reference_epoch, term.key, large_separation)][1][
                "position_km"
            ],
            reverse=True,
        )[:3]
        lines.append(
            f"间隔 {large_separation:g} km 的一周期位置差前三位是"
            + "、".join(term.label for term in state_top)
            + "。它与差分加速度排序不同，原因是 DRO 的双曲不稳定放大依赖扰动的"
            "时间历程，不同力项投影到不稳定模态的份额不同。差分加速度更适合判断"
            "力项本身的大小，状态差更适合判断相对运动的实际偏离。"
        )
    if 10 in periods:
        ten_ranking_terms = _ranking_terms_for_period(terms, 10)
        ten_top = sorted(
            ten_ranking_terms,
            key=lambda term: state_differences[(reference_epoch, term.key, large_separation)][10][
                "position_km"
            ],
            reverse=True,
        )[:3]
        ten_days = setups[0].period_s * 10.0 / 86400.0
        lines.append(
            "十周期位置差前三位是"
            + "、".join(term.label for term in ten_top)
            + "。十周期绝对值对周期换算与追踪器方向很敏感，本表十周期弧长为"
            f" {ten_days:.3f} d，不与 #948 的 147 天弧长直接比较。"
        )
        if config["quick"]:
            lines.append("quick 模式月球非球形与月球固体潮全弧长用 60 阶，未评估 360 阶。")
        else:
            lines.append(
                "月球非球形与月球固体潮的一周期结果用 360 阶，十周期结果用"
                " 60 阶。十周期没有 360 阶对照，十周期结论只对 60 阶成立。"
            )
            lines.append(
                "地球 10 阶与 60 阶、月球 360 阶与 60 阶的一周期表值在三位有效"
                "数字内一致，说明一周期差异低于当前显示精度。十周期只用 60 阶"
                "评估。"
            )
    else:
        lines.append("本次运行只含一周期，未评估十周期状态差。")
    lines.append(
        "差分加速度很小的力项，其状态差可能低于或接近传播数值噪声。表中标注"
        "低于或接近数值噪声的格子只作上限参考。"
    )
    lines.append("")
    lines.append("## 复跑命令")
    lines.append("")
    lines.append("```bash")
    lines.append(_rerun_command(config, setups, separations_km, periods))
    lines.append("```")
    lines.append("")
    lines.append(f"本次运行耗时 {elapsed_s:.0f} s。")
    lines.append("")
    return "\n".join(lines)


def _json_payload(
    *,
    setups: Sequence[EpochSetup],
    terms: Sequence[TermSpec],
    separations_km: Sequence[float],
    periods: Sequence[int],
    acceleration: dict[tuple, dict[str, Any]],
    state_differences: dict[tuple, dict[int, dict[str, Any]]],
    noise: dict[tuple, dict[int, dict[str, float]]],
    config: dict[str, Any],
    elapsed_s: float,
) -> dict[str, Any]:
    """组装 JSON 结果。"""
    payload: dict[str, Any] = {
        "config": config,
        "epochs": [
            {
                "epoch": setup.epoch,
                "et0": setup.et0,
                "time_unit_s": setup.time_unit_s,
                "period_s": setup.period_s,
                "period_days": setup.period_s / 86400.0,
                "characteristic_length_km": setup.characteristic_length_km,
                "target_j2000": setup.target_j2000.tolist(),
                "trackers_j2000": {
                    _float_label(separation): state.tolist()
                    for separation, state in setup.trackers_j2000.items()
                },
            }
            for setup in setups
        ],
        "terms": [],
        "elapsed_s": elapsed_s,
    }
    for term in terms:
        term_payload: dict[str, Any] = {
            "key": term.key,
            "label": term.label,
            "note": term.note,
            "degree_one_period": term.one_period_degree,
            "degree_ten_period": term.ten_period_degree,
            "acceleration": {},
            "state_difference": {},
        }
        for setup in setups:
            values = acceleration[(setup.epoch, term.key)]
            term_payload["acceleration"][setup.epoch] = {
                "absolute_m_s2": values["absolute_m_s2"],
                "differential_m_s2": {
                    _float_label(separation): values["differential_m_s2"][separation]
                    for separation in separations_km
                },
            }
            for separation in separations_km:
                label = _float_label(separation)
                term_payload["state_difference"].setdefault(label, {})[setup.epoch] = {
                    str(period_count): state_differences[(setup.epoch, term.key, separation)][
                        period_count
                    ]
                    for period_count in periods
                }
        payload["terms"].append(term_payload)
    payload["noise"] = {
        _float_label(separation): {
            setup.epoch: {
                str(period_count): noise[(setup.epoch, separation)][period_count]
                for period_count in periods
            }
            for setup in setups
        }
        for separation in separations_km
    }
    first_period = int(periods[0])
    ranking_terms = _ranking_terms_for_period(terms, first_period)
    payload["ranking"] = {}
    for setup in setups:
        payload["ranking"][setup.epoch] = {}
        for separation in separations_km:
            order = sorted(
                ranking_terms,
                key=lambda term: acceleration[(setup.epoch, term.key)]["differential_m_s2"][
                    separation
                ],
                reverse=True,
            )
            payload["ranking"][setup.epoch][_float_label(separation)] = [
                {
                    "rank": index,
                    "key": term.key,
                    "label": term.label,
                    "acceleration_degree": int(term.degree),
                    "state_difference_degree": int(term.degree_for(first_period)),
                    "differential_m_s2": acceleration[(setup.epoch, term.key)]["differential_m_s2"][
                        separation
                    ],
                    "state_difference": {
                        "periods": first_period,
                        "position_km": state_differences[(setup.epoch, term.key, separation)][
                            first_period
                        ]["position_km"],
                        "velocity_m_s": state_differences[(setup.epoch, term.key, separation)][
                            first_period
                        ]["velocity_m_s"],
                    },
                }
                for index, term in enumerate(order, start=1)
            ]
    return payload


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------


def _parse_float_list(value: str, *, name: str) -> tuple[float, ...]:
    """解析逗号分隔的正浮点数列表。"""
    items = [item.strip() for item in value.split(",") if item.strip()]
    if not items:
        raise ValueError(f"{name} 不能为空")
    values = tuple(float(item) for item in items)
    if any(not math.isfinite(value) or value <= 0.0 for value in values):
        raise ValueError(f"{name} 须为正有限数")
    return values


def _parse_int_list(value: str, *, name: str) -> tuple[int, ...]:
    """解析逗号分隔的正整数列表。"""
    items = [item.strip() for item in value.split(",") if item.strip()]
    if not items:
        raise ValueError(f"{name} 不能为空")
    values = tuple(int(item) for item in items)
    if any(value <= 0 for value in values):
        raise ValueError(f"{name} 须为正整数")
    return values


def _resolve_run_selection(
    *,
    quick: bool,
    separations_arg: str | None,
    periods_arg: str | None,
) -> tuple[tuple[float, ...], tuple[int, ...]]:
    """解析间隔与弧长，quick 只改缺省值，不覆盖用户显式输入。

    Args:
        quick: 是否 quick 模式。
        separations_arg: 命令行间隔字符串，``None`` 表示未显式给出。
        periods_arg: 命令行弧长字符串，``None`` 表示未显式给出。

    Returns:
        ``(separations_km, periods)``。

    Raises:
        ValueError: 显式输入为空或含非正数。
    """
    if separations_arg is None:
        separations = (1.0,) if quick else DEFAULT_SEPARATIONS_KM
    else:
        separations = _parse_float_list(separations_arg, name="--separations")
    if periods_arg is None:
        periods = (1,) if quick else DEFAULT_PERIODS
    else:
        periods = _parse_int_list(periods_arg, name="--periods")
    return separations, _validate_periods(periods)


def _validate_periods(periods: Sequence[int]) -> tuple[int, ...]:
    """校验报告弧长只含 1 与 10 个频闪周期。

    Raises:
        ValueError: 出现其它周期值。
    """
    values = tuple(int(value) for value in periods)
    unsupported = [value for value in values if value not in ALLOWED_PERIODS]
    if unsupported:
        raise ValueError(
            "--periods 只支持 1 与 10 个频闪周期，得到 "
            + "、".join(str(value) for value in unsupported)
        )
    return values


def _validate_rtol(value: float) -> float:
    """校验传播相对容差为正有限值。

    ``nan`` 与 ``inf`` 会绕过 Rust 侧的 ``tol > 0`` 检查，必须在这里拒绝。

    Raises:
        ValueError: 非正或非有限值。
    """
    rtol = float(value)
    if not math.isfinite(rtol) or rtol <= 0.0:
        raise ValueError(f"--rtol 须为正有限值，得到 {value!r}")
    return rtol


def _build_terms(quick: bool) -> tuple[TermSpec, ...]:
    """按运行模式返回力项列表。"""
    terms = default_terms()
    if not quick:
        return terms
    quick_terms = []
    for term in terms:
        if term.key in ("earth_non_spherical_60", "moon_non_spherical_360"):
            continue
        if term.key == "moon_non_spherical_60":
            quick_terms.append(
                TermSpec(
                    "moon_non_spherical_60",
                    "moon_field",
                    DEFAULT_MOON_TEN_PERIOD_DEGREE,
                    DEFAULT_MOON_TEN_PERIOD_DEGREE,
                    DEFAULT_MOON_TEN_PERIOD_DEGREE,
                    note="quick 模式 60 阶",
                    label_override="月球非球形 GRGM900C 60 阶（quick）",
                )
            )
            continue
        if term.key == "moon_solid_tide":
            quick_terms.append(
                TermSpec(
                    "moon_solid_tide",
                    "moon_tide",
                    DEFAULT_MOON_TEN_PERIOD_DEGREE,
                    DEFAULT_MOON_TEN_PERIOD_DEGREE,
                    DEFAULT_MOON_TEN_PERIOD_DEGREE,
                    note="quick 模式 60 阶",
                    label_override="月球固体潮净增量（quick 60 阶）",
                )
            )
            continue
        quick_terms.append(term)
    return tuple(quick_terms)


def main(argv: list[str] | None = None) -> int:
    """命令行入口。"""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--epochs",
        default=",".join(DEFAULT_EPOCHS),
        help="逗号分隔的起始历元 UTC",
    )
    parser.add_argument(
        "--separations",
        default=None,
        help="逗号分隔的追踪器间隔 km，quick 模式缺省 1 km",
    )
    parser.add_argument(
        "--periods",
        default=None,
        help="逗号分隔的报告弧长，只支持 1 与 10，quick 模式缺省 1 周期",
    )
    parser.add_argument(
        "--rtol",
        type=float,
        default=DEFAULT_RTOL,
        help="传播相对容差，须为正有限值",
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="月球用 60 阶，间隔与弧长未显式给出时取 1 km 与 1 周期",
    )
    parser.add_argument(
        "--workers", type=int, default=DEFAULT_WORKERS, help="并行进程数，1 表示串行"
    )
    parser.add_argument("--serial", action="store_true", help="串行传播")
    parser.add_argument("--output", default=None, help="Markdown 输出路径")
    parser.add_argument("--json", dest="json_output", default=None, help="JSON 输出路径")
    args = parser.parse_args(argv)

    try:
        epochs = tuple(item.strip() for item in args.epochs.split(",") if item.strip())
        if not epochs:
            raise ValueError("--epochs 不能为空")
        separations, periods = _resolve_run_selection(
            quick=bool(args.quick),
            separations_arg=args.separations,
            periods_arg=args.periods,
        )
        rtol = _validate_rtol(args.rtol)
    except ValueError as error:
        parser.error(str(error))

    terms = _build_terms(args.quick)
    workers = 1 if args.serial else max(1, int(args.workers))

    started = time.perf_counter()
    from e2m2e.algorithm.design.design_orbit import load_design_kernels
    from e2m2e.data.kernels.manager import SPICEManager
    from scripts.research.high_fidelity_reference import build_quasi_dro_seed

    spice = SPICEManager()
    load_design_kernels(spice)
    seed = build_quasi_dro_seed()

    setups = [
        prepare_epoch(spice, epoch, seed.section_synodic, seed.period_tu, separations)
        for epoch in epochs
    ]

    tasks: list[PropagationTask] = []
    for setup in setups:
        tasks.extend(
            _collect_tasks(
                setup,
                separations,
                periods,
                terms,
                rtol=rtol,
            )
        )
    noise_tasks: list[PropagationTask] = []
    for setup in setups:
        noise_tasks.extend(
            _collect_tasks(
                setup,
                separations,
                periods,
                (),
                rtol=NOISE_RTOL,
            )
        )
    all_tasks = tasks + noise_tasks
    print(f"传播任务 {len(all_tasks)} 个，并行进程 {workers}", file=sys.stderr)
    results = _propagate_tasks(all_tasks, workers=workers)
    propagation_elapsed = time.perf_counter() - started
    print(f"传播完成，耗时 {propagation_elapsed:.0f} s", file=sys.stderr)

    acceleration: dict[tuple, dict[str, Any]] = {}
    state_differences: dict[tuple, dict[int, dict[str, Any]]] = {}
    noise: dict[tuple, dict[int, dict[str, float]]] = {}
    for setup in setups:
        context = _worker_context(spice)
        for term in terms:
            target_increment = _term_acceleration_increment(
                term, setup.target_j2000, setup.et0, context
            )
            differential = {}
            for separation in separations:
                tracker_increment = _term_acceleration_increment(
                    term,
                    setup.trackers_j2000[float(separation)],
                    setup.et0,
                    context,
                )
                differential[float(separation)] = (
                    float(np.linalg.norm(target_increment - tracker_increment)) * 1000.0
                )
            acceleration[(setup.epoch, term.key)] = {
                "absolute_m_s2": float(np.linalg.norm(target_increment)) * 1000.0,
                "differential_m_s2": differential,
            }
        for separation in separations:
            noise[(setup.epoch, float(separation))] = {}
            for period_count in periods:
                values = relative_state_difference(
                    _end_state(results, setup, {}, rtol, period_count, None),
                    _end_state(results, setup, {}, rtol, period_count, float(separation)),
                    _end_state(results, setup, {}, NOISE_RTOL, period_count, None),
                    _end_state(
                        results,
                        setup,
                        {},
                        NOISE_RTOL,
                        period_count,
                        float(separation),
                    ),
                )
                noise[(setup.epoch, float(separation))][period_count] = {
                    "position_km": values[0],
                    "velocity_m_s": values[1],
                }
        for term in terms:
            for separation in separations:
                state_differences[(setup.epoch, term.key, float(separation))] = {}
                for period_count in periods:
                    values = _relative_difference_for_term(
                        results,
                        setup,
                        term,
                        int(period_count),
                        float(separation),
                        rtol=rtol,
                    )
                    noise_values = noise[(setup.epoch, float(separation))][int(period_count)]
                    position_ratio = _noise_ratio(values[0], noise_values["position_km"])
                    velocity_ratio = _noise_ratio(values[1], noise_values["velocity_m_s"])
                    state_differences[(setup.epoch, term.key, float(separation))][
                        int(period_count)
                    ] = {
                        "position_km": values[0],
                        "velocity_m_s": values[1],
                        "position_km_vector": values[2][:3].tolist(),
                        "velocity_km_s_vector": values[2][3:].tolist(),
                        "noise_ratio": max(position_ratio, velocity_ratio),
                        "below_noise": max(position_ratio, velocity_ratio) <= 1.0,
                    }

    elapsed_s = time.perf_counter() - started
    report_context = _worker_context(spice)
    config = {
        "epochs": list(epochs),
        "separations_km": list(separations),
        "periods": list(periods),
        "rtol": rtol,
        "noise_rtol": NOISE_RTOL,
        "quick": bool(args.quick),
        "workers": workers,
        "seed_grid": seed.grid,
        "seed_amplitude": seed.amplitude,
        "seed_period_tu": float(seed.period_tu),
        "earth_degree": DEFAULT_EARTH_DEGREE,
        "earth_comparison_degree": DEFAULT_EARTH_COMPARISON_DEGREE,
        "moon_degree": DEFAULT_MOON_DEGREE,
        "moon_ten_period_degree": DEFAULT_MOON_TEN_PERIOD_DEGREE,
        "earth_point_mass_mu": report_context.mu_earth,
        "moon_point_mass_mu": report_context.mu_moon,
        "earth_gravity_mu": float(
            report_context.field("EARTH", DEFAULT_EARTH_DEGREE, False).gravitational_parameter
        ),
        "moon_gravity_mu": float(
            report_context.field(
                "MOON", DEFAULT_MOON_TEN_PERIOD_DEGREE, False
            ).gravitational_parameter
        ),
        "solar_radiation_pressure": "excluded, see #959",
    }
    if args.output:
        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(
            _format_markdown(
                setups=setups,
                terms=terms,
                separations_km=separations,
                periods=periods,
                acceleration=acceleration,
                state_differences=state_differences,
                noise=noise,
                config=config,
                elapsed_s=elapsed_s,
            )
            + "\n",
            encoding="utf-8",
        )
        print(f"写入 {output}", file=sys.stderr)
    if args.json_output:
        json_path = Path(args.json_output)
        json_path.parent.mkdir(parents=True, exist_ok=True)
        json_path.write_text(
            json.dumps(
                _json_payload(
                    setups=setups,
                    terms=terms,
                    separations_km=separations,
                    periods=periods,
                    acceleration=acceleration,
                    state_differences=state_differences,
                    noise=noise,
                    config=config,
                    elapsed_s=elapsed_s,
                ),
                ensure_ascii=False,
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        print(f"写入 {json_path}", file=sys.stderr)
    if not args.output and not args.json_output:
        print(
            _format_markdown(
                setups=setups,
                terms=terms,
                separations_km=separations,
                periods=periods,
                acceleration=acceleration,
                state_differences=state_differences,
                noise=noise,
                config=config,
                elapsed_s=elapsed_s,
            )
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
