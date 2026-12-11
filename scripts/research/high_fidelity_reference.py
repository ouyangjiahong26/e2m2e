#!/usr/bin/env python
"""高保真拟 DRO 参考轨迹修正（#954）。

以 #948 的 33 点 0.0255 法向拟 DRO 成员在截面相位 1.5 pi 的状态为种子，
把它映射到地心 J2000，再用一周期多重打靶修正初始状态与周期，得到一条在
高保真力模型下闭合的参考轨迹。每个历元独立成一条轨迹，四个季节历元可
按进程并行。

坐标与自由变量
--------------

会合系状态是无量纲的 CR3BP 状态，时间以 TU 计。第 ``i`` 个节点的时间为
``et0 + i * period_grid / n_nodes * TU``，初始猜测取全模型下种子轨迹在
这些时刻的等分采样，因此初始连续残差为零，只剩参考闭合残差需要修正。节点
状态是自由变量，周期在阻尼牛顿中自由，在最小二乘中默认固定。自由周期
不得小于等于末段起点，否则末段时长为零或为负。分段传播在 J2000 完成，
端点状态与 STM 经 :mod:`scripts.research.high_fidelity_relative` 的
``SynodicFrame`` 换回会合系，闭合段再把终点映射到 ``et0`` 时刻的会合系，
因此闭合条件是惯性系闭合，而不是会合系状态周期。

最低阶延拓级默认用位置 km 与速度 mm/s 缩放的最小二乘信赖域求解，
残差范数小于 1 表示 1 km 与 1 mm/s 两个判据同时满足。默认固定周期，
未知量与连续方程都是 6n，此时 ``--gauge-z`` 追加一行固定初始点法向
坐标，形成 6n+1 个残差对 6n 个未知量的超定软约束。``--free-period``
把周期也作为未知量，未知量变为 6n+1。同时启用 ``--gauge-z`` 时，规范行
与连续方程构成方阵，对周期加下界，拒绝末段时长为负的周期。高阶延拓级
改用阻尼牛顿，牛顿步
取缩放后的最小范数解并用信赖域限制单步范数。周期只通过最后一段的时长
进入方程，内部节点时间在一次求解内固定，最后一段吸收周期变化。

收敛判据
--------

位置闭合不超过 1 km，速度闭合不超过 1 mm/s，连续残差也必须同时满足
两个判据。求解默认把残差目标压到 1 m 与 0.1 mm/s 以下，再把实际残差
写进结果。没有达到判据时状态三元组如实报告 FAILED、STAGNATED、
INFEASIBLE 或 MAX_ITERATIONS，不把未收敛结果标成收敛。自由周期不大于
末段起点时以 INFEASIBLE 与 INVALID_PERIOD 拒绝。

力模型
------

DE440s 的地球、月球、太阳质点引力，EGM96 地球非球形至少 10 阶，GRGM900C
月球 360 阶不截断，月球与地球固体潮，金星、木星第三体，炮弹光压 5 m2、
500 kg、Cr 1.5，配地球与月圆锥阴影。相对论不在本 issue 的范围内。

用法
----

    .venv/bin/python scripts/research/high_fidelity_reference.py \\
        --epochs 2026-01-01T00:00:00 --nodes 16 --output /tmp/ref.md

四历元全模型复现命令：

    .venv/bin/python scripts/research/high_fidelity_reference.py \\
        --epochs 2026-01-01T00:00:00,2026-04-01T00:00:00,\\
2026-07-01T00:00:00,2026-10-01T00:00:00 \\
        --nodes 16 --solver least-squares --gauge-z --gauge-weight 100 \\
        --max-nfev 200 --max-iterations 2 --output /tmp/ref.md

``--output`` 给出 Markdown 路径，JSON 默认写到同名 ``.json``。四个历元默认
并行，每个进程各自加载 SPICE。全模型计算量很大，调试时可用 ``--earth-degree``
与 ``--moon-degree`` 降低阶次，或用 ``--no-continuation`` 关闭逐级延拓。
``--solver newton`` 退回纯阻尼牛顿路径。``--nodes`` 可按需改为 32。
"""

from __future__ import annotations

import argparse
import importlib
import json
import math
import multiprocessing
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Protocol

import numpy as np
import numpy.typing as npt
from scipy.optimize import least_squares

from e2m2e.algorithm.coordinate.coordinate_system import CoordinateSystem
from e2m2e.algorithm.coordinate.standard_axes import ICRSAxes
from e2m2e.algorithm.coordinate.standard_origins import CelestialBodyOrigin
from e2m2e.algorithm.coordinate.synodic_j2000 import SynodicJ2000System
from e2m2e.algorithm.design.design_orbit import load_design_kernels
from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.dynamics.ephemeris_system import EphemerisSystem
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.forces import (
    ConicalShadowModel,
    ForceModel,
    GravityField,
    IndirectTerm,
    SolarRadiationPressure,
    ThirdBodyGravity,
)
from e2m2e.algorithm.torus import construct_normal_quasi_dro
from e2m2e.algorithm.torus.construction import evaluate_torus_curve
from e2m2e.data.kernels.manager import SPICEManager
from e2m2e.data.templates.seed import _DRO_SEED_X0
from e2m2e.exceptions import E2M2EError, PropagationFailure, RustExtensionUnavailableError
from e2m2e.status import ConvergenceState, FailureCause, ResultStatus


class SynodicFrameLike(Protocol):
    """求解器使用的最小会合系帧接口。

    实际实现是 :class:`scripts.research.high_fidelity_relative.SynodicFrame`。
    测试可注入单位映射帧，因此求解器只依赖这一组方法。
    """

    et0: float
    time_unit: float
    system: Any

    def to_j2000(self, state_synodic: npt.ArrayLike, et: float) -> np.ndarray:
        """把会合系状态换成地心 J2000。"""

    def from_j2000(self, state_j2000: npt.ArrayLike, et: float) -> np.ndarray:
        """把地心 J2000 状态换回会合系。"""

    def to_j2000_matrix(self, et: float) -> np.ndarray:
        """返回会合系到 J2000 的 6x6 线性部分。"""

    def from_j2000_matrix(self, et: float) -> np.ndarray:
        """返回 J2000 到会合系的 6x6 线性部分。"""


__all__ = [
    "DEFAULT_EPOCHS",
    "EpochResult",
    "InvalidPeriodError",
    "QuasiDroSeed",
    "ReferenceSolution",
    "build_quasi_dro_seed",
    "build_reference_model",
    "cr3bp_node_guess",
    "solve_periodic_reference",
    "solve_periodic_reference_least_squares",
]

#: 默认四个季节历元，单位 UTC。
DEFAULT_EPOCHS = (
    "2026-01-01T00:00:00",
    "2026-04-01T00:00:00",
    "2026-07-01T00:00:00",
    "2026-10-01T00:00:00",
)

#: 拟 DRO 代表成员的网格与目标法向振幅。
DEFAULT_GRID = 33
DEFAULT_AMPLITUDE = 0.0255

#: 调用方截面相位，对应本仓 2:1 DRO 种子的物理 +z 峰值。
DEFAULT_SECTION_PHASE_Z = 1.5 * math.pi

#: 默认多重打靶节点数。#948 测得单周期 STM 范数约 3e6，16 节点把每段
#: 放大压到约 2.5 倍，最小二乘求解更稳。
DEFAULT_NODES = 16

#: 最小二乘求解的默认函数评估上限。
DEFAULT_MAX_NFEV = 400

#: 默认力模型阶次。
DEFAULT_EARTH_DEGREE = 10
DEFAULT_MOON_DEGREE = 360

#: 逐级延拓的中间阶次，最终阶次由命令行参数决定。
_CONTINUATION_LEVELS = ((2, 2), (10, 10), (10, 60))

#: 收敛判据：位置 km，速度 km/s。1 mm/s 等于 1e-6 km/s。
REQUIRED_POSITION_KM = 1.0
REQUIRED_VELOCITY_KM_S = 1e-6

#: 求解目标，比验收判据更紧，留出报告余量。
DEFAULT_TARGET_POSITION_KM = 1e-3
DEFAULT_TARGET_VELOCITY_KM_S = 1e-7

#: 传播容差与最大步长。最大步长 1800 s 时 360 阶 STM 分段约为 600 s 的
#: 四成耗时，自适应误差控制仍按 1e-12 收步。
DEFAULT_RTOL = 1e-12
DEFAULT_ATOL = 1e-12
DEFAULT_MAX_STEP = 1800.0

#: 单段传播的最大积分步数。
DEFAULT_MAX_STEPS = 200_000

#: 最小范数牛顿步中周期的缩放，单位 TU。
_PERIOD_STEP_SCALE = 1.0

#: 信赖域半径：缩放后的状态与周期步长范数上限。
_TRUST_RADIUS_INITIAL = 0.01
_TRUST_RADIUS_MAX = 0.5
_TRUST_RADIUS_MIN = 1e-8
_TRUST_GROWTH = 1.5
_TRUST_SHRINK = 0.25


@dataclass(frozen=True)
class QuasiDroSeed:
    """CR3BP 拟 DRO 种子在截面相位处的状态与周期。

    Attributes:
        section_synodic: 截面处的会合系无量纲状态，形状 ``(6,)``。
        period_tu: 拟 DRO 的频闪周期，单位 TU。
        rotation_number: 每频闪周期的慢相位推进角，单位 rad。
        amplitude: 环面相对种子轨道的最大法向偏离，月球距离单位。
        grid: 环面相位网格点。
    """

    section_synodic: np.ndarray
    period_tu: float
    rotation_number: float
    amplitude: float
    grid: int


@dataclass(frozen=True)
class ReferenceSolution:
    """一周期多重打靶的修正结果。

    Attributes:
        status: 收敛状态。
        cause: 失败原因码，收敛时为 NONE。
        message: 结局说明。
        initial_synodic: 修正后的会合系初始状态，形状 ``(6,)``。
        node_states_synodic: 修正后的各节点会合系状态，形状 ``(n_nodes, 6)``。
        period_tu: 修正后的周期，单位 TU。
        iterations: 求解次数。牛顿路径是接受的迭代步数，最小二乘路径
            是函数评估次数。
        residual_history: 物理二范数残差指标，位置按 km、速度按 km/s
            换算。牛顿路径按接受的迭代步记录，最小二乘路径按函数评估
            记录，两条路径的量纲一致但采样点不同。
        closure_position_km: 惯性系下的参考闭合位置残差，单位 km。
        closure_velocity_km_s: 惯性系下的参考闭合速度残差，单位 km/s。
        max_continuity_position_km: 各分段连续位置残差的最大值，单位 km。
        max_continuity_velocity_km_s: 各分段连续速度残差的最大值，单位 km/s。
    """

    status: ConvergenceState
    cause: FailureCause
    message: str
    initial_synodic: np.ndarray
    node_states_synodic: np.ndarray
    period_tu: float
    iterations: int
    residual_history: list[float] = field(default_factory=list)
    closure_position_km: float = float("nan")
    closure_velocity_km_s: float = float("nan")
    max_continuity_position_km: float = float("nan")
    max_continuity_velocity_km_s: float = float("nan")

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)


@dataclass(frozen=True)
class EpochResult:
    """单个历元的参考轨迹修正结果与报告字段。"""

    epoch: str
    et0: float
    time_unit_s: float
    node_epochs: list[float]
    characteristic_length_km: float
    seed_j2000: np.ndarray
    seed_synodic: np.ndarray
    initial_j2000: np.ndarray
    initial_synodic: np.ndarray
    period_guess_tu: float
    period_tu: float
    period_seed_tu: float
    status: str
    cause: str
    message: str
    converged: bool
    meets_requirement: bool
    closure_position_km: float
    closure_velocity_km_s: float
    max_continuity_position_km: float
    max_continuity_velocity_km_s: float
    correction_position_km: float
    correction_velocity_m_s: float
    arc_max_position_km: float
    arc_max_velocity_m_s: float
    iterations: int
    elapsed_s: float
    residual_history: list[float]
    node_states_synodic: np.ndarray


@dataclass(frozen=True)
class _Evaluation:
    """一次残差与雅可比评估的结果。"""

    residual: np.ndarray
    jacobian: np.ndarray | None
    metric: float
    closure_position_km: float
    closure_velocity_km_s: float
    max_continuity_position_km: float
    max_continuity_velocity_km_s: float


class _ModelEvaluationError(Exception):
    """模型求值失败，携带精确的状态三元组。"""

    def __init__(
        self,
        status: ConvergenceState,
        cause: FailureCause,
        message: str,
    ) -> None:
        self.status = status
        self.cause = cause
        self.message = message
        super().__init__(message)


def _propagation_failure_status(
    error: BaseException,
) -> tuple[ConvergenceState, FailureCause, str]:
    """把传播、能力与输入异常映射成状态三元组。

    ``PropagationFailure`` 只继承 ``E2M2EError``，不继承 ``RuntimeError``，
    必须专门捕获。``NotImplementedError`` 与 ``RustExtensionUnavailableError``
    表示传播能力不可用。其它 ``E2M2EError``、``ValueError`` 与 ``TypeError``
    按输入或配置错误处理。``RuntimeError`` 归为传播失败。
    """
    name = type(error).__name__
    if isinstance(error, PropagationFailure):
        return (
            ConvergenceState.FAILED,
            FailureCause.INTEGRATION_FAILED,
            f"传播失败（{name}）：{error}",
        )
    if isinstance(error, (RustExtensionUnavailableError, NotImplementedError)):
        return (
            ConvergenceState.FAILED,
            FailureCause.BACKEND_FAILURE,
            f"传播能力不可用（{name}）：{error}",
        )
    if isinstance(error, (E2M2EError, ValueError, TypeError)):
        return (
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            f"输入或配置错误（{name}）：{error}",
        )
    return (
        ConvergenceState.FAILED,
        FailureCause.INTEGRATION_FAILED,
        f"传播失败（{name}）：{error}",
    )


_MODEL_EXCEPTION_TYPES: tuple[type[BaseException], ...] = (
    PropagationFailure,
    RustExtensionUnavailableError,
    NotImplementedError,
    E2M2EError,
    ValueError,
    TypeError,
    RuntimeError,
)


class _FrameCache:
    """缓存会合系与 J2000 之间的仿射线性部分，避免重复调用 SPICE。"""

    def __init__(self, frame: SynodicFrameLike) -> None:
        self.frame = frame
        self._forward: dict[float, np.ndarray] = {}
        self._inverse: dict[float, np.ndarray] = {}

    def to_j2000_matrix(self, et: float) -> np.ndarray:
        matrix = self._forward.get(et)
        if matrix is None:
            matrix = self.frame.to_j2000_matrix(et)
            self._forward[et] = matrix
        return matrix

    def from_j2000_matrix(self, et: float) -> np.ndarray:
        matrix = self._inverse.get(et)
        if matrix is None:
            matrix = self.frame.from_j2000_matrix(et)
            self._inverse[et] = matrix
        return matrix


def build_quasi_dro_seed(
    *,
    grid: int = DEFAULT_GRID,
    amplitude: float = DEFAULT_AMPLITUDE,
    phase_z: float = DEFAULT_SECTION_PHASE_Z,
    dynamics: CR3BPDynamics | None = None,
) -> QuasiDroSeed:
    """构造 #948 的拟 DRO 代表成员并取截面状态。

    Args:
        grid: 环面相位网格点数。
        amplitude: 目标最大法向振幅，月球距离单位。
        phase_z: 调用方法向模态初相，单位 rad。
        dynamics: 地月 CR3BP 动力学，缺省用标准地月系统。

    Returns:
        :class:`QuasiDroSeed`，截面状态为会合系无量纲状态。

    Raises:
        RuntimeError: 环面构造未收敛。
    """
    if dynamics is None:
        dynamics = CR3BPDynamics(earth_moon_system())
    standard = _correct_dro(dynamics, _DRO_SEED_X0, None)
    orbit = _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, standard)
    torus = construct_normal_quasi_dro(orbit, amplitude, n_points=grid, dynamics=dynamics)
    if torus.status is not ConvergenceState.CONVERGED:
        raise RuntimeError(f"CR3BP 拟 DRO 环面未收敛：{torus.status.value} {torus.message}")
    phase = 0.5 * math.pi - float(phase_z)
    section = np.asarray(evaluate_torus_curve(torus.curve_states, [phase])[0], dtype=float)
    return QuasiDroSeed(
        section_synodic=section,
        period_tu=float(torus.strobe_period),
        rotation_number=float(torus.rotation_number),
        amplitude=float(torus.amplitude),
        grid=int(grid),
    )


def cr3bp_node_guess(
    dynamics: CR3BPDynamics,
    state_synodic: npt.ArrayLike,
    period_tu: float,
    n_nodes: int,
) -> np.ndarray:
    """用 CR3BP 传播给出多重打靶节点的初始猜测。

    Args:
        dynamics: 地月 CR3BP 动力学。
        state_synodic: 起始会合系状态，形状 ``(6,)``。
        period_tu: 一个周期的时长，单位 TU。
        n_nodes: 节点数。

    Returns:
        节点猜测，形状 ``(n_nodes, 6)``，时间为 ``i * period_tu / n_nodes``。

    Raises:
        ValueError: 节点数非正。
    """
    if n_nodes < 1:
        raise ValueError(f"n_nodes 须为正，当前 {n_nodes}")
    state = np.asarray(state_synodic, dtype=float)
    times = np.arange(n_nodes) * (float(period_tu) / n_nodes)
    result = dynamics.propagate(state, (0.0, float(period_tu)), t_eval=times)
    return np.asarray(result["states"], dtype=float)


def build_reference_model(
    spice: SPICEManager,
    *,
    earth_degree: int = DEFAULT_EARTH_DEGREE,
    moon_degree: int = DEFAULT_MOON_DEGREE,
    srp_area: float | None = 5.0,
    srp_mass: float = 500.0,
    srp_cr: float = 1.5,
    rtol: float = DEFAULT_RTOL,
    atol: float = DEFAULT_ATOL,
    max_step: float = DEFAULT_MAX_STEP,
) -> ForceModel:
    """构造地心 J2000 的全模型力。

    Args:
        spice: 已加载行星历内核的 SPICE 管理器。
        earth_degree: 地球球谐阶次，使用 EGM96 系数。
        moon_degree: 月球球谐阶次，使用包内 GRGM900C 系数。
        srp_area: 光压迎风截面积，``None`` 表示不启用光压。
        srp_mass: 光压模型质量。
        srp_cr: 光压反射系数。
        rtol: 传播相对容差。
        atol: 传播绝对容差。
        max_step: 最大积分步长，单位 s。

    Returns:
        配好固体潮、第三体与圆锥阴影光压的 ``ForceModel``。

    Raises:
        ValueError: 球谐阶次小于 2，无法启用固体潮。
    """
    if earth_degree < 2 or moon_degree < 2:
        raise ValueError("earth_degree 与 moon_degree 须不小于 2")
    data = Path(__file__).resolve().parent.parent.parent / "e2m2e" / "algorithm" / "forces" / "data"
    bodies = ["EARTH", "MOON", "SUN", "VENUS", "JUPITER"]
    system = EphemerisSystem(bodies=bodies, spice=spice, origin="EARTH")
    system.coordinate_system = CoordinateSystem(
        axes=ICRSAxes(),
        origin=CelestialBodyOrigin("EARTH", spice=spice),
    )
    forces = [
        GravityField(
            "EARTH",
            degree=int(earth_degree),
            gravity_file=data / "EGM96.cof",
            tide_mode="solid",
        ),
        GravityField("MOON", degree=int(moon_degree), tide_mode="solid"),
        IndirectTerm("MOON"),
        ThirdBodyGravity("SUN"),
        ThirdBodyGravity("VENUS"),
        ThirdBodyGravity("JUPITER"),
    ]
    if srp_area is not None:
        forces.append(
            SolarRadiationPressure(
                area=float(srp_area),
                mass=float(srp_mass),
                cr=float(srp_cr),
                shadow=ConicalShadowModel(["EARTH", "MOON"]),
            )
        )
    model = ForceModel(system, forces=forces)
    model.rtol = float(rtol)
    model.atol = float(atol)
    model.max_step = float(max_step)
    return model


def _continuation_levels(earth_degree: int, moon_degree: int) -> tuple[tuple[int, int], ...]:
    """按请求阶次裁剪中间延拓级次，最后一级始终是请求阶次。"""
    levels: list[tuple[int, int]] = []
    for earth, moon in _CONTINUATION_LEVELS:
        if earth <= earth_degree and moon <= moon_degree:
            levels.append((earth, moon))
    levels.append((int(earth_degree), int(moon_degree)))
    unique: list[tuple[int, int]] = []
    for level in levels:
        if level not in unique:
            unique.append(level)
    return tuple(unique)


def _propagate(
    model: Any,
    state: npt.ArrayLike,
    t_span: tuple[float, float],
    *,
    with_stm: bool,
    max_steps: int,
) -> dict[str, Any]:
    """调用模型传播，统一 t_eval 为区间终点。"""
    return model.propagate(
        state,
        t_span,
        t_eval=[float(t_span[1])],
        with_stm=with_stm,
        max_steps=max_steps,
    )


def _flow_rate(model: Any, state: np.ndarray, et: float, time_unit_s: float) -> np.ndarray:
    """用短传播估计 J2000 状态导数，供周期的雅可比列使用。"""
    step = min(1.0, max(1e-3 * float(time_unit_s), 1e-9))
    result = _propagate(model, state, (et, et + step), with_stm=False, max_steps=1_000)
    end = np.asarray(result["states"], dtype=float)[-1]
    acceleration = (end[3:] - state[3:]) / step
    return np.concatenate([state[3:], acceleration])


class InvalidPeriodError(ValueError):
    """自由周期不大于末段起点时抛出。

    节点时间按 ``i * period_guess / nodes`` 铺开，末段从第 ``nodes - 1``
    个节点走到 ``et0 + period``。周期不大于 ``minimum_period_tu`` 时末段
    时长为零或负，反向积分可以得到很小的残差，必须拒绝并报 INFEASIBLE。

    Attributes:
        period_tu: 被拒绝的周期，单位 TU。
        min_period_tu: 允许的最小周期，单位 TU。
    """

    def __init__(self, period_tu: float, min_period_tu: float) -> None:
        self.period_tu = float(period_tu)
        self.min_period_tu = float(min_period_tu)
        super().__init__(
            f"周期 {self.period_tu:.9f} TU 须大于末段起点 {self.min_period_tu:.9f} TU，"
            "末段时长为零或负"
        )


class _PeriodicShooting:
    """在一个固定节点时间网格上做一周期多重打靶。

    未知量为各节点会合系状态与周期。第 ``i`` 段从节点 ``i`` 传播到节点
    ``i+1``，最后一段从末节点传播到 ``et0 + period``，并把终点映射回
    ``et0`` 时刻的会合系。周期自由时未知量比连续方程多一个，牛顿步取
    缩放后的最小范数解。周期固定时节点网格按该周期均匀铺开，未知量只含
    节点状态。
    """

    def __init__(
        self,
        model: Any,
        frame: SynodicFrameLike,
        guess_nodes: np.ndarray,
        period_guess_tu: float,
        *,
        max_steps: int = DEFAULT_MAX_STEPS,
        free_period: bool = True,
    ) -> None:
        self.model = model
        self.frame = frame
        self.cache = _FrameCache(frame)
        self.nodes = int(np.asarray(guess_nodes).shape[0])
        if self.nodes < 1:
            raise ValueError("节点数须为正")
        self.guess = np.asarray(guess_nodes, dtype=float).reshape(self.nodes, 6)
        self.period_guess = float(period_guess_tu)
        self.free_period = bool(free_period)
        self.step_tu = self.period_guess / self.nodes
        self.time_unit_s = float(frame.time_unit)
        self.et0 = float(frame.et0)
        self.node_epochs = np.array(
            [self.et0 + index * self.step_tu * self.time_unit_s for index in range(self.nodes)]
        )
        self.max_steps = int(max_steps)
        self.l_c0 = float(frame.system.synodic_axes.characteristic_length(self.et0))

    @property
    def minimum_period_tu(self) -> float:
        """自由周期下界，等于末段起点的会合系时间。

        周期不超过该值时末段时长为零或为负，反向积分会得到没有物理意义
        的残差，必须拒绝。
        """
        return self.period_guess * (self.nodes - 1) / self.nodes

    def initial_unknowns(self) -> np.ndarray:
        """返回展平的初始未知量。"""
        if self.free_period:
            return np.concatenate([self.guess.ravel(), [self.period_guess]])
        return self.guess.ravel().copy()

    def _segment(
        self,
        state_synodic: np.ndarray,
        et_start: float,
        et_end: float,
        output_epoch: float,
        *,
        with_stm: bool,
    ) -> tuple[np.ndarray, np.ndarray | None, np.ndarray]:
        """传播一段并把端点状态与 STM 换回会合系。

        Returns:
            ``(end_synodic, jacobian_block, end_j2000)``。``with_stm=False``
            时 ``jacobian_block`` 为 ``None``。
        """
        start_j2000 = self.frame.to_j2000(state_synodic, et_start)
        result = _propagate(
            self.model,
            start_j2000,
            (et_start, et_end),
            with_stm=with_stm,
            max_steps=self.max_steps,
        )
        end_j2000 = np.asarray(result["states"], dtype=float)[-1]
        end_synodic = self.frame.from_j2000(end_j2000, output_epoch)
        block = None
        if with_stm:
            phi = np.asarray(result["stm"], dtype=float)[-1]
            block = (
                self.cache.from_j2000_matrix(output_epoch)
                @ phi
                @ self.cache.to_j2000_matrix(et_start)
            )
        return end_synodic, block, end_j2000

    def evaluate(self, unknowns: np.ndarray, *, with_stm: bool) -> _Evaluation:
        """计算连续残差与可选雅可比。"""
        unknowns = np.asarray(unknowns, dtype=float)
        states = unknowns[: 6 * self.nodes].reshape(self.nodes, 6)
        period = float(unknowns[-1]) if self.free_period else self.period_guess
        min_period = self.minimum_period_tu if self.free_period else 0.0
        if (
            not math.isfinite(period)
            or period <= 0.0
            or (self.free_period and period <= self.minimum_period_tu)
        ):
            raise InvalidPeriodError(period, min_period)
        residual = np.zeros(6 * self.nodes)
        columns = 6 * self.nodes + (1 if self.free_period else 0)
        jacobian = np.zeros((6 * self.nodes, columns)) if with_stm else None
        continuity_position = 0.0
        continuity_velocity = 0.0
        closure_position = float("nan")
        closure_velocity = float("nan")
        end_j2000_final = None
        final_epoch = self.et0 + period * self.time_unit_s

        for index in range(self.nodes):
            is_final = index == self.nodes - 1
            et_end = final_epoch if is_final else float(self.node_epochs[index + 1])
            output_epoch = self.et0 if is_final else et_end
            end_synodic, block, end_j2000 = self._segment(
                states[index],
                float(self.node_epochs[index]),
                et_end,
                output_epoch,
                with_stm=with_stm,
            )
            rows = slice(6 * index, 6 * (index + 1))
            next_rows = slice(0, 6) if is_final else slice(rows.start + 6, rows.stop + 6)
            residual[rows] = end_synodic - states[0 if is_final else index + 1]
            position = float(np.linalg.norm(residual[rows][:3])) * self.l_c0
            velocity = float(np.linalg.norm(residual[rows][3:])) * self.l_c0 / self.time_unit_s
            continuity_position = max(continuity_position, position)
            continuity_velocity = max(continuity_velocity, velocity)
            if is_final:
                end_j2000_final = end_j2000
                delta = end_j2000 - self.frame.to_j2000(states[0], self.et0)
                closure_position = float(np.linalg.norm(delta[:3]))
                closure_velocity = float(np.linalg.norm(delta[3:]))
            if jacobian is not None:
                jacobian[rows, rows] = block
                jacobian[rows, next_rows] -= np.eye(6)
                if is_final and self.free_period:
                    rate = _flow_rate(self.model, end_j2000, et_end, self.time_unit_s)
                    jacobian[rows, -1] = (
                        self.cache.from_j2000_matrix(self.et0) @ rate * self.time_unit_s
                    )

        if jacobian is not None:
            assert end_j2000_final is not None
        metric = self._metric(residual)
        return _Evaluation(
            residual=residual,
            jacobian=jacobian,
            metric=metric,
            closure_position_km=closure_position,
            closure_velocity_km_s=closure_velocity,
            max_continuity_position_km=continuity_position,
            max_continuity_velocity_km_s=continuity_velocity,
        )

    def _metric(self, residual: np.ndarray) -> float:
        """把残差块换算到 km 与 km/s 后的二范数，供线搜索比较。"""
        blocks = residual.reshape(self.nodes, 6)
        position = blocks[:, :3] * self.l_c0
        velocity = blocks[:, 3:] * self.l_c0 / self.time_unit_s
        return float(np.sqrt(np.sum(position**2) + np.sum(velocity**2)))

    def meets(self, evaluation: _Evaluation, position_km: float, velocity_km_s: float) -> bool:
        """判断连续残差与参考闭合残差是否同时达到目标。"""
        return (
            evaluation.max_continuity_position_km <= position_km
            and evaluation.max_continuity_velocity_km_s <= velocity_km_s
            and evaluation.closure_position_km <= position_km
            and evaluation.closure_velocity_km_s <= velocity_km_s
        )


def solve_periodic_reference(
    model: Any,
    frame: SynodicFrameLike,
    guess_nodes: npt.ArrayLike,
    period_guess_tu: float,
    *,
    max_iterations: int = 8,
    target_position_km: float = DEFAULT_TARGET_POSITION_KM,
    target_velocity_km_s: float = DEFAULT_TARGET_VELOCITY_KM_S,
    max_steps: int = DEFAULT_MAX_STEPS,
) -> ReferenceSolution:
    """用阻尼牛顿修正一周期多重打靶，得到闭合参考轨迹。

    未知量比连续方程多一个。牛顿步取缩放后的最小范数解，状态分量按
    会合系单位缩放，周期按 :data:`_PERIOD_STEP_SCALE` 缩放，并用信赖域
    限制单步范数。线搜索找不到下降步时缩小信赖域再试。

    Args:
        model: 提供 ``propagate(..., with_stm=...)`` 的力模型。
        frame: 会合系与 J2000 的帧适配器。
        guess_nodes: 节点初始猜测，形状 ``(n_nodes, 6)``。
        period_guess_tu: 周期初始猜测，单位 TU。
        max_iterations: 牛顿迭代上限。
        target_position_km: 连续残差与参考闭合位置残差的目标，单位 km。
        target_velocity_km_s: 连续残差与参考闭合速度残差的目标，单位 km/s。
        max_steps: 每段传播的最大积分步数。

    Returns:
        :class:`ReferenceSolution`。未达到目标时以状态三元组如实报告。
    """
    shooting = _PeriodicShooting(
        model,
        frame,
        np.asarray(guess_nodes, dtype=float),
        float(period_guess_tu),
        max_steps=max_steps,
    )
    unknowns = shooting.initial_unknowns()
    try:
        current = shooting.evaluate(unknowns, with_stm=True)
    except InvalidPeriodError as error:
        return _solution_from_evaluation(
            shooting,
            unknowns,
            _failed_evaluation(shooting),
            ConvergenceState.INFEASIBLE,
            FailureCause.INVALID_PERIOD,
            str(error),
            0,
            [],
        )
    except _MODEL_EXCEPTION_TYPES as error:
        status, cause, message = _propagation_failure_status(error)
        return _solution_from_evaluation(
            shooting,
            unknowns,
            _failed_evaluation(shooting),
            status,
            cause,
            message,
            0,
            [],
        )
    history = [current.metric]
    iterations = 0
    attempts = 0
    trust = _TRUST_RADIUS_INITIAL
    message = "达到残差目标"

    while iterations < int(max_iterations) and attempts < 10 * int(max_iterations):
        attempts += 1
        if shooting.meets(current, target_position_km, target_velocity_km_s):
            message = "达到残差目标"
            break
        assert current.jacobian is not None
        scale = np.ones(unknowns.size)
        scale[-1] = _PERIOD_STEP_SCALE
        jacobian = current.jacobian * scale[None, :]
        scaled_step = np.linalg.lstsq(jacobian, -current.residual, rcond=1e-10)[0]
        step_norm = float(np.linalg.norm(scaled_step))
        if step_norm > trust:
            scaled_step *= trust / step_norm
        step = scale * scaled_step
        if not np.all(np.isfinite(step)):
            return _solution_from_evaluation(
                shooting,
                unknowns,
                current,
                ConvergenceState.FAILED,
                FailureCause.SINGULAR_JACOBIAN,
                "雅可比步长非有限",
                iterations,
                history,
            )

        accepted: _Evaluation | None = None
        accepted_unknowns: np.ndarray | None = None
        invalid_period: InvalidPeriodError | None = None
        propagation_failure: BaseException | None = None
        valid_candidate_seen = False
        for index, damping in enumerate((1.0, 0.5, 0.25, 0.125, 0.0625, 0.02, 0.005, 1e-3)):
            candidate = unknowns + damping * step
            try:
                evaluation = shooting.evaluate(candidate, with_stm=index == 0)
            except InvalidPeriodError as error:
                invalid_period = error
                continue
            except _MODEL_EXCEPTION_TYPES as error:
                if propagation_failure is None:
                    propagation_failure = error
                continue
            valid_candidate_seen = True
            if evaluation.metric < current.metric or shooting.meets(
                evaluation, target_position_km, target_velocity_km_s
            ):
                accepted = evaluation
                accepted_unknowns = candidate
                break
        if accepted is None or accepted_unknowns is None:
            if not valid_candidate_seen and propagation_failure is not None:
                status, cause, message = _propagation_failure_status(propagation_failure)
                return _solution_from_evaluation(
                    shooting,
                    unknowns,
                    _failed_evaluation(shooting),
                    status,
                    cause,
                    message,
                    iterations,
                    history,
                )
            if not valid_candidate_seen and invalid_period is not None:
                return _solution_from_evaluation(
                    shooting,
                    unknowns,
                    _failed_evaluation(shooting),
                    ConvergenceState.INFEASIBLE,
                    FailureCause.INVALID_PERIOD,
                    str(invalid_period),
                    iterations,
                    history,
                )
            if attempts >= 10 * int(max_iterations):
                return _solution_from_evaluation(
                    shooting,
                    unknowns,
                    current,
                    ConvergenceState.STAGNATED,
                    FailureCause.STAGNATION_DETECTED,
                    f"{attempts} 次尝试中只接受 {iterations} 步，尝试预算耗尽",
                    iterations,
                    history,
                )
            trust *= _TRUST_SHRINK
            if trust < _TRUST_RADIUS_MIN:
                return _solution_from_evaluation(
                    shooting,
                    unknowns,
                    current,
                    ConvergenceState.STAGNATED,
                    FailureCause.STAGNATION_DETECTED,
                    "信赖域缩到下限仍没有下降步",
                    iterations,
                    history,
                )
            continue
        unknowns = accepted_unknowns
        current = accepted
        iterations += 1
        trust = min(_TRUST_RADIUS_MAX, trust * _TRUST_GROWTH)
        history.append(current.metric)
        if current.jacobian is None:
            try:
                current = shooting.evaluate(unknowns, with_stm=True)
            except _MODEL_EXCEPTION_TYPES as error:
                status, cause, message = _propagation_failure_status(error)
                return _solution_from_evaluation(
                    shooting,
                    unknowns,
                    current,
                    status,
                    cause,
                    message,
                    iterations,
                    history,
                )

    budget_exhausted = iterations < int(max_iterations) and attempts >= 10 * int(max_iterations)
    met = shooting.meets(current, target_position_km, target_velocity_km_s)
    if met:
        status, cause = ConvergenceState.CONVERGED, FailureCause.NONE
    elif budget_exhausted:
        status, cause = ConvergenceState.STAGNATED, FailureCause.STAGNATION_DETECTED
        message = f"{attempts} 次尝试中只接受 {iterations} 步，尝试预算耗尽"
    else:
        status, cause = ConvergenceState.MAX_ITERATIONS, FailureCause.MAX_ITERATIONS_REACHED
        message = f"{iterations} 次迭代后未达到残差目标"
    return _solution_from_evaluation(
        shooting, unknowns, current, status, cause, message, iterations, history
    )


def _failed_evaluation(shooting: _PeriodicShooting) -> _Evaluation:
    """构造拒绝周期时的占位评估，闭合与连续残差记为 NaN。"""
    return _Evaluation(
        residual=np.full(6 * shooting.nodes, np.nan),
        jacobian=None,
        metric=float("inf"),
        closure_position_km=float("nan"),
        closure_velocity_km_s=float("nan"),
        max_continuity_position_km=float("nan"),
        max_continuity_velocity_km_s=float("nan"),
    )


def _solution_from_evaluation(
    shooting: _PeriodicShooting,
    unknowns: np.ndarray,
    evaluation: _Evaluation,
    status: ConvergenceState,
    cause: FailureCause,
    message: str,
    iterations: int,
    history: list[float],
) -> ReferenceSolution:
    """把求解状态整理成 :class:`ReferenceSolution`。"""
    states = unknowns[: 6 * shooting.nodes].reshape(shooting.nodes, 6)
    period = float(unknowns[-1]) if shooting.free_period else shooting.period_guess
    return ReferenceSolution(
        status=status,
        cause=cause,
        message=message,
        initial_synodic=states[0].copy(),
        node_states_synodic=states.copy(),
        period_tu=period,
        iterations=int(iterations),
        residual_history=[float(value) for value in history],
        closure_position_km=float(evaluation.closure_position_km),
        closure_velocity_km_s=float(evaluation.closure_velocity_km_s),
        max_continuity_position_km=float(evaluation.max_continuity_position_km),
        max_continuity_velocity_km_s=float(evaluation.max_continuity_velocity_km_s),
    )


def _physical_residual_scale(nodes: int, l_c: float, time_unit_s: float) -> np.ndarray:
    """构造会合系残差到位置 km 与速度 mm/s 的对角缩放。

    验收判据是 1 km 与 1 mm/s，因此把位置块乘以瞬时地月距，速度块乘以
    ``l_c / TU * 1e6``。缩放后的残差范数小于 1 表示两个判据同时满足。
    """
    scale = np.empty((int(nodes), 6))
    scale[:, :3] = float(l_c)
    scale[:, 3:] = float(l_c) / float(time_unit_s) * 1e6
    return scale.ravel()


def solve_periodic_reference_least_squares(
    model: Any,
    frame: SynodicFrameLike,
    guess_nodes: npt.ArrayLike,
    period_guess_tu: float,
    *,
    max_nfev: int = DEFAULT_MAX_NFEV,
    gauge_z: float | None = None,
    gauge_weight: float = 100.0,
    free_period: bool = False,
    target_position_km: float = DEFAULT_TARGET_POSITION_KM,
    target_velocity_km_s: float = DEFAULT_TARGET_VELOCITY_KM_S,
    max_steps: int = DEFAULT_MAX_STEPS,
) -> ReferenceSolution:
    """用缩放最小二乘修正一周期多重打靶。

    残差按位置 km 与速度 mm/s 缩放，交给 ``scipy.optimize.least_squares``
    的 ``trf`` 信赖域求解。``gauge_z`` 非空时追加一行
    ``(x0_z - gauge_z) * l_c``，固定初始点法向坐标。默认固定周期，此时
    未知量与连续方程都是 ``6n``，追加规范行后是 ``6n+1`` 个残差对 ``6n``
    个未知量的超定软约束。``free_period=True`` 时未知量为 ``6n+1``，
    同时启用 ``gauge_z`` 时规范行与连续方程一起构成方阵，同时对周期加
    下界，拒绝末段时长为负的周期。

    Args:
        model: 提供 ``propagate(..., with_stm=...)`` 的力模型。
        frame: 会合系与 J2000 的帧适配器。
        guess_nodes: 节点初始猜测，形状 ``(n_nodes, 6)``。
        period_guess_tu: 周期初始猜测，单位 TU。
        max_nfev: 最小二乘函数评估上限。
        gauge_z: 初始点法向坐标目标值，``None`` 表示不加规范行。
        gauge_weight: 规范行相对位置残差的权重。
        free_period: 是否把周期作为自由变量。自由周期下界为末段起点
            ``period_guess * (nodes - 1) / nodes``，不允许末段时长为零或为负。
        target_position_km: 连续残差与参考闭合位置残差的目标，单位 km。
        target_velocity_km_s: 连续残差与参考闭合速度残差的目标，单位 km/s。
        max_steps: 每段传播的最大积分步数。

    Returns:
        :class:`ReferenceSolution`。未达到目标时以状态三元组如实报告。
    """
    shooting = _PeriodicShooting(
        model,
        frame,
        np.asarray(guess_nodes, dtype=float),
        float(period_guess_tu),
        max_steps=max_steps,
        free_period=free_period,
    )
    unknowns = shooting.initial_unknowns()
    initial_period = float(period_guess_tu)
    min_period = shooting.minimum_period_tu if free_period else 0.0
    if (
        not math.isfinite(initial_period)
        or initial_period <= 0.0
        or (free_period and initial_period <= shooting.minimum_period_tu)
    ):
        error = InvalidPeriodError(initial_period, min_period)
        return _solution_from_evaluation(
            shooting,
            unknowns,
            _failed_evaluation(shooting),
            ConvergenceState.INFEASIBLE,
            FailureCause.INVALID_PERIOD,
            str(error),
            0,
            [],
        )
    scale = _physical_residual_scale(shooting.nodes, shooting.l_c0, shooting.time_unit_s)
    cache: dict[bytes, _Evaluation] = {}
    history: list[float] = []

    def evaluate(candidate: np.ndarray, with_stm: bool) -> _Evaluation:
        key = np.asarray(candidate, dtype=float).tobytes()
        cached = cache.get(key)
        if cached is not None and (not with_stm or cached.jacobian is not None):
            return cached
        evaluation = shooting.evaluate(candidate, with_stm=with_stm)
        cache.clear()
        cache[key] = evaluation
        return evaluation

    def model_evaluate(candidate: np.ndarray, with_stm: bool) -> _Evaluation:
        """求值并区分周期、传播、能力与输入异常。"""
        try:
            return evaluate(candidate, with_stm=with_stm)
        except InvalidPeriodError:
            raise
        except (
            PropagationFailure,
            RustExtensionUnavailableError,
            NotImplementedError,
            E2M2EError,
            ValueError,
            TypeError,
            RuntimeError,
        ) as error:
            status, cause, message = _propagation_failure_status(error)
            raise _ModelEvaluationError(status, cause, message) from error

    def fun(candidate: np.ndarray) -> np.ndarray:
        evaluation = model_evaluate(candidate, with_stm=False)
        residual = scale * evaluation.residual
        if gauge_z is not None:
            residual = np.concatenate(
                [
                    residual,
                    [(float(candidate[2]) - float(gauge_z)) * shooting.l_c0 * float(gauge_weight)],
                ]
            )
        history.append(shooting._metric(evaluation.residual))
        return residual

    def jac(candidate: np.ndarray) -> np.ndarray:
        evaluation = model_evaluate(candidate, with_stm=True)
        assert evaluation.jacobian is not None
        jacobian = scale[:, None] * evaluation.jacobian
        if gauge_z is not None:
            row = np.zeros(np.asarray(candidate).size)
            row[2] = shooting.l_c0 * float(gauge_weight)
            jacobian = np.vstack([jacobian, row[None, :]])
        return jacobian

    bounds: tuple[Any, Any] = (-np.inf, np.inf)
    if shooting.free_period:
        lower = np.full(unknowns.size, -np.inf)
        # 下界取严格大于末段起点，避免试探点落在 evaluate 的拒绝区间。
        lower[-1] = np.nextafter(shooting.minimum_period_tu, np.inf)
        bounds = (lower, np.full(unknowns.size, np.inf))
    try:
        result = least_squares(
            fun,
            unknowns,
            jac=jac,
            method="trf",
            bounds=bounds,
            x_scale="jac",
            max_nfev=int(max_nfev),
            ftol=1e-12,
            xtol=1e-12,
            gtol=1e-12,
        )
    except InvalidPeriodError as error:
        return _solution_from_evaluation(
            shooting,
            unknowns,
            _failed_evaluation(shooting),
            ConvergenceState.INFEASIBLE,
            FailureCause.INVALID_PERIOD,
            str(error),
            0,
            history,
        )
    except _ModelEvaluationError as error:
        return _solution_from_evaluation(
            shooting,
            unknowns,
            _failed_evaluation(shooting),
            error.status,
            error.cause,
            error.message,
            0,
            history,
        )
    except (ValueError, TypeError) as error:
        name = type(error).__name__
        return _solution_from_evaluation(
            shooting,
            unknowns,
            _failed_evaluation(shooting),
            ConvergenceState.FAILED,
            FailureCause.UNKNOWN,
            f"least_squares 失败（{name}）：{error}",
            0,
            history,
        )
    except RuntimeError as error:
        name = type(error).__name__
        return _solution_from_evaluation(
            shooting,
            unknowns,
            _failed_evaluation(shooting),
            ConvergenceState.FAILED,
            FailureCause.UNKNOWN,
            f"least_squares 失败（{name}）：{error}",
            0,
            history,
        )
    try:
        evaluation = model_evaluate(result.x, with_stm=True)
    except InvalidPeriodError as error:
        return _solution_from_evaluation(
            shooting,
            unknowns,
            _failed_evaluation(shooting),
            ConvergenceState.INFEASIBLE,
            FailureCause.INVALID_PERIOD,
            str(error),
            0,
            history,
        )
    except _ModelEvaluationError as error:
        return _solution_from_evaluation(
            shooting,
            unknowns,
            _failed_evaluation(shooting),
            error.status,
            error.cause,
            error.message,
            0,
            history,
        )
    if shooting.meets(evaluation, target_position_km, target_velocity_km_s):
        status, cause, message = ConvergenceState.CONVERGED, FailureCause.NONE, "达到残差目标"
    elif result.status == 0:
        status = ConvergenceState.MAX_ITERATIONS
        cause = FailureCause.MAX_ITERATIONS_REACHED
        message = f"{result.nfev} 次函数评估后未达到残差目标"
    else:
        status = ConvergenceState.STAGNATED
        cause = FailureCause.STAGNATION_DETECTED
        message = str(result.message)
    return _solution_from_evaluation(
        shooting,
        np.asarray(result.x, dtype=float),
        evaluation,
        status,
        cause,
        message,
        int(result.nfev),
        history,
    )


def _synodic_frame(synodic: SynodicJ2000System, et0: float) -> Any:
    """按运行方式导入并构造会合系帧适配器。"""
    module = f"{__package__}.high_fidelity_relative" if __package__ else "high_fidelity_relative"
    frame_type = importlib.import_module(module).SynodicFrame
    return frame_type.from_system(synodic, et0)


def _period_scaling(frame: SynodicFrameLike, dynamics: CR3BPDynamics) -> float:
    """按当前频闪周期的地月距换算频闪周期，返回无量纲时间倍率。"""
    length = float(frame.system.synodic_axes.characteristic_length(frame.et0))
    reference = dynamics.system.characteristic_length
    if reference is None:
        raise ValueError("CR3BP 系统未设置特征长度")
    return (length / float(reference)) ** 1.5


def _node_epochs(et0: float, grid_period_tu: float, nodes: int, time_unit_s: float) -> np.ndarray:
    """按求解器的固定网格周期给出各节点历元，单位 SPICE ET 秒。"""
    return np.array(
        [
            float(et0) + index * float(grid_period_tu) / int(nodes) * float(time_unit_s)
            for index in range(int(nodes))
        ]
    )


def _seed_nodes_on_grid(
    dynamics: CR3BPDynamics,
    state_synodic: npt.ArrayLike,
    grid_period_tu: float,
    nodes: int,
) -> np.ndarray:
    """把 CR3BP 种子采样到求解器节点的同一批会合系时间。

    ``SynodicFrame.time_unit`` 与 CR3BP 的 ``characteristic_time`` 相同，
    ``grid_period_tu`` 个会合系时间单位就是 ``grid_period_tu`` 个 CR3BP
    无量纲时间。种子按这些时刻传播，第 i 个种子节点与第 i 个修正节点
    落在同一历元，弧段差不再混入相位差。
    """
    return cr3bp_node_guess(
        dynamics,
        state_synodic,
        float(grid_period_tu),
        int(nodes),
    )


def _meets_requirement(solution: ReferenceSolution) -> bool:
    """判断闭合残差与连续残差是否同时达到验收判据。"""
    return (
        solution.status is ConvergenceState.CONVERGED
        and solution.closure_position_km <= REQUIRED_POSITION_KM
        and solution.closure_velocity_km_s <= REQUIRED_VELOCITY_KM_S
        and solution.max_continuity_position_km <= REQUIRED_POSITION_KM
        and solution.max_continuity_velocity_km_s <= REQUIRED_VELOCITY_KM_S
    )


def _sample_even_nodes(
    model: Any,
    frame: SynodicFrameLike,
    initial_synodic: npt.ArrayLike,
    period_tu: float,
    n_nodes: int,
    *,
    max_steps: int,
) -> np.ndarray:
    """把收敛的初始状态按均匀周期网格重新采样成节点猜测。

    只传播状态，不取 STM。用于延拓级之间把节点时间网格换成上一级收敛
    周期，避免固定网格的最后一段过长。
    """
    et0 = float(frame.et0)
    time_unit = float(frame.time_unit)
    times = np.array([et0 + index * period_tu / n_nodes * time_unit for index in range(n_nodes)])
    nodes = np.empty((n_nodes, 6))
    nodes[0] = np.asarray(initial_synodic, dtype=float)
    if n_nodes == 1:
        return nodes
    start_j2000 = frame.to_j2000(initial_synodic, et0)
    result = model.propagate(
        start_j2000,
        (et0, float(times[-1])),
        t_eval=times[1:],
        max_steps=max_steps,
    )
    states = np.asarray(result["states"], dtype=float)
    for index, (state, epoch) in enumerate(zip(states, times[1:], strict=True), start=1):
        nodes[index] = frame.from_j2000(state, epoch)
    return nodes


def _run_epoch(payload: dict[str, Any]) -> dict[str, Any]:
    """子进程入口：加载 SPICE，构建全模型，修正一个历元的参考轨迹。"""
    for variable in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ.setdefault(variable, "1")
    started = time.perf_counter()
    spice = SPICEManager()
    load_design_kernels(spice)
    et0 = float(spice.utc_to_et(payload["epoch"]))
    dynamics = CR3BPDynamics(earth_moon_system())
    synodic = SynodicJ2000System(dynamics.system, spice)
    frame = _synodic_frame(synodic, et0)
    seed_synodic = np.asarray(payload["seed_synodic"], dtype=float)
    period_tu = float(payload["period_tu"])
    length_scale = _period_scaling(frame, dynamics)
    period_guess = period_tu * length_scale
    seed_j2000 = frame.to_j2000(seed_synodic, et0)
    characteristic_length = float(synodic.synodic_axes.characteristic_length(et0))
    levels = (
        _continuation_levels(int(payload["earth_degree"]), int(payload["moon_degree"]))
        if payload["continuation"]
        else ((int(payload["earth_degree"]), int(payload["moon_degree"])),)
    )

    nodes = int(payload["nodes"])
    period = period_guess
    grid_period = period_guess
    node_guess = np.empty((nodes, 6))
    solution: ReferenceSolution | None = None
    for earth_degree, moon_degree in levels:
        model = build_reference_model(
            spice,
            earth_degree=earth_degree,
            moon_degree=moon_degree,
            srp_area=payload["srp_area"],
            srp_mass=payload["srp_mass"],
            srp_cr=payload["srp_cr"],
            rtol=payload["rtol"],
            atol=payload["atol"],
            max_step=payload["max_step"],
        )
        if solution is None:
            node_guess = _sample_even_nodes(
                model,
                frame,
                seed_synodic,
                period_guess,
                nodes,
                max_steps=int(payload["max_steps"]),
            )
        else:
            node_guess = _sample_even_nodes(
                model,
                frame,
                solution.initial_synodic,
                solution.period_tu,
                nodes,
                max_steps=int(payload["max_steps"]),
            )
            period = solution.period_tu
        grid_period = period
        first_level = (earth_degree, moon_degree) == tuple(levels[0])
        if payload["solver"] == "least-squares" and first_level:
            solution = solve_periodic_reference_least_squares(
                model,
                frame,
                node_guess,
                period,
                max_nfev=int(payload["max_nfev"]),
                gauge_z=float(seed_synodic[2]) if payload["gauge_z"] else None,
                gauge_weight=float(payload["gauge_weight"]),
                free_period=bool(payload["free_period"]),
                target_position_km=float(payload["target_position_km"]),
                target_velocity_km_s=float(payload["target_velocity_km_s"]),
                max_steps=int(payload["max_steps"]),
            )
        else:
            solution = solve_periodic_reference(
                model,
                frame,
                node_guess,
                period,
                max_iterations=int(payload["max_iterations"]),
                target_position_km=float(payload["target_position_km"]),
                target_velocity_km_s=float(payload["target_velocity_km_s"]),
                max_steps=int(payload["max_steps"]),
            )

    assert solution is not None
    initial_j2000 = frame.to_j2000(solution.initial_synodic, et0)
    correction = initial_j2000 - seed_j2000
    node_epochs = _node_epochs(et0, grid_period, nodes, frame.time_unit)
    cr3bp_guess = _seed_nodes_on_grid(dynamics, seed_synodic, grid_period, nodes)
    guess_j2000 = np.array(
        [
            frame.to_j2000(state, epoch)
            for state, epoch in zip(cr3bp_guess, node_epochs, strict=True)
        ]
    )
    corrected_j2000 = np.array(
        [
            frame.to_j2000(state, epoch)
            for state, epoch in zip(solution.node_states_synodic, node_epochs, strict=True)
        ]
    )
    arc_delta = corrected_j2000 - guess_j2000
    arc_position = float(np.max(np.linalg.norm(arc_delta[:, :3], axis=1)))
    arc_velocity = float(np.max(np.linalg.norm(arc_delta[:, 3:], axis=1))) * 1000.0
    elapsed = time.perf_counter() - started
    meets = _meets_requirement(solution)
    return {
        "epoch": payload["epoch"],
        "et0": et0,
        "time_unit_s": float(frame.time_unit),
        "node_epochs": [float(epoch) for epoch in node_epochs],
        "characteristic_length_km": characteristic_length,
        "seed_j2000": seed_j2000.tolist(),
        "seed_synodic": seed_synodic.tolist(),
        "initial_j2000": initial_j2000.tolist(),
        "initial_synodic": solution.initial_synodic.tolist(),
        "period_guess_tu": float(period_guess),
        "period_tu": float(solution.period_tu),
        "period_seed_tu": float(period_guess),
        "status": solution.status.value,
        "cause": solution.cause.value,
        "message": solution.message,
        "converged": solution.status is ConvergenceState.CONVERGED,
        "meets_requirement": bool(meets),
        "closure_position_km": float(solution.closure_position_km),
        "closure_velocity_km_s": float(solution.closure_velocity_km_s),
        "max_continuity_position_km": float(solution.max_continuity_position_km),
        "max_continuity_velocity_km_s": float(solution.max_continuity_velocity_km_s),
        "correction_position_km": float(np.linalg.norm(correction[:3])),
        "correction_velocity_m_s": float(np.linalg.norm(correction[3:])) * 1000.0,
        "arc_max_position_km": arc_position,
        "arc_max_velocity_m_s": arc_velocity,
        "iterations": int(solution.iterations),
        "elapsed_s": float(elapsed),
        "residual_history": [float(value) for value in solution.residual_history],
        "node_states_synodic": solution.node_states_synodic.tolist(),
    }


def _format_markdown(results: list[EpochResult], config: dict[str, Any]) -> str:
    """生成结果表的 Markdown。"""
    lines = ["# 高保真拟 DRO 参考轨迹（#954）", ""]
    lines.append(f"- 拟 DRO 成员：{config['grid']} 点，振幅 {config['amplitude']:.6f}")
    lines.append(f"- 截面相位：{config['section_phase_z'] / math.pi:.3f} pi")
    lines.append(f"- 节点数：{config['nodes']}")
    lines.append(
        f"- 力模型：EGM96 地球 {config['earth_degree']} 阶，GRGM900C 月球 "
        f"{config['moon_degree']} 阶，月球与地球固体潮，太阳、金星、木星，"
        f"光压 {config['srp_area']} m2、{config['srp_mass']:.0f} kg、Cr {config['srp_cr']}，"
        "地球与月球圆锥阴影"
    )
    lines.append(
        f"- 验收判据：位置不超过 {REQUIRED_POSITION_KM:.0f} km，"
        f"速度不超过 {REQUIRED_VELOCITY_KM_S * 1e6:.3f} mm/s"
    )
    lines.append(
        "- 求解配置："
        f"solver={config.get('solver', 'newton')}，"
        f"free_period={config.get('free_period', False)}，"
        f"gauge_z={config.get('gauge_z', False)}，"
        f"gauge_weight={config.get('gauge_weight', 0.0)}，"
        f"max_iterations={config.get('max_iterations', 0)}，"
        f"max_nfev={config.get('max_nfev', 0)}，"
        f"max_steps={config.get('max_steps', 0)}"
    )
    lines.append("")
    lines.append("## 结果")
    lines.append("")
    header = [
        "历元",
        "状态",
        "判据",
        "闭合 dr km",
        "闭合 dv mm/s",
        "连续 dr km",
        "连续 dv mm/s",
        "周期 TU",
        "周期变化 %",
        "周期变化 s",
        "初值修正 dr km",
        "初值修正 dv m/s",
        "弧段差 km",
        "弧段 dv m/s",
        "求解次数",
        "耗时 s",
    ]
    lines.append("| " + " | ".join(header) + " |")
    lines.append("| " + " | ".join(["---"] * len(header)) + " |")
    for result in results:
        period_change = result.period_tu - result.period_seed_tu
        relative = period_change / result.period_seed_tu * 100.0
        lines.append(
            "| "
            + " | ".join(
                [
                    result.epoch,
                    f"{result.status}/{result.cause}",
                    "已闭合" if result.meets_requirement else "未闭合",
                    f"{result.closure_position_km:.3e}",
                    f"{result.closure_velocity_km_s * 1e6:.3e}",
                    f"{result.max_continuity_position_km:.3e}",
                    f"{result.max_continuity_velocity_km_s * 1e6:.3e}",
                    f"{result.period_tu:.9f}",
                    f"{relative:+.4f}",
                    f"{period_change * result.time_unit_s:+.1f}",
                    f"{result.correction_position_km:.3e}",
                    f"{result.correction_velocity_m_s:.3e}",
                    f"{result.arc_max_position_km:.3e}",
                    f"{result.arc_max_velocity_m_s:.3e}",
                    str(result.iterations),
                    f"{result.elapsed_s:.1f}",
                ]
            )
            + " |"
        )
    lines.append("")
    lines.append("## 判读")
    lines.append("")
    lines.append(
        "闭合残差取末段终点与初始点的 J2000 状态差。连续残差是各分段端点"
        "与下一节点差的最大值。初值修正是修正后初始状态相对 CR3BP 种子在"
        "J2000 下的位置与速度差。弧段差是各节点相对 CR3BP 种子在同一批"
        "节点历元上的最大位置与速度差，种子按节点历元对应的 CR3BP 时间"
        "重新采样，不把相位差重复计入。各节点历元写在 JSON 的 node_epochs "
        "字段。"
    )
    lines.append("")
    lines.append("周期变化相对种子频闪周期乘当前频闪周期的地月距的长度尺度换算值。")
    lines.append("求解次数在最小二乘路径是函数评估次数，在牛顿路径是接受的迭代步数。")
    lines.append(
        "残差历史两条路径都记录物理二范数指标（位置 km、速度 km/s），"
        "牛顿按接受步记录，最小二乘按函数评估记录。"
    )
    lines.append("")
    if not all(result.meets_requirement for result in results):
        lines.append("至少一个历元未达到闭合判据，残差与状态原样列出，不标成收敛。")
    else:
        lines.append("全部历元达到闭合判据。")
    lines.append("")
    return "\n".join(lines)


def _exit_code(results: list[EpochResult]) -> int:
    """全部历元达到验收判据返回 0，否则返回 1。"""
    return 0 if all(result.meets_requirement for result in results) else 1


def _json_safe(value: Any) -> Any:
    """把非有限浮点转成 ``None``，保证输出是严格 JSON。"""
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, np.floating):
        number = float(value)
        return number if math.isfinite(number) else None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.ndarray):
        return [_json_safe(item) for item in value.tolist()]
    if isinstance(value, dict):
        return {key: _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    return value


def _json_payload(results: list[EpochResult], config: dict[str, Any]) -> dict[str, Any]:
    """组装可写入 JSON 的结果。"""
    return {
        "config": config,
        "requirements": {
            "closure_position_km": REQUIRED_POSITION_KM,
            "closure_velocity_km_s": REQUIRED_VELOCITY_KM_S,
        },
        "results": [asdict(result) for result in results],
    }


def _dump_json(results: list[EpochResult], config: dict[str, Any]) -> str:
    """序列化结果，非有限值写 null，拒绝 NaN 字面量。"""
    payload = _json_safe(_json_payload(results, config))
    return json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n"


def _parse_epochs(value: str) -> list[str]:
    """解析逗号分隔的历元列表。"""
    epochs = [item.strip() for item in value.split(",") if item.strip()]
    if not epochs:
        raise ValueError("--epochs 不能为空")
    return epochs


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--epochs",
        default=",".join(DEFAULT_EPOCHS),
        help="逗号分隔的起始历元 UTC",
    )
    parser.add_argument("--nodes", type=int, default=DEFAULT_NODES, help="多重打靶节点数")
    parser.add_argument("--grid", type=int, default=DEFAULT_GRID, help="拟 DRO 相位网格点数")
    parser.add_argument(
        "--amplitude", type=float, default=DEFAULT_AMPLITUDE, help="拟 DRO 法向振幅"
    )
    parser.add_argument(
        "--section-phase-z",
        type=float,
        default=DEFAULT_SECTION_PHASE_Z,
        help="截面处调用方法向初相，单位 rad",
    )
    parser.add_argument("--earth-degree", type=int, default=DEFAULT_EARTH_DEGREE)
    parser.add_argument("--moon-degree", type=int, default=DEFAULT_MOON_DEGREE)
    parser.add_argument("--no-continuation", action="store_true", help="关闭逐级延拓")
    parser.add_argument("--srp-area", type=float, default=5.0, help="光压迎风面积 m2")
    parser.add_argument("--srp-mass", type=float, default=500.0, help="光压模型质量 kg")
    parser.add_argument("--srp-cr", type=float, default=1.5, help="光压反射系数")
    parser.add_argument("--rtol", type=float, default=DEFAULT_RTOL)
    parser.add_argument("--atol", type=float, default=DEFAULT_ATOL)
    parser.add_argument("--max-step", type=float, default=DEFAULT_MAX_STEP)
    parser.add_argument("--max-steps", type=int, default=DEFAULT_MAX_STEPS)
    parser.add_argument("--max-iterations", type=int, default=8, help="每个延拓级的牛顿迭代上限")
    parser.add_argument(
        "--solver",
        choices=("least-squares", "newton"),
        default="least-squares",
        help="最低阶延拓级使用的求解器",
    )
    parser.add_argument(
        "--max-nfev", type=int, default=DEFAULT_MAX_NFEV, help="最小二乘函数评估上限"
    )
    parser.add_argument(
        "--gauge-z",
        action="store_true",
        help="最小二乘固定初始点法向坐标到种子值",
    )
    parser.add_argument("--gauge-weight", type=float, default=100.0, help="法向规范行权重")
    parser.add_argument(
        "--free-period",
        action="store_true",
        help="最小二乘级把周期作为自由变量，默认固定周期",
    )
    parser.add_argument("--target-position-km", type=float, default=DEFAULT_TARGET_POSITION_KM)
    parser.add_argument("--target-velocity-km-s", type=float, default=DEFAULT_TARGET_VELOCITY_KM_S)
    parser.add_argument("--output", default=None, help="Markdown 输出路径")
    parser.add_argument("--json-output", default=None, help="JSON 输出路径")
    parser.add_argument("--serial", action="store_true", help="历元串行执行，默认按进程并行")
    args = parser.parse_args(argv)

    try:
        epochs = _parse_epochs(args.epochs)
    except ValueError as error:
        parser.error(str(error))
    if args.nodes < 1:
        parser.error("--nodes 须为正")
    if args.earth_degree < 2 or args.moon_degree < 2:
        parser.error("--earth-degree 与 --moon-degree 须不小于 2")

    started = time.perf_counter()
    seed = build_quasi_dro_seed(
        grid=args.grid,
        amplitude=args.amplitude,
        phase_z=args.section_phase_z,
    )
    payload_base = {
        "seed_synodic": seed.section_synodic.tolist(),
        "period_tu": seed.period_tu,
        "nodes": args.nodes,
        "earth_degree": args.earth_degree,
        "moon_degree": args.moon_degree,
        "continuation": not args.no_continuation,
        "srp_area": args.srp_area if args.srp_area > 0.0 else None,
        "srp_mass": args.srp_mass,
        "srp_cr": args.srp_cr,
        "rtol": args.rtol,
        "atol": args.atol,
        "max_step": args.max_step,
        "max_steps": args.max_steps,
        "max_iterations": args.max_iterations,
        "solver": args.solver,
        "max_nfev": args.max_nfev,
        "gauge_z": args.gauge_z,
        "gauge_weight": args.gauge_weight,
        "free_period": args.free_period,
        "target_position_km": args.target_position_km,
        "target_velocity_km_s": args.target_velocity_km_s,
    }
    payloads = [{**payload_base, "epoch": epoch} for epoch in epochs]
    if args.serial or len(payloads) == 1:
        raw_results = [_run_epoch(payload) for payload in payloads]
    else:
        context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=len(payloads), mp_context=context) as pool:
            raw_results = list(pool.map(_run_epoch, payloads))
    raw_results.sort(key=lambda item: item["epoch"])
    results = [EpochResult(**item) for item in raw_results]

    config = {
        "epochs": epochs,
        "nodes": args.nodes,
        "grid": seed.grid,
        "amplitude": seed.amplitude,
        "section_phase_z": args.section_phase_z,
        "rotation_number": seed.rotation_number,
        "earth_degree": args.earth_degree,
        "moon_degree": args.moon_degree,
        "continuation": not args.no_continuation,
        "srp_area": args.srp_area,
        "srp_mass": args.srp_mass,
        "srp_cr": args.srp_cr,
        "rtol": args.rtol,
        "atol": args.atol,
        "max_step": args.max_step,
        "max_steps": args.max_steps,
        "max_iterations": args.max_iterations,
        "solver": args.solver,
        "max_nfev": args.max_nfev,
        "gauge_z": args.gauge_z,
        "gauge_weight": args.gauge_weight,
        "free_period": args.free_period,
        "target_position_km": args.target_position_km,
        "target_velocity_km_s": args.target_velocity_km_s,
        "total_elapsed_s": time.perf_counter() - started,
    }
    text = _format_markdown(results, config)
    if args.output:
        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(text + "\n", encoding="utf-8")
        json_path = Path(args.json_output) if args.json_output else output.with_suffix(".json")
        json_path.write_text(_dump_json(results, config), encoding="utf-8")
        print(f"写入 {output} 与 {json_path}")
    else:
        print(text)
        if args.json_output:
            Path(args.json_output).write_text(_dump_json(results, config), encoding="utf-8")
            print(f"写入 {args.json_output}")
    return _exit_code(results)


if __name__ == "__main__":
    sys.exit(main())
