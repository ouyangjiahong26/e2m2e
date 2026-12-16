"""CR3BP 拟 DRO 的单条设计与单分支延拓（#897）。

单条设计接受一个平面 DRO 种子、频闪周期、目标平均振幅 ``w_xy`` 与
``w_z``、模态初相、网格精度与采样设置。``w_xy`` 与 ``w_z`` 使用
:mod:`e2m2e.algorithm.torus.amplitude` 的切片平均定义，二维分支把缺失
的相角方向取一个采样点。最大偏离只作为诊断量报告。

单分支延拓固定频闪周期，沿给定 ``(delta w_xy, delta w_z)`` 方向生成
相邻收敛成员。遇到目标比例不一致、参数边界、共振带、延拓失败或迭代
失败时，保留此前已收敛成员并返回结构化停止原因。默认测试使用小振幅
与小网格，长振幅与密网格标定放在独立脚本。
"""

from __future__ import annotations

import enum
import math
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Literal

import numpy as np

from e2m2e.data.types.orbit import Orbit
from e2m2e.exceptions import E2M2EError
from e2m2e.status import ConvergenceState, FailureCause, ResultStatus

from .amplitude import (
    quasi_dro_curve_max,
    quasi_dro_curve_metric,
    slice_mean_amplitude_rows,
    slice_mean_max_deviations,
)
from .construction import (
    _FINE_OVERSAMPLE,
    InvariantTorus,
    TorusError,
    _center_directions,
    _nearest_resonance,
    construct_invariant_torus,
    evaluate_torus_curve,
)
from .continuation import continue_invariant_torus
from .three_dimensional import (
    InvariantTorus3D,
    _surface_values_2d,
    construct_invariant_torus_3d,
    continue_invariant_torus_3d,
)

if TYPE_CHECKING:
    from e2m2e.algorithm.dynamics import CR3BPDynamics

__all__ = [
    "QuasiDroBranch",
    "QuasiDroBranchContinuationResult",
    "QuasiDroStopReason",
    "QuasiDroTorus",
    "continue_quasi_dro",
    "design_quasi_dro",
]

#: 单条设计的默认二维网格点数。二维分支只需一个相角方向。
_DEFAULT_2D_POINTS = 33

#: 单条设计的默认三维网格。9 乘 9 是默认测试可运行的包络。
_DEFAULT_3D_POINTS = 9

#: 分支延拓的默认起始振幅（月球距离单位）。
_DEFAULT_START_AMPLITUDE = 2e-4

#: 低阶共振判定的最大分母与最大角距（rad）。
_RESONANCE_MAX_DENOMINATOR = 32
_RESONANCE_GAP_TOL = 5e-3

#: 目标比例与分支方向比例的一致性容差。
_RATIO_REL_TOL = 1e-2


class QuasiDroBranch(enum.Enum):
    """拟 DRO 分支类型。"""

    PLANAR = "planar"
    NORMAL = "normal"
    MIXED = "mixed"


class QuasiDroStopReason(enum.Enum):
    """单分支延拓的结构化停止原因。"""

    TARGET_REACHED = "target_reached"
    MEMBER_LIMIT = "member_limit"
    TARGET_UNREACHABLE = "target_unreachable"
    RESONANCE = "resonance"
    PARAMETER_BOUNDARY = "parameter_boundary"
    CONTINUATION_FAILED = "continuation_failed"
    ITERATION_FAILED = "iteration_failed"
    INTEGRATION_FAILED = "integration_failed"
    START_FAILED = "start_failed"


@dataclass(frozen=True)
class QuasiDroTorus:
    """单条拟 DRO 环面或采样轨迹及定义级诊断。

    Attributes:
        status: 收敛状态。
        cause: 失败原因码，成功时为 ``NONE``。
        message: 结局说明。
        branch: 分支类型，取 planar、normal 或 mixed。
        surface_states: theta0=0 频闪截面采样，形状 ``(N1, N2, 6)``。二维
            分支缺失的相角方向长度为 1。
        phases_xy: 面内相角网格，弧度。
        phases_z: 法向相角网格，弧度。
        rotation_numbers: 两个旋转数 ``(rho_xy, rho_z)``。二维分支的
            非活动方向取种子中心乘子辐角，作为零振幅极限。
        second_periods: 两个第二周期，单位为频闪周期同单位。
        second_period_days: 两个第二周期换算为天，系统未定尺度时为
            ``None``。
        mean_amplitudes: 切片平均振幅 ``(w_xy, w_z)``。
        max_deviations: 同一套切片均值下的最大偏离 ``(max_xy, max_z)``。
        strobe_period: 频闪周期，等于种子 DRO 周期。
        invariance_residual: 不变性残差。
        conjugacy_residual: 共轭性残差。
        lunar_distance_min: 返回状态到月心的最小距离（长度单位）。
        lunar_distance_max: 返回状态到月心的最大距离（长度单位）。
        lunar_distance_min_km: 最小月心距换算为 km。
        lunar_distance_max_km: 最大月心距换算为 km。
        newton_iterations: 牛顿迭代次数。
        residual_history: 逐次求解系统残差。
        trajectory_states: 可选采样轨迹，形状 ``(n_samples, 6)``。
        trajectory_times: 可选采样时间，形状 ``(n_samples,)``。
        trajectory_phases_xy: 可选面内相位序列。
        trajectory_phases_z: 可选法向截面相位序列，按 ``phi = pi / 2 - phase_z``
            映射后推进。
        phase_xy: 采样使用的面内初相（rad），直接作为截面相位。
        phase_z: 调用方法向模态初相（rad）。
    """

    status: ConvergenceState
    cause: FailureCause
    message: str
    branch: QuasiDroBranch
    surface_states: np.ndarray
    phases_xy: np.ndarray
    phases_z: np.ndarray
    rotation_numbers: tuple[float, float]
    second_periods: tuple[float, float]
    second_period_days: tuple[float | None, float | None]
    mean_amplitudes: tuple[float, float]
    max_deviations: tuple[float, float]
    strobe_period: float
    invariance_residual: float
    conjugacy_residual: float
    lunar_distance_min: float
    lunar_distance_max: float
    lunar_distance_min_km: float
    lunar_distance_max_km: float
    newton_iterations: int
    residual_history: tuple[float, ...]
    trajectory_states: np.ndarray | None = None
    trajectory_times: np.ndarray | None = None
    trajectory_phases_xy: np.ndarray | None = None
    trajectory_phases_z: np.ndarray | None = None
    phase_xy: float | None = None
    phase_z: float | None = None

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)


@dataclass(frozen=True)
class QuasiDroBranchContinuationResult:
    """单分支延拓结果：状态三元组、结构化停止原因与已接受成员。"""

    status: ConvergenceState
    cause: FailureCause
    message: str
    stop_reason: QuasiDroStopReason
    members: tuple[QuasiDroTorus, ...]

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)


def _validate_seed(orbit: Orbit) -> float:
    """校验种子周期并返回频闪周期。"""
    if orbit.period is None or not math.isfinite(float(orbit.period)) or float(orbit.period) <= 0.0:
        raise TorusError("orbit.period 未设置或非正，须先给出 DRO 单圈周期")
    return float(orbit.period)


def _branch_for(w_xy: float, w_z: float) -> QuasiDroBranch:
    """按两条目标平均振幅判定分支类型。"""
    if not math.isfinite(w_xy) or not math.isfinite(w_z) or w_xy < 0.0 or w_z < 0.0:
        raise TorusError(f"w_xy 与 w_z 须为非负有限值，当前 ({w_xy}, {w_z})")
    if w_xy == 0.0 and w_z == 0.0:
        raise TorusError("w_xy 与 w_z 不能同时为零，零振幅退化为周期 DRO")
    if w_xy == 0.0:
        return QuasiDroBranch.NORMAL
    if w_z == 0.0:
        return QuasiDroBranch.PLANAR
    return QuasiDroBranch.MIXED


def _resolved_grid(
    branch: QuasiDroBranch,
    n_xy: int | None,
    n_z: int | None,
) -> tuple[int, int]:
    """按分支解析并校验相位网格。"""
    if branch is QuasiDroBranch.PLANAR:
        n1 = _DEFAULT_2D_POINTS if n_xy is None else int(n_xy)
        if n_z is not None and int(n_z) != 1:
            raise TorusError(f"平面分支的 n_z 只能省略或为 1，当前 {n_z}")
        if n1 % 2 == 0 or n1 < 9:
            raise TorusError(f"平面分支的 n_xy 须为不小于 9 的奇数，当前 {n1}")
        return n1, 1
    if branch is QuasiDroBranch.NORMAL:
        n2 = _DEFAULT_2D_POINTS if n_z is None else int(n_z)
        if n_xy is not None and int(n_xy) != 1:
            raise TorusError(f"法向分支的 n_xy 只能省略或为 1，当前 {n_xy}")
        if n2 % 2 == 0 or n2 < 9:
            raise TorusError(f"法向分支的 n_z 须为不小于 9 的奇数，当前 {n2}")
        return 1, n2
    n1 = _DEFAULT_3D_POINTS if n_xy is None else int(n_xy)
    n2 = _DEFAULT_3D_POINTS if n_z is None else int(n_z)
    for value, name in ((n1, "n_xy"), (n2, "n_z")):
        if value % 2 == 0 or value < 9:
            raise TorusError(f"混合分支的 {name} 须为不小于 9 的奇数，当前 {value}")
    return n1, n2


def _validate_strobe_period(seed_period: float, strobe_period: float | None) -> float:
    """频闪周期在单条设计中必须等于种子 DRO 周期。"""
    if strobe_period is None:
        return seed_period
    value = float(strobe_period)
    if not math.isfinite(value) or value <= 0.0:
        raise TorusError(f"strobe_period 须为正有限值，当前 {strobe_period}")
    if not math.isclose(value, seed_period, rel_tol=1e-12, abs_tol=0.0):
        raise TorusError(f"strobe_period（{value:.12g}）须等于种子 DRO 周期（{seed_period:.12g}）")
    return value


def _center_arguments(orbit: Orbit, dynamics: CR3BPDynamics) -> tuple[float, float]:
    """返回种子轨道的法向与面内中心乘子辐角。"""
    from e2m2e.algorithm.family.resonant_branch import monodromy

    assert orbit.period is not None
    state0 = np.asarray(orbit.states[0], dtype=float)
    try:
        matrix = monodromy(dynamics, state0, float(orbit.period))
        flow = np.asarray(dynamics.equations_of_motion(0.0, state0), dtype=float)
        normal, in_plane, _ = _center_directions(matrix, flow)
    except (E2M2EError, TorusError):
        return float("nan"), float("nan")
    return float(normal.alpha), float(in_plane.alpha) if in_plane is not None else float("nan")


def _surface_metric(n1: int, n2: int):
    """把切片平均振幅包装成兼容扁平与二维曲面输入的稀疏求和度量。"""

    def metric(surface: np.ndarray):
        array = np.asarray(surface, dtype=float)
        if array.ndim == 2:
            array = array.reshape(n1, n2, 6)
        elif array.ndim != 3 or array.shape != (n1, n2, 6):
            raise ValueError(f"曲面须为 ({n1}, {n2}, 6) 或扁平形状，当前 {array.shape}")
        return slice_mean_amplitude_rows(array)

    return metric


def _fine_curve_max_metric(branch: Literal["planar", "normal"]):
    """8 倍细网格上的切片最大偏离诊断闭包。"""

    def metric(curve: np.ndarray) -> float:
        fine_count = _FINE_OVERSAMPLE * curve.shape[0]
        phases = np.arange(fine_count) * (2.0 * math.pi / fine_count)
        fine = evaluate_torus_curve(curve, phases)
        return quasi_dro_curve_max(fine, branch)

    return metric


def _periods_for_rotations(
    rotations: tuple[float, float], strobe_period: float, dynamics: CR3BPDynamics
) -> tuple[tuple[float, float], tuple[float | None, float | None]]:
    """由两个旋转数计算两个第二周期与天数换算。"""
    characteristic_time = getattr(dynamics.system, "characteristic_time", None)
    periods: list[float] = []
    days: list[float | None] = []
    for rotation in rotations:
        if math.isfinite(rotation) and rotation > 0.0:
            period = strobe_period * 2.0 * math.pi / rotation
            periods.append(period)
            if characteristic_time is None:
                days.append(None)
            else:
                days.append(float(period) * float(characteristic_time) / 86400.0)
        else:
            periods.append(float("nan"))
            days.append(None)
    return (periods[0], periods[1]), (days[0], days[1])


def _lunar_distance_range(
    states: np.ndarray, dynamics: CR3BPDynamics
) -> tuple[float, float, float, float]:
    """返回状态位置到月心的最小最大距离与 km 换算。"""
    array = np.asarray(states, dtype=float).reshape(-1, 6)
    if array.size == 0:
        nan = float("nan")
        return nan, nan, nan, nan
    moon_x = 1.0 - float(dynamics.system.mu)
    distance = np.sqrt((array[:, 0] - moon_x) ** 2 + array[:, 1] ** 2 + array[:, 2] ** 2)
    distance_min = float(np.min(distance))
    distance_max = float(np.max(distance))
    characteristic_length = getattr(dynamics.system, "characteristic_length", None)
    scale = float(characteristic_length) if characteristic_length is not None else float("nan")
    return distance_min, distance_max, distance_min * scale, distance_max * scale


def _sample_trajectory(
    torus: QuasiDroTorus,
    dynamics: CR3BPDynamics,
    *,
    phase_xy: float,
    phase_z: float,
    n_periods: int,
    samples_per_period: int,
) -> QuasiDroTorus:
    """从截面初相出发传播采样轨迹并填回结果。"""
    if n_periods < 1:
        raise TorusError(f"sample_periods 须为正，当前 {n_periods}")
    if samples_per_period < 1:
        raise TorusError(f"samples_per_period 须为正，当前 {samples_per_period}")
    if torus.status is not ConvergenceState.CONVERGED:
        return replace(
            torus,
            phase_xy=float(phase_xy),
            phase_z=float(phase_z),
        )
    period = float(torus.strobe_period)
    solver_phase_z = 0.5 * math.pi - float(phase_z)
    if torus.branch is QuasiDroBranch.PLANAR:
        initial = evaluate_torus_curve(torus.surface_states[:, 0, :], [phase_xy])[0]
    elif torus.branch is QuasiDroBranch.NORMAL:
        initial = evaluate_torus_curve(torus.surface_states[0, :, :], [solver_phase_z])[0]
    else:
        initial = _surface_values_2d(
            torus.surface_states, np.array([phase_xy]), np.array([solver_phase_z])
        )[0, 0]
    count = int(n_periods) * int(samples_per_period)
    times = np.linspace(0.0, float(n_periods) * period, count + 1)
    try:
        output = dynamics.propagate(initial, (0.0, float(n_periods) * period), t_eval=times)
    except E2M2EError as error:
        nan = float("nan")
        return replace(
            torus,
            status=ConvergenceState.FAILED,
            cause=FailureCause.INTEGRATION_FAILED,
            message=f"轨迹采样传播失败：{error}",
            trajectory_states=np.empty((0, 6)),
            trajectory_times=np.empty(0),
            trajectory_phases_xy=np.empty(0),
            trajectory_phases_z=np.empty(0),
            phase_xy=float(phase_xy),
            phase_z=float(phase_z),
            lunar_distance_min=nan,
            lunar_distance_max=nan,
            lunar_distance_min_km=nan,
            lunar_distance_max_km=nan,
        )
    states = np.asarray(output["states"], dtype=float)
    fraction = times / period
    rho_xy, rho_z = torus.rotation_numbers
    if torus.branch is QuasiDroBranch.PLANAR:
        phases_xy = (float(phase_xy) + rho_xy * fraction) % (2.0 * math.pi)
        phases_z = np.zeros_like(times)
    elif torus.branch is QuasiDroBranch.NORMAL:
        phases_xy = np.zeros_like(times)
        phases_z = (solver_phase_z + rho_z * fraction) % (2.0 * math.pi)
    else:
        phases_xy = (float(phase_xy) + rho_xy * fraction) % (2.0 * math.pi)
        phases_z = (solver_phase_z + rho_z * fraction) % (2.0 * math.pi)
    distance_min, distance_max, distance_min_km, distance_max_km = _lunar_distance_range(
        states, dynamics
    )
    return replace(
        torus,
        trajectory_states=states,
        trajectory_times=times,
        trajectory_phases_xy=phases_xy,
        trajectory_phases_z=phases_z,
        phase_xy=float(phase_xy),
        phase_z=float(phase_z),
        lunar_distance_min=distance_min,
        lunar_distance_max=distance_max,
        lunar_distance_min_km=distance_min_km,
        lunar_distance_max_km=distance_max_km,
    )


def _from_1d_torus(
    torus: InvariantTorus,
    orbit: Orbit,
    dynamics: CR3BPDynamics,
    branch: QuasiDroBranch,
    *,
    center_arguments: tuple[float, float] | None = None,
) -> QuasiDroTorus:
    """把一维不变环面转为统一拟 DRO 结果。"""
    normal_alpha, in_plane_alpha = (
        center_arguments if center_arguments is not None else _center_arguments(orbit, dynamics)
    )
    if branch is QuasiDroBranch.PLANAR:
        rotations = (float(torus.rotation_number), normal_alpha)
        means = (float(torus.mean_amplitude), 0.0)
        maxima = (float(torus.amplitude), 0.0)
        surface = np.asarray(torus.curve_states, dtype=float)[:, None, :]
        phases_xy = np.asarray(torus.phases, dtype=float)
        phases_z = np.array([0.0])
    else:
        rotations = (in_plane_alpha, float(torus.rotation_number))
        means = (0.0, float(torus.mean_amplitude))
        maxima = (0.0, float(torus.amplitude))
        surface = np.asarray(torus.curve_states, dtype=float)[None, :, :]
        phases_xy = np.array([0.0])
        phases_z = np.asarray(torus.phases, dtype=float)
    second_periods, second_period_days = _periods_for_rotations(
        rotations, float(torus.strobe_period), dynamics
    )
    distance_min, distance_max, distance_min_km, distance_max_km = _lunar_distance_range(
        surface, dynamics
    )
    result = QuasiDroTorus(
        status=torus.status,
        cause=torus.cause,
        message=torus.message,
        branch=branch,
        surface_states=surface,
        phases_xy=phases_xy,
        phases_z=phases_z,
        rotation_numbers=rotations,
        second_periods=second_periods,
        second_period_days=second_period_days,
        mean_amplitudes=means,
        max_deviations=maxima,
        strobe_period=float(torus.strobe_period),
        invariance_residual=float(torus.invariance_residual),
        conjugacy_residual=float(torus.conjugacy_residual),
        lunar_distance_min=distance_min,
        lunar_distance_max=distance_max,
        lunar_distance_min_km=distance_min_km,
        lunar_distance_max_km=distance_max_km,
        newton_iterations=int(torus.newton_iterations),
        residual_history=tuple(float(value) for value in torus.residual_history),
    )
    return result


def _from_3d_torus(
    torus: InvariantTorus3D,
    dynamics: CR3BPDynamics,
) -> QuasiDroTorus:
    """把三维不变环面转为统一拟 DRO 结果。"""
    rotations = (float(torus.rotation_numbers[0]), float(torus.rotation_numbers[1]))
    second_periods, second_period_days = _periods_for_rotations(
        rotations, float(torus.strobe_period), dynamics
    )
    distance_min, distance_max, distance_min_km, distance_max_km = _lunar_distance_range(
        torus.surface_states, dynamics
    )
    return QuasiDroTorus(
        status=torus.status,
        cause=torus.cause,
        message=torus.message,
        branch=QuasiDroBranch.MIXED,
        surface_states=np.asarray(torus.surface_states, dtype=float).copy(),
        phases_xy=np.asarray(torus.phases_xy, dtype=float).copy(),
        phases_z=np.asarray(torus.phases_z, dtype=float).copy(),
        rotation_numbers=rotations,
        second_periods=second_periods,
        second_period_days=second_period_days,
        mean_amplitudes=(float(torus.mean_amplitudes[0]), float(torus.mean_amplitudes[1])),
        max_deviations=(float(torus.max_deviations[0]), float(torus.max_deviations[1])),
        strobe_period=float(torus.strobe_period),
        invariance_residual=float(torus.invariance_residual),
        conjugacy_residual=float(torus.conjugacy_residual),
        lunar_distance_min=distance_min,
        lunar_distance_max=distance_max,
        lunar_distance_min_km=distance_min_km,
        lunar_distance_max_km=distance_max_km,
        newton_iterations=int(torus.newton_iterations),
        residual_history=tuple(float(value) for value in torus.residual_history),
    )


def _construct_quasi_dro_raw(
    orbit: Orbit,
    *,
    w_xy: float,
    w_z: float,
    branch: QuasiDroBranch,
    n1: int,
    n2: int,
    dynamics: CR3BPDynamics,
    tolerance: float,
    max_iterations: int,
) -> tuple[InvariantTorus | InvariantTorus3D, QuasiDroTorus]:
    """构造原始环面并转为统一结果，供单条设计与分支延拓共用。"""
    if branch is QuasiDroBranch.MIXED:
        raw_3d = construct_invariant_torus_3d(
            orbit,
            (w_xy, w_z),
            n_points=(n1, n2),
            dynamics=dynamics,
            tolerance=tolerance,
            max_iterations=max_iterations,
            amplitude_metric=_surface_metric(n1, n2),
            max_metric=slice_mean_max_deviations,
        )
        return raw_3d, _from_3d_torus(raw_3d, dynamics)
    metric_name: Literal["planar", "normal"] = (
        "planar" if branch is QuasiDroBranch.PLANAR else "normal"
    )
    raw_1d = construct_invariant_torus(
        orbit,
        w_xy if branch is QuasiDroBranch.PLANAR else w_z,
        n_points=n1 if branch is QuasiDroBranch.PLANAR else n2,
        dynamics=dynamics,
        tolerance=tolerance,
        max_iterations=max_iterations,
        growth_direction="in_plane" if branch is QuasiDroBranch.PLANAR else "normal",
        amplitude_metric=lambda curve: quasi_dro_curve_metric(curve, metric_name),
        max_metric=_fine_curve_max_metric(metric_name),
    )
    return raw_1d, _from_1d_torus(raw_1d, orbit, dynamics, branch)


def design_quasi_dro(
    orbit: Orbit,
    *,
    w_xy: float,
    w_z: float,
    strobe_period: float | None = None,
    n_xy: int | None = None,
    n_z: int | None = None,
    phase_xy: float = 0.0,
    phase_z: float = 0.0,
    sample_periods: int = 0,
    samples_per_period: int = 100,
    dynamics: CR3BPDynamics | None = None,
    tolerance: float = 1e-9,
    max_iterations: int = 50,
) -> QuasiDroTorus:
    """设计一条 CRTBP 拟 DRO 环面，可选采样一段轨迹。

    Args:
        orbit: 平面 DRO 种子轨道，周期必须已设置。
        w_xy: 目标面内平均振幅（月球距离单位）。
        w_z: 目标法向平均振幅（月球距离单位）。
        strobe_period: 频闪周期（TU）。缺省取种子周期，给定时必须与种子
            周期一致。
        n_xy: 面内相位网格点数。平面分支默认 33，混合分支默认 9。
        n_z: 法向相位网格点数。法向分支默认 33，混合分支默认 9。
        phase_xy: 采样轨迹的面内模态初相（rad），直接作为截面相位。
        phase_z: 采样轨迹的法向模态初相（rad），按仓库约定映射为截面
            相位 ``phi = pi / 2 - phase_z``。
        sample_periods: 采样轨迹覆盖的频闪周期数。0 表示不采样轨迹。
        samples_per_period: 每个频闪周期的采样点数。
        dynamics: 地月 CR3BP 动力学，缺省用标准地月系统。
        tolerance: 求解残差容差。
        max_iterations: 牛顿迭代上限。

    Returns:
        :class:`QuasiDroTorus`，不可行或未收敛以状态三元组报告。

    Raises:
        TorusError: 种子周期、振幅、网格或采样参数不合法等确定性输入错误。
    """
    from e2m2e.algorithm.dynamics import CR3BPDynamics
    from e2m2e.algorithm.family.orbits.walk import earth_moon_system

    seed_period = _validate_seed(orbit)
    branch = _branch_for(float(w_xy), float(w_z))
    _validate_strobe_period(seed_period, strobe_period)
    n1, n2 = _resolved_grid(branch, n_xy, n_z)
    if sample_periods < 0:
        raise TorusError(f"sample_periods 不能为负，当前 {sample_periods}")
    if samples_per_period < 1:
        raise TorusError(f"samples_per_period 须为正，当前 {samples_per_period}")
    if not math.isfinite(float(phase_xy)) or not math.isfinite(float(phase_z)):
        raise TorusError("phase_xy 与 phase_z 须为有限值")
    if max_iterations < 1:
        raise TorusError(f"max_iterations 须为正，当前 {max_iterations}")
    if dynamics is None:
        dynamics = CR3BPDynamics(earth_moon_system())

    _, result = _construct_quasi_dro_raw(
        orbit,
        w_xy=float(w_xy),
        w_z=float(w_z),
        branch=branch,
        n1=n1,
        n2=n2,
        dynamics=dynamics,
        tolerance=tolerance,
        max_iterations=max_iterations,
    )

    if sample_periods > 0:
        result = _sample_trajectory(
            result,
            dynamics,
            phase_xy=float(phase_xy),
            phase_z=float(phase_z),
            n_periods=sample_periods,
            samples_per_period=samples_per_period,
        )
    return result


def _default_start_amplitudes(
    branch: QuasiDroBranch, direction: tuple[float, float]
) -> tuple[float, float]:
    """按分支与方向生成默认起始振幅。"""
    if branch is QuasiDroBranch.PLANAR:
        return _DEFAULT_START_AMPLITUDE, 0.0
    if branch is QuasiDroBranch.NORMAL:
        return 0.0, _DEFAULT_START_AMPLITUDE
    scale = _DEFAULT_START_AMPLITUDE / max(direction[0], direction[1])
    return direction[0] * scale, direction[1] * scale


def _target_ratio_matches(
    branch: QuasiDroBranch,
    direction: tuple[float, float],
    target: tuple[float, float],
) -> bool:
    """判断目标平均振幅是否落在给定分支方向上。"""
    if branch is QuasiDroBranch.PLANAR:
        return target[1] == 0.0
    if branch is QuasiDroBranch.NORMAL:
        return target[0] == 0.0
    if target[0] <= 0.0 or target[1] <= 0.0:
        return False
    return math.isclose(
        target[0] / direction[0],
        target[1] / direction[1],
        rel_tol=_RATIO_REL_TOL,
        abs_tol=0.0,
    )


def _stop_reason_from_result(
    status: ConvergenceState,
    cause: FailureCause,
    *,
    target_requested: bool,
    target_reached: bool,
    member_limit_reached: bool,
    last_member: QuasiDroTorus | None,
) -> QuasiDroStopReason:
    """把算法层状态三元组映射为结构化停止原因。"""
    if target_reached:
        return QuasiDroStopReason.TARGET_REACHED
    if status is ConvergenceState.CONVERGED:
        if target_requested:
            return QuasiDroStopReason.TARGET_UNREACHABLE
        return QuasiDroStopReason.MEMBER_LIMIT
    if cause is FailureCause.SINGULAR_JACOBIAN and last_member is not None:
        indices = (
            (0,)
            if last_member.branch is QuasiDroBranch.PLANAR
            else (1,)
            if last_member.branch is QuasiDroBranch.NORMAL
            else (0, 1)
        )
        for index in indices:
            rotation = last_member.rotation_numbers[index]
            if not math.isfinite(rotation):
                continue
            resonance = _nearest_resonance(
                rotation % (2.0 * math.pi), max_denominator=_RESONANCE_MAX_DENOMINATOR
            )
            if resonance is not None and resonance[2] <= _RESONANCE_GAP_TOL:
                return QuasiDroStopReason.RESONANCE
        return QuasiDroStopReason.CONTINUATION_FAILED
    if cause is FailureCause.STAGNATION_DETECTED:
        return QuasiDroStopReason.PARAMETER_BOUNDARY
    if cause is FailureCause.INTEGRATION_FAILED:
        return QuasiDroStopReason.INTEGRATION_FAILED
    if cause is FailureCause.MAX_ITERATIONS_REACHED:
        if member_limit_reached and target_requested:
            return QuasiDroStopReason.TARGET_UNREACHABLE
        return QuasiDroStopReason.ITERATION_FAILED
    if cause is FailureCause.DIVERGENCE_DETECTED:
        return QuasiDroStopReason.CONTINUATION_FAILED
    if member_limit_reached and not target_requested:
        return QuasiDroStopReason.MEMBER_LIMIT
    return QuasiDroStopReason.CONTINUATION_FAILED


def continue_quasi_dro(
    orbit: Orbit,
    *,
    direction: tuple[float, float],
    start_amplitudes: tuple[float, float] | None = None,
    target_amplitudes: tuple[float, float] | None = None,
    max_members: int = 10,
    strobe_period: float | None = None,
    n_xy: int | None = None,
    n_z: int | None = None,
    dynamics: CR3BPDynamics | None = None,
    tolerance: float = 1e-9,
    max_iterations: int = 50,
    initial_step: float = 1e-3,
    min_step: float | None = None,
    max_step: float | None = None,
) -> QuasiDroBranchContinuationResult:
    """固定频闪周期，沿给定平均振幅方向延拓拟 DRO 分支。

    Args:
        orbit: 平面 DRO 种子轨道，周期必须已设置。
        direction: 平均振幅增量方向 ``(delta w_xy, delta w_z)``，两分量
            非负且不能同时为零。
        start_amplitudes: 起始圆面平均振幅。缺省按分支取小振幅。
        target_amplitudes: 目标平均振幅。缺省按 ``max_members`` 生成。
        max_members: 成员数上限，含起始成员。
        strobe_period: 频闪周期（TU）。缺省取种子周期，给定时必须一致。
        n_xy: 面内相位网格点数。
        n_z: 法向相位网格点数。
        dynamics: 地月 CR3BP 动力学，缺省用标准地月系统。
        tolerance: 求解残差容差。
        max_iterations: 牛顿迭代上限。
        initial_step: 伪弧长初始步长。
        min_step: 最小步长，缺省取 1e-5。
        max_step: 最大步长，缺省取 5e-3。

    Returns:
        :class:`QuasiDroBranchContinuationResult`，失败时保留已收敛成员。

    Raises:
        TorusError: 方向、起始振幅、目标振幅或步长配置不合法。
    """
    from e2m2e.algorithm.dynamics import CR3BPDynamics
    from e2m2e.algorithm.family.orbits.walk import earth_moon_system

    seed_period = _validate_seed(orbit)
    _validate_strobe_period(seed_period, strobe_period)
    try:
        raw_direction = (float(direction[0]), float(direction[1]))
    except (TypeError, IndexError, ValueError) as error:
        raise TorusError(f"direction 须为两个数值组成的序列，当前 {direction!r}") from error
    if any(not math.isfinite(value) or value < 0.0 for value in raw_direction) or (
        raw_direction[0] == 0.0 and raw_direction[1] == 0.0
    ):
        raise TorusError(f"direction 须为非负有限值且不同时为零，当前 {direction!r}")
    if raw_direction[0] == 0.0:
        branch = QuasiDroBranch.NORMAL
    elif raw_direction[1] == 0.0:
        branch = QuasiDroBranch.PLANAR
    else:
        branch = QuasiDroBranch.MIXED
    n1, n2 = _resolved_grid(branch, n_xy, n_z)
    if max_members < 2:
        raise TorusError(f"max_members 须不小于 2，当前 {max_members}")
    if max_iterations < 1:
        raise TorusError(f"max_iterations 须为正，当前 {max_iterations}")
    step_min = 1e-5 if min_step is None else float(min_step)
    step_max = 5e-3 if max_step is None else float(max_step)
    initial = float(initial_step)
    if not (0.0 < step_min <= initial <= step_max):
        raise TorusError(
            f"步长须满足 0 < min_step <= initial_step <= max_step，"
            f"当前 {step_min:g}/{initial:g}/{step_max:g}"
        )
    if dynamics is None:
        dynamics = CR3BPDynamics(earth_moon_system())

    if start_amplitudes is None:
        start_pair = _default_start_amplitudes(branch, raw_direction)
    else:
        try:
            start_pair = (float(start_amplitudes[0]), float(start_amplitudes[1]))
        except (TypeError, IndexError, ValueError) as error:
            raise TorusError(
                f"start_amplitudes 须为两个数值组成的序列，当前 {start_amplitudes!r}"
            ) from error
        if any(not math.isfinite(value) or value < 0.0 for value in start_pair):
            raise TorusError(f"start_amplitudes 须为非负有限值，当前 {start_amplitudes!r}")
        if not _target_ratio_matches(branch, raw_direction, start_pair):
            raise TorusError(f"start_amplitudes {start_pair!r} 不在方向 {raw_direction!r} 上")
        if start_pair[0] == 0.0 and start_pair[1] == 0.0:
            raise TorusError("start_amplitudes 不能同时为零")
        if branch is QuasiDroBranch.MIXED and (start_pair[0] <= 0.0 or start_pair[1] <= 0.0):
            raise TorusError("混合分支的 start_amplitudes 两分量都须为正")

    target_pair: tuple[float, float] | None = None
    if target_amplitudes is not None:
        try:
            target_pair = (float(target_amplitudes[0]), float(target_amplitudes[1]))
        except (TypeError, IndexError, ValueError) as error:
            raise TorusError(
                f"target_amplitudes 须为两个数值组成的序列，当前 {target_amplitudes!r}"
            ) from error
        if any(not math.isfinite(value) or value < 0.0 for value in target_pair) or (
            target_pair[0] == 0.0 and target_pair[1] == 0.0
        ):
            raise TorusError(
                f"target_amplitudes 须为非负有限值且不同时为零，当前 {target_amplitudes!r}"
            )

    raw_seed, start = _construct_quasi_dro_raw(
        orbit,
        w_xy=start_pair[0],
        w_z=start_pair[1],
        branch=branch,
        n1=n1,
        n2=n2,
        dynamics=dynamics,
        tolerance=tolerance,
        max_iterations=max_iterations,
    )
    if start.status is not ConvergenceState.CONVERGED:
        return QuasiDroBranchContinuationResult(
            status=start.status,
            cause=start.cause,
            message=start.message,
            stop_reason=QuasiDroStopReason.START_FAILED,
            members=(),
        )

    if target_pair is not None and not _target_ratio_matches(branch, raw_direction, target_pair):
        return QuasiDroBranchContinuationResult(
            status=ConvergenceState.INFEASIBLE,
            cause=FailureCause.CONSTRAINT_VIOLATION,
            message=(
                f"目标平均振幅 {target_pair!r} 不在分支方向 {raw_direction!r} 上，无法沿该方向到达"
            ),
            stop_reason=QuasiDroStopReason.TARGET_UNREACHABLE,
            members=(start,),
        )

    if branch is QuasiDroBranch.MIXED:
        assert isinstance(raw_seed, InvariantTorus3D)
        result_3d = continue_invariant_torus_3d(
            raw_seed,
            orbit,
            direction=raw_direction,
            target_amplitudes=target_pair,
            amplitude_metric=_surface_metric(n1, n2),
            max_metric=slice_mean_max_deviations,
            dynamics=dynamics,
            tolerance=tolerance,
            max_iterations=max_iterations,
            initial_step=initial,
            min_step=step_min,
            max_step=step_max,
            max_members=max_members,
        )
        members = tuple(_from_3d_torus(member, dynamics) for member in result_3d.members)
        reached = target_pair is not None and all(
            members[-1].mean_amplitudes[index] >= target_pair[index] - tolerance
            for index in range(2)
        )
        stop_reason = _stop_reason_from_result(
            result_3d.status,
            result_3d.cause,
            target_requested=target_pair is not None,
            target_reached=reached,
            member_limit_reached=len(members) >= max_members,
            last_member=members[-1] if members else None,
        )
        return QuasiDroBranchContinuationResult(
            status=result_3d.status,
            cause=result_3d.cause,
            message=result_3d.message,
            stop_reason=stop_reason,
            members=members,
        )

    assert isinstance(raw_seed, InvariantTorus)
    metric_name: Literal["planar", "normal"] = (
        "planar" if branch is QuasiDroBranch.PLANAR else "normal"
    )
    active_target = None
    if target_pair is not None:
        active_target = target_pair[0] if branch is QuasiDroBranch.PLANAR else target_pair[1]
    result_1d = continue_invariant_torus(
        raw_seed,
        orbit,
        target_mean_amplitude=active_target,
        amplitude_metric=lambda curve: quasi_dro_curve_metric(curve, metric_name),
        max_metric=_fine_curve_max_metric(metric_name),
        dynamics=dynamics,
        tolerance=tolerance,
        max_iterations=max_iterations,
        initial_step=initial,
        min_step=step_min,
        max_step=step_max,
        max_members=max_members,
    )
    center_arguments = _center_arguments(orbit, dynamics)
    converted = [
        _from_1d_torus(
            member,
            orbit,
            dynamics,
            branch,
            center_arguments=center_arguments,
        )
        for member in result_1d.members
    ]
    members = tuple(converted)
    reached = False
    if active_target is not None and members:
        active_index = 0 if branch is QuasiDroBranch.PLANAR else 1
        reached = members[-1].mean_amplitudes[active_index] >= active_target - tolerance
    stop_reason = _stop_reason_from_result(
        result_1d.status,
        result_1d.cause,
        target_requested=target_pair is not None,
        target_reached=reached,
        member_limit_reached=len(members) >= max_members,
        last_member=members[-1] if members else None,
    )
    return QuasiDroBranchContinuationResult(
        status=result_1d.status,
        cause=result_1d.cause,
        message=result_1d.message,
        stop_reason=stop_reason,
        members=members,
    )
