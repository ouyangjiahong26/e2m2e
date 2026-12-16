"""显式起点驱动的轨道族延拓。

``design_orbit`` 的 ``orbit_family`` 任务允许调用方以内置初猜之外的轨道作为
起点。周期族从提供的 CR3BP 周期轨道出发，调用已有 Rust 全周期 PAL 入口继续
生成成员。Lissajous 族不是周期延拓，按振幅参数从起点线性采样。返回的成员
始终以传入起点为首项，最多 ``n_orbits`` 条。
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np

from ...data.templates.seed import MOON_RADIUS_KM
from ...data.types.orbit import Orbit, OrbitFamily
from ...integrators import planar_full_period_pal_py, spatial_full_period_pal_py
from ...status import ConvergenceState, FailureCause
from ..dynamics import CR3BPDynamics
from ..orbit_taxonomy import LOW_MOON_RHO_MAX_DU
from ..results import FamilyGenerationResult
from .orbits.walk import (
    _earth_distance_minmax,
    _moon_distance_minmax,
    _y_amplitude_max,
    _z_amplitude_max,
    earth_moon_system,
)

__all__ = ["continue_family_from_seed"]

#: 显式起点延拓的步数预算。``n_orbits`` 只限制返回成员数，不能兼作行走步数，
#: 否则远离请求窗口的起点会在到达窗口前被截断。该值与 Rust 族生成的步数预算同量级。
_WALK_STEP_BUDGET = 800

#: 周期成员参考轨迹每个周期的采样点数。含首尾端点，供振幅计算与插值使用。
_PERIOD_TRAJECTORY_POINTS = 181

#: 需要平动点约束的族。月心族、地心族不在此列。
_POINT_BOUND_FAMILIES = frozenset(
    {
        "halo",
        "nrho",
        "axial",
        "lyapunov",
        "vertical",
        "lissajous",
        "short_period_orbit",
        "long_period_orbit",
        "horseshoe",
        "figure_eight",
        "ring",
    }
)


@dataclass(frozen=True)
class _SeedPlan:
    """单族从显式起点延拓的计划。"""

    planar: bool
    step_size: float
    measure: Callable[[CR3BPDynamics, Orbit], float]
    direction: str | None
    desired_sign: int
    low: float | None
    high: float | None
    n_revolutions: int = 1
    low_lunar_filter: bool = False
    normalize_period_doubled: bool = False
    two_sided: bool = False


def continue_family_from_seed(
    family_type: str,
    seed: Orbit,
    *,
    libration_point: int | None,
    n_orbits: int,
    dynamics: CR3BPDynamics | None = None,
    **parameters: Any,
) -> FamilyGenerationResult:
    """从显式 CR3BP 起点生成轨道族。

    Args:
        family_type: 轨道族类型，取 ``design_*_family`` 支持的族名。
        seed: 已设计或从轨道库读取的 CR3BP 参考轨道。
        libration_point: 平动点编号，月心族与地心族为 None。
        n_orbits: 族成员数量上限，含传入起点。
        dynamics: CR3BP 动力学，缺省构造标准地月系统。
        **parameters: 与 ``design_*_family`` 同名的族参数。
    """
    if n_orbits < 1:
        raise ValueError(f"n_orbits 必须大于 0，当前 {n_orbits}")
    _validate_seed(seed)
    _validate_seed_point(seed, family_type, libration_point)
    if dynamics is None:
        dynamics = CR3BPDynamics(earth_moon_system())
    if family_type == "lissajous":
        return _continue_lissajous(seed, libration_point, n_orbits, dynamics, parameters)

    plan = _build_plan(family_type, seed, libration_point, parameters, dynamics)
    seed_member = _seed_member(seed, family_type, libration_point, parameters, plan, dynamics)
    if n_orbits == 1:
        expanded = _expand_periodic_member(dynamics, seed_member)
        return _result(
            family_type,
            libration_point,
            parameters,
            [expanded],
            request_n=n_orbits,
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="已按显式起点返回 1 条成员",
        )

    seed_measure = plan.measure(dynamics, seed_member)
    seed_in_window = _in_window(seed_measure, plan.low, plan.high)
    desired_sign = _seed_desired_sign(seed_measure, plan)
    direction: str | None
    if plan.direction is not None and seed_in_window:
        direction = plan.direction
    else:
        direction = _probe_direction(
            dynamics,
            seed_member,
            plan,
            family_type,
            desired_sign,
        )
    if direction is None:
        at_bound = plan.direction is None and desired_sign == 0
        expanded = _expand_periodic_member(dynamics, seed_member)
        return _result(
            family_type,
            libration_point,
            parameters,
            [expanded],
            request_n=n_orbits,
            status=ConvergenceState.CONVERGED if at_bound else ConvergenceState.STAGNATED,
            cause=FailureCause.NONE if at_bound else FailureCause.STAGNATION_DETECTED,
            message=(
                "显式起点已达到请求边界，仅保留起点"
                if at_bound
                else "显式起点在请求方向上没有可延续的族成员，仅保留起点"
            ),
        )

    directions = [direction]
    if plan.two_sided and seed_in_window:
        opposite = _opposite_direction(direction)
        if opposite != direction:
            directions.append(opposite)

    needed = n_orbits - 1
    step_budget = max(_WALK_STEP_BUDGET, needed * 4)
    candidates: list[tuple[float, float, Orbit]] = []
    failure: tuple[ConvergenceState, FailureCause, str] | None = None
    for walk_direction in directions:
        walked, walk_failure = _walk_direction(
            dynamics,
            seed_member,
            plan,
            family_type,
            walk_direction,
            needed=needed,
            step_budget=step_budget,
            seed_measure=seed_measure,
        )
        candidates.extend(walked)
        if failure is None and walk_failure is not None:
            failure = walk_failure

    candidates.sort(key=lambda item: (item[0], item[1]))
    members = [seed_member]
    for _, measure, member in candidates:
        if any(_same_orbit(member, existing) for existing in members):
            continue
        member.parameters = _member_parameters(
            family_type,
            libration_point,
            parameters,
            member,
            measure,
            seed.parameters,
        )
        members.append(member)
        if len(members) >= n_orbits:
            break

    members = [_expand_periodic_member(dynamics, member) for member in members]
    if len(members) == 1 and not _in_window(seed_measure, plan.low, plan.high):
        return _result(
            family_type,
            libration_point,
            parameters,
            members,
            request_n=n_orbits,
            status=ConvergenceState.INFEASIBLE,
            cause=FailureCause.CONSTRAINT_VIOLATION,
            message="显式起点在步数预算内未到达请求窗口",
        )
    if failure is not None and len(members) < n_orbits:
        status, cause, message = failure
        return _result(
            family_type,
            libration_point,
            parameters,
            members,
            request_n=n_orbits,
            status=status,
            cause=cause,
            message=message,
        )
    message = "从显式起点继续生成族成员完成"
    if len(members) < n_orbits:
        message = f"从显式起点保留 {len(members)} 条请求窗口内成员"
    return _result(
        family_type,
        libration_point,
        parameters,
        members,
        request_n=n_orbits,
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message=message,
    )


def _validate_seed(seed: Orbit) -> None:
    if seed.states.ndim != 2 or seed.states.shape[0] < 1 or seed.states.shape[1] != 6:
        raise ValueError("显式起点状态序列形状必须为 (n, 6) 且至少包含一行")
    if seed.period is None or not math.isfinite(float(seed.period)) or float(seed.period) <= 0.0:
        raise ValueError("显式起点必须提供有限正周期")
    if not np.all(np.isfinite(np.asarray(seed.states, dtype=float))):
        raise ValueError("显式起点状态必须全部为有限数")


def _validate_seed_point(
    seed: Orbit,
    family_type: str,
    libration_point: int | None,
) -> None:
    """校验请求平动点与起点记录携带的平动点一致。"""
    if family_type not in _POINT_BOUND_FAMILIES:
        if libration_point is not None:
            raise ValueError(f"{family_type} 不绑定平动点，不能给出 libration_point")
        return
    if libration_point is None:
        raise ValueError(f"{family_type} 显式起点需要 libration_point")
    seed_point: int | None = None
    for key in ("libration_point", "collinear_point", "point"):
        value = seed.parameters.get(key)
        if value is not None:
            seed_point = int(value)
            break
    if seed_point is None:
        for value in (seed.family_type, getattr(seed, "orbit_type", None)):
            label = str(value or "").strip().lower()
            if (
                len(label) >= 2
                and label[0] == "l"
                and label[1] in "12345"
                and (len(label) == 2 or label[2] == "_")
            ):
                seed_point = int(label[1])
                break
    if seed_point is not None and int(seed_point) != int(libration_point):
        raise ValueError(
            f"显式起点的平动点 L{int(seed_point)} 与请求 L{int(libration_point)} 不一致"
        )


def _build_plan(
    family_type: str,
    seed: Orbit,
    libration_point: int | None,
    parameters: dict[str, Any],
    dynamics: CR3BPDynamics,
) -> _SeedPlan:
    du = _characteristic_length(dynamics)
    if family_type == "halo":
        target = _required_float(parameters, "max_amplitude_km")
        seed_z = float(seed.states[0, 2]) * du
        if seed_z == 0.0 or seed_z * target <= 0.0:
            raise ValueError("Halo 起点 z 方向与 max_amplitude_km 的北南符号不一致")
        low, high = sorted((0.0, target))
        if abs(seed_z) >= abs(target):
            return _SeedPlan(
                planar=False,
                step_size=0.002,
                measure=_halo_z0_km,
                direction=None,
                desired_sign=0,
                low=low,
                high=high,
            )
        return _SeedPlan(
            planar=False,
            step_size=0.002,
            measure=_halo_z0_km,
            direction=None,
            desired_sign=1 if target > seed_z else -1,
            low=low,
            high=high,
        )
    if family_type in ("axial", "vertical"):
        target = _required_float(parameters, "max_amplitude_km")
        if not math.isfinite(target) or target == 0.0:
            raise ValueError(f"{family_type} max_amplitude_km 必须为有限非零数")
        seed_vz = float(seed.states[0, 5])
        if abs(seed_vz) <= 1e-12 or seed_vz * target <= 0.0:
            raise ValueError(f"{family_type} 起点的 vz0 方向与 max_amplitude_km 的上下族符号不一致")
        bound = abs(target)
        seed_amp = _z_amp_km(dynamics, seed)
        step = 0.004 if family_type == "axial" else 0.005
        return _SeedPlan(
            planar=False,
            step_size=step,
            measure=_z_amp_km,
            direction=None,
            desired_sign=1 if seed_amp < bound else 0,
            low=None,
            high=bound,
        )
    if family_type == "nrho":
        max_height = _required_float(parameters, "perilune_height_max_km")
        north_south = int(parameters.get("north_south", 2))
        seed_z = float(seed.states[0, 2])
        if abs(seed_z) > 1e-12 and (
            (north_south == 1 and seed_z < 0.0) or (north_south == 2 and seed_z > 0.0)
        ):
            raise ValueError("NRHO 起点南北方向与请求不一致")
        # Rust NRHO 生成器在距月心等于月球半径加 500 km 时停止，续延沿用该下界。
        return _SeedPlan(
            planar=False,
            step_size=0.002,
            measure=_perilune_height_km,
            direction=None,
            desired_sign=-1,
            low=500.0,
            high=max_height,
        )
    if family_type == "lyapunov":
        low = _required_float(parameters, "min_amplitude_km")
        high = _required_float(parameters, "max_amplitude_km")
        direction_name = str(parameters.get("continuation_direction") or "increase-amplitude")
        desired = -1 if direction_name == "decrease-amplitude" else 1
        return _SeedPlan(
            planar=True,
            step_size=0.002,
            measure=_y_amp_km,
            direction=None,
            desired_sign=desired,
            low=low,
            high=high,
            two_sided=True,
        )
    if family_type in ("dro", "low_lunar_orbit", "resonant_orbit"):
        low = _required_float(parameters, "min_amplitude_km")
        high = _required_float(parameters, "max_amplitude_km")
        if family_type == "resonant_orbit":
            measure = _earth_mean_km
            step = 0.004
        else:
            measure = _moon_mean_km
            if family_type == "low_lunar_orbit":
                step = 0.005 if parameters.get("direction") == "retrograde" else 0.001
            else:
                step = 0.005
        seed_amp = measure(dynamics, seed)
        return _SeedPlan(
            planar=True,
            step_size=step,
            measure=measure,
            direction=None,
            desired_sign=_window_direction(seed_amp, low, high),
            low=low,
            high=high,
            low_lunar_filter=family_type == "low_lunar_orbit",
            two_sided=True,
        )
    if family_type == "direct_prograde_orbit":
        low = _required_float(parameters, "min_amplitude_km")
        high = _required_float(parameters, "max_amplitude_km")
        return _SeedPlan(
            planar=True,
            step_size=0.001,
            measure=_moon_mean_km,
            direction=_x0_direction(parameters, "decrease-x0"),
            desired_sign=0,
            low=low,
            high=high,
        )
    if family_type in ("short_period_orbit", "long_period_orbit", "horseshoe"):
        if libration_point not in (4, 5):
            raise ValueError(f"{family_type} 显式起点需要 L4 或 L5 平动点")
        low = _required_float(parameters, "min_amplitude_km")
        high = _required_float(parameters, "max_amplitude_km")
        point = int(libration_point)

        def measure(dynamics: CR3BPDynamics, orbit: Orbit) -> float:
            return _l45_mean_km(dynamics, orbit, point)

        return _SeedPlan(
            planar=True,
            step_size=0.01,
            measure=measure,
            direction=_x0_direction(parameters, "decrease-x0"),
            desired_sign=0,
            low=low,
            high=high,
        )
    if family_type in ("figure_eight", "ring"):
        if libration_point != 2:
            raise ValueError(f"{family_type} 显式起点只支持 L2")
        low = _required_float(parameters, "min_x0_km")
        high = _required_float(parameters, "max_x0_km")
        return _SeedPlan(
            planar=False,
            step_size=0.005,
            measure=_x0_km,
            direction=_x0_direction(parameters, "increase-x0"),
            desired_sign=0,
            low=low,
            high=high,
            n_revolutions=2,
            normalize_period_doubled=True,
        )
    raise ValueError(f"不支持的显式起点族：{family_type!r}")


def _call_pal(
    dynamics: CR3BPDynamics,
    seed: Orbit,
    plan: _SeedPlan,
    n_additional: int,
    direction: str,
) -> Any:
    entry = planar_full_period_pal_py if plan.planar else spatial_full_period_pal_py
    assert seed.period is not None
    return entry(
        float(dynamics.system.mu),
        np.asarray(seed.states[0], dtype=float).tolist(),
        float(seed.period),
        int(n_additional),
        plan.step_size,
        direction,
        rtol=dynamics.rtol,
        atol=dynamics.atol,
        max_step=dynamics.max_step,
        n_revolutions=plan.n_revolutions,
    )


def _probe_direction(
    dynamics: CR3BPDynamics,
    seed: Orbit,
    plan: _SeedPlan,
    family_type: str,
    desired_sign: int,
) -> str | None:
    if desired_sign == 0:
        return None
    seed_measure = plan.measure(dynamics, seed)
    scored: list[tuple[float, str]] = []
    for direction in ("increase-x0", "decrease-x0"):
        raw = _call_pal(dynamics, seed, plan, 1, direction)
        if raw.status is not ConvergenceState.CONVERGED or len(raw.states) < 2:
            continue
        probe = _member_from_pal(
            raw.states[1],
            raw.periods[1],
            raw.closure_errors[1],
            dynamics,
            family_type,
        )
        delta = plan.measure(dynamics, probe) - seed_measure
        scored.append((delta * desired_sign, direction))
    if not scored:
        return None
    scored.sort(reverse=True)
    return scored[0][1] if scored[0][0] > 0.0 else None


def _walk_direction(
    dynamics: CR3BPDynamics,
    seed_member: Orbit,
    plan: _SeedPlan,
    family_type: str,
    direction: str,
    *,
    needed: int,
    step_budget: int,
    seed_measure: float,
) -> tuple[
    list[tuple[float, float, Orbit]],
    tuple[ConvergenceState, FailureCause, str] | None,
]:
    """沿一个方向持续行走，直到收集到足够成员、行走终止或耗尽步数预算。"""
    candidates: list[tuple[float, float, Orbit]] = []
    failure: tuple[ConvergenceState, FailureCause, str] | None = None
    current = seed_member
    steps_used = 0
    entered_window = _in_window(seed_measure, plan.low, plan.high)
    while steps_used < step_budget and len(candidates) < needed:
        remaining = needed - len(candidates)
        batch = min(
            step_budget - steps_used,
            max(remaining, 8 if entered_window else 32),
        )
        raw = _call_pal(dynamics, current, plan, batch, direction)
        if raw.status is not ConvergenceState.CONVERGED and failure is None:
            failure = (raw.status, raw.cause, str(raw.message))
        produced = len(raw.states) - 1
        if produced <= 0:
            break
        for index in range(1, len(raw.states)):
            raw_member = _member_from_pal(
                raw.states[index],
                raw.periods[index],
                raw.closure_errors[index],
                dynamics,
                family_type,
            )
            member = raw_member
            if plan.normalize_period_doubled:
                member = _normalize_period_doubled_member(dynamics, member, family_type)
            measure = plan.measure(dynamics, member)
            inside = _in_window(measure, plan.low, plan.high)
            if not inside:
                continue
            entered_window = True
            if plan.low_lunar_filter:
                _, rho_max = _moon_distance_minmax(dynamics, member)
                if rho_max > LOW_MOON_RHO_MAX_DU:
                    continue
            candidates.append((abs(measure - seed_measure), measure, member))
            if len(candidates) >= needed:
                break
        steps_used += produced
        if (
            len(candidates) >= needed
            or raw.status is not ConvergenceState.CONVERGED
            or produced < batch
        ):
            break
        current = _member_from_pal(
            raw.states[-1],
            raw.periods[-1],
            raw.closure_errors[-1],
            dynamics,
            family_type,
        )
    return candidates, failure


def _same_orbit(first: Orbit, second: Orbit) -> bool:
    first_states = np.asarray(first.states, dtype=float)
    second_states = np.asarray(second.states, dtype=float)
    if first_states.shape != second_states.shape:
        return False
    if not np.allclose(first_states, second_states, rtol=1e-10, atol=1e-12):
        return False
    if first.period is None or second.period is None:
        return first.period is second.period
    return math.isclose(float(first.period), float(second.period), rel_tol=1e-10, abs_tol=1e-12)


def _seed_member(
    seed: Orbit,
    family_type: str,
    libration_point: int | None,
    parameters: dict[str, Any],
    plan: _SeedPlan,
    dynamics: CR3BPDynamics,
) -> Orbit:
    member = seed.copy()
    member.system = dynamics.system
    member.family_type = family_type
    member.is_periodic = True
    measure = plan.measure(dynamics, member)
    member.parameters = _member_parameters(
        family_type,
        libration_point,
        parameters,
        member,
        measure,
        seed.parameters,
    )
    return member


def _member_from_pal(
    state: Any,
    period: float,
    closure_error: float,
    dynamics: CR3BPDynamics,
    family_type: str,
) -> Orbit:
    orbit = Orbit(
        states=np.asarray(state, dtype=float).reshape(1, -1),
        times=np.array([0.0]),
        system=dynamics.system,
    )
    orbit.period = float(period)
    orbit.closure_error = float(closure_error)
    orbit.periodicity_error = orbit.closure_error
    orbit.family_type = family_type
    orbit.is_periodic = True
    return orbit


def _expand_periodic_member(dynamics: CR3BPDynamics, orbit: Orbit) -> Orbit:
    """把单状态周期成员展开为一个周期的参考轨迹。"""
    if orbit.states.shape[0] >= 2 or orbit.period is None or float(orbit.period) <= 0.0:
        return orbit
    period = float(orbit.period)
    t0 = float(orbit.times[0]) if orbit.times.size > 0 else 0.0
    t_eval = np.linspace(t0, t0 + period, _PERIOD_TRAJECTORY_POINTS)
    result = dynamics.propagate(
        initial_state=np.asarray(orbit.states[0], dtype=float),
        t_span=(t0, t0 + period),
        t_eval=t_eval,
        with_stm=False,
        with_jacobi=False,
    )
    states = np.asarray(result["states"], dtype=float)
    times = np.asarray(result["time"], dtype=float)
    if states.shape[0] < 2:
        raise RuntimeError("周期成员参考轨迹传播未返回足够状态")
    metadata = orbit.metadata.copy()
    expanded = orbit.copy()
    expanded.states = states
    expanded.times = times
    expanded.compute_basic_properties()
    expanded.period = period
    expanded.closure_error = orbit.closure_error
    expanded.periodicity_error = orbit.periodicity_error
    expanded.is_periodic = orbit.is_periodic
    expanded.family_type = orbit.family_type
    expanded.parameters = dict(orbit.parameters)
    expanded.metadata = metadata
    return expanded


def _normalize_period_doubled_member(
    dynamics: CR3BPDynamics, member: Orbit, family_type: str
) -> Orbit:
    from .orbits.period_doubling import (
        _perpendicular_crossing,
        _refine_child_seed,
        _stored_state_closure_error,
    )

    assert member.period is not None
    state = np.asarray(member.states[0], dtype=float)
    crossing = _perpendicular_crossing(dynamics, state, float(member.period))
    refined = _refine_child_seed(dynamics, crossing, float(member.period))
    if refined.status is ConvergenceState.CONVERGED:
        crossing = np.asarray(refined.states[0], dtype=float)
        period = float(refined.periods[0])
        closure_error = float(refined.closure_errors[0])
    else:
        period = float(member.period)
        closure_error = _stored_state_closure_error(dynamics, crossing, period)
    member.states = crossing.reshape(1, -1)
    member.period = period
    member.closure_error = closure_error
    member.periodicity_error = closure_error
    member.family_type = family_type
    return member


def _result(
    family_type: str,
    libration_point: int | None,
    parameters: dict[str, Any],
    members: list[Orbit],
    *,
    request_n: int,
    status: ConvergenceState,
    cause: FailureCause,
    message: str,
) -> FamilyGenerationResult:
    family = OrbitFamily(orbits=members, family_type=family_type, system=members[0].system)
    family.metadata.update(_family_metadata(family_type, libration_point, parameters))
    return FamilyGenerationResult(
        status=status,
        cause=cause,
        message=message,
        family=family,
        requested_members=request_n,
        generated_members=len(members),
    )


def _member_parameters(
    family_type: str,
    libration_point: int | None,
    parameters: dict[str, Any],
    member: Orbit,
    measure: float,
    seed_parameters: dict[str, Any],
) -> dict[str, Any]:
    result: dict[str, Any] = {}
    if family_type not in ("dro", "direct_prograde_orbit", "low_lunar_orbit", "resonant_orbit"):
        result["libration_point"] = libration_point
    if family_type == "halo":
        target = float(parameters["max_amplitude_km"])
        result.update(
            halo_class=0 if target > 0.0 else 1,
            amplitude_z=abs(float(member.states[0, 2])),
        )
    elif family_type == "nrho":
        result.update(
            halo_class=0 if int(parameters.get("north_south", 2)) == 1 else 1,
            perilune_height_km=float(measure),
        )
    elif family_type in ("axial", "vertical"):
        result.update(amplitude_z_km=float(measure), amplitude_km=float(measure))
    elif family_type == "resonant_orbit":
        result.update(
            amplitude_km=float(measure),
            resonance_p=parameters.get("p"),
            resonance_q=parameters.get("q"),
            resonance_direction=str(parameters.get("direction") or "prograde"),
        )
    elif family_type in ("figure_eight", "ring"):
        result.update(
            north_south=parameters.get("north_south"),
            x0_km=float(measure),
        )
    else:
        result["amplitude_km"] = float(measure)
    for key, value in seed_parameters.items():
        result.setdefault(key, value)
    return result


def _family_metadata(
    family_type: str,
    libration_point: int | None,
    parameters: dict[str, Any],
) -> dict[str, Any]:
    periodic = family_type != "lissajous"
    metadata: dict[str, Any] = {
        "periodicity": "periodic" if periodic else "quasi-periodic",
        "backend": "rust",
        "seed_continuation": True,
    }
    if libration_point is not None:
        metadata["libration_point"] = libration_point
    for key in (
        "min_amplitude_km",
        "max_amplitude_km",
        "perilune_height_max_km",
        "continuation_direction",
        "match_tolerance_km",
        "amplitude_in_km",
        "amplitude_out_km",
    ):
        value = parameters.get(key)
        if value is not None:
            metadata[key] = value
    if (
        parameters.get("min_amplitude_km") is not None
        and parameters.get("max_amplitude_km") is not None
    ):
        metadata["amplitude_range_km"] = [
            float(parameters["min_amplitude_km"]),
            float(parameters["max_amplitude_km"]),
        ]
    if family_type == "nrho":
        metadata["continuation_direction"] = "toward-moon"
    elif family_type == "resonant_orbit":
        metadata.update(
            resonance_p=parameters.get("p"),
            resonance_q=parameters.get("q"),
            resonance_direction=str(parameters.get("direction") or "prograde"),
        )
    elif family_type in ("figure_eight", "ring"):
        metadata["x0_range_km"] = [
            parameters.get("min_x0_km"),
            parameters.get("max_x0_km"),
        ]
    elif family_type == "lissajous":
        metadata["sampling"] = "linear-amplitudes"
    return metadata


def _continue_lissajous(
    seed: Orbit,
    libration_point: int | None,
    n_orbits: int,
    dynamics: CR3BPDynamics,
    parameters: dict[str, Any],
) -> FamilyGenerationResult:
    if libration_point is None:
        raise ValueError("Lissajous 显式起点需要 libration_point")
    from .rust_generation import generate_rust_family

    target_in = _required_float(parameters, "amplitude_in_km")
    target_out = _required_float(parameters, "amplitude_out_km")
    required = ("amplitude_in_km", "amplitude_out_km", "phase_in", "phase_out")
    missing = [key for key in required if seed.parameters.get(key) is None]
    if missing:
        raise ValueError("Lissajous 显式起点缺少参数：" + "、".join(missing))
    seed_in = float(seed.parameters["amplitude_in_km"])
    seed_out = float(seed.parameters["amplitude_out_km"])
    seed_phase_in = float(seed.parameters["phase_in"])
    seed_phase_out = float(seed.parameters["phase_out"])
    if (
        not math.isfinite(seed_in)
        or not math.isfinite(seed_out)
        or seed_in <= 0.0
        or seed_out <= 0.0
    ):
        raise ValueError("Lissajous 起点的振幅必须为有限正数")
    if not 0.0 <= seed_phase_in <= 1.0 or not 0.0 <= seed_phase_out <= 1.0:
        raise ValueError("Lissajous 起点的相位必须在 [0, 1] 内")

    seed_member = seed.copy()
    seed_member.system = dynamics.system
    seed_member.family_type = "lissajous"
    seed_member.is_periodic = False
    seed_member.parameters = {
        **seed.parameters,
        "libration_point": int(libration_point),
        "amplitude_in_km": seed_in,
        "amplitude_out_km": seed_out,
        "phase_in": seed_phase_in,
        "phase_out": seed_phase_out,
        "sampling_fraction": 1.0,
    }
    members = [seed_member]
    if n_orbits == 1:
        return _result(
            "lissajous",
            libration_point,
            parameters,
            members,
            request_n=n_orbits,
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="已按显式 Lissajous 起点返回 1 条成员",
        )

    degenerate = math.isclose(seed_in, target_in, rel_tol=1e-12, abs_tol=1e-12) and math.isclose(
        seed_out, target_out, rel_tol=1e-12, abs_tol=1e-12
    )
    rejected = 0
    failure: tuple[ConvergenceState, FailureCause, str] | None = None
    rust_metadata: dict[str, Any] = {}
    for index in range(1, n_orbits):
        frac = index / (n_orbits - 1)
        if degenerate:
            scale = 1.0 - frac * (1.0 - 1.0 / n_orbits)
            amp_in = target_in * scale
            amp_out = target_out if libration_point in (4, 5) else target_out * scale
        else:
            amp_in = seed_in + frac * (target_in - seed_in)
            amp_out = (
                seed_out if libration_point in (4, 5) else seed_out + frac * (target_out - seed_out)
            )
        generated = generate_rust_family(
            "lissajous",
            int(libration_point),
            1,
            dynamics,
            amplitude_in_km=amp_in,
            amplitude_out_km=amp_out,
            phase_in=seed_phase_in,
            phase_out=seed_phase_out,
        )
        if generated.family.orbits and not rust_metadata:
            rust_metadata.update(generated.family.metadata)
        if not generated.family.orbits:
            rejected += 1
            if generated.status is not ConvergenceState.CONVERGED and failure is None:
                failure = (generated.status, generated.cause, generated.message)
            continue
        orbit = generated.family.orbits[0]
        orbit.family_type = "lissajous"
        orbit.parameters["libration_point"] = int(libration_point)
        orbit.parameters["sampling_fraction"] = amp_in / target_in if target_in > 0.0 else frac
        members.append(orbit)

    if failure is not None:
        status, cause, message = failure
    elif rejected:
        status = ConvergenceState.INFEASIBLE
        cause = FailureCause.CONSTRAINT_VIOLATION
        message = f"Lissajous 从显式起点采样的 {rejected} 个成员未通过有界性验证"
    else:
        status = ConvergenceState.CONVERGED
        cause = FailureCause.NONE
        message = "Lissajous 族从显式起点线性采样完成"
    if rejected and len(members) > 1:
        message = f"{message}，保留 {len(members)} 条成员"
    result = _result(
        "lissajous",
        libration_point,
        parameters,
        members,
        request_n=n_orbits,
        status=status,
        cause=cause,
        message=message,
    )
    result.family.metadata.update(rust_metadata)
    return result


def _characteristic_length(dynamics: CR3BPDynamics) -> float:
    du = dynamics.system.characteristic_length
    if du is None:
        raise ValueError("CR3BP 系统缺少特征长度")
    return float(du)


def _required_float(parameters: dict[str, Any], key: str) -> float:
    value = parameters.get(key)
    if value is None:
        raise ValueError(f"显式起点延拓缺少参数 {key}")
    return float(value)


def _x0_direction(parameters: dict[str, Any], default: str) -> str:
    direction = str(parameters.get("continuation_direction") or default)
    if direction not in ("increase-x0", "decrease-x0"):
        raise ValueError(
            f"continuation_direction 必须为 increase-x0 或 decrease-x0，当前 {direction!r}"
        )
    return direction


def _window_direction(seed_measure: float, low: float, high: float) -> int:
    if seed_measure < low:
        return 1
    if seed_measure > high:
        return -1
    return 1 if (high - seed_measure) >= (seed_measure - low) else -1


def _seed_desired_sign(seed_measure: float, plan: _SeedPlan) -> int:
    """返回从当前起点朝请求窗口移动所需的度量变化方向。"""
    if plan.low is not None and seed_measure < plan.low - 1e-6:
        return 1
    if plan.high is not None and seed_measure > plan.high + 1e-6:
        return -1
    return plan.desired_sign


def _opposite_direction(direction: str) -> str:
    return "decrease-x0" if direction == "increase-x0" else "increase-x0"


def _in_window(value: float, low: float | None, high: float | None) -> bool:
    return not (
        (low is not None and value < low - 1e-6) or (high is not None and value > high + 1e-6)
    )


def _halo_z0_km(dynamics: CR3BPDynamics, orbit: Orbit) -> float:
    return float(orbit.states[0, 2]) * _characteristic_length(dynamics)


def _z_amp_km(dynamics: CR3BPDynamics, orbit: Orbit) -> float:
    return _z_amplitude_max(dynamics, orbit) * _characteristic_length(dynamics)


def _y_amp_km(dynamics: CR3BPDynamics, orbit: Orbit) -> float:
    return _y_amplitude_max(dynamics, orbit) * _characteristic_length(dynamics)


def _moon_mean_km(dynamics: CR3BPDynamics, orbit: Orbit) -> float:
    minimum, maximum = _moon_distance_minmax(dynamics, orbit)
    return 0.5 * (minimum + maximum) * _characteristic_length(dynamics)


def _perilune_height_km(dynamics: CR3BPDynamics, orbit: Orbit) -> float:
    minimum, _ = _moon_distance_minmax(dynamics, orbit)
    return minimum * _characteristic_length(dynamics) - MOON_RADIUS_KM


def _earth_mean_km(dynamics: CR3BPDynamics, orbit: Orbit) -> float:
    minimum, maximum = _earth_distance_minmax(dynamics, orbit)
    return 0.5 * (minimum + maximum) * _characteristic_length(dynamics)


def _l45_mean_km(dynamics: CR3BPDynamics, orbit: Orbit, point: int) -> float:
    from .orbits.triangular import _l45_distance

    minimum, maximum = _l45_distance(dynamics, orbit, point)
    return 0.5 * (minimum + maximum) * _characteristic_length(dynamics)


def _x0_km(dynamics: CR3BPDynamics, orbit: Orbit) -> float:
    return float(orbit.states[0, 0]) * _characteristic_length(dynamics)
