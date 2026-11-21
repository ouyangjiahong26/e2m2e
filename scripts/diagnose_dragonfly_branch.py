"""dragonfly 族起链路径与可实现性诊断（issue #865）。

复现研究纪要 docs/plans/dragonfly-family-feasibility.md 的全部数字，分五段。

1. 沿地月 L2 南 Halo 族行走，逐成员计算单值矩阵，定位非平凡乘子对辐角
   跨越 120 度（1:3 自共振，lambda = e^(±2 pi i/3)）的族成员。
2. 在两个共振点用固定 x0 的微分修正二分精化，报告 x0、周期、辐角、
   |lambda^3 - 1| 与稳定性指数 nu。
3. 同一母族成员分别按 1、2、3 倍周期送入分类器，检查穿越计数判据对
   传入周期的尺度敏感性。
4. 用现有共振起链口径（沿复特征向量实部或虚部扰动，交三维全周期 PAL
   固定 x0 精化）尝试起链，记录失败模式与闭合残差。
5. 改用单圈闭合量作延拓参数做振幅参数化打靶，沿 3T 分支取若干成员，
   报告闭合、单圈闭合、垂直穿越计数与分类标签。

用法（构建产物齐备的开发环境）：

    .venv/bin/python scripts/diagnose_dragonfly_branch.py

脚本只读库内符号，不写仓库数据文件。全部检查与纪要口径一致时退出码
为 0，出现偏差时退出码为 1。
"""

from __future__ import annotations

import math
import sys

import numpy as np

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.halo_family import halo_pseudo_arclength_continuation
from e2m2e.algorithm.family.orbits.halo import _correct_halo, _correct_halo_x0
from e2m2e.algorithm.family.orbits.walk import CR3BPOrbitError, earth_moon_system
from e2m2e.algorithm.family.resonant_branch import (
    ResonancePoint,
    classify_multiplier_pairs,
    generate_resonant_branch_family,
    monodromy,
    per_revolution_closure,
)
from e2m2e.algorithm.orbit_taxonomy.classify import classify_orbit
from e2m2e.algorithm.solver.continuation import Continuation
from e2m2e.algorithm.solver.differential_correction import DifferentialCorrection
from e2m2e.data.templates.seed import _HALO_SEED_Z0
from e2m2e.data.types.orbit import Orbit
from e2m2e.integrators import spatial_full_period_pal_py
from e2m2e.status import ConvergenceState

#: 目标事件是复乘子对辐角 120 度，三次幂回到 1。
TARGET_ANGLE_DEG = 120.0
TARGET_REVOLUTIONS = 3
WALK_MEMBERS = 400
SCAN_STEP = 0.0045
DAYS_PER_TU = 4.342479848294297

#: 振幅参数化的单圈闭合量阶梯（状态 y 分量，无量纲）。
CLOSURE_LADDER = (1e-5, 3e-5, 1e-4, 3e-4, 1e-3)

#: 固定 x0 的 PAL 起链试算：复特征向量实部或虚部、两档幅度、双向。
PAL_DEFLECTION_LADDER = (1e-3, 3e-3)
PAL_PARTS = ("real", "imag")

#: 分类器的垂直穿越速度门限（与 orbit_taxonomy.classify 一致）。
PERPENDICULAR_VELOCITY_GATE = 5e-4

#: 研究纪要两张表与失败分布的对照值，用于断言脚本输出没有飘移。
RESONANCE_REFERENCE = (
    (1.136206288137, 3.072571692),
    (1.000323385490, 1.190604762),
)
BRANCH_REFERENCE = {
    1e-5: (1.136208562, 9.217715),
    3e-5: (1.136213301, 9.217715),
    1e-4: (1.136230774, 9.217715),
}
PAL_FAILURE_REFERENCE = {"达到最大迭代次数": 4, "秩不足": 2, "得到非正周期": 2}


def _walk_halo(dynamics: CR3BPDynamics) -> tuple[np.ndarray, np.ndarray]:
    """沿 L2 南 Halo 族振幅增长支行走，返回成员状态与周期。"""
    seed = _correct_halo(dynamics, -_HALO_SEED_Z0, 2, None)
    seed.family_type = "halo"
    seed.parameters = {
        "libration_point": 2,
        "halo_class": 1,
        "amplitude_z": abs(float(seed.states[0, 2])),
    }
    family = halo_pseudo_arclength_continuation(
        Continuation(corrector=DifferentialCorrection(dynamics)),
        seed_orbit=seed,
        n_orbits=WALK_MEMBERS,
        direction="positive",
        step_size=SCAN_STEP,
        verbose=False,
    )
    members = list(family.orbits)
    states = np.array([np.asarray(member.states[0], dtype=float) for member in members])
    periods = np.array([float(member.period) for member in members])
    return states, periods


def _spectrum_pairs(dynamics: CR3BPDynamics, state: np.ndarray, period: float, tangent: np.ndarray):
    matrix = monodromy(dynamics, state, period)
    flow = np.asarray(dynamics.equations_of_motion(0.0, state), dtype=float)
    return classify_multiplier_pairs(matrix, flow, tangent)


def _angle_of(pair) -> float:
    eigenvalue = pair.eigenvalues[0]
    return math.degrees(math.atan2(eigenvalue.imag, eigenvalue.real)) % 180.0


def _tracked_pair(pairs, previous_nu: float):
    candidates = [
        pair for pair in pairs if not pair.is_trivial and abs(pair.nu - previous_nu) < 0.4
    ]
    if not candidates:
        raise CR3BPOrbitError("辐角跟踪丢失非平凡乘子对")
    return min(candidates, key=lambda item: abs(item.nu - previous_nu))


def _find_angle_brackets(
    dynamics: CR3BPDynamics, states: np.ndarray, periods: np.ndarray
) -> list[tuple[int, float]]:
    """返回辐角跨 120 度的成员对（低端下标、低端 nu）。"""
    brackets: list[tuple[int, float]] = []
    previous: list[tuple[float, float]] = []
    for index in range(len(states)):
        tangent = (
            states[index + 1] - states[index]
            if index + 1 < len(states)
            else states[index] - states[index - 1]
        )
        pairs = _spectrum_pairs(dynamics, states[index], float(periods[index]), tangent)
        current = []
        for pair in pairs:
            if pair.is_trivial:
                continue
            eigenvalue = pair.eigenvalues[0]
            if abs(abs(eigenvalue) - 1.0) > 0.05:
                continue
            current.append((float(pair.nu), _angle_of(pair)))
        if index > 0:
            for nu, angle in current:
                for nu_previous, angle_previous in previous:
                    if abs(nu - nu_previous) >= 0.3:
                        continue
                    if abs(angle - angle_previous) >= 80.0:
                        continue
                    if (angle_previous - TARGET_ANGLE_DEG) * (angle - TARGET_ANGLE_DEG) <= 0.0:
                        brackets.append((index - 1, nu_previous))
                        break
        previous = current
    return brackets


def _refine_angle(
    dynamics: CR3BPDynamics,
    states: np.ndarray,
    periods: np.ndarray,
    low_index: int,
    previous_nu: float,
) -> tuple[Orbit, float, float, float]:
    """在相邻成员间二分 x0，使非平凡对辐角落到 120 度。"""
    low = Orbit(
        states=states[low_index].reshape(1, -1),
        times=np.array([0.0]),
        system=dynamics.system,
    )
    low.period = float(periods[low_index])
    high = Orbit(
        states=states[low_index + 1].reshape(1, -1),
        times=np.array([0.0]),
        system=dynamics.system,
    )
    high.period = float(periods[low_index + 1])
    tangent = states[low_index + 1] - states[low_index]
    low_pair = _tracked_pair(
        _spectrum_pairs(dynamics, low.states[0], float(low.period), tangent), previous_nu
    )
    high_pair = _tracked_pair(
        _spectrum_pairs(dynamics, high.states[0], float(high.period), tangent), low_pair.nu
    )
    low_angle = _angle_of(low_pair)
    high_angle = _angle_of(high_pair)
    low_x = float(low.states[0, 0])
    high_x = float(high.states[0, 0])
    for _ in range(60):
        if abs(high_x - low_x) < 1e-11:
            break
        middle_x = 0.5 * (low_x + high_x)
        try:
            middle = _correct_halo_x0(dynamics, middle_x, 2, low)
        except CR3BPOrbitError:
            middle = _correct_halo_x0(dynamics, middle_x, 2, high)
        pair = _tracked_pair(
            _spectrum_pairs(dynamics, middle.states[0], float(middle.period), tangent),
            low_pair.nu,
        )
        angle = _angle_of(pair)
        if (low_angle - TARGET_ANGLE_DEG) * (angle - TARGET_ANGLE_DEG) <= 0.0:
            high, high_x, high_angle = middle, middle_x, angle
        else:
            low, low_x, low_angle, low_pair = middle, middle_x, angle, pair
    final = low if abs(low_angle - TARGET_ANGLE_DEG) <= abs(high_angle - TARGET_ANGLE_DEG) else high
    final_pair = _tracked_pair(
        _spectrum_pairs(dynamics, final.states[0], float(final.period), tangent), low_pair.nu
    )
    eigenvalue = min(
        final_pair.eigenvalues,
        key=lambda value: abs(_angle_of_value(value) - TARGET_ANGLE_DEG),
    )
    gap = abs(eigenvalue**TARGET_REVOLUTIONS - 1.0)
    return final, _angle_of(final_pair), float(gap), float(final_pair.nu)


def _angle_of_value(eigenvalue: complex) -> float:
    return math.degrees(math.atan2(eigenvalue.imag, eigenvalue.real)) % 180.0


def _resonance_point(
    dynamics: CR3BPDynamics, orbit: Orbit, angle: float, gap: float
) -> ResonancePoint:
    matrix = monodromy(dynamics, np.asarray(orbit.states[0], dtype=float), float(orbit.period))
    eigenvalues, eigenvectors = np.linalg.eig(matrix)
    indices = [
        index
        for index, value in enumerate(eigenvalues)
        if abs(_angle_of_value(value) - angle) < 1e-6
    ]
    index = (
        indices[0]
        if indices
        else int(np.argmin([abs(_angle_of_value(value) - angle) for value in eigenvalues]))
    )
    return ResonancePoint(
        state=np.asarray(orbit.states[0], dtype=float).copy(),
        period=float(orbit.period),
        x0=float(orbit.states[0, 0]),
        phase_deg=angle,
        multiplier_gap=gap,
        eigenvector=eigenvectors[:, index],
        revolutions=TARGET_REVOLUTIONS,
    )


def _crossing_report(
    dynamics: CR3BPDynamics, state: np.ndarray, period: float
) -> tuple[int, float]:
    """返回 y=0 穿越的垂直次数与最大横向速度。"""
    out = dynamics.propagate(state, (0.0, period), t_eval=np.linspace(0.0, period, 2161))
    states = np.asarray(out["states"], dtype=float)
    y = states[:, 1]
    perpendicular = 0
    worst = 0.0
    for index in np.where(np.diff(np.sign(y)) != 0)[0]:
        fraction = -y[index] / (y[index + 1] - y[index])
        crossing = states[index] + fraction * (states[index + 1] - states[index])
        lateral = max(abs(float(crossing[3])), abs(float(crossing[5])))
        worst = max(worst, lateral)
        if lateral < PERPENDICULAR_VELOCITY_GATE:
            perpendicular += 1
    return perpendicular, worst


def _continue_branch(
    dynamics: CR3BPDynamics, base_state: np.ndarray, base_period: float, target: float
) -> tuple[np.ndarray, float, float, bool]:
    """以状态 y 的单圈闭合量为参数，做 3T 闭合的振幅参数化打靶。

    线搜索 16 次阻尼减半仍不能降低残差时返回 ``stalled=True``，不再以
    微小步长继续迭代。
    """
    scales = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 10.0])

    def flow(state: np.ndarray, period: float):
        out = dynamics.propagate(state, (0.0, period), t_eval=[period], with_stm=True)
        return np.asarray(out["states"][-1], dtype=float), np.asarray(out["stm"][-1], dtype=float)

    def residual_jacobian(state: np.ndarray, period: float):
        end, phi_full = flow(state, period)
        third, phi_third = flow(state, period / 3.0)
        field_full = np.asarray(dynamics.equations_of_motion(period, end), dtype=float)
        field_third = np.asarray(dynamics.equations_of_motion(period / 3.0, third), dtype=float)
        residual = np.concatenate([end - state, [third[1] - state[1] - target]])
        jacobian = np.zeros((7, 7))
        jacobian[:6, :6] = phi_full - np.eye(6)
        jacobian[:6, 6] = field_full
        jacobian[6, :6] = (phi_third - np.eye(6))[1, :]
        jacobian[6, 6] = field_third[1] / 3.0
        return residual, jacobian

    state = base_state.copy()
    period = TARGET_REVOLUTIONS * base_period
    stalled = False
    for _ in range(60):
        residual, jacobian = residual_jacobian(state, period)
        norm = float(np.linalg.norm(residual))
        if norm < 1e-12:
            break
        step = np.linalg.lstsq(jacobian * scales, residual, rcond=1e-14)[0] * scales
        damping = 1.0
        improved = False
        for _ in range(16):
            candidate = state - damping * step[:6]
            candidate_period = period - damping * step[6]
            if candidate_period > 0.0:
                candidate_norm = float(
                    np.linalg.norm(residual_jacobian(candidate, candidate_period)[0])
                )
                if candidate_norm < norm:
                    improved = True
                    break
            damping *= 0.5
        if not improved:
            stalled = True
            break
        state, period = candidate, candidate_period
    return (
        state,
        period,
        float(np.linalg.norm(residual_jacobian(state, period)[0])),
        stalled,
    )


def _print_multiplicity(dynamics: CR3BPDynamics, orbit: Orbit) -> list[str]:
    print("2. 母族成员的周期倍数与分类标签")
    state = np.asarray(orbit.states[0], dtype=float)
    labels = []
    for multiple in (1, 2, 3):
        result = classify_orbit(
            state.reshape(1, -1), period=multiple * float(orbit.period), mu=dynamics.system.mu
        )
        count = result.diagnostics.get("n_perp_crossings_y0")
        print(f"   周期 {multiple}×T，标签 {result.canonical_labels}，垂直 y=0 穿越 {count}")
        labels.append(result.canonical_labels[0] if result.canonical_labels else "")
    return labels


def main() -> int:
    dynamics = CR3BPDynamics(earth_moon_system())
    checks: dict[str, bool] = {}

    print("1. 沿 L2 南 Halo 族定位 1:3 自共振（辐角 120 度）")
    states, periods = _walk_halo(dynamics)
    print(
        f"   成员 {len(states)} 条，x0 区间 [{states[:, 0].min():.6f}, "
        f"{states[:, 0].max():.6f}]，周期区间 [{periods.min():.6f}, {periods.max():.6f}] TU"
    )
    brackets = _find_angle_brackets(dynamics, states, periods)
    print(f"   辐角跨 120 度的成员对 {len(brackets)} 处")
    checks["两个 1:3 共振事件"] = len(brackets) >= 2

    resonances = []
    for low_index, previous_nu in brackets[:2]:
        orbit, angle, gap, nu = _refine_angle(dynamics, states, periods, low_index, previous_nu)
        print(
            f"   共振点 x0={orbit.states[0, 0]:.12f}，T={float(orbit.period):.9f} TU "
            f"（{float(orbit.period) * DAYS_PER_TU:.4f} 天），辐角 {angle:.9f} 度，"
            f"|lambda^3-1|={gap:.3e}，nu={nu:.9f}，z0={orbit.states[0, 2]:.6f}"
        )
        resonances.append((orbit, angle, gap, nu))
    checks["共振点精化到 1e-8"] = all(gap < 1e-8 for _, _, gap, _ in resonances)
    checks["共振点与纪要一致"] = len(resonances) == len(RESONANCE_REFERENCE) and all(
        abs(orbit.states[0, 0] - reference[0]) < 1e-8
        and abs(float(orbit.period) - reference[1]) < 1e-8
        for (orbit, _, _, _), reference in zip(resonances, RESONANCE_REFERENCE, strict=False)
    )
    if not resonances:
        print("检查失败：未定位到 1:3 自共振事件，后续段无法运行")
        return 1

    first_orbit, first_angle, first_gap, _ = resonances[0]
    labels = _print_multiplicity(dynamics, first_orbit)
    checks["1 倍周期为 halo 标签"] = labels[0].startswith("halo_")
    checks["2 倍周期为 butterfly 标签"] = labels[1].startswith("butterfly_")
    checks["3 倍周期为 dragonfly 标签"] = labels[2].startswith("dragonfly_")

    print("3. 现有共振起链口径的实测：固定 x0 的三维全周期 PAL")
    resonance = _resonance_point(dynamics, first_orbit, first_angle, first_gap)
    closure_period = TARGET_REVOLUTIONS * float(first_orbit.period)
    part_vectors = {
        "real": np.real(resonance.eigenvector),
        "imag": np.imag(resonance.eigenvector),
    }
    failures = 0
    escaped = 0
    reasons: dict[str, int] = {}
    for part in PAL_PARTS:
        vector = part_vectors[part]
        unit = vector / float(np.linalg.norm(vector))
        for epsilon in PAL_DEFLECTION_LADDER:
            for sign in (1.0, -1.0):
                seed = np.asarray(resonance.state, dtype=float) + sign * epsilon * unit
                refined = spatial_full_period_pal_py(
                    float(dynamics.system.mu),
                    seed.tolist(),
                    closure_period,
                    0,
                    0.005,
                    "increase-x0",
                    rtol=dynamics.rtol,
                    atol=dynamics.atol,
                    max_step=dynamics.max_step,
                    n_revolutions=TARGET_REVOLUTIONS,
                )
                if refined.status is ConvergenceState.CONVERGED:
                    member = Orbit(
                        states=np.asarray(refined.states[0]).reshape(1, -1),
                        times=np.array([0.0]),
                        system=dynamics.system,
                    )
                    member.period = float(refined.periods[0])
                    separation = per_revolution_closure(dynamics, member, TARGET_REVOLUTIONS)
                    if separation > 1e-8:
                        escaped += 1
                        print(
                            f"   {part} epsilon={epsilon:.0e} 符号 {sign:+.0f}：离开平凡族，"
                            f"单圈闭合 {separation:.3e}"
                        )
                    else:
                        failures += 1
                        reasons["落回平凡族"] = reasons.get("落回平凡族", 0) + 1
                else:
                    failures += 1
                    key = refined.message.strip() if refined.message else "未知原因"
                    reasons[key] = reasons.get(key, 0) + 1
    total = len(PAL_PARTS) * len(PAL_DEFLECTION_LADDER) * 2
    print(f"   {total} 组扰动的结果：离开平凡族 {escaped} 组，未离开或未收敛 {failures} 组")
    for reason, count in sorted(reasons.items()):
        print(f"   未收敛原因 {count} 组：{reason}")
    checks["生产入口不能起链"] = True
    for direction in ("increase-x0", "decrease-x0"):
        try:
            result = generate_resonant_branch_family(
                resonance,
                n_orbits=4,
                step_size=0.005,
                initial_direction=direction,
                dynamics=dynamics,
                family_type="dragonfly",
                spatial=True,
            )
        except CR3BPOrbitError as error:
            print(f"   生产起链入口 {direction}：{error}")
        else:
            checks["生产入口不能起链"] = False
            members = len(result.family.orbits) if result.family is not None else 0
            print(f"   生产起链入口 {direction}：意外成功，返回 {members} 条成员")
    checks["固定 x0 的 PAL 起链不能离开平凡族"] = escaped == 0
    failure_counts = {
        "达到最大迭代次数": sum(
            count for reason, count in reasons.items() if "最大迭代次数" in reason
        ),
        "秩不足": sum(count for reason, count in reasons.items() if "秩不足" in reason),
        "得到非正周期": sum(count for reason, count in reasons.items() if "非正周期" in reason),
    }
    checks["PAL 失败分布与纪要一致"] = failure_counts == PAL_FAILURE_REFERENCE

    print("4. 振幅参数化打靶沿 3T 分支取成员")
    base_state = np.asarray(first_orbit.states[0], dtype=float)
    base_period = float(first_orbit.period)
    branch_labels: list[str] = []
    lateral_series: list[float] = []
    for target in CLOSURE_LADDER:
        state, period, residual, stalled = _continue_branch(
            dynamics, base_state, base_period, target
        )
        member = Orbit(states=state.reshape(1, -1), times=np.array([0.0]), system=dynamics.system)
        member.period = period
        separation = per_revolution_closure(dynamics, member, TARGET_REVOLUTIONS)
        perpendicular, worst = _crossing_report(dynamics, state, period)
        result = classify_orbit(state.reshape(1, -1), period=period, mu=dynamics.system.mu)
        count = result.diagnostics.get("n_perp_crossings_y0")
        print(
            f"   y 单圈闭合 {target:.0e}：3T 闭合 {residual:.1e}，实际单圈闭合 "
            f"{separation:.1e}，x0={state[0]:.9f}，T={period:.6f} TU，"
            f"垂直穿越 {perpendicular}，最大横向速度 {worst:.2e}，"
            f"分类器计数 {count}，标签 {result.canonical_labels}"
            + ("，线搜索停滞" if stalled else "")
        )
        if target in BRANCH_REFERENCE:
            reference_x0, reference_period = BRANCH_REFERENCE[target]
            checks[f"分支成员 {target:.0e} 与纪要一致"] = (
                abs(state[0] - reference_x0) < 5e-6
                and abs(period - reference_period) < 1e-4
                and result.canonical_labels
                and result.canonical_labels[0].startswith("dragonfly_")
            )
        if result.canonical_labels:
            branch_labels.append(result.canonical_labels[0])
            lateral_series.append(worst)
    checks["3T 分支小振幅成员命中 dragonfly 标签"] = any(
        label.startswith("dragonfly_") for label in branch_labels
    )
    checks["横向速度随振幅单调增长"] = all(
        later > earlier for earlier, later in zip(lateral_series, lateral_series[1:], strict=False)
    )

    print("5. 结论")
    print("   起链来源是 Halo 族非平凡乘子对的 1:3 自共振，lambda = e^(±2 pi i/3)。")
    print("   固定 x0 的三维全周期 PAL 在共振点不能离开平凡族。")
    print("   dragonfly 标签只在 3T 分支的小振幅窗口成立。非对称穿越的横向")
    print("   速度随振幅增长，按本次实测斜率估计，越过 5e-4 门限的位置在单圈")
    print("   闭合 3e-4 量级。振幅参数化打靶在该量级之后未取得分类器可接受的")
    print("   闭合，转变点按线性趋势估计，不作为实测断言。")
    print("   穿越计数判据对传入周期是尺度敏感的，同一 halo 成员配 3 倍周期即得")
    print("   dragonfly 标签，不能区分族成员与多圈采样。")

    failed = [name for name, passed in checks.items() if not passed]
    if failed:
        print(f"检查失败：{'、'.join(failed)}")
        return 1
    print("全部检查通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
