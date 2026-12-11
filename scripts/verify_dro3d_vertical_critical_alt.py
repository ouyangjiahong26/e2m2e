#!/usr/bin/env python
"""三维 DRO 前提的第二套参数化复核（#847）。

用法（诊断脚本约定：直接用虚拟环境解释器，不要用 ``uv run``）：

    .venv/bin/python scripts/verify_dro3d_vertical_critical_alt.py

本脚本不复用 #689 的扫描方式，用另一套参数化独立复核同一前提：平面 DRO 族上
不存在面外线性临界点，因而没有可生长的三维周期分岔支。三处参数化与首扫不同：

1. 质量参数取 DE440 的 mu 与 0.01215 各扫一遍。0.01215 是 #847 任务要求给出的
   四位有效数字取值，等价于 DE421/DE440 地月质量比 0.012150585…/0.012150584…
   的四位有效数字截断。首扫只用 DE421 的 mu，结论不得直接外推到其他质量比。
2. 延拓变量取近月点 x，即一个周期内距月心最近点的旋转系 x 坐标（DU），用库内
   ``_walk_family`` 按测得值命中目标。首扫以修正器的固定 x0 为延拓变量，
   近月点 x 由轨道几何测得而不是直接取修正参数。
3. 判据只取单值矩阵的面外特征值模，按 ``max|lambda| - 1`` 是否离开零判定，不用
   z-vz 块半迹。辛结构使稳定侧的特征值严格落在单位圆上，模恒为 1 到积分噪声，
   所以临界点表现为 ``max|lambda| - 1`` 由零跳离，判据按离开零的起始点（onset）
   定位并在延拓变量上二分精化，与半迹过 +1 是同一事件，lambda = +1 处模仍为 1，
   越过后面外对变为实对，模大于 1。跳支识别用特征值派生的 nu = lambda + 1/lambda 的
   相邻位移，nu 不参与判据。

逐成员记录面外特征值、模间隙 ``max|lambda| - 1``、到最近实合并点 ±1 的特征值平面
距离（发生临界时该距离归零）、振幅与周期。输出穿越计数、最近临界距离与两端
趋势。面外对与面内块、平凡对的解耦逐成员核对，跨块耦合或特征值不匹配时记失败
点，不计入结论。

存在穿越时以退出码 0 结束并打印各穿越点，按 #847 的约定另开实现 issue。两侧都未
发现穿越时以退出码 1 结束，把输出追加进 ``.out-of-scope/three-dimensional-dro.md``
作为第二条独立证据。结论按停止位置分三种情形：两侧都走到近月点 x 的物理边界且无跳支
区间时写物理阻塞，延拓在物理边界前停止（成员预算耗尽或步长退到下限）且无跳支
区间时只写已覆盖范围内无穿越，存在跳支区间时结论不可得出。延拓停止原因与修正
重试逐侧打印。
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

from e2m2e.algorithm.dynamics import CR3BPDynamics, CR3BPSystem
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import _moon_distance_minmax, _walk_family
from e2m2e.data.constants import Datum
from e2m2e.data.templates.seed import _DRO_SEED_X0, CHAR_PERIOD_SEC
from e2m2e.data.types.orbit import Orbit

#: 复核覆盖的质量参数：名称取输出标签。DE440 取 `constants.toml` 的值，0.01215
#: 取 #847 任务要求给出的四位有效数字取值，即 DE421/DE440 地月质量比的四位有效
#: 数字截断。
_MU_CASES: tuple[tuple[str, float, str], ...] = (
    ("DE440", float(Datum.DE440.mu), "DE440 地月"),
    ("MU_01215", 0.01215, "四位有效数字取值（DE421/DE440 地月质量比的截断）"),
)

#: 面外特征值模离开 1 的判定阈值。稳定侧面外对落在单位圆上，辛结构保证模严格
#: 为 1，实测偏差在积分噪声量级（1e-15），阈值取 1e-8 留出余量。
_MODULUS_TOL = 1e-8

#: 面外块与面内块的跨块耦合阈值。平面轨道的两块精确解耦，超过该值说明成员
#: 已不是平面轨道或积分失败。
_COUPLING_TOL = 1e-8

#: 面外块特征值与全谱特征值的匹配阈值。
_EIGENVALUE_MATCH_TOL = 1e-6

#: 按近月点 x 命中目标的容差（DU，约 0.4 km）。族成员在延拓变量上的间距约
#: 0.005 DU，该容差远小于间距。
_TARGET_TOL = 1e-6

#: 延拓步长下限，与包内族行走 ``_walk_family`` 的退半步下限一致。
_MIN_WALK_STEP = 1e-4

#: 相邻成员稳定性指数 nu = lambda + 1/lambda 位移的跳支判据，按
#: |Delta nu| > threshold·max(1, |nu|) 记跳支。与共享扫描器
#: ``stability._JUMP_THRESHOLD`` 的判据相同。判据本身用特征值模，nu 只用于跳支识别。
_JUMP_THRESHOLD = 0.3

#: 临界点二分精化的延拓变量区间宽与迭代上限。
_REFINE_TOL = 1e-6
_MAX_REFINE_ITER = 40

#: 两端趋势取该数量的尾段成员比较单调性。
_TREND_WINDOW = 5

#: 无量纲时间到天的换算，与 ``data/templates/seed.py`` 的特征时间同源。
_DAYS_PER_TIME_UNIT = CHAR_PERIOD_SEC / (2.0 * np.pi * 86400.0)


def _period(orbit: Orbit) -> float:
    """周期（周期轨道必有 period，运行时检查）。"""
    assert orbit.period is not None
    return float(orbit.period)


def _char_length(dynamics: CR3BPDynamics) -> float:
    """特征长度（DU 转 km，系统必有缩放）。"""
    length = dynamics.system.characteristic_length
    assert length is not None
    return float(length)


def _moon_amplitude_km(dynamics: CR3BPDynamics, orbit: Orbit) -> float:
    """一个周期内距月心距离 min/max 均值（km），与 ``design_dro`` 同定义。"""
    minimum, maximum = _moon_distance_minmax(dynamics, orbit)
    return 0.5 * (minimum + maximum) * _char_length(dynamics)


def _perilune(dynamics: CR3BPDynamics, orbit: Orbit) -> tuple[float, float]:
    """一个周期内距月心最近点的旋转系 x 坐标与月心距（均为 DU）。

    最近点从修正器返回的整周期轨迹上取，近月点 x 为该点的 x 坐标，不受修正器
    固定参数的影响。近月点恰在 x 轴上时该值等于 x 轴穿越点，本脚本不假定这一点。
    """
    states = np.asarray(orbit.states, dtype=float)
    x_moon = 1.0 - dynamics.system.mu
    distance = np.hypot(states[:, 0] - x_moon, states[:, 1])
    index = int(np.argmin(distance))
    return float(states[index, 0]), float(distance[index])


def _perilune_x(dynamics: CR3BPDynamics, orbit: Orbit) -> float:
    """延拓变量：近月点 x（DU）。"""
    return _perilune(dynamics, orbit)[0]


def _corrector(dynamics: CR3BPDynamics) -> Callable[[float, Orbit | None], Orbit]:
    """把 ``_correct_dro`` 包装成 ``_walk_family`` 需要的 ``(参数, 初猜)`` 形状。"""

    def correct_at(x0: float, guess: Orbit | None) -> Orbit:
        return _correct_dro(dynamics, x0, guess)

    return correct_at


def _monodromy(dynamics: CR3BPDynamics, orbit: Orbit) -> np.ndarray:
    """成员的单圈单值矩阵。"""
    return np.asarray(
        dynamics.compute_state_transition_matrix(orbit.states[0], _period(orbit)), dtype=float
    )


def _vertical_eigenvalues(monodromy: np.ndarray) -> tuple[np.ndarray, float, float]:
    """面外 z-vz 块特征值、跨块耦合与全谱匹配偏差。

    平面轨道的单值矩阵按面内（x, y, vx, vy）与面外（z, vz）两块精确解耦，
    面外块的两个特征值就是单值矩阵的面外特征值。这里在同一函数里核对解耦与
    匹配，任一不满足由调用方记为失败点。
    """
    matrix = np.asarray(monodromy, dtype=float)
    normal = [2, 5]
    planar = [0, 1, 3, 4]
    coupling = max(
        float(np.max(np.abs(matrix[np.ix_(normal, planar)]))),
        float(np.max(np.abs(matrix[np.ix_(planar, normal)]))),
    )
    block = matrix[np.ix_(normal, normal)]
    values = np.linalg.eigvals(block)
    full = np.linalg.eigvals(matrix)
    mismatch = max(float(min(abs(value - other) for other in full)) for value in values)
    return values, coupling, mismatch


def _modulus_gap(values: np.ndarray) -> float:
    """判据值 max|lambda| - 1，稳定侧为零，越过临界后为正。"""
    return float(np.max(np.abs(values)) - 1.0)


def _stability_indices(values: tuple[complex, complex]) -> tuple[complex, complex]:
    """特征值派生的稳定性指数 nu = lambda + 1/lambda，只用于跳支跟踪，不参与判据。"""
    return (
        values[0] + 1.0 / values[0],
        values[1] + 1.0 / values[1],
    )


def _merge_distance(values: np.ndarray) -> float:
    """面外特征值到最近实合并点 ±1 的特征值平面距离，临界处归零。"""
    return min(float(min(abs(value - 1.0), abs(value + 1.0))) for value in values)


def _merge_point(values: Sequence[complex]) -> float:
    """最近实合并点的符号（+1 或 -1），由最靠近它的特征值决定。"""
    candidates = [abs(value - 1.0) for value in values] + [abs(value + 1.0) for value in values]
    return 1.0 if int(np.argmin(candidates)) < len(values) else -1.0


@dataclass(frozen=True)
class _Member:
    """一个族成员及其面外谱量。"""

    perilune_x: float
    x0: float
    amplitude_km: float
    orbit: Orbit
    eigenvalues: tuple[complex, complex]
    stability_indices: tuple[complex, complex]
    gap: float
    merge_distance: float

    @property
    def unstable(self) -> bool:
        return self.gap > _MODULUS_TOL


class _SideResult(NamedTuple):
    """单方向延拓结果：成员序列、停止原因、修正重试与是否走到物理边界。"""

    label: str
    members: list[_Member]
    stop_reason: str
    retries: list[tuple[float, str]]
    reached_edge: bool


def _member(dynamics: CR3BPDynamics, orbit: Orbit) -> _Member:
    """由轨道算出成员记录，谱结构不合规时抛 ``ValueError``。"""
    values, coupling, mismatch = _vertical_eigenvalues(_monodromy(dynamics, orbit))
    if coupling > _COUPLING_TOL:
        raise ValueError(f"面内与面外块未解耦（跨块耦合 {coupling:.3e}）")
    if mismatch > _EIGENVALUE_MATCH_TOL:
        raise ValueError(f"面外块特征值与全谱不匹配（偏差 {mismatch:.3e}）")
    order = np.argsort(np.imag(values))
    ordered: tuple[complex, complex] = (
        complex(values[order[0]]),
        complex(values[order[1]]),
    )
    perilune_x = _perilune_x(dynamics, orbit)
    return _Member(
        perilune_x=perilune_x,
        x0=float(orbit.states[0, 0]),
        amplitude_km=_moon_amplitude_km(dynamics, orbit),
        orbit=orbit,
        eigenvalues=ordered,
        stability_indices=_stability_indices(ordered),
        gap=_modulus_gap(values),
        merge_distance=_merge_distance(values),
    )


def _walk_side(
    dynamics: CR3BPDynamics,
    seed_orbit: Orbit,
    step: float,
    count: int,
    label: str,
) -> _SideResult:
    """按近月点 x 自种子单方向延拓，返回成员与停止原因。

    每一步交给 ``_walk_family``：在修正器的 x0 上试探并按测得的近月点 x 命中
    目标。修正失败时把步长减半重试（下限 ``_MIN_WALK_STEP``），越出近月点 x
    的物理范围（0 到月心 x）即停止。
    """
    x_moon = 1.0 - dynamics.system.mu
    seed = _member(dynamics, seed_orbit)
    members = [seed]
    retries: list[tuple[float, str]] = []
    orbit = seed_orbit
    target = seed.perilune_x
    step = abs(step) * (1.0 if step >= 0.0 else -1.0)
    correct_at = _corrector(dynamics)

    def measure(candidate: Orbit) -> float:
        return _perilune_x(dynamics, candidate)

    while len(members) < count:
        next_target = target + step
        if not 0.0 < next_target < x_moon:
            return _SideResult(
                label,
                members,
                f"近月点 x={next_target:.6f} 越出物理范围（0 < x < {x_moon:.6f}），"
                f"止于 x={target:.6f}（{len(members)} 条成员）",
                retries,
                True,
            )
        try:
            new_orbit = _walk_family(
                correct_at=correct_at,
                measure=measure,
                target=next_target,
                p_seed=float(orbit.states[0, 0]),
                dp_init=next_target - target,
                max_step=abs(step) * 2.0,
                tol=_TARGET_TOL,
                seed_orbit=orbit,
            )
            member = _member(dynamics, new_orbit)
        except Exception as exc:  # noqa: BLE001 - 诊断脚本：失败即退半步重试
            retries.append((next_target, f"{type(exc).__name__}: {exc}"))
            step *= 0.5
            if abs(step) < _MIN_WALK_STEP:
                return _SideResult(
                    label,
                    members,
                    f"在近月点 x={next_target:.6f} 修正失败（{type(exc).__name__}: {exc}），"
                    f"步长已退到下限 {_MIN_WALK_STEP:.1e} 以下，"
                    f"止于 x={target:.6f}（{len(members)} 条成员）",
                    retries,
                    False,
                )
            continue
        members.append(member)
        orbit = new_orbit
        target = member.perilune_x
    return _SideResult(label, members, f"成员预算耗尽（{len(members)} 条）", retries, False)


def _jump_intervals(members: list[_Member]) -> list[tuple[float, float, float]]:
    """相邻成员稳定性指数位移超阈的区间，返回 (x_lo, x_hi, 位移)。"""
    jumps: list[tuple[float, float, float]] = []
    for lower, upper in zip(members[:-1], members[1:], strict=True):
        if _is_jump(lower, upper):
            jumps.append((lower.perilune_x, upper.perilune_x, _displacement(lower, upper)))
    return jumps


def _crossings(members: list[_Member]) -> list[tuple[int, int]]:
    """相邻成员稳定标记变化的区间下标对，跳支区间由调用方剔除。"""
    jumps = {
        (index, index + 1)
        for index, (lower, upper) in enumerate(zip(members[:-1], members[1:], strict=True))
        if _is_jump(lower, upper)
    }
    return [
        (index, index + 1)
        for index, (lower, upper) in enumerate(zip(members[:-1], members[1:], strict=True))
        if (index, index + 1) not in jumps and lower.unstable != upper.unstable
    ]


def _displacement(lower: _Member, upper: _Member) -> float:
    """相邻成员稳定性指数的最大位移。"""
    return max(
        abs(first - second)
        for first, second in zip(lower.stability_indices, upper.stability_indices, strict=True)
    )


def _is_jump(lower: _Member, upper: _Member) -> bool:
    scale = max(
        1.0,
        abs(lower.stability_indices[0]),
        abs(lower.stability_indices[1]),
    )
    return _displacement(lower, upper) > _JUMP_THRESHOLD * scale


def _refine_crossing(
    dynamics: CR3BPDynamics,
    stable: _Member,
    unstable: _Member,
) -> tuple[_Member, float, bool]:
    """在近月点 x 上二分临界点，返回 (不稳定侧成员, 区间宽, 是否达标)。

    稳定侧 ``max|lambda| - 1`` 恒为零，二分只保留判定变化的分点。区间宽已到
    ``_REFINE_TOL`` 时接受当前不稳定侧成员。
    """
    low, high = stable.perilune_x, unstable.perilune_x
    best = unstable
    orbit = stable.orbit
    for _ in range(_MAX_REFINE_ITER):
        if abs(high - low) <= _REFINE_TOL:
            return best, abs(high - low), True
        middle = 0.5 * (low + high)
        seed_x0 = float(orbit.states[0, 0])
        candidate_orbit = _walk_family(
            correct_at=_corrector(dynamics),
            measure=lambda candidate: _perilune_x(dynamics, candidate),
            target=middle,
            p_seed=seed_x0,
            dp_init=middle - seed_x0,
            max_step=max(abs(high - low), abs(middle - seed_x0)),
            tol=_TARGET_TOL,
            seed_orbit=orbit,
        )
        candidate = _member(dynamics, candidate_orbit)
        orbit = candidate_orbit
        if candidate.unstable:
            best = candidate
            high = candidate.perilune_x
        else:
            low = candidate.perilune_x
    return best, abs(high - low), abs(high - low) <= _REFINE_TOL


def _format_eigenvalues(values: tuple[complex, ...]) -> str:
    return " ".join(f"{value.real:+.9f}{value.imag:+.9f}i" for value in values)


def _trend(members: list[_Member]) -> str:
    """族端点尾段成员的合并距离序列与单调性说明。"""
    window = members[-_TREND_WINDOW:]
    distances = [member.merge_distance for member in window]
    if len(distances) > 1:
        steps = list(np.diff(distances))
        if all(step < 0.0 for step in steps):
            shape = "单调减小"
        elif all(step > 0.0 for step in steps):
            shape = "单调增大"
        else:
            shape = "非单调"
    else:
        shape = "成员不足"
    return "、".join(f"{value:.6e}" for value in distances) + f"（{shape}）"


def _report_side(side: _SideResult) -> None:
    members = side.members
    amplitudes = [member.amplitude_km for member in members]
    perilunes = [member.perilune_x for member in members]
    gaps = [member.gap for member in members]
    distances = [member.merge_distance for member in members]
    nearest = min(range(len(members)), key=lambda index: distances[index])
    first, last = members[0], members[-1]
    print(
        f"# {side.label}：{len(members)} 条成员，近月点 x 由 {perilunes[0]:.6f} 到 "
        f"{perilunes[-1]:.6f} DU，振幅由 {amplitudes[0]:.1f} 到 {amplitudes[-1]:.1f} km，"
        f"停止原因：{side.stop_reason}"
    )
    print(
        f"#   起点 lambda = {_format_eigenvalues(first.eigenvalues)}，max|lambda| - 1 = "
        f"{first.gap:+.3e}，合并距离 {first.merge_distance:.6e}"
    )
    print(
        f"#   终点 lambda = {_format_eigenvalues(last.eigenvalues)}，max|lambda| - 1 = "
        f"{last.gap:+.3e}，合并距离 {last.merge_distance:.6e}"
    )
    print(
        f"#   max|lambda| - 1 最大值 {max(gaps):+.3e}，正值成员 "
        f"{sum(1 for gap in gaps if gap > _MODULUS_TOL)} 条"
    )
    print(
        f"#   最近临界距离 {distances[nearest]:.6e}（近月点 x={members[nearest].perilune_x:.6f}、"
        f"振幅 {members[nearest].amplitude_km:.1f} km、lambda = "
        f"{_format_eigenvalues(members[nearest].eigenvalues)}、合并点 "
        f"{_merge_point(members[nearest].eigenvalues):+.0f}）"
    )
    print(f"#   族端点趋势（合并距离）：{_trend(members)}")
    if side.retries:
        print(f"#   修正重试 {len(side.retries)} 次（步长减半后继续，未中断覆盖）")
        for target, message in side.retries[:5]:
            print(f"#     近月点 x={target:.6f}: {message}")
        if len(side.retries) > 5:
            print(f"#     其余 {len(side.retries) - 5} 次略")
    jumps = _jump_intervals(members)
    if jumps:
        print(f"#   跳支区间 {len(jumps)} 个")
        for lower, upper, displacement in jumps:
            print(f"#     [{lower:.6f}, {upper:.6f}] Delta nu_max={displacement:.6f}")


def _scan_case(
    mu: float,
    description: str,
    step: float,
    max_members: int,
    trace: bool,
) -> tuple[int, bool]:
    """扫描一个质量参数，返回 (穿越计数, 扫描是否干净)。"""
    system = CR3BPSystem(mu=mu, primary="Earth", secondary="Moon")._with_default_scales()
    dynamics = CR3BPDynamics(system)
    x_moon = 1.0 - mu
    print(
        f"\n# ===== mu = {mu!r}（{description}）、DU = {_char_length(dynamics):.1f} km、"
        f"月心 x = {x_moon:.6f}"
    )
    seed_orbit = _correct_dro(dynamics, _DRO_SEED_X0, None)
    seed = _member(dynamics, seed_orbit)
    print(
        f"# 种子 x0={seed.x0:.6f}、近月点 x={seed.perilune_x:.6f}、振幅 "
        f"{seed.amplitude_km:.1f} km、周期 {_period(seed_orbit):.6f}、T = "
        f"{_period(seed_orbit) * _DAYS_PER_TIME_UNIT:.6f} d"
    )
    print(
        f"# 种子 lambda = {_format_eigenvalues(seed.eigenvalues)}，"
        f"max|lambda| - 1 = {seed.gap:+.3e}，"
        f"合并距离 {seed.merge_distance:.6e}"
    )

    decreasing = _walk_side(
        dynamics, seed_orbit, -abs(step), max_members, "近月点 x 减小侧（振幅增大侧）"
    )
    increasing = _walk_side(
        dynamics, seed_orbit, +abs(step), max_members, "近月点 x 增大侧（振幅减小侧）"
    )

    merged = {member.perilune_x: member for member in decreasing.members + increasing.members}
    ordered = [merged[key] for key in sorted(merged)]
    for side in (decreasing, increasing):
        _report_side(side)
        if trace:
            print("#   x0        近月点 x    振幅(km)   max|lambda|-1    合并距离   lambda")
            for member in side.members:
                print(
                    f"    {member.x0:.6f}  {member.perilune_x:.6f}  {member.amplitude_km:10.1f}"
                    f"  {member.gap:+.3e}  {member.merge_distance:.6e}"
                    f"  {_format_eigenvalues(member.eigenvalues)}"
                )

    pairs = _crossings(ordered)
    jumps = _jump_intervals(ordered)
    retries = len(decreasing.retries) + len(increasing.retries)
    at_edge = decreasing.reached_edge and increasing.reached_edge
    print(
        f"# 合并有序族（{len(ordered)} 条去重成员）：穿越 {len(pairs)} 处、"
        f"跳支区间 {len(jumps)} 个、修正重试 {retries} 次"
    )
    for low_index, high_index in pairs:
        lower, upper = ordered[low_index], ordered[high_index]
        refined, width, converged = _refine_crossing(dynamics, lower, upper)
        print(
            f"# 穿越：近月点 x in [{lower.perilune_x:.9f}, {upper.perilune_x:.9f}]，"
            f"精化后不稳定侧 x={refined.perilune_x:.9f}（区间宽 {width:.3e}，"
            f"{'已达标' if converged else '未达标'}），lambda = "
            f"{_format_eigenvalues(refined.eigenvalues)}，max|lambda| - 1 = {refined.gap:+.3e}，"
            f"合并点 {_merge_point(refined.eigenvalues):+.0f}"
        )
    clean = not jumps
    if pairs:
        print(
            f"# 结论（mu = {mu!r}）：发现 {len(pairs)} 处面外特征值离开单位圆，须另开实现单并复核。"
        )
    elif not clean:
        print(f"# 结论（mu = {mu!r}）：已覆盖范围内无穿越，但存在跳支区间，结论不可得出。")
    elif at_edge:
        print(
            f"# 结论（mu = {mu!r}）：两侧均走到族参数物理边界、无跳支区间，"
            f"覆盖范围内无面外特征值离开单位圆，作为 #689 前提的第二条独立证据。"
        )
    else:
        print(
            f"# 结论（mu = {mu!r}）：已覆盖范围内无面外特征值离开单位圆，"
            f"延拓在物理边界前停止（停止原因见逐侧输出）、无跳支区间，"
            f"结论只作用于已覆盖范围。"
        )
    return len(pairs), clean


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="三维 DRO 前提的第二套参数化复核（#847）")
    parser.add_argument(
        "--step",
        type=float,
        default=0.005,
        help="近月点 x 延拓步长（DU，须 > 0）",
    )
    parser.add_argument(
        "--max-members", type=int, default=100, help="单方向成员上限（含种子，须 >= 2）"
    )
    parser.add_argument(
        "--mu",
        action="append",
        choices=[name for name, _, _ in _MU_CASES],
        help="质量参数标签，可重复，缺省为 DE440 与 MU_01215",
    )
    parser.add_argument("--trace", action="store_true", help="逐成员打印谱量")
    args = parser.parse_args(argv)
    if not args.step > 0.0:
        parser.error(f"--step 须为正数（得到 {args.step}）")
    if args.max_members < 2:
        parser.error(f"--max-members 须 >= 2（得到 {args.max_members}）")

    selected = args.mu or [name for name, _, _ in _MU_CASES]
    total = 0
    unclean = False
    for name, mu, description in _MU_CASES:
        if name not in selected:
            continue
        crossings, clean = _scan_case(mu, description, args.step, args.max_members, args.trace)
        total += crossings
        unclean = unclean or not clean
    if total:
        return 0
    if unclean:
        print("# 注意：至少一个质量参数的扫描不干净，结论按覆盖范围解读。", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
