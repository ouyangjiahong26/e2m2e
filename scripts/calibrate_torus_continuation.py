"""DRO 环面族 3:8 共振穿越标定（#842 第二阶段）。

人工诊断脚本，不进默认测试套件，与第一阶段包络标定
（calibrate_invariant_torus.py）分开，避免把长时延拓藏进已有入口。
直接使用 .venv/bin/python 运行：

    .venv/bin/python scripts/calibrate_torus_continuation.py [--n-points {33,65,129}]

族、方向与种子的依据（实测修正计划前提，详见 ADR 0063 修订 5 至 7）：
3:8 共振（rho = 3 pi/4，第二周期约 40 天）在平面 DRO 面内族的旋转数区
间上，法向族辐角 1.416 rad 距共振 0.94 rad 且扭转极缓，任何网格都到
不了共振，故走行取面内生长种子（growth_direction="in_plane"），目
标设为共振下方 0.05 rad（3 pi/4 - 0.05），穿越在先、到达在后。标准种
子（x0=0.79188556619742，面内辐角 2.417 rad）的面内族要到振幅约
0.113 才到达共振，该处 3:8 KAM 间隙宽于任何直线跃步（65 点实测：
走行止于共振上方 3.7e-4，跃步 5e-3 至 0.15 均停在 1.7e-7 至 2.4e-5
的间隙内部平台），本支物理断开。共振邻接种子（x0=0.8090，面内辐
角 2.3579 rad，共振上方 0.0017 rad）的族在振幅约 0.02 处穿越共振，
该处间隙与曲线振幅同阶收窄，可被伪弧长延拓（必要时共振跃步）穿
越。网格阶梯实测：默认 33 点在共振邻接种子上以成员 22 与 23 穿越共
振（rho 2.356274 与 2.356088）、残差门与长弧门全过，但走行止步于
rho 2.312167（A approx 0.077 的带宽下限，步长缩至最小仍不收敛），到不了
目标 3 pi/4 - 0.05，退出码 1。65 点覆盖全程并到达目标，退出码 0。

脚本先用标准种子 DRO 按默认法向生长构造 1e-4、17 点小环面，验证面内
规范收敛，再对共振邻接种子按所选网格以面内生长构造 1e-4 收敛种子
进入伪弧长延拓。逐成员打印振幅、rho、不变性残差、共轭残差与相邻
成员段长（q 空间距离，其切向分量即伪弧长步长）。

退出码 0 要求：小振幅构造收敛、PAL 到达目标、存在相邻收敛成员严格
夹住 3 pi/4、全部已接受成员不变性残差不超过 1e-8 且共轭残差不超过
1e-4（面内族贴近 3:8 共振时共轭残差由共振除数主导，阈值按实测放
宽并如实报告最大值）、共振后首个成员 40 周期长弧距离不超过 1e-6。
否则退出码 1 并保留部分族输出。
"""

from __future__ import annotations

import argparse
import math
import sys
import time

import numpy as np

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.torus import (
    construct_invariant_torus,
    continue_invariant_torus,
    torus_long_time_distance,
)

#: DRO 的 3:8 共振旋转数 p/q·2 pi = 3/8·2 pi。
RESONANCE = 3.0 * math.pi / 4.0

#: 延拓目标：越过共振 0.05 rad（面内族沿振幅增长方向 rho 下降，目标在
#: 共振下方），证明穿越而非单点贴近。
TARGET = RESONANCE - 0.05

#: 标准种子 DRO：法向族扭转极缓到不了共振，仅用于小振幅面内规范探针。
_STANDARD_SEED_X0 = 0.79188556619742

#: 共振邻接种子 DRO：面内辐角 2.357900 rad（共振上方 0.001705 rad），
#: 族在振幅约 0.02 处穿越共振。标准种子的族要到振幅约 0.113 才到共
#: 振，该处 3:8 KAM 间隙宽于直线跃步（见模块 docstring），本支断开。
_CROSSING_SEED_X0 = 0.8090

#: 验收阈值。共轭残差阈值按面内族贴近 3:8 共振的实测放宽（种子处
#: 1.8e-5，由共振除数主导而非求解质量），报告最大值。
_INVARIANCE_LIMIT = 1e-8
_CONJUGACY_LIMIT = 1e-4
_LONG_ARC_LIMIT = 1e-6


def _member_q(member) -> np.ndarray:
    """成员到求解未知量空间的映射（rho 取连续报告值，本走行不跨 2 pi）。"""
    return np.concatenate([member.curve_states.ravel(), [member.rotation_number]])


def _attempt(n_points: int) -> bool:
    dynamics = CR3BPDynamics(earth_moon_system())
    standard = _correct_dro(dynamics, _STANDARD_SEED_X0, None)
    print(f"[n={n_points}] 标准种子 DRO period={float(standard.period):.6f} TU")

    small = construct_invariant_torus(standard, 1e-4, n_points=17, dynamics=dynamics)
    print(
        f"[n={n_points}] 法向生长小振幅探针(1e-4, 17点): {small.status.value} "
        f"inv={small.invariance_residual:.2e} conj={small.conjugacy_residual:.2e} "
        f"amp={small.amplitude:.4e} rho={small.rotation_number:.6f}"
    )
    if small.status.value != "converged":
        print(f"  {small.message}")
        return False

    dro = _correct_dro(dynamics, _CROSSING_SEED_X0, None)
    print(f"[n={n_points}] 共振邻接种子 DRO period={float(dro.period):.6f} TU")
    seed = construct_invariant_torus(
        dro, 1e-4, n_points=n_points, dynamics=dynamics, growth_direction="in_plane"
    )
    print(
        f"[n={n_points}] 面内生长种子(1e-4, {n_points}点): {seed.status.value} "
        f"inv={seed.invariance_residual:.2e} conj={seed.conjugacy_residual:.2e} "
        f"amp={seed.amplitude:.4e} rho={seed.rotation_number:.6f} "
        f"(距 3 pi/4 {seed.rotation_number - RESONANCE:+.6f} rad)"
    )
    if seed.status.value != "converged":
        print(f"  {seed.message}")
        return False

    started = time.perf_counter()
    result = continue_invariant_torus(
        seed,
        dro,
        target_rotation_number=TARGET,
        dynamics=dynamics,
        tolerance=1e-9,
        max_iterations=50,
        initial_step=1e-3,
        min_step=1e-5,
        max_step=5e-3,
        max_members=400,
    )
    elapsed = time.perf_counter() - started
    print(
        f"[n={n_points}] PAL: {result.status.value} {len(result.members)} 个成员 "
        f"({elapsed:.0f}s) {result.message}"
    )

    prev = _member_q(seed)
    worst_inv = 0.0
    worst_conj = 0.0
    crossing = None
    for index, member in enumerate(result.members):
        q = _member_q(member)
        segment = 0.0 if index == 0 else float(np.linalg.norm(q - prev))
        prev = q
        worst_inv = max(worst_inv, member.invariance_residual)
        worst_conj = max(worst_conj, member.conjugacy_residual)
        print(
            f"  [{index:3d}] amp={member.amplitude:.5e} rho={member.rotation_number:.6f} "
            f"inv={member.invariance_residual:.2e} conj={member.conjugacy_residual:.2e} "
            f"it={member.newton_iterations} seg={segment:.3e}"
        )
        if index > 0 and crossing is None:
            low, high = result.members[index - 1].rotation_number, member.rotation_number
            if low < RESONANCE < high or high < RESONANCE < low:
                crossing = (index - 1, index)

    amplitudes = [member.amplitude for member in result.members]
    print(
        f"[n={n_points}] 振幅包络 [{min(amplitudes):.5e}, {max(amplitudes):.5e}]，"
        f"rho 区间 [{result.members[0].rotation_number:.6f}, "
        f"{result.members[-1].rotation_number:.6f}]"
    )

    ok = result.status.value == "converged"
    residuals_ok = worst_inv <= _INVARIANCE_LIMIT and worst_conj <= _CONJUGACY_LIMIT
    print(
        f"[n={n_points}] 残差门（inv<={_INVARIANCE_LIMIT:g}, conj<={_CONJUGACY_LIMIT:g}）: "
        f"{'通过' if residuals_ok else '未通过'}（最差 inv={worst_inv:.2e} conj={worst_conj:.2e}）"
    )
    if crossing is None:
        print(f"[n={n_points}] 未找到严格夹住 3 pi/4 的相邻成员对")
        return False
    low, high = crossing
    print(
        f"[n={n_points}] 3:8 前后成员 [{low}] rho={result.members[low].rotation_number:.6f}、"
        f"[{high}] rho={result.members[high].rotation_number:.6f}（3 pi/4={RESONANCE:.6f}）"
    )
    after = result.members[high]
    distance = torus_long_time_distance(
        after.curve_states, after.strobe_period, dynamics, n_periods=40
    )
    print(
        f"[n={n_points}] 共振后首个成员 40 周期长弧距离 {distance:.3e}"
        f"（阈值 {_LONG_ARC_LIMIT:g}）：{'通过' if distance <= _LONG_ARC_LIMIT else '未通过'}"
    )
    return ok and residuals_ok and distance <= _LONG_ARC_LIMIT


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--n-points", type=int, choices=(33, 65, 129), default=33, help="环面网格点数"
    )
    args = parser.parse_args()
    return 0 if _attempt(args.n_points) else 1


if __name__ == "__main__":
    sys.exit(main())
