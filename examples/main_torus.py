#!/usr/bin/env python3
"""main_torus —— 一维不变环面示例

在标准 2:1 DRO 邻域构造频闪不变闭曲线，用三项定义级诊断验收，再沿族做
伪弧长延拓，并把截面闭曲线与种子轨道画在会合系。

用法：
    python examples/main_torus.py            # 交互式出图
    python examples/main_torus.py --save     # 存成 PNG（无头服务器可用）

前置条件：``make dev`` 完成。纯 CR3BP 计算，不读 SPICE 内核。
"""

from __future__ import annotations

import argparse
import pathlib
import time

# 输出图片保存到脚本所在目录（无论从哪运行）
_OUT_DIR = pathlib.Path(__file__).resolve().parent

#: 标准 2:1 DRO 的振幅口径（距月心最小与最大距离的均值，km）。
_SEED_AMPLITUDE_KM = 90800.0

#: 环面目标振幅（DU），相对种子轨道的最大法向偏离。
_AMPLITUDE_DU = 1e-4


def main() -> None:
    parser = argparse.ArgumentParser(description="不变环面示例（一维）")
    parser.add_argument("--save", action="store_true", help="存为 PNG 而非交互式显示")
    parser.add_argument(
        "--log-level", default="WARNING", help="日志级别（DEBUG/INFO/WARNING/ERROR）"
    )
    parser.add_argument("--n-points", type=int, default=17, help="截面网格点数，须为奇数")
    parser.add_argument("--members", type=int, default=5, help="族延拓成员上限，含种子")
    args = parser.parse_args()

    from e2m2e.tools.logging import configure_logging

    configure_logging(level=args.log_level)

    if args.save:
        import matplotlib

        matplotlib.use("Agg")

    from _plot_setup import setup_cjk_font

    setup_cjk_font()

    import matplotlib.pyplot as plt

    from e2m2e.algorithm.dynamics import CR3BPDynamics
    from e2m2e.algorithm.family import design_dro
    from e2m2e.algorithm.family.orbits.walk import earth_moon_system
    from e2m2e.algorithm.torus import (
        conjugacy_residual,
        construct_invariant_torus,
        continue_invariant_torus,
        invariance_residual,
        torus_long_time_distance,
    )

    print("=" * 60)
    print("e2m2e 不变环面示例（一维，DRO 邻域）")
    print("=" * 60)

    dynamics = CR3BPDynamics(earth_moon_system())

    # 1. 种子周期轨道：标准 2:1 DRO
    started = time.perf_counter()
    orbit = design_dro(_SEED_AMPLITUDE_KM, dynamics=dynamics)
    print(f"\n1. 种子 DRO 振幅 {_SEED_AMPLITUDE_KM:.0f} km")
    print(f"   周期 {float(orbit.period):.6f} TU，设计耗时 {time.perf_counter() - started:.1f} s")

    # 2. 构造频闪截面上的不变闭曲线
    started = time.perf_counter()
    torus = construct_invariant_torus(
        orbit, _AMPLITUDE_DU, n_points=args.n_points, dynamics=dynamics
    )
    elapsed = time.perf_counter() - started
    print(f"\n2. 构造不变环面（振幅 {_AMPLITUDE_DU:g}，{args.n_points} 点）")
    print(
        f"   状态 {torus.status.value}，牛顿迭代 {torus.newton_iterations} 次，耗时 {elapsed:.1f} s"
    )
    if torus.status.value != "converged":
        print(f"   {torus.message}")
        return
    print(f"   旋转数 rho = {torus.rotation_number:.6f} rad")
    print(f"   第二周期 = {torus.second_period_days:.2f} 天")
    print(f"   实测振幅 = {torus.amplitude:.6e} DU")

    # 3. 三项定义级诊断：不变性、共轭性、长时到环面距离
    invariance = invariance_residual(
        torus.curve_states, torus.rotation_number, torus.strobe_period, dynamics
    )
    conjugacy = conjugacy_residual(
        torus.curve_states, torus.rotation_number, torus.strobe_period, dynamics
    )
    started = time.perf_counter()
    long_time = torus_long_time_distance(
        torus.curve_states, torus.strobe_period, dynamics, n_periods=20
    )
    print("\n3. 定义级诊断")
    print(f"   不变性残差 {invariance:.2e}（构造结果自带 {torus.invariance_residual:.2e}）")
    print(f"   共轭性残差 {conjugacy:.2e} rad（构造结果自带 {torus.conjugacy_residual:.2e}）")
    print(
        f"   20 个频闪周期后的到环面最大距离 {long_time:.2e}"
        f"（耗时 {time.perf_counter() - started:.1f} s）"
    )

    # 4. 沿族做伪弧长延拓
    started = time.perf_counter()
    family = continue_invariant_torus(torus, orbit, max_members=args.members, dynamics=dynamics)
    elapsed = time.perf_counter() - started
    print(f"\n4. 族延拓（成员上限 {args.members}）")
    print(f"   状态 {family.status.value}，成员 {len(family.members)} 个，耗时 {elapsed:.1f} s")
    for index, member in enumerate(family.members):
        print(
            f"   成员 {index}: 振幅 {member.amplitude:.6e} DU "
            f"rho {member.rotation_number:.6f} rad "
            f"不变性残差 {member.invariance_residual:.2e} "
            f"共轭残差 {member.conjugacy_residual:.2e}"
        )

    # 5. 出图：种子轨道、最大振幅成员与种子环面截面
    mu = dynamics.system.mu
    fig = plt.figure(figsize=(9, 7), dpi=100)
    ax = fig.add_subplot(111, projection="3d")
    ax.plot(
        orbit.states[:, 0],
        orbit.states[:, 1],
        orbit.states[:, 2],
        color="tab:blue",
        linewidth=1.0,
        label="种子 DRO",
    )
    for index, member in enumerate(family.members):
        color = plt.cm.viridis(index / max(1, len(family.members) - 1))
        ax.plot(
            member.curve_states[:, 0],
            member.curve_states[:, 1],
            member.curve_states[:, 2],
            color=color,
            linewidth=1.2,
            label=f"环面成员 {index}（振幅 {member.amplitude:.2e}）",
        )
    ax.scatter([1.0 - mu], [0.0], [0.0], color="gray", s=30, label="月球")
    ax.set_xlabel("x（会合系，DU）")
    ax.set_ylabel("y（会合系，DU）")
    ax.set_zlabel("z（会合系，DU）")
    ax.set_title(f"DRO 邻域不变环面（rho={torus.rotation_number:.4f} rad）")
    ax.legend(loc="upper left", fontsize=8)
    ax.set_box_aspect((2, 2, 0.6))

    if args.save:
        path = _OUT_DIR / "main_torus.png"
        fig.savefig(path, bbox_inches="tight")
        print(f"\n图已保存到 {path}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
