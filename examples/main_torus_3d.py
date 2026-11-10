#!/usr/bin/env python3
"""main_torus_3d —— 三维不变环面示例

在标准 2:1 DRO 邻域构造频闪截面上的二维不变曲面（双振幅钉扎），用三项
定义级诊断验收，再沿振幅平面内指定方向延拓几个成员，并把曲面画在会合系。

用法：
    python examples/main_torus_3d.py            # 交互式出图
    python examples/main_torus_3d.py --save     # 存成 PNG（无头服务器可用）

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

#: 目标平均振幅对 (面内, 法向)，月球距离单位。
_AMPLITUDES = (1e-3, 5e-4)


def main() -> None:
    parser = argparse.ArgumentParser(description="不变环面示例（三维）")
    parser.add_argument("--save", action="store_true", help="存为 PNG 而非交互式显示")
    parser.add_argument(
        "--log-level", default="WARNING", help="日志级别（DEBUG/INFO/WARNING/ERROR）"
    )
    parser.add_argument("--members", type=int, default=3, help="族延拓成员上限，含种子")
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
        conjugacy_residual_3d,
        construct_invariant_torus_3d,
        continue_invariant_torus_3d,
        invariance_residual_3d,
        torus3d_long_time_distance,
    )

    print("=" * 60)
    print("e2m2e 不变环面示例（三维，DRO 邻域）")
    print("=" * 60)

    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = design_dro(_SEED_AMPLITUDE_KM, dynamics=dynamics)
    print(f"\n1. 种子 DRO 振幅 {_SEED_AMPLITUDE_KM:.0f} km，周期 {float(orbit.period):.6f} TU")

    # 2. 9 乘 9 网格构造双振幅钉扎的二维不变曲面
    started = time.perf_counter()
    torus = construct_invariant_torus_3d(orbit, _AMPLITUDES, n_points=(9, 9), dynamics=dynamics)
    elapsed = time.perf_counter() - started
    print(f"\n2. 构造三维不变环面（目标平均振幅 {_AMPLITUDES}，9 乘 9 网格）")
    print(
        f"   状态 {torus.status.value}，牛顿迭代 {torus.newton_iterations} 次，耗时 {elapsed:.1f} s"
    )
    if torus.status.value != "converged":
        print(f"   {torus.message}")
        return
    print(f"   旋转数对 = ({torus.rotation_numbers[0]:.6f}, {torus.rotation_numbers[1]:.6f}) rad")
    print(f"   第二周期对 = ({torus.second_periods[0]:.2f}, {torus.second_periods[1]:.2f}) TU")
    print(f"   实测平均振幅 = ({torus.mean_amplitudes[0]:.6e}, {torus.mean_amplitudes[1]:.6e}) DU")
    print(f"   最大偏离诊断值 = ({torus.max_deviations[0]:.6e}, {torus.max_deviations[1]:.6e}) DU")

    # 3. 三项定义级诊断
    invariance = invariance_residual_3d(
        torus.surface_states, torus.rotation_numbers, torus.strobe_period, dynamics
    )
    conjugacy = conjugacy_residual_3d(
        torus.surface_states, torus.rotation_numbers, torus.strobe_period, dynamics
    )
    long_time = torus3d_long_time_distance(
        torus.surface_states, torus.strobe_period, dynamics, n_periods=10
    )
    print("\n3. 定义级诊断")
    print(f"   不变性残差 {invariance:.2e}（构造结果自带 {torus.invariance_residual:.2e}）")
    print(f"   共轭性残差 {conjugacy:.2e} rad（构造结果自带 {torus.conjugacy_residual:.2e}）")
    print(f"   10 个频闪周期后的到曲面最大距离 {long_time:.2e}")

    # 4. 沿振幅平面内 (1, 1) 方向延拓
    started = time.perf_counter()
    family = continue_invariant_torus_3d(
        torus, orbit, direction=(1.0, 1.0), max_members=args.members, dynamics=dynamics
    )
    print(f"\n4. 族延拓（方向 (1, 1)，成员上限 {args.members}）")
    print(
        f"   状态 {family.status.value}，成员 {len(family.members)} 个，"
        f"耗时 {time.perf_counter() - started:.1f} s"
    )
    for index, member in enumerate(family.members):
        print(
            f"   成员 {index}: 平均振幅 "
            f"({member.mean_amplitudes[0]:.6e}, {member.mean_amplitudes[1]:.6e}) DU "
            f"不变性残差 {member.invariance_residual:.2e} "
            f"共轭残差 {member.conjugacy_residual:.2e}"
        )

    # 5. 出图：种子轨道、曲面采样与最大振幅成员的曲面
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
        surface = member.surface_states.reshape(-1, 6)
        ax.scatter(
            surface[:, 0],
            surface[:, 1],
            surface[:, 2],
            s=6,
            color=plt.cm.viridis(index / max(1, len(family.members) - 1)),
            label=f"曲面成员 {index}",
        )
    ax.scatter([1.0 - mu], [0.0], [0.0], color="gray", s=30, label="月球")
    ax.set_xlabel("x（会合系，DU）")
    ax.set_ylabel("y（会合系，DU）")
    ax.set_zlabel("z（会合系，DU）")
    ax.set_title("DRO 邻域三维不变环面的频闪截面曲面")
    ax.legend(loc="upper left", fontsize=8)
    ax.set_box_aspect((2, 2, 0.6))

    if args.save:
        path = _OUT_DIR / "main_torus_3d.png"
        fig.savefig(path, bbox_inches="tight")
        print(f"\n图已保存到 {path}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
