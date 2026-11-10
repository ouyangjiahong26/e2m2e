#!/usr/bin/env python3
"""main_formation —— 邻域相对运动与有界编队示例

在标准 2:1 DRO 邻域生成一维环面族，用族的不同成员承载三颗星，设计插入
脉冲并按长时窗口验收星对距离包络，画出各星参考轨迹与承载环面。

用法：
    python examples/main_formation.py            # 交互式出图
    python examples/main_formation.py --save     # 存成 PNG（无头服务器可用）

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

#: 环面族种子振幅（DU）。
_SEED_AMPLITUDE_DU = 1e-4


def main() -> None:
    parser = argparse.ArgumentParser(description="邻域相对运动与有界编队示例")
    parser.add_argument("--save", action="store_true", help="存为 PNG 而非交互式显示")
    parser.add_argument(
        "--log-level", default="WARNING", help="日志级别（DEBUG/INFO/WARNING/ERROR）"
    )
    parser.add_argument("--members", type=int, default=5, help="环面族成员上限")
    parser.add_argument("--satellites", type=int, default=3, help="编队卫星数量")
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
    from e2m2e.algorithm.proximity import design_bounded_formation, relative_distance_tier
    from e2m2e.algorithm.torus import construct_invariant_torus, continue_invariant_torus

    print("=" * 60)
    print("e2m2e 邻域相对运动与有界编队示例")
    print("=" * 60)

    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = design_dro(_SEED_AMPLITUDE_KM, dynamics=dynamics)
    print(f"\n1. 种子 DRO 振幅 {_SEED_AMPLITUDE_KM:.0f} km，周期 {float(orbit.period):.6f} TU")

    # 2. 环面族：各星的目标环面由族的不同成员承载
    started = time.perf_counter()
    seed = construct_invariant_torus(orbit, _SEED_AMPLITUDE_DU, n_points=17, dynamics=dynamics)
    family = continue_invariant_torus(seed, orbit, max_members=args.members, dynamics=dynamics)
    elapsed = time.perf_counter() - started
    amplitudes = [float(member.amplitude) for member in family.members]
    print(f"\n2. 环面族（成员上限 {args.members}）")
    print(
        f"   状态 {family.status.value}，成员 {len(family.members)} 个，"
        f"振幅 {amplitudes[0]:.6e} 到 {amplitudes[-1]:.6e} DU，"
        f"耗时 {elapsed:.1f} s"
    )
    if family.status.value != "converged":
        print(f"   {family.message}")
        return

    # 3. 多星有界编队设计：目标距离取族振幅跨度的六成
    span = amplitudes[-1] - amplitudes[0]
    started = time.perf_counter()
    design = design_bounded_formation(
        family,
        orbit,
        n_satellites=args.satellites,
        target_distance=0.6 * span,
        dynamics=dynamics,
    )
    elapsed = time.perf_counter() - started
    print(f"\n3. 有界编队设计（{args.satellites} 颗星，目标距离 {0.6 * span:.6e} DU）")
    print(f"   状态 {design.status.value}，{design.message}，耗时 {elapsed:.1f} s")
    if design.status.value != "converged":
        return
    print(f"   尺度 L = {design.scale_length:.6f} DU，选中振幅跨度 {design.achieved_span:.6e} DU")
    print(f"   转移时间 {design.transfer_time:.6f} TU，修正预算 {design.correction_budget:.2e}")
    for satellite in design.satellites:
        print(
            f"   星 {satellite.index}: 承载成员振幅 {satellite.amplitude:.6e} DU "
            f"相位 {satellite.phase:.4f} rad "
            f"插入脉冲 {satellite.insertion_dv:.3e} DU/TU "
            f"管半径 {satellite.tube_radius:.3e} DU "
            f"到环面距离 {satellite.torus_distance:.2e} "
            f"线性残差 {satellite.linear_residual:.2e} "
            f"修正残差 {satellite.correction_residual:.2e}"
        )
    for pair in design.pairs:
        print(
            f"   星对 {pair.first}-{pair.second}: 距离 "
            f"{pair.min_distance:.3e} 到 {pair.max_distance:.3e} DU "
            f"解析界 {pair.analytic_bound:.3e} "
            f"比值 {pair.ratio_to_bound:.3f} "
            f"d/L {pair.distance_ratio:.3e} 档位 {pair.tier}"
        )
        print(f"     按 d/L 复核档位：{relative_distance_tier(pair.distance_ratio)}")

    # 4. 出图：种子轨道、各星参考轨迹与承载环面截面
    mu = dynamics.system.mu
    fig = plt.figure(figsize=(10, 8), dpi=100)
    ax = fig.add_subplot(111, projection="3d")
    ax.plot(
        orbit.states[:, 0],
        orbit.states[:, 1],
        orbit.states[:, 2],
        color="tab:blue",
        linewidth=1.0,
        label="种子 DRO",
    )
    for satellite in design.satellites:
        color = plt.cm.plasma(satellite.index / max(1, len(design.satellites) - 1))
        curve = satellite.torus.curve_states
        ax.plot(
            curve[:, 0],
            curve[:, 1],
            curve[:, 2],
            color=color,
            linewidth=1.2,
            label=f"星 {satellite.index} 承载环面",
        )
        states = satellite.reference_states
        ax.plot(
            states[:, 0],
            states[:, 1],
            states[:, 2],
            color=color,
            linewidth=0.8,
            linestyle="--",
            label=f"星 {satellite.index} 参考轨迹",
        )
    ax.scatter([1.0 - mu], [0.0], [0.0], color="gray", s=30, label="月球")
    ax.set_xlabel("x（会合系，DU）")
    ax.set_ylabel("y（会合系，DU）")
    ax.set_zlabel("z（会合系，DU）")
    ax.set_title("以不变环面族为参考的三星有界编队")
    ax.legend(loc="upper left", fontsize=8)
    ax.set_box_aspect((2, 2, 0.6))

    if args.save:
        path = _OUT_DIR / "main_formation.png"
        fig.savefig(path, bbox_inches="tight")
        print(f"\n图已保存到 {path}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
