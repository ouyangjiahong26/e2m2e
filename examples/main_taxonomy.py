#!/usr/bin/env python3
"""main_taxonomy —— 轨道分类学示例

对两条已收敛的周期轨道调用分类器，读出规范标签、标签图例字段与未归类
原因，并把两条轨道画在会合系。

用法：
    python examples/main_taxonomy.py            # 交互式出图
    python examples/main_taxonomy.py --save     # 存成 PNG（无头服务器可用）

前置条件：``make dev`` 完成。纯 CR3BP 计算，不读 SPICE 内核。
"""

from __future__ import annotations

import argparse
import pathlib

# 输出图片保存到脚本所在目录（无论从哪运行）
_OUT_DIR = pathlib.Path(__file__).resolve().parent


def main() -> None:
    parser = argparse.ArgumentParser(description="轨道分类学示例")
    parser.add_argument("--save", action="store_true", help="存为 PNG 而非交互式显示")
    parser.add_argument(
        "--log-level", default="WARNING", help="日志级别（DEBUG/INFO/WARNING/ERROR）"
    )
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
    from e2m2e.algorithm.family import design_dro, design_halo
    from e2m2e.algorithm.family.orbits.walk import earth_moon_system
    from e2m2e.algorithm.orbit_taxonomy import classify_orbit, label_legend

    print("=" * 60)
    print("e2m2e 轨道分类学示例")
    print("=" * 60)

    dynamics = CR3BPDynamics(earth_moon_system())
    mu = dynamics.system.mu
    legend = label_legend()

    cases = (
        ("L2 Halo（面外振幅 3000 km）", design_halo(2, 3000.0, dynamics=dynamics)),
        ("DRO（振幅 30000 km）", design_dro(30000.0, dynamics=dynamics)),
    )

    orbits = []
    for title, orbit in cases:
        orbits.append((title, orbit))
        result = classify_orbit(orbit.states, period=float(orbit.period), mu=mu)
        print(f"\n{title}，周期 {float(orbit.period):.6f} TU")
        print(f"  状态 {result.status.value}，{result.message}")
        if result.status.value != "converged":
            continue
        print(f"  规范标签 {result.canonical_labels}")
        if result.orbit_class is not None:
            print(f"  轨道类别 {result.orbit_class}")
        if result.unclassified_reason is not None:
            print(f"  未归类原因 {result.unclassified_reason}")
        for label in result.labels:
            print(
                f"  标签字段 family={label.family} "
                f"libration_point={label.libration_point} "
                f"hemisphere={label.hemisphere} "
                f"resonance={label.resonance}"
            )
        for canonical in result.canonical_labels:
            print(f"  图例条目 {canonical}: {legend[canonical]}")
        print(f"  诊断量 {result.diagnostics}")

    # 出图：两条分类对象轨道
    fig = plt.figure(figsize=(9, 7), dpi=100)
    ax = fig.add_subplot(111, projection="3d")
    for index, (title, orbit) in enumerate(orbits):
        ax.plot(
            orbit.states[:, 0],
            orbit.states[:, 1],
            orbit.states[:, 2],
            linewidth=1.2,
            color=plt.cm.tab10(index),
            label=title,
        )
    ax.scatter([1.0 - mu], [0.0], [0.0], color="gray", s=30, label="月球")
    ax.set_xlabel("x（会合系，DU）")
    ax.set_ylabel("y（会合系，DU）")
    ax.set_zlabel("z（会合系，DU）")
    ax.set_title("两条分类对象轨道的会合系轨迹")
    ax.legend(loc="upper left", fontsize=8)
    ax.set_box_aspect((2, 2, 0.6))

    if args.save:
        path = _OUT_DIR / "main_taxonomy.png"
        fig.savefig(path, bbox_inches="tight")
        print(f"\n图已保存到 {path}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
