#!/usr/bin/env python3
"""main_triangular_lissajous：L4/L5 三频李萨如示例

上半张图是 ``design_orbit`` 的 L4/L5 设计结果（星历修正后的会合系三维轨迹与
三个坐标投影），下半张图是同一初猜在纯 CR3BP 下长弧传播后的会合系频率谱。

用法：
    python examples/main_triangular_lissajous.py            # 交互式出图
    python examples/main_triangular_lissajous.py --save     # 存成 PNG（无头服务器可用）
    python examples/main_triangular_lissajous.py --save --design-days 90 \
        --amplitude-in 15000

前置条件：SPICE 内核位于仓库根 ``kernels/``（或设 ``$SPICE_KERNEL_DIR``），
Rust 扩展已随 ``make dev`` 构建。

为什么设计弧与频率诊断弧分开：``design_orbit`` 对 L4/L5 做的是有限弧长的星历
固定时刻打靶，不是长期有界保证。20000 km 面内振幅、6000 km 面外振幅的 L4 轨迹
相对 L4 的最大偏离从首月的约 18000 km 涨到末月的约 250000 km（730 天弧），长弧
漂移会把谱峰淹没。频率结构属于三模态谱线性叠加本身，因此诊断用纯 CR3BP 长弧。
弧长决定频率分辨率：面内长周期峰 omega_l approx 0.2982 与零频只隔约两个频点，窗泄漏会把
峰位抬偏，L4 实测 180 天弧 +0.17%、365 天 +0.07%、730 天 +0.02%（分辨率依次
0.15、0.075、0.037 rad/TU）。诊断弧因此设 180 天下限。近 1:1 共振（omega_v 比 omega_s
高 4.77%）是动力学风险，收窄 KAM 收敛域（ADR 0075），与谱分辨无关。
"""

from __future__ import annotations

import argparse
import pathlib
import time

import numpy as np

# 输出图片保存到脚本所在目录（无论从哪运行）
_OUT_DIR = pathlib.Path(__file__).resolve().parent

#: 星历修正与频率诊断的采样间隔（秒）。频率分辨率由弧长决定，与采样间隔无关。
OUTPUT_STEP_SEC = 3600.0


def linear_mode_frequencies(mu: float) -> dict[str, float]:
    """三角点三个线性模态频率（rad/TU）。

    面内两模态由特征方程 omega^4 - omega^2 + 27 mu(1-mu)/4 = 0 给出，垂直模态为
    omega_v=1（无量纲会合系）。地月 mu=0.01215 时约为 0.9545、0.2982、1.0。
    """
    discriminant = 1.0 - 27.0 * mu * (1.0 - mu)
    root = float(np.sqrt(discriminant))
    return {
        "short": float(np.sqrt(0.5 * (1.0 + root))),
        "long": float(np.sqrt(0.5 * (1.0 - root))),
        "vertical": 1.0,
    }


def periodogram(
    signal: np.ndarray, dt_tu: float, pad_factor: int = 8
) -> tuple[np.ndarray, np.ndarray]:
    """Hann 窗加零填充的周期图，返回 (角频率 rad/TU, 幅值)。

    幅值按窗函数求和归一，量纲与输入信号相同，可与线性模态振幅直接比较。
    零填充只做频谱插值，不改变频率分辨率，分辨率由弧长决定。
    """
    centred = signal - signal.mean()
    window = np.hanning(len(centred))
    n_fft = (1 << int(np.ceil(np.log2(len(centred))))) * pad_factor
    spectrum = np.abs(np.fft.rfft(centred * window, n_fft)) * 2.0 / window.sum()
    frequencies = 2.0 * np.pi * np.fft.rfftfreq(n_fft, dt_tu)
    return frequencies, spectrum


def measure_peak(
    frequencies: np.ndarray,
    spectrum: np.ndarray,
    expected: float,
    half_width: float,
    minimum: float = 0.0,
) -> tuple[float, float]:
    """在 ``expected ± half_width`` 内取最强谱峰，返回 (实测频率, 幅值)。

    搜索窗排除零频以下与 ``minimum`` 以下的频点，避免弧长短、窗下界落到负值
    时把直流分量误认为谱峰。用抛物线插值细化峰位，避免实测值只能落在零填充网格
    的频点上。
    """
    window = (np.abs(frequencies - expected) <= half_width) & (frequencies >= minimum)
    index = int(np.argmax(np.where(window, spectrum, -np.inf)))
    magnitude = np.maximum(spectrum, 1e-300)
    left, centre, right = (
        np.log(magnitude[index - 1]),
        np.log(magnitude[index]),
        np.log(magnitude[index + 1]),
    )
    denominator = left - 2.0 * centre + right
    offset = 0.0 if denominator == 0.0 else 0.5 * (left - right) / denominator
    step = frequencies[1] - frequencies[0]
    return float(frequencies[index] + offset * step), float(spectrum[index])


def design_arc(
    point: str, amplitude_in: float, amplitude_out: float, duration_days: float
) -> np.ndarray:
    """设计一条 L4/L5 李萨如，打印收敛信息，返回质心归一的会合系位置。

    相对 L4/L5 的最大偏离用固定平均特征长度换算。星历的会合系位置按逐点瞬时
    地月距离归一，固定长度的换算值与真实距离相比偏低约 5% 到偏高约 8%，只作
    量级判读，处理方式与 ``design_orbit`` 内 DRO 星历逃逸检查一致。
    """
    from e2m2e.algorithm.design import design_orbit
    from e2m2e.algorithm.dynamics import LibrationPoint
    from e2m2e.algorithm.family import earth_moon_system
    from e2m2e.api.models import OrbitDesignTaskRequest
    from e2m2e.status import ConvergenceState

    request = OrbitDesignTaskRequest(
        orbit_type=point,
        amplitude_in=amplitude_in,
        amplitude_out=amplitude_out,
        phase_in=0.0,
        phase_out=0.0,
        duration=duration_days * 86400.0,
        output_step=OUTPUT_STEP_SEC,
    )
    start = time.perf_counter()
    result = design_orbit(request)
    elapsed = time.perf_counter() - start

    system = earth_moon_system()
    synodic = np.array(result.ephemeris.synodic_position, dtype=float)
    synodic[:, 0] -= system.mu  # 地心归一改为质心归一，月球在 1-mu
    libration = LibrationPoint.L4 if point == "l4" else LibrationPoint.L5
    offset_km = (
        np.linalg.norm(synodic - system.L_points[libration], axis=1) * system.characteristic_length
    )

    correction = result.correction
    print(
        f"   收敛 = {correction.status is ConvergenceState.CONVERGED}"
        f"（{correction.iterations} 次迭代），耗时 {elapsed:.1f} s，"
        f"星历行数 = {len(synodic)}"
    )
    print(f"   Jacobi 常数 = {result.cr3bp_jacobi:.6f}")
    print(
        f"   相对 {point.upper()} 的最大偏离 = {offset_km.max():.0f} km"
        f"（{duration_days:.0f} 天弧，固定特征长度换算，量级判读）"
    )
    return synodic


def cr3bp_displacement(
    point: str, amplitude_in: float, amplitude_out: float, duration_days: float
) -> np.ndarray:
    """把三模态一阶初猜在纯 CR3BP 下传播，返回相对 L4/L5 的位置偏移（无量纲）。"""
    from scipy.integrate import solve_ivp

    from e2m2e.algorithm.dynamics import LibrationPoint
    from e2m2e.algorithm.dynamics.dynamics import CR3BPDynamics
    from e2m2e.algorithm.family import compute_triangular_initial_guess, earth_moon_system

    system = earth_moon_system()
    dynamics = CR3BPDynamics(system)
    number = 4 if point == "l4" else 5
    state0, _nominal_period = compute_triangular_initial_guess(
        system, number, amplitude_in, amplitude_out, 0.0, 0.0
    )
    dt_tu = OUTPUT_STEP_SEC / system.characteristic_time
    duration_tu = duration_days * 86400.0 / system.characteristic_time
    times = np.arange(0.0, duration_tu, dt_tu)
    solution = solve_ivp(
        lambda t, y: dynamics.equations_of_motion(t, y),
        (0.0, times[-1]),
        state0,
        t_eval=times,
        rtol=1e-12,
        atol=1e-14,
        method="DOP853",
    )
    if not solution.success:
        raise RuntimeError(f"CR3BP 传播失败：{solution.message}")
    libration = LibrationPoint.L4 if point == "l4" else LibrationPoint.L5
    displacement = solution.y[:3].T - system.L_points[libration]
    print(
        f"   纯 CR3BP {duration_days:.0f} 天弧：最大偏移 "
        f"{np.linalg.norm(displacement, axis=1).max() * system.characteristic_length:.0f} km"
    )
    return displacement


def diagnose_spectrum(
    displacement: np.ndarray, mode_frequencies: dict[str, float]
) -> tuple[np.ndarray, np.ndarray, float]:
    """量测三个模态频率并打印偏差，返回面内与垂直周期图及频率分辨率。

    面内两模态都在 x 分量上按频率区分，垂直模态在 z 分量上量测，三者不在同一张
    谱上比较。测量窗取 3 倍频率分辨率与相邻模态间距一半中的较小值，弧长过短时
    窗不会跨到邻近模态。
    """
    from e2m2e.algorithm.family import earth_moon_system

    dt_tu = OUTPUT_STEP_SEC / earth_moon_system().characteristic_time
    duration_tu = dt_tu * (len(displacement) - 1)
    resolution = 2.0 * np.pi / duration_tu
    in_plane_gap = 0.5 * abs(mode_frequencies["short"] - mode_frequencies["long"])
    in_plane_width = min(3.0 * resolution, in_plane_gap)
    vertical_width = min(3.0 * resolution, 0.5 * mode_frequencies["vertical"])

    in_plane = periodogram(displacement[:, 0], dt_tu)
    vertical = periodogram(displacement[:, 2], dt_tu)
    print(
        f"   采样 {len(displacement)} 点，弧长 {duration_tu:.1f} TU，"
        f"频率分辨率 {resolution:.4f} rad/TU"
    )
    for name, expected, source, half_width in (
        ("面内短周期 omega_s", mode_frequencies["short"], in_plane, in_plane_width),
        ("面内长周期 omega_l", mode_frequencies["long"], in_plane, in_plane_width),
        ("垂直 omega_v", mode_frequencies["vertical"], vertical, vertical_width),
    ):
        peak_frequency, peak_amplitude = measure_peak(
            *source, expected, half_width, 0.5 * resolution
        )
        deviation = 100.0 * (peak_frequency - expected) / expected
        print(
            f"   {name}：线性 {expected:.5f}，实测 {peak_frequency:.5f} rad/TU，"
            f"偏差 {deviation:+.2f}%，幅值 {peak_amplitude:.4f}（月球距离）"
        )
    return in_plane, vertical, resolution


def plot_point(
    point: str,
    designed: np.ndarray,
    in_plane: tuple[np.ndarray, np.ndarray],
    vertical: tuple[np.ndarray, np.ndarray],
    mode_frequencies: dict[str, float],
    amplitude_in: float,
    amplitude_out: float,
    design_days: float,
    cr3bp_days: float,
):
    """画设计结果的三维轨迹与三个投影，以及纯 CR3BP 长弧的频率谱。"""
    import matplotlib.pyplot as plt
    from _plot_setup import setup_cjk_font

    setup_cjk_font()

    from e2m2e.algorithm.dynamics import LibrationPoint
    from e2m2e.algorithm.family import earth_moon_system

    system = earth_moon_system()
    mu = system.mu
    libration = LibrationPoint.L4 if point == "l4" else LibrationPoint.L5
    anchor = system.L_points[libration]

    figure = plt.figure(figsize=(16, 9), dpi=100)
    grid = figure.add_gridspec(2, 4, height_ratios=(1.25, 1.0))

    axis_3d = figure.add_subplot(grid[0, 0], projection="3d")
    axis_3d.plot(designed[:, 0], designed[:, 1], designed[:, 2], linewidth=0.8, alpha=0.85)
    axis_3d.scatter(anchor[0], anchor[1], anchor[2], marker="x", color="red", s=80, zorder=6)
    axis_3d.text(anchor[0], anchor[1], anchor[2] + 0.01, point.upper(), color="red", fontsize=11)
    axis_3d.plot([-mu], [0], [0], marker="o", color="blue", markersize=10, linestyle="None")
    axis_3d.plot([1 - mu], [0], [0], marker="o", color="silver", markersize=8, linestyle="None")
    axis_3d.set_xlabel("X")
    axis_3d.set_ylabel("Y")
    axis_3d.set_zlabel("Z")
    axis_3d.set_title(f"设计结果会合系 3D（{design_days:.0f} 天星历修正）")

    projections = (
        (0, 1, "X（无量纲）", "Y（无量纲）", "X-Y 投影（面内）"),
        (0, 2, "X（无量纲）", "Z（无量纲）", "X-Z 投影"),
        (1, 2, "Y（无量纲）", "Z（无量纲）", "Y-Z 投影"),
    )
    for column, (first, second, xlabel, ylabel, title) in enumerate(projections, start=1):
        panel = figure.add_subplot(grid[0, column])
        panel.plot(designed[:, first], designed[:, second], linewidth=0.6, alpha=0.7)
        panel.plot([anchor[first]], [anchor[second]], marker="x", color="red", linestyle="None")
        panel.set_xlabel(xlabel)
        panel.set_ylabel(ylabel)
        panel.set_title(title)
        panel.set_aspect("equal", adjustable="datalim")

    for column, (label, source, keys) in enumerate(
        (
            ("面内（X 分量）", in_plane, ("short", "long")),
            ("垂直（Z 分量）", vertical, ("vertical",)),
        )
    ):
        panel = figure.add_subplot(grid[1, column])
        frequencies, spectrum = source
        panel.plot(frequencies, spectrum, linewidth=0.9)
        panel.set_xlim(0.0, 1.4)
        panel.set_xlabel("角频率（rad/TU）")
        panel.set_ylabel("幅值（月球距离）")
        panel.set_title(f"频率谱：{label}（纯 CR3BP {cr3bp_days:.0f} 天弧）")
        for key in keys:
            panel.axvline(
                mode_frequencies[key],
                color="red",
                linestyle="--",
                linewidth=0.8,
                label=f"线性 omega={mode_frequencies[key]:.4f}",
            )
        panel.legend(loc="upper right", fontsize=8)

    notes = figure.add_subplot(grid[1, 2:4])
    notes.axis("off")
    notes.text(
        0.0,
        1.0,
        (
            f"振幅：面内 {amplitude_in:.0f} km（均分给短周期与长周期模态）\n"
            f"      面外 {amplitude_out:.0f} km\n"
            f"线性频率：omega_s={mode_frequencies['short']:.5f}、"
            f"omega_l={mode_frequencies['long']:.5f}、"
            f"omega_v={mode_frequencies['vertical']:.5f} rad/TU\n"
            "三频不可约，谱峰落在三个模态频率上即为三频拟周期\n"
            "（没有周期闭合，谱上也没有倍频梳）\n"
            f"设计弧取 {design_days:.0f} 天，是有限弧长的星历修正，\n"
            "不是长期有界保证。长期驻留要靠 control_orbit 做保持。"
        ),
        va="top",
        fontsize=9,
        linespacing=1.6,
    )

    figure.suptitle(f"{point.upper()} 三频李萨如：设计轨迹、投影与频率谱", fontsize=14)
    figure.tight_layout()
    return figure


def main() -> None:
    parser = argparse.ArgumentParser(description="L4/L5 三频李萨如示例（设计 + 可视化 + 频率谱）")
    parser.add_argument("--save", action="store_true", help="存为 PNG 而非交互式显示")
    parser.add_argument(
        "--design-days", type=float, default=180.0, help="星历修正弧长（天），缺省 180"
    )
    parser.add_argument(
        "--spectrum-days", type=float, default=730.0, help="频率谱弧长（天），缺省 730"
    )
    parser.add_argument(
        "--amplitude-in", type=float, default=20000.0, help="面内振幅（km），缺省 20000"
    )
    parser.add_argument(
        "--amplitude-out", type=float, default=6000.0, help="面外振幅（km），缺省 6000"
    )
    parser.add_argument(
        "--log-level", default="WARNING", help="日志级别（DEBUG/INFO/WARNING/ERROR）"
    )
    args = parser.parse_args()
    if not all(
        np.isfinite([args.design_days, args.spectrum_days, args.amplitude_in, args.amplitude_out])
    ):
        parser.error("时长与振幅必须是有限值")
    if args.design_days <= 0.0:
        parser.error("--design-days 必须为正")
    if args.spectrum_days < 180.0:
        parser.error("--spectrum-days 不得短于 180 天，否则面内长周期峰与零频分不开")
    if args.amplitude_in <= 0.0 or args.amplitude_out <= 0.0:
        parser.error("--amplitude-in 与 --amplitude-out 必须为正")

    from e2m2e.tools.logging import configure_logging

    configure_logging(level=args.log_level)

    print("=" * 60)
    print("e2m2e L4/L5 三频李萨如示例")
    print("=" * 60)

    if args.save:
        import matplotlib

        matplotlib.use("Agg")

    from e2m2e.algorithm.family import earth_moon_system

    mode_frequencies = linear_mode_frequencies(earth_moon_system().mu)

    for point in ("l4", "l5"):
        print(
            f"\n{point.upper()}：面内 {args.amplitude_in:.0f} km，面外 {args.amplitude_out:.0f} km"
        )
        designed = design_arc(point, args.amplitude_in, args.amplitude_out, args.design_days)
        displacement = cr3bp_displacement(
            point, args.amplitude_in, args.amplitude_out, args.spectrum_days
        )
        in_plane, vertical, _resolution = diagnose_spectrum(displacement, mode_frequencies)
        figure = plot_point(
            point,
            designed,
            in_plane,
            vertical,
            mode_frequencies,
            args.amplitude_in,
            args.amplitude_out,
            args.design_days,
            args.spectrum_days,
        )
        if args.save:
            path = _OUT_DIR / f"main_triangular_lissajous_{point}.png"
            figure.savefig(str(path), dpi=150, bbox_inches="tight", pad_inches=0.1)
            print(f"   已保存 {path}")

    print(
        "\n包络：l4 的 amplitude_in 为 (0, 100000] km，l5 为 (0, 95000] km，"
        "两者共用 amplitude_out 的 (0, 76000] km（ADR 0071）。"
    )
    print(
        "近 1:1 共振（omega_v 比 omega_s 高 4.77%）收窄 KAM 收敛域（ADR 0075），是动力学风险，"
        "与频率谱分辨无关。"
    )

    if not args.save:
        import matplotlib.pyplot as plt

        plt.show()

    print("\n" + "=" * 60)
    print("示例完成！")
    print("=" * 60)


if __name__ == "__main__":
    main()
