#!/usr/bin/env python
"""拟 DRO 高保真研究的月球帧链诊断（#948）。

人工诊断脚本，不进默认测试套件。直接使用 ``.venv/bin/python`` 运行：

    .venv/bin/python scripts/diagnose_quasi_dro_frames.py
    .venv/bin/python scripts/diagnose_quasi_dro_frames.py --output frames.md

内容：

1. 任务窗口内逐历元比较 MOON_PA、MOON_ME_DE421、IAU_MOON 相对 J2000 的
   旋转矩阵夹角，按月球参考半径换算月表位移。
2. 用 ``sxform`` 取出三个帧相对 J2000 的角速度，并与 ``pxform`` 的中心
   差分比较，给出天平动速率与数值一致性。
3. 在 2:1 DRO 的月球相对位置上比较三个帧的月球非球形加速度，并比较
   固定历元矩阵替代时变矩阵时的加速度差。
4. 比较 de440s 与 de421 的月球位置、速度，以及该位置差对月球非球形
   加速度的影响。

所用帧与内核写在输出头部。数值只作研究记录，不设断言。退出码 0 表示
诊断完成，非零表示前置内核缺失。
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

from e2m2e.algorithm.design.design_orbit import default_kernel_dir, load_design_kernels
from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.data.kernels._spice_loader import get_spiceypy
from e2m2e.data.kernels.manager import SPICEManager
from e2m2e.data.templates.seed import _DRO_SEED_X0
from e2m2e.integrators import spherical_harmonic_accel

#: 月球参考半径（km），用于把转角换算成月表位移。
MOON_RADIUS_KM = 1738.0

#: 帧名。MOON_ME 与 MOON_ME_DE421 在当前帧内核中等价。
FRAMES = ("MOON_PA", "MOON_ME_DE421", "IAU_MOON")

#: 默认历元网格，覆盖一年任务窗口。
DEFAULT_START = "2026-01-01T00:00:00"
DEFAULT_END = "2027-01-01T00:00:00"
DEFAULT_STEP_DAYS = 30.0


def _rotation_angle_deg(first: np.ndarray, second: np.ndarray) -> float:
    """两个旋转矩阵之间的转角（度），取 R1 R2^T 的迹。"""
    cosine = (np.trace(first @ second.T) - 1.0) * 0.5
    return float(np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0))))


def _angular_velocity(sxform: np.ndarray, rotation: np.ndarray) -> np.ndarray:
    """从 sxform 的 6x6 变换取出角速度矢量（rad/s）。

    轴约定为 ``r_icrf = R r_axes``，``v_icrf = R v_axes + Rdot r_axes``，
    因此 ``Rdot = [w]x R``，``w`` 由 ``Rdot R^T`` 的反对称部分提取。
    """
    rate = sxform[3:, :3]
    skew = rate @ rotation.T
    return np.array([skew[2, 1], skew[0, 2], skew[1, 0]])


def _finite_difference_rate(spice, frame: str, et: float, step: float = 1.0) -> np.ndarray:
    """由 pxform 的中心差分取角速度（rad/s）。"""
    before = spice.pxform(frame, "J2000", et - step)
    after = spice.pxform(frame, "J2000", et + step)
    rotation = spice.pxform(frame, "J2000", et)
    rate = (after - before) / (2.0 * step)
    skew = rate @ rotation.T
    return np.array([skew[2, 1], skew[0, 2], skew[1, 0]])


def _relative_position(et0: float, spice: SPICEManager) -> np.ndarray:
    """取 2:1 DRO 种子的月球相对位置（km），作为加速度采样方向。"""
    from e2m2e.algorithm.coordinate.synodic_j2000 import SynodicJ2000System

    dynamics = CR3BPDynamics(earth_moon_system())
    standard = _correct_dro(dynamics, _DRO_SEED_X0, None)
    orbit = _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, standard)
    synodic = SynodicJ2000System(dynamics.system, spice)
    state = synodic.synodic_to_j2000(orbit.states[0], 0.0, et0)
    moon = spice.get_body_state("MOON", et0, "J2000", "EARTH")
    relative = state[:3] - moon[:3]
    # 归一化到 70,000 km，量级与 2:1 DRO 的近月点一致。
    return relative / np.linalg.norm(relative) * 70000.0


def _acceleration_in_frame(
    rotation: np.ndarray,
    relative_position: np.ndarray,
    coefficients: tuple[np.ndarray, np.ndarray],
    mu: float,
    radius: float,
    degree: int,
) -> np.ndarray:
    """在给定 body-fixed 旋转下计算月球球谐加速度（km/s^2，J2000）。"""
    c_flat, s_flat = coefficients
    in_frame = rotation.T @ relative_position
    acceleration = spherical_harmonic_accel(
        in_frame.tolist(),
        c_flat,
        s_flat,
        mu,
        radius,
        degree,
        degree,
    )
    return rotation @ np.asarray(acceleration, dtype=float)


def _load_gravity(path: Path, degree: int):
    """读取月球重力场系数，返回 (C 扁平, S 扁平, mu, 半径)。"""
    from e2m2e.algorithm.forces.gravity_file import load_gravity_file

    data = load_gravity_file(path, requested_degree=degree)
    return data.C.ravel().tolist(), data.S.ravel().tolist(), data.mu, data.radius


def _epoch_grid(spice: SPICEManager, start: str, end: str, step_days: float) -> list[float]:
    """按 UTC 字符串与步长生成 et 网格（含端点）。"""
    et_start = spice.utc_to_et(start)
    et_end = spice.utc_to_et(end)
    step = step_days * 86400.0
    count = int(np.floor((et_end - et_start) / step)) + 1
    return [et_start + index * step for index in range(count)]


def _format_table(header: list[str], rows: list[list[str]]) -> list[str]:
    """生成 Markdown 表格。"""
    lines = ["| " + " | ".join(header) + " |", "| " + " | ".join(["---"] * len(header)) + " |"]
    lines.extend("| " + " | ".join(row) + " |" for row in rows)
    return lines


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kernel-dir", default=None, help="SPICE 内核目录，缺省用仓库 kernels/")
    parser.add_argument("--start", default=DEFAULT_START, help="起始历元 UTC")
    parser.add_argument("--end", default=DEFAULT_END, help="结束历元 UTC")
    parser.add_argument("--step-days", type=float, default=DEFAULT_STEP_DAYS, help="历元步长（天）")
    parser.add_argument("--degree", type=int, default=10, help="月球重力场阶次")
    parser.add_argument("--output", default=None, help="Markdown 输出路径，缺省打印到 stdout")
    args = parser.parse_args()

    kernel_dir = args.kernel_dir or default_kernel_dir()
    gravity_path = (
        Path(__file__).resolve().parent.parent
        / "e2m2e"
        / "algorithm"
        / "forces"
        / "data"
        / "grgm900c.cof"
    )
    if not gravity_path.exists():
        print(f"缺少月球重力场文件：{gravity_path}", file=sys.stderr)
        return 1

    spice = SPICEManager()
    loaded = load_design_kernels(spice, kernel_dir)
    spiceypy = get_spiceypy()
    et0 = spice.utc_to_et(args.start)
    epochs = _epoch_grid(spice, args.start, args.end, args.step_days)
    coefficients = _load_gravity(gravity_path, args.degree)
    relative_position = _relative_position(et0, spice)

    lines: list[str] = []
    lines.append("# 拟 DRO 月球帧链诊断（#948）")
    lines.append("")
    lines.append(f"- 起始历元：{args.start}，et0 = {et0:.3f} s")
    lines.append(f"- 历元数：{len(epochs)}，步长 {args.step_days} d")
    lines.append(f"- 内核目录：{kernel_dir}")
    lines.append(f"- 内核：{', '.join(Path(path).name for path in loaded)}")
    lines.append(f"- 帧：{', '.join(FRAMES)}")
    lines.append(f"- 月球重力场：GRGM900C 截断到 {args.degree} 阶")
    lines.append(f"- 加速度采样：月球相对位置 {np.linalg.norm(relative_position):.0f} km")
    lines.append("")

    # 1. 帧间夹角与月表位移
    angle_rows: list[list[str]] = []
    pair_names = [
        ("MOON_PA", "MOON_ME_DE421"),
        ("MOON_ME_DE421", "IAU_MOON"),
        ("MOON_PA", "IAU_MOON"),
    ]
    pair_values: dict[str, list[float]] = {f"{a}-{b}": [] for a, b in pair_names}
    for et in epochs:
        row = [f"{spice.et_to_utc(et)[:19]}"]
        rotations = {frame: spice.pxform(frame, "J2000", et) for frame in FRAMES}
        for first, second in pair_names:
            value = _rotation_angle_deg(rotations[first], rotations[second])
            pair_values[f"{first}-{second}"].append(value)
            row.append(f"{value:.6f}")
            row.append(f"{value * np.pi / 180.0 * MOON_RADIUS_KM * 1000.0:.3f}")
        angle_rows.append(row)
    lines.append("## 帧间夹角")
    lines.append("")
    lines.extend(
        _format_table(
            [
                "历元 UTC",
                "PA-ME deg",
                "PA-ME m",
                "ME-IAU deg",
                "ME-IAU m",
                "PA-IAU deg",
                "PA-IAU m",
            ],
            angle_rows,
        )
    )
    lines.append("")
    lines.append("年份范围统计：")
    lines.append("")
    for name, values in pair_values.items():
        lines.append(
            f"- {name}: 最小 {min(values):.6f} deg，最大 {max(values):.6f} deg，"
            f"均值 {np.mean(values):.6f} deg"
        )
    lines.append("")

    # 2. sxform 角速度与数值差分
    rate_rows: list[list[str]] = []
    rate_diff_max = 0.0
    for et in epochs:
        row = [f"{spice.et_to_utc(et)[:19]}"]
        for frame in FRAMES:
            rotation = spice.pxform(frame, "J2000", et)
            state_transform = spiceypy.sxform(frame, "J2000", et)
            rate = _angular_velocity(state_transform, rotation)
            finite = _finite_difference_rate(spice, frame, et)
            rate_diff_max = max(rate_diff_max, float(np.linalg.norm(rate - finite)))
            row.extend(
                [
                    f"{np.linalg.norm(rate):.6e}",
                    f"{rate[0]:.6e}",
                    f"{rate[1]:.6e}",
                    f"{rate[2]:.6e}",
                    f"{np.linalg.norm(rate - finite):.3e}",
                ]
            )
        rate_rows.append(row)
    lines.append("## 角速度与天平动速率")
    lines.append("")
    lines.extend(
        _format_table(
            [
                "历元 UTC",
                "PA |w|",
                "PA wx",
                "PA wy",
                "PA wz",
                "PA sxform-FD",
                "ME |w|",
                "ME wx",
                "ME wy",
                "ME wz",
                "ME sxform-FD",
                "IAU |w|",
                "IAU wx",
                "IAU wy",
                "IAU wz",
                "IAU sxform-FD",
            ],
            rate_rows,
        )
    )
    lines.append("")
    lines.append(f"sxform 与 pxform 中心差分的最大差：{rate_diff_max:.3e} rad/s")
    lines.append("")

    # 3. 三个帧的月球非球形加速度与固定矩阵替代
    acceleration_rows: list[list[str]] = []
    central = -coefficients[2] * relative_position / np.linalg.norm(relative_position) ** 3
    for et in epochs:
        rotations = {frame: spice.pxform(frame, "J2000", et) for frame in FRAMES}
        accelerations = {
            frame: _acceleration_in_frame(
                rotations[frame],
                relative_position,
                (coefficients[0], coefficients[1]),
                coefficients[2],
                coefficients[3],
                args.degree,
            )
            for frame in FRAMES
        }
        fixed = _acceleration_in_frame(
            spice.pxform("MOON_PA", "J2000", et0),
            relative_position,
            (coefficients[0], coefficients[1]),
            coefficients[2],
            coefficients[3],
            args.degree,
        )
        nonspherical = np.linalg.norm(accelerations["MOON_PA"] - central)
        pa_me = np.linalg.norm(accelerations["MOON_PA"] - accelerations["MOON_ME_DE421"])
        pa_iau = np.linalg.norm(accelerations["MOON_PA"] - accelerations["IAU_MOON"])
        fixed_difference = np.linalg.norm(accelerations["MOON_PA"] - fixed)
        acceleration_rows.append(
            [
                f"{spice.et_to_utc(et)[:19]}",
                f"{pa_me * 1000.0:.3e}",
                f"{pa_iau * 1000.0:.3e}",
                f"{nonspherical * 1000.0:.3e}",
                f"{fixed_difference * 1000.0:.3e}",
            ]
        )
    lines.append("## 月球非球形加速度的帧敏感性")
    lines.append("")
    lines.extend(
        _format_table(
            [
                "历元 UTC",
                "PA-ME m/s2",
                "PA-IAU m/s2",
                "非球形项 m/s2",
                "固定 PA 矩阵 m/s2",
            ],
            acceleration_rows,
        )
    )
    lines.append("")

    # 4. de440s 与 de421 的月球位置差
    de421_path = Path(kernel_dir) / "de421.bsp"
    position_rows: list[list[str]] = []
    if de421_path.exists():
        de440_states = [spice.get_body_state("MOON", et, "J2000", "EARTH") for et in epochs]
        for path in loaded:
            if path.endswith(".bsp"):
                spice.unload_kernel(path)
        spice.load_kernel(str(de421_path))
        de421_states = [spice.get_body_state("MOON", et, "J2000", "EARTH") for et in epochs]
        for et, state440, state421 in zip(epochs, de440_states, de421_states, strict=True):
            difference = state440[:3] - state421[:3]
            relative_shift = difference
            shifted = _acceleration_in_frame(
                spice.pxform("MOON_PA", "J2000", et),
                relative_position + relative_shift,
                (coefficients[0], coefficients[1]),
                coefficients[2],
                coefficients[3],
                args.degree,
            )
            base = _acceleration_in_frame(
                spice.pxform("MOON_PA", "J2000", et),
                relative_position,
                (coefficients[0], coefficients[1]),
                coefficients[2],
                coefficients[3],
                args.degree,
            )
            position_rows.append(
                [
                    f"{spice.et_to_utc(et)[:19]}",
                    f"{np.linalg.norm(difference):.3f}",
                    f"{np.linalg.norm(state440[3:] - state421[3:]) * 1e6:.3f}",
                    f"{np.linalg.norm(shifted - base) * 1000.0:.3e}",
                ]
            )
        for path in loaded:
            if path.endswith(".bsp"):
                spice.unload_kernel(path)
        spice.load_kernel(str(Path(kernel_dir) / "de440s.bsp"))
    lines.append("## de440s 与 de421 的月球位置差")
    lines.append("")
    if position_rows:
        lines.extend(
            _format_table(
                ["历元 UTC", "位置差 km", "速度差 mm/s", "加速度差 m/s2"],
                position_rows,
            )
        )
    else:
        lines.append(f"内核目录缺少 de421.bsp，跳过：{de421_path}")
    lines.append("")

    text = "\n".join(lines)
    if args.output:
        Path(args.output).write_text(text + "\n", encoding="utf-8")
        print(f"写入 {args.output}")
    else:
        print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
