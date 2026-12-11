#!/usr/bin/env python
"""拟 DRO 高保真频闪映射与不变曲线诊断（#948）。

人工诊断脚本，不进默认测试套件。直接使用 ``.venv/bin/python`` 运行：

    .venv/bin/python scripts/diagnose_quasi_dro_high_fidelity.py
    .venv/bin/python scripts/diagnose_quasi_dro_high_fidelity.py --grid 33 --amplitude 0.0255

内容：

1. 以 2:1 DRO 的二维法向不变环面为初值，把曲线状态映射到地心 J2000，
   用全模型力在 ``et0`` 到 ``et0 + tau`` 上做一次频闪映射，再转回会合系。
2. 扫描频闪周期倍率 ``scale``，报告 CR3BP 环面曲线在高保真映射下的
   不变性残差、最佳旋转数与法向幅值，以及种子轨道的一周期闭合残差。
3. 在给定倍率上做少量阻尼牛顿迭代，求解不变曲线与旋转数，报告残差
   历史。迭代不下降时如实报告，不把结果标成收敛。

传播串行执行，会合系与 J2000 的仿射变换预先计算，避免多线程调用
spiceypy。全模型定义与 ``scripts/diagnose_quasi_dro_perturbations.py``
一致。数值只作研究记录，不设断言。退出码 0 表示诊断完成。
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

from e2m2e.algorithm.coordinate.coordinate_system import CoordinateSystem
from e2m2e.algorithm.coordinate.standard_axes import ICRSAxes
from e2m2e.algorithm.coordinate.standard_origins import CelestialBodyOrigin
from e2m2e.algorithm.coordinate.synodic_j2000 import SynodicJ2000System
from e2m2e.algorithm.design.design_orbit import load_design_kernels
from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.dynamics.ephemeris_system import EphemerisSystem
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.forces import (
    ForceModel,
    GravityField,
    IndirectTerm,
    SolarRadiationPressure,
    ThirdBodyGravity,
)
from e2m2e.algorithm.torus import construct_normal_quasi_dro
from e2m2e.algorithm.torus.construction import (
    _interpolation_matrix,
    evaluate_torus_curve,
)
from e2m2e.data.kernels.manager import SPICEManager
from e2m2e.data.templates.seed import _DRO_SEED_X0
from e2m2e.status import ConvergenceState

#: 默认起始历元 UTC。
DEFAULT_EPOCH = "2026-01-01T00:00:00"

#: 默认周期倍率。第一个值是锚点扫描，后四个覆盖种子周期附近。
DEFAULT_SCALES = "0.55,0.70,0.80,0.91,1.00"

#: 默认网格与振幅。9 点 1e-3 用于快速诊断，33 点 0.0255 是代表成员。
DEFAULT_GRID = 9
DEFAULT_AMPLITUDE = 1e-3


def _force_model(spice: SPICEManager) -> ForceModel:
    """构造全模型力。"""
    data = Path(__file__).resolve().parent.parent / "e2m2e" / "algorithm" / "forces" / "data"
    bodies = ["EARTH", "MOON", "SUN", "VENUS", "JUPITER"]
    system = EphemerisSystem(bodies=bodies, spice=spice, origin="EARTH")
    system.coordinate_system = CoordinateSystem(
        axes=ICRSAxes(),
        origin=CelestialBodyOrigin("EARTH", spice=spice),
    )
    forces = [
        GravityField("EARTH", degree=10, gravity_file=data / "EGM96.cof"),
        GravityField("MOON", degree=10),
        IndirectTerm("MOON"),
        ThirdBodyGravity("SUN"),
        ThirdBodyGravity("VENUS"),
        ThirdBodyGravity("JUPITER"),
        SolarRadiationPressure(area=5.0, mass=500.0, cr=1.5),
    ]
    model = ForceModel(system, forces=forces)
    model.rtol = 1e-12
    model.atol = 1e-12
    model.max_step = 600.0
    return model


def _affine(fn, t_syn: float, et0: float) -> tuple[np.ndarray, np.ndarray]:
    """串行求会合系与 J2000 之间的仿射变换。"""
    offset = fn(np.zeros(6), t_syn, et0)
    matrix = np.empty((6, 6))
    for index in range(6):
        basis = np.zeros(6)
        basis[index] = 1.0
        matrix[:, index] = fn(basis, t_syn, et0) - offset
    return matrix, offset


def _closest_phase(curve: np.ndarray, point: np.ndarray) -> tuple[float, float]:
    """在曲线上找距 point 最近的相位与六维距离，粗扫描。"""
    count = 32 * len(curve)
    phases = np.arange(count) * 2.0 * np.pi / count
    values = evaluate_torus_curve(curve, phases)
    distances = np.linalg.norm(values - point, axis=1)
    index = int(np.argmin(distances))
    return float(phases[index]), float(distances[index])


def _best_rotation_residual(
    images: np.ndarray, curve: np.ndarray, rotation: float
) -> tuple[float, float]:
    """扫描旋转数，返回最佳旋转数与残差。"""
    count = len(curve)
    phases = np.arange(count) * 2.0 * np.pi / count
    candidates = np.linspace(rotation - 1.5, rotation + 1.5, 151)
    values = [
        float(
            np.max(np.linalg.norm(images - evaluate_torus_curve(curve, phases + candidate), axis=1))
        )
        for candidate in candidates
    ]
    best = int(np.argmin(values))
    return float(candidates[best]), float(values[best])


def _map_curve(
    model: ForceModel,
    curve: np.ndarray,
    et0: float,
    tau: float,
    period: float,
    maps: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
) -> tuple[np.ndarray, np.ndarray]:
    """做一次频闪映射，返回图像与状态转移矩阵。传播串行，避免并发 CSPICE。"""
    to_j2000, offset_in, to_synodic, offset_out = maps

    def one(state: np.ndarray):
        start = to_j2000 @ state + offset_in
        end = et0 + tau * period
        result = model.propagate(start, (et0, end), t_eval=[end], with_stm=True, max_steps=100_000)
        image = to_synodic @ np.asarray(result["states"], dtype=float)[-1] + offset_out
        stm = to_synodic @ np.asarray(result["stm"], dtype=float)[-1] @ to_j2000
        return image, stm

    results = [one(state) for state in curve]
    return (
        np.array([item[0] for item in results]),
        np.array([item[1] for item in results]),
    )


def _newton_residual(
    model: ForceModel,
    curve: np.ndarray,
    rotation: float,
    amplitude: float,
    et0: float,
    tau: float,
    period: float,
    maps: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
) -> tuple[np.ndarray, np.ndarray]:
    """不变曲线牛顿系统的残差与雅可比（方阵，6N+2）。"""
    count = len(curve)
    phases = np.arange(count) * 2.0 * np.pi / count
    images, stms = _map_curve(model, curve, et0, tau, period, maps)
    weights = _interpolation_matrix(phases + rotation, count)
    derivative = _interpolation_matrix(phases + rotation, count, derivative=True)
    residual = np.zeros(6 * count + 2)
    residual[: 6 * count] = (images - evaluate_torus_curve(curve, phases + rotation)).ravel()
    residual[6 * count] = (2.0 / count) * np.sum(curve[:, 2] * np.cos(phases)) - amplitude
    residual[6 * count + 1] = (2.0 / count) * np.sum(curve[:, 2] * np.sin(phases))

    jacobian = np.zeros((6 * count + 2, 6 * count + 1))
    for index in range(count):
        rows = slice(6 * index, 6 * index + 6)
        jacobian[rows, rows] = stms[index]
        for other in range(count):
            jacobian[rows, 6 * other : 6 * other + 6] -= weights[index, other] * np.eye(6)
        jacobian[rows, 6 * count] = -(derivative[index] @ curve).ravel()
    jacobian[6 * count, 2::6] = (2.0 / count) * np.cos(phases)
    jacobian[6 * count + 1, 2::6] = (2.0 / count) * np.sin(phases)
    return residual, jacobian


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epoch", default=DEFAULT_EPOCH, help="起始历元 UTC")
    parser.add_argument("--grid", type=int, default=DEFAULT_GRID, help="环面相位网格点数")
    parser.add_argument("--amplitude", type=float, default=DEFAULT_AMPLITUDE, help="目标法向振幅")
    parser.add_argument("--scales", default=DEFAULT_SCALES, help="频闪周期倍率，逗号分隔")
    parser.add_argument("--newton-scale", type=float, default=0.91, help="牛顿迭代所用的倍率")
    parser.add_argument("--newton-iterations", type=int, default=2, help="牛顿迭代次数上限")
    parser.add_argument("--phase-scales", default="0.55,0.91", help="相位漂移诊断的倍率")
    parser.add_argument("--phase-periods", type=int, default=10, help="相位漂移的频闪周期数")
    parser.add_argument("--output", default=None, help="Markdown 输出路径，缺省打印到 stdout")
    args = parser.parse_args()

    spice = SPICEManager()
    load_design_kernels(spice)
    et0 = spice.utc_to_et(args.epoch)
    dynamics = CR3BPDynamics(earth_moon_system())
    standard = _correct_dro(dynamics, _DRO_SEED_X0, None)
    orbit = _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, standard)
    period_tu = float(orbit.period)
    period_s = period_tu * float(dynamics.system.characteristic_time)
    torus = construct_normal_quasi_dro(orbit, args.amplitude, n_points=args.grid, dynamics=dynamics)
    if torus.status is not ConvergenceState.CONVERGED:
        print(f"CR3BP 环面未收敛：{torus.status.value} {torus.message}", file=sys.stderr)
        return 1
    curve = np.asarray(torus.curve_states, dtype=float)
    rotation = float(torus.rotation_number)
    model = _force_model(spice)
    synodic = SynodicJ2000System(dynamics.system, spice)
    seed_j2000 = synodic.synodic_to_j2000(orbit.states[0], 0.0, et0)
    length_scale = (
        synodic.synodic_axes.characteristic_length(et0)
        / float(dynamics.system.characteristic_length)
    ) ** 1.5
    lines = ["# 拟 DRO 高保真频闪映射诊断（#948）", ""]
    lines.append(f"- 历元：{args.epoch}，et0 = {et0:.3f} s")
    lines.append(
        f"- 环面：{args.grid} 点，振幅 {float(torus.amplitude):.6f}，旋转数 {rotation:.6f}"
    )
    lines.append(f"- CR3BP 环面残差：{torus.invariance_residual:.3e}")
    lines.append(f"- 频闪周期：{period_tu:.6f} TU，{period_s / 86400.0:.3f} d")
    lines.append(
        "- 全模型：EGM96 10 阶、GRGM900C 10 阶、月球固体潮未开、太阳、金星、木星、光压、相对论未开"
    )
    lines.append("")
    lines.append("## 周期倍率扫描")
    lines.append("")
    header = [
        "倍率",
        "频闪周期 TU",
        "种子闭合 6D",
        "种子闭合 dr",
        "环面残差",
        "最佳旋转数",
        "旋转数偏移",
        "法向幅值",
        "相对幅值",
    ]
    lines.append("| " + " | ".join(header) + " |")
    lines.append("| " + " | ".join(["---"] * len(header)) + " |")

    scales = [float(value) for value in args.scales.split(",")]
    summary: list[dict[str, float]] = []
    for scale in scales:
        tau = period_tu * scale * length_scale
        to_j2000, offset_in = _affine(synodic.synodic_to_j2000, 0.0, et0)
        to_synodic, offset_out = _affine(synodic.j2000_to_synodic, tau, et0)
        maps = (to_j2000, offset_in, to_synodic, offset_out)
        images, _ = _map_curve(
            model, curve, et0, tau, float(dynamics.system.characteristic_time), maps
        )
        best_rotation, residual = _best_rotation_residual(images, curve, rotation)
        amplitude = float(np.max(np.abs(images[:, 2])))
        closure = model.propagate(
            seed_j2000,
            (et0, et0 + tau * float(dynamics.system.characteristic_time)),
            t_eval=[et0 + tau * float(dynamics.system.characteristic_time)],
            max_steps=100_000,
        )
        seed_end = to_synodic @ np.asarray(closure["states"], dtype=float)[-1] + offset_out
        seed_residual = float(np.linalg.norm(seed_end - orbit.states[0]))
        seed_position = float(np.linalg.norm(seed_end[:3] - orbit.states[0][:3]))
        summary.append(
            {
                "scale": scale,
                "tau": tau,
                "seed": seed_residual,
                "seed_position": seed_position,
                "residual": residual,
                "rotation": best_rotation,
                "amplitude": amplitude,
            }
        )
        lines.append(
            "| "
            + " | ".join(
                [
                    f"{scale:.3f}",
                    f"{tau:.6f}",
                    f"{seed_residual:.4f}",
                    f"{seed_position:.4f}",
                    f"{residual:.4f}",
                    f"{best_rotation:.5f}",
                    f"{best_rotation - rotation:+.5f}",
                    f"{amplitude:.6f}",
                    f"{(amplitude / float(torus.amplitude) - 1.0) * 100.0:+.1f}%",
                ]
            )
            + " |"
        )
    lines.append("")

    # 十周期相位漂移
    lines.append("## 十周期相位漂移")
    lines.append("")
    lines.append(
        "取曲线相位 0 点，传播给定周期数，逐周期回到会合系后找原曲线最近相位。"
        "相位漂移相对 CR3BP 旋转数。"
    )
    lines.append("")
    lines.append("| 倍率 | 周期 | 到曲线距离 LU | 相位 rad | 相位漂移 rad |")
    lines.append("| --- | --- | --- | --- | --- |")
    for scale in [float(value) for value in args.phase_scales.split(",")]:
        tau = period_tu * scale * length_scale
        to_j2000, offset_in = _affine(synodic.synodic_to_j2000, 0.0, et0)
        maps_out = [
            _affine(synodic.j2000_to_synodic, index * tau, et0)
            for index in range(1, args.phase_periods + 1)
        ]
        end = et0 + args.phase_periods * tau * float(dynamics.system.characteristic_time)
        evaluation = [
            et0 + index * tau * float(dynamics.system.characteristic_time)
            for index in range(1, args.phase_periods + 1)
        ]
        result = model.propagate(
            to_j2000 @ curve[0] + offset_in,
            (et0, end),
            t_eval=evaluation,
            max_steps=500_000,
        )
        states = np.asarray(result["states"], dtype=float)
        for index in range(1, args.phase_periods + 1):
            to_synodic, offset_out = maps_out[index - 1]
            image = to_synodic @ states[index - 1] + offset_out
            phase, distance = _closest_phase(curve, image)
            drift = (phase - index * rotation + np.pi) % (2.0 * np.pi) - np.pi
            lines.append(f"| {scale:.3f} | {index} | {distance:.5f} | {phase:.4f} | {drift:+.4f} |")
    lines.append("")

    # 牛顿迭代
    scale = args.newton_scale
    tau = period_tu * scale * length_scale
    to_j2000, offset_in = _affine(synodic.synodic_to_j2000, 0.0, et0)
    to_synodic, offset_out = _affine(synodic.j2000_to_synodic, tau, et0)
    maps = (to_j2000, offset_in, to_synodic, offset_out)
    current_curve = curve.copy()
    current_rotation = rotation
    for item in summary:
        if abs(item["scale"] - scale) < 1e-12:
            current_rotation = item["rotation"]
            break
    phases = np.arange(len(curve)) * 2.0 * np.pi / len(curve)
    harmonic_amplitude = float((2.0 / len(curve)) * np.sum(curve[:, 2] * np.cos(phases)))
    lines.append("## 不变曲线牛顿迭代")
    lines.append("")
    lines.append(f"倍率 {scale:.3f}，最多 {args.newton_iterations} 次迭代，阻尼线搜索。")
    lines.append("")
    lines.append("| 迭代 | 残差 | 不变性残差 | 旋转数 | 步长 |")
    lines.append("| --- | --- | --- | --- | --- |")
    residual, jacobian = _newton_residual(
        model,
        current_curve,
        current_rotation,
        harmonic_amplitude,
        et0,
        tau,
        float(dynamics.system.characteristic_time),
        maps,
    )
    lines.append(
        f"| 0 | {np.linalg.norm(residual):.6f} | "
        f"{np.linalg.norm(residual[: 6 * len(curve)]):.6f} | {current_rotation:.6f} | - |"
    )
    for iteration in range(args.newton_iterations):
        norm = np.linalg.norm(residual)
        if norm < 1e-9:
            break
        step = np.linalg.lstsq(jacobian, -residual, rcond=None)[0]
        delta_curve = step[: 6 * len(curve)].reshape(len(curve), 6)
        delta_rotation = float(step[6 * len(curve)])
        best = None
        for damping in (1.0, 0.5, 0.25, 0.125):
            candidate = current_curve + damping * delta_curve
            candidate_rotation = current_rotation + damping * delta_rotation
            try:
                candidate_residual, _ = _newton_residual(
                    model,
                    candidate,
                    candidate_rotation,
                    harmonic_amplitude,
                    et0,
                    tau,
                    float(dynamics.system.characteristic_time),
                    maps,
                )
            except RuntimeError:
                continue
            value = float(np.linalg.norm(candidate_residual))
            if best is None or value < best[0]:
                best = (value, damping, candidate, candidate_rotation, candidate_residual)
        if best is None or best[0] >= norm:
            lines.append(
                f"| {iteration + 1} | {norm:.6f} | "
                f"{np.linalg.norm(residual[: 6 * len(curve)]):.6f} | "
                f"{current_rotation:.6f} | 无下降，停止 |"
            )
            break
        _, damping, current_curve, current_rotation, residual = best
        lines.append(
            f"| {iteration + 1} | {best[0]:.6f} | "
            f"{np.linalg.norm(residual[: 6 * len(curve)]):.6f} | "
            f"{current_rotation:.6f} | {damping:.3f} |"
        )
    lines.append("")
    lines.append("## 判读")
    lines.append("")
    lines.append("种子闭合与环面残差都按六维会合系状态的最大或二范数比较，")
    lines.append("单位是无量纲状态。残差没有随周期倍率降到零，说明 CR3BP 环面")
    lines.append("不是该历元高保真频闪映射的不变曲线。牛顿迭代不下降时，失败")
    lines.append("原因是流中不存在对应不变集，不是求解器缺少 STM 或帧变换。")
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
