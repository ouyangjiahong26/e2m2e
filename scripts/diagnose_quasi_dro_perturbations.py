#!/usr/bin/env python
"""拟 DRO 高保真研究的扰动预算与相对运动诊断（#948）。

人工诊断脚本，不进默认测试套件。直接使用 ``.venv/bin/python`` 运行：

    .venv/bin/python scripts/diagnose_quasi_dro_perturbations.py
    .venv/bin/python scripts/diagnose_quasi_dro_perturbations.py --output budget.md

内容：

1. 以 2:1 DRO 的 33 点 0.0255 法向分支成员为对象，在相位 1.5 pi 取截面
   状态，映射到地心 J2000。
2. 以地球、月球、太阳质点引力为基准，逐项启用地球非球形引力、月球非球形
   引力、月球固体潮、地球固体潮、金星、木星、光压、相对论修正与全模型，
   记录加速度增量、一周期与十周期的位置差与速度差。
3. 用同一初值附近的 10 km 邻近航天器记录相对状态差，判断各力项对相对
   运动的影响。
4. 差分光压：目标面质比 0.01 m^2/kg，邻近航天器 0.02 m^2/kg，比较 1、10、
   1000 km 初始间隔的相对漂移。

基准与口径写在输出头部。调用方数值与文献值按 ADR 0055 只记录并人工
对照，不进入断言。退出码 0 表示诊断完成。
"""

from __future__ import annotations

import argparse
import math
import sys
import time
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
    ConicalShadowModel,
    ForceModel,
    GravityField,
    IndirectTerm,
    PointMassGravity,
    RelativisticCorrection,
    SolarRadiationPressure,
    ThirdBodyGravity,
)
from e2m2e.algorithm.torus import construct_normal_quasi_dro
from e2m2e.algorithm.torus.construction import evaluate_torus_curve
from e2m2e.data.kernels.manager import SPICEManager
from e2m2e.data.templates.seed import _DRO_SEED_X0

#: 默认起始历元 UTC。
DEFAULT_EPOCH = "2026-01-01T00:00:00"

#: 代表成员的网格与振幅。0.0255 是 33 点在默认容差下可达的收敛振幅，
#: 161 点 0.029 是 issue #947 的验收成员，构造耗时以小时计。
DEFAULT_GRID = 33
DEFAULT_AMPLITUDE = 0.0255

#: 调用方法向初相，对应本仓 2:1 DRO 种子的物理 +z 峰值。
SECTION_PHASE_Z = 1.5 * math.pi

#: 基准模型中的天体。
BASE_BODIES = ["EARTH", "MOON", "SUN"]

#: 邻近航天器的初始间隔（km）。
DEPUTY_SEPARATION_KM = 10.0

#: 差分光压实验的初始间隔（km）。
DIFFERENTIAL_SEPARATIONS_KM = (1.0, 10.0, 1000.0)

#: 力项配置名。全部相对同一基准模型启用。
CONFIG_NAMES = (
    "base",
    "no_sun",
    "earth2",
    "earth10",
    "earth60",
    "moon10",
    "moon20",
    "moon60",
    "moon_tide",
    "earth_tide",
    "venus",
    "jupiter",
    "srp",
    "srp_shadow",
    "srp_a2m_lo",
    "srp_a2m_hi",
    "srp_cr10",
    "srp_cr20",
    "relativity",
    "all",
)


def _force_data_dir() -> Path:
    """返回包内重力系数目录。"""
    return Path(__file__).resolve().parent.parent / "e2m2e" / "algorithm" / "forces" / "data"


def _ephemeris_system(spice: SPICEManager, bodies: list[str]) -> EphemerisSystem:
    """构造地心 J2000 星历系统。"""
    system = EphemerisSystem(bodies=bodies, spice=spice, origin="EARTH")
    system.coordinate_system = CoordinateSystem(
        axes=ICRSAxes(),
        origin=CelestialBodyOrigin("EARTH", spice=spice),
    )
    return system


def _force_model(spice: SPICEManager, forces, bodies: list[str]) -> ForceModel:
    """构造固定容差的力模型。"""
    model = ForceModel(_ephemeris_system(spice, bodies), forces=forces)
    model.rtol = 1e-12
    model.atol = 1e-12
    model.max_step = 600.0
    return model


def _build_force_model(name: str, spice: SPICEManager, degree_earth: int, degree_moon: int):
    """按配置名构建力模型。"""
    data = _force_data_dir()
    earth = PointMassGravity("EARTH")
    moon = ThirdBodyGravity("MOON")
    sun = ThirdBodyGravity("SUN")
    bodies = list(BASE_BODIES)
    if name == "base":
        return _force_model(spice, [earth, moon, sun], bodies)
    if name == "no_sun":
        return _force_model(spice, [earth, moon], ["EARTH", "MOON"])
    if name == "earth2":
        return _force_model(spice, [GravityField("EARTH", degree=2), moon, sun], bodies)
    if name == "earth10":
        field = GravityField("EARTH", degree=degree_earth, gravity_file=data / "EGM96.cof")
        return _force_model(spice, [field, moon, sun], bodies)
    if name == "earth60":
        field = GravityField("EARTH", degree=60, gravity_file=data / "EGM96.cof")
        return _force_model(spice, [field, moon, sun], bodies)
    if name == "moon10":
        field = GravityField("MOON", degree=degree_moon)
        return _force_model(spice, [earth, field, IndirectTerm("MOON"), sun], bodies)
    if name == "moon20":
        field = GravityField("MOON", degree=20)
        return _force_model(spice, [earth, field, IndirectTerm("MOON"), sun], bodies)
    if name == "moon60":
        field = GravityField("MOON", degree=60)
        return _force_model(spice, [earth, field, IndirectTerm("MOON"), sun], bodies)
    if name == "moon_tide":
        field = GravityField("MOON", degree=degree_moon, tide_mode="solid")
        return _force_model(spice, [earth, field, IndirectTerm("MOON"), sun], bodies)
    if name == "earth_tide":
        field = GravityField(
            "EARTH",
            degree=degree_earth,
            gravity_file=data / "EGM96.cof",
            tide_mode="solid",
        )
        return _force_model(spice, [field, moon, sun], bodies)
    if name == "venus":
        return _force_model(
            spice, [earth, moon, sun, ThirdBodyGravity("VENUS")], bodies + ["VENUS"]
        )
    if name == "jupiter":
        return _force_model(
            spice, [earth, moon, sun, ThirdBodyGravity("JUPITER")], bodies + ["JUPITER"]
        )
    if name == "srp":
        return _force_model(
            spice,
            [earth, moon, sun, SolarRadiationPressure(area=5.0, mass=500.0, cr=1.5)],
            bodies,
        )
    if name == "srp_shadow":
        shadow = ConicalShadowModel(["EARTH", "MOON"])
        return _force_model(
            spice,
            [earth, moon, sun, SolarRadiationPressure(area=5.0, mass=500.0, cr=1.5, shadow=shadow)],
            bodies,
        )
    if name == "srp_a2m_lo":
        return _force_model(
            spice,
            [earth, moon, sun, SolarRadiationPressure(area=2.5, mass=500.0, cr=1.5)],
            bodies,
        )
    if name == "srp_a2m_hi":
        return _force_model(
            spice,
            [earth, moon, sun, SolarRadiationPressure(area=10.0, mass=500.0, cr=1.5)],
            bodies,
        )
    if name == "srp_cr10":
        return _force_model(
            spice,
            [earth, moon, sun, SolarRadiationPressure(area=5.0, mass=500.0, cr=1.0)],
            bodies,
        )
    if name == "srp_cr20":
        return _force_model(
            spice,
            [earth, moon, sun, SolarRadiationPressure(area=5.0, mass=500.0, cr=2.0)],
            bodies,
        )
    if name == "relativity":
        return _force_model(spice, [earth, moon, sun, RelativisticCorrection("EARTH")], bodies)
    if name == "all":
        return _force_model(
            spice,
            [
                GravityField("EARTH", degree=degree_earth, gravity_file=data / "EGM96.cof"),
                GravityField("MOON", degree=degree_moon),
                IndirectTerm("MOON"),
                sun,
                ThirdBodyGravity("VENUS"),
                ThirdBodyGravity("JUPITER"),
                SolarRadiationPressure(area=5.0, mass=500.0, cr=1.5),
                RelativisticCorrection("EARTH"),
            ],
            bodies + ["VENUS", "JUPITER"],
        )
    raise ValueError(f"未知力项配置 {name!r}")


def _section_state(
    grid: int, amplitude: float, spice: SPICEManager, epoch: str
) -> tuple[np.ndarray, np.ndarray, object]:
    """构造代表成员，返回截面状态、种子状态与环面。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    standard = _correct_dro(dynamics, _DRO_SEED_X0, None)
    orbit = _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, standard)
    torus = construct_normal_quasi_dro(orbit, amplitude, n_points=grid, dynamics=dynamics)
    phase = 0.5 * math.pi - SECTION_PHASE_Z
    section = evaluate_torus_curve(torus.curve_states, [phase])[0]
    synodic = SynodicJ2000System(dynamics.system, spice)
    et0 = spice.utc_to_et(epoch)
    return (
        synodic.synodic_to_j2000(section, 0.0, et0),
        synodic.synodic_to_j2000(orbit.states[0], 0.0, et0),
        torus,
    )


def _propagate_pair(
    model: ForceModel,
    target: np.ndarray,
    deputy: np.ndarray,
    et0: float,
    period: float,
    periods: int,
) -> dict[str, np.ndarray]:
    """传播目标与邻近航天器，返回一秒加速度差与一周期、N 周期状态。"""
    end = et0 + periods * period
    target_acceleration = model.propagate(
        target, (et0, et0 + 1.0), t_eval=[et0 + 1.0], max_steps=1000
    )
    deputy_acceleration = model.propagate(
        deputy, (et0, et0 + 1.0), t_eval=[et0 + 1.0], max_steps=1000
    )
    target_out = model.propagate(target, (et0, end), t_eval=[et0 + period, end], max_steps=500_000)
    deputy_out = model.propagate(deputy, (et0, end), t_eval=[et0 + period, end], max_steps=500_000)
    target_states = np.asarray(target_out["states"], dtype=float)
    deputy_states = np.asarray(deputy_out["states"], dtype=float)
    return {
        "acceleration_target": (
            np.asarray(target_acceleration["states"], dtype=float)[-1][3:] - target[3:]
        ),
        "acceleration_deputy": (
            np.asarray(deputy_acceleration["states"], dtype=float)[-1][3:] - deputy[3:]
        ),
        "target_1": target_states[0],
        "target_n": target_states[1],
        "deputy_1": deputy_states[0],
        "deputy_n": deputy_states[1],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epoch", default=DEFAULT_EPOCH, help="起始历元 UTC")
    parser.add_argument("--member", choices=("torus", "seed"), default="torus", help="代表成员")
    parser.add_argument("--grid", type=int, default=DEFAULT_GRID, help="环面相位网格点数")
    parser.add_argument("--amplitude", type=float, default=DEFAULT_AMPLITUDE, help="目标法向振幅")
    parser.add_argument("--periods", type=int, default=10, help="长时传播的频闪周期数")
    parser.add_argument("--earth-degree", type=int, default=10, help="地球重力场阶次")
    parser.add_argument("--moon-degree", type=int, default=10, help="月球重力场阶次")
    parser.add_argument("--output", default=None, help="Markdown 输出路径，缺省打印到 stdout")
    args = parser.parse_args()
    if args.periods < 2:
        parser.error("--periods 须不小于 2，一周期与长时结果需要两个不同时刻")

    spice = SPICEManager()
    load_design_kernels(spice)
    et0 = spice.utc_to_et(args.epoch)
    section_state, seed_state, torus = _section_state(args.grid, args.amplitude, spice, args.epoch)
    state = section_state if args.member == "torus" else seed_state
    dynamics = CR3BPDynamics(earth_moon_system())
    period = float(torus.strobe_period) * float(dynamics.system.characteristic_time)
    radial = state[:3] / np.linalg.norm(state[:3])
    deputy = state.copy()
    deputy[:3] += DEPUTY_SEPARATION_KM * radial

    results: dict[str, dict[str, np.ndarray]] = {}
    started = time.perf_counter()

    # 传播串行，避免多线程并发调用 CSPICE 的进程级全局状态。
    for name in CONFIG_NAMES:
        model = _build_force_model(name, spice, args.earth_degree, args.moon_degree)
        results[name] = _propagate_pair(model, state, deputy, et0, period, args.periods)

    base = results["base"]

    def make_row(label: str, values: dict[str, np.ndarray], reference: dict[str, np.ndarray]):
        acceleration = (
            np.linalg.norm(values["acceleration_target"] - reference["acceleration_target"])
            * 1000.0
        )
        target_1 = np.linalg.norm(values["target_1"][:3] - reference["target_1"][:3])
        velocity_1 = np.linalg.norm(values["target_1"][3:] - reference["target_1"][3:])
        target_n = np.linalg.norm(values["target_n"][:3] - reference["target_n"][:3])
        velocity_n = np.linalg.norm(values["target_n"][3:] - reference["target_n"][3:])
        relative_1 = np.linalg.norm(
            (values["deputy_1"][:3] - values["target_1"][:3])
            - (reference["deputy_1"][:3] - reference["target_1"][:3])
        )
        relative_n = np.linalg.norm(
            (values["deputy_n"][:3] - values["target_n"][:3])
            - (reference["deputy_n"][:3] - reference["target_n"][:3])
        )
        return [
            label,
            f"{acceleration:.3e}",
            f"{target_1:.3f}",
            f"{velocity_1:.3e}",
            f"{target_n:.1f}",
            f"{velocity_n:.3e}",
            f"{relative_1:.3f}",
            f"{relative_n:.1f}",
        ]

    rows: list[list[str]] = []
    rows.append(make_row("太阳潮汐项", base, results["no_sun"]))
    for name in CONFIG_NAMES[1:]:
        if name == "no_sun":
            continue
        rows.append(make_row(name, results[name], base))
    rows.append(make_row("月球固体潮净增量", results["moon_tide"], results["moon10"]))
    rows.append(make_row("地球固体潮净增量", results["earth_tide"], results["earth10"]))

    lines = ["# 拟 DRO 高保真扰动预算（#948）", ""]
    lines.append(f"- 历元：{args.epoch}，et0 = {et0:.3f} s")
    if args.member == "torus":
        lines.append(
            f"- 代表成员：{args.grid} 点，振幅 {float(torus.amplitude):.6f}，截面相位 1.5 pi"
        )
    else:
        lines.append("- 代表成员：2:1 DRO 种子首点，月心近侧穿越 0.192 LU")
    lines.append("- 基准模型：地球、月球、太阳质点引力")
    lines.append(f"- 频闪周期：{torus.strobe_period:.6f} TU，{period / 86400.0:.3f} d")
    lines.append(f"- 邻近航天器间隔：{DEPUTY_SEPARATION_KM:.0f} km")
    lines.append(f"- 全模型阶次：地球 {args.earth_degree}，月球 {args.moon_degree}")
    lines.append("")
    lines.append("## 力项预算")
    lines.append("")
    header = [
        "力项",
        "加速度增量 m/s2",
        "一周期 dr km",
        "一周期 dv km/s",
        f"{args.periods} 周期 dr km",
        f"{args.periods} 周期 dv km/s",
        "相对差 1 周期 km",
        f"相对差 {args.periods} 周期 km",
    ]
    lines.append("| " + " | ".join(header) + " |")
    lines.append("| " + " | ".join(["---"] * len(header)) + " |")
    for row in rows:
        lines.append("| " + " | ".join(row) + " |")
    lines.append("")
    lines.append("## 差分光压")
    lines.append("")
    lines.append(
        "同面质比两侧都取 0.01 m2/kg。差面质比目标取 0.01 m2/kg，"
        "邻近航天器取 0.02 m2/kg。其余力项相同。"
    )
    lines.append("")
    lines.append(
        "| 初始间隔 km | 同面质比 1 周期 km | 同面质比长周期 km | "
        "差面质比 1 周期 km | 差面质比长周期 km |"
    )
    lines.append("| --- | --- | --- | --- | --- |")
    for separation in DIFFERENTIAL_SEPARATIONS_KM:
        deputy_srp = state.copy()
        deputy_srp[:3] += separation * radial
        target_model = _build_force_model("srp", spice, args.earth_degree, args.moon_degree)
        deputy_model = _force_model(
            spice,
            [
                PointMassGravity("EARTH"),
                ThirdBodyGravity("MOON"),
                ThirdBodyGravity("SUN"),
                SolarRadiationPressure(area=10.0, mass=500.0, cr=1.5),
            ],
            list(BASE_BODIES),
        )
        target_pair = _propagate_pair(target_model, state, deputy_srp, et0, period, args.periods)
        same_pair = target_pair
        deputy_pair = _propagate_pair(deputy_model, deputy_srp, state, et0, period, args.periods)
        initial_offset = separation * radial
        same_one = np.linalg.norm(
            (same_pair["deputy_1"][:3] - same_pair["target_1"][:3]) - initial_offset
        )
        same_many = np.linalg.norm(same_pair["deputy_n"][:3] - same_pair["target_n"][:3])
        one = np.linalg.norm(
            (deputy_pair["target_1"][:3] - target_pair["target_1"][:3]) - initial_offset
        )
        many = np.linalg.norm(deputy_pair["target_n"][:3] - target_pair["target_n"][:3])
        lines.append(
            f"| {separation:.0f} | {same_one:.3f} | {same_many:.1f} | {one:.3f} | {many:.1f} |"
        )
    lines.append("")
    lines.append(f"单次运行耗时约 {time.perf_counter() - started:.0f} s。")
    lines.append("")
    lines.append("调用方的 11184 km、73200 至 109000 km 与 154 至 1065 km 等数值")
    lines.append("是他人仿真输出，按 ADR 0055 只作人工对照，不进入断言。")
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
