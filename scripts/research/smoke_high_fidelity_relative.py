#!/usr/bin/env python
"""高保真相对 STM 与帧适配的冒烟入口（#953）。

研究脚本，不进默认测试套件。直接使用 ``.venv/bin/python`` 运行：

    .venv/bin/python scripts/research/smoke_high_fidelity_relative.py
    .venv/bin/python scripts/research/smoke_high_fidelity_relative.py --case cr3bp
    .venv/bin/python scripts/research/smoke_high_fidelity_relative.py --earth-degree 10 \\
        --moon-degree 10 --extra-bodies VENUS,JUPITER --srp-area 5.0

``ephemeris`` 案例用质点星历力模型构造 2:1 DRO 目标与 1 km 径向偏移的追踪器，
输出会合系相对 STM、目标 LVLH 相对状态与 STM，并用 1 m 位置与 1 mm/s 速度
的 6x6 中心差分做数值比对。默认弧长 60 s。600 s 时 1 m 位置差分的误差实测约
2.475e-5，超过 1e-6。该误差随步长减小而增大，并随积分容差变化，来源是
STM 路径与状态传播路径的积分差在 1/(2h) 下的放大，不是中心差分的截断
误差。后续 issue 选定弧长与步长时应让两条路径共用同一套积分设置，或改用固定步长
传播。可用 ``--duration-days`` 观察该退化。
``cr3bp`` 案例不读 SPICE，用解析 STM 与数值 STM 做数值比对。退出码 0 表示冒烟完成。
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

from e2m2e.algorithm.coordinate.synodic_j2000 import SynodicJ2000System
from e2m2e.algorithm.design.design_orbit import default_kernel_dir, load_design_kernels
from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.data.kernels.manager import SPICEManager
from e2m2e.data.templates.seed import _DRO_SEED_X0

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from research.high_fidelity_relative import (  # noqa: E402
    SynodicFrame,
    build_force_model,
    central_difference_stm,
    make_synodic_relative_flow,
    propagate_relative_stm,
    propagate_relative_trajectory,
    relative_trajectory_to_target_lvlh,
    target_lvlh_rotation,
)

DEFAULT_EPOCH = "2026-01-01T00:00:00"
DEFAULT_DURATION_DAYS = 60.0 / 86400.0
DEFAULT_SEPARATION_KM = 1.0


def _relative_error(reference: np.ndarray, candidate: np.ndarray) -> float:
    """返回 Frobenius 范数意义下的相对误差。"""
    return float(np.linalg.norm(candidate - reference) / np.linalg.norm(reference))


def _run_ephemeris(args: argparse.Namespace) -> int:
    """运行质点或高保真星历案例。"""
    spice = SPICEManager()
    kernel_dir = args.kernel_dir or default_kernel_dir()
    load_design_kernels(spice, kernel_dir)
    et0 = spice.utc_to_et(args.epoch)
    dynamics = CR3BPDynamics(earth_moon_system())
    standard = _correct_dro(dynamics, _DRO_SEED_X0, None)
    orbit = _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, standard)
    synodic = SynodicJ2000System(dynamics.system, spice)
    frame = SynodicFrame.from_system(synodic, et0)
    target0 = frame.to_j2000(orbit.states[0], et0)

    moon0 = np.asarray(spice.get_body_state("MOON", et0, "J2000", "EARTH"), dtype=float)
    radial = target0[:3] - moon0[:3]
    radial /= np.linalg.norm(radial)
    tracker0 = target0.copy()
    tracker0[:3] += args.separation_km * radial

    extra_bodies = tuple(
        body.strip().upper() for body in args.extra_bodies.split(",") if body.strip()
    )
    model = build_force_model(
        spice,
        earth_degree=args.earth_degree,
        moon_degree=args.moon_degree,
        extra_third_bodies=extra_bodies,
        srp_area=args.srp_area,
    )
    duration = args.duration_days * 86400.0
    et_span = (et0, et0 + duration)

    trajectory = propagate_relative_trajectory(
        model,
        frame,
        target0,
        tracker0,
        et_span,
        t_eval=np.array([et0, et0 + duration]),
    )
    stm = propagate_relative_stm(model, frame, target0, et_span, t_eval=[et_span[1]])
    rho_lvlh, stm_lvlh = relative_trajectory_to_target_lvlh(model, frame, trajectory)

    flow = make_synodic_relative_flow(model, frame, target0, et_span)
    position_step = 1e-3 / frame.characteristic_length(et0)
    velocity_step = 1e-6 / frame.velocity_unit(et0)
    steps = np.array([position_step] * 3 + [velocity_step] * 3)
    numerical = central_difference_stm(flow, np.zeros(6), steps)
    analytical = stm.stm_synodic[-1]
    stm_error = _relative_error(analytical, numerical)

    rotation = target_lvlh_rotation(
        trajectory.target_j2000[-1],
        np.asarray(spice.get_body_state("MOON", trajectory.et[-1], "J2000", "EARTH"), dtype=float),
    )

    print("# 高保真相对 STM 冒烟（星历案例）")
    print(f"- 内核目录：{kernel_dir}")
    print(f"- 历元：{args.epoch}，et0 = {et0:.3f} s")
    print(f"- 传播时长：{args.duration_days:.6f} d")
    print(f"- 力模型：地球阶次 {args.earth_degree}，月球阶次 {args.moon_degree}")
    print(f"- 额外第三体：{extra_bodies or '无'}，光压面积：{args.srp_area}")
    print(f"- 初始间隔：{args.separation_km:.3f} km")
    print(f"- 会合系相对 STM 范数：{np.linalg.norm(analytical):.6e}")
    print(f"- 会合系相对 STM 行列式：{np.linalg.det(analytical):.6e}")
    print(f"- 位置差分半宽：1 m = {position_step:.6e} DU")
    print(f"- 速度差分半宽：1 mm/s = {velocity_step:.6e} DU/TU")
    print(f"- 1 m 位置中心差分 6x6 相对误差：{stm_error:.3e}")
    print(f"- LVLH 旋转正交残差：{np.linalg.norm(rotation.T @ rotation - np.eye(3)):.3e}")
    print(f"- LVLH 相对位置 km：{rho_lvlh[:3]}")
    print(f"- LVLH 相对速度 km/s：{rho_lvlh[3:]}")
    print(f"- LVLH 相对 STM 范数：{np.linalg.norm(stm_lvlh):.6e}")
    linear_gap = np.linalg.norm(trajectory.rho_synodic[-1] - trajectory.rho_synodic_linear[-1])
    print(f"- 非线性与线性会合系状态差：{linear_gap:.3e}")
    return 0


def _run_cr3bp(args: argparse.Namespace) -> int:
    """运行 CR3BP 解析 STM 与数值 STM 的数值比对。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    state = _correct_dro(dynamics, _DRO_SEED_X0, None).states[0]
    t_span = (0.0, args.cr3bp_periods)
    analytical = np.asarray(
        dynamics.propagate(state, t_span, t_eval=[t_span[1]], with_stm=True)["stm"],
        dtype=float,
    )[-1]

    def flow(initial: np.ndarray) -> np.ndarray:
        result = dynamics.propagate(initial, t_span, t_eval=[t_span[1]])
        return np.asarray(result["states"], dtype=float)[-1]

    numerical = central_difference_stm(flow, state, args.cr3bp_step)
    error = _relative_error(analytical, numerical)
    print("# 高保真相对 STM 冒烟（CR3BP 案例）")
    print(f"- 传播时长：{args.cr3bp_periods:.6f} TU")
    print(f"- 差分步长：{args.cr3bp_step:.1e}")
    print(f"- 解析 STM 范数：{np.linalg.norm(analytical):.6e}")
    print(f"- 数值 STM 相对误差：{error:.3e}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=("ephemeris", "cr3bp"), default="ephemeris")
    parser.add_argument("--epoch", default=DEFAULT_EPOCH, help="起始历元 UTC")
    parser.add_argument(
        "--kernel-dir",
        default=None,
        help="SPICE 内核目录，缺省用仓库 kernels/",
    )
    parser.add_argument(
        "--duration-days",
        type=float,
        default=DEFAULT_DURATION_DAYS,
        help="星历案例传播时长（天）",
    )
    parser.add_argument(
        "--separation-km",
        type=float,
        default=DEFAULT_SEPARATION_KM,
        help="追踪器相对目标的初始径向间隔（km）",
    )
    parser.add_argument("--earth-degree", type=int, default=0, help="地球球谐阶次")
    parser.add_argument("--moon-degree", type=int, default=0, help="月球球谐阶次")
    parser.add_argument("--extra-bodies", default="", help="额外第三体，逗号分隔")
    parser.add_argument("--srp-area", type=float, default=None, help="光压迎风面积 m^2")
    parser.add_argument("--cr3bp-periods", type=float, default=0.5, help="CR3BP 传播时长 TU")
    parser.add_argument("--cr3bp-step", type=float, default=1e-6, help="CR3BP 差分步长")
    args = parser.parse_args()

    if args.case == "cr3bp":
        return _run_cr3bp(args)
    return _run_ephemeris(args)


if __name__ == "__main__":
    sys.exit(main())
