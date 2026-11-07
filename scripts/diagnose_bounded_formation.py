"""拟 DRO 远距离有界编队设计的多星算例（#869）。

人工诊断脚本，不进默认测试套件。直接使用 .venv/bin/python 运行：

    .venv/bin/python scripts/diagnose_bounded_formation.py

内容：
1. 标准 DRO 种子邻域构造九成员环面族（振幅 1e-4 到 3.8e-3 DU），
   验证族内成员全部收敛。
2. 以四颗星、60 天长时窗口跑一次编队设计，输出逐星插入脉冲、到承载
   环面的长时距离、线性解经 Encke 重传播前后的节点残差，以及星对距离
   包络、解析界、d/L 档位与修正预算。
3. 退出码只反映设计状态，数值供人工对照。

实测（2026-11-07，本机，AMD64）：
- 九成员族振幅 0.0001 到 0.00376679 DU，构造约 20 s。
- 四星设计（目标距离 0.00220007 DU，60 天窗口）：三对星落在远距档，
  d/L 最大 1.67e-2，星对包络对解析界最大 1.000，到承载环面距离最大
  4.5e-9，修正后节点残差最大 2.2e-15，修正预算 1.5e-3。
"""

from __future__ import annotations

import sys
import time

from e2m2e.algorithm.dynamics import CR3BP_Dynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.proximity import design_bounded_formation
from e2m2e.algorithm.torus import construct_invariant_torus, continue_invariant_torus

#: 标准 DRO 种子（与 tests/algorithm/conftest.py 的 DRO_X0 同值）。
_DRO_X0 = 0.79188556619742

#: 环面族起始振幅（DU）。
_SEED_AMPLITUDE = 1e-4

#: 族成员上限。
_MEMBER_LIMIT = 9

#: 卫星数量。
_SATELLITES = 4

#: 长时窗口（天）。
_HORIZON_DAYS = 60.0


def main() -> int:
    dynamics = CR3BP_Dynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, _DRO_X0, None)
    if orbit.period is None or dynamics.system.characteristic_time is None:
        raise RuntimeError("种子轨道周期或系统特征时间未设置")
    period = float(orbit.period)
    tu_seconds = float(dynamics.system.characteristic_time)
    period_days = period * tu_seconds / 86400.0
    print(f"dro period={period:.6f} TU ({period_days:.2f} d)")

    started = time.perf_counter()
    seed = construct_invariant_torus(orbit, _SEED_AMPLITUDE, n_points=17, dynamics=dynamics)
    family = continue_invariant_torus(seed, orbit, max_members=_MEMBER_LIMIT, dynamics=dynamics)
    elapsed = time.perf_counter() - started
    amplitudes = [float(member.amplitude) for member in family.members]
    print(
        f"family {family.status.value} members={len(family.members)} "
        f"amplitude={amplitudes[0]:.6g}..{amplitudes[-1]:.6g} {elapsed:.0f}s"
    )
    if family.status.value != "converged":
        print(f"  {family.message}")
        return 1

    span = amplitudes[-1] - amplitudes[0]
    horizon = _HORIZON_DAYS * 86400.0 / tu_seconds
    started = time.perf_counter()
    design = design_bounded_formation(
        family,
        orbit,
        n_satellites=_SATELLITES,
        target_distance=0.6 * span,
        dynamics=dynamics,
        horizon=horizon,
        samples=400,
    )
    elapsed = time.perf_counter() - started
    print(f"design {design.status.value} {design.message} {elapsed:.0f}s")
    print(
        f"scale L={design.scale_length:.6f} DU target={design.target_distance:.6g} "
        f"span={design.achieved_span:.6g} tof={design.transfer_time:.6f} TU "
        f"budget={design.correction_budget:.3e}"
    )
    for satellite in design.satellites:
        print(
            f"  sat{satellite.index} amp={satellite.amplitude:.6g} phase={satellite.phase:.4f} "
            f"dv={satellite.insertion_dv:.6e} tube={satellite.tube_radius:.6g} "
            f"torus={satellite.torus_distance:.2e} lin={satellite.linear_residual:.2e} "
            f"cor={satellite.correction_residual:.2e}"
        )
    for pair in design.pairs:
        print(
            f"  pair {pair.first}-{pair.second} d={pair.min_distance:.6g}..{pair.max_distance:.6g} "
            f"bound={pair.analytic_bound:.6g} ratio={pair.ratio_to_bound:.3f} "
            f"d/L={pair.distance_ratio:.3e} tier={pair.tier}"
        )
    return 0 if design.status.value == "converged" else 1


if __name__ == "__main__":
    sys.exit(main())
