"""三维不变环面构造的网格与振幅包络标定（#884）。

人工诊断脚本，不进默认测试套件。直接使用 .venv/bin/python 运行：

    .venv/bin/python scripts/calibrate_invariant_torus_3d.py

种子取标准 2:1-DRO（面内与法向各一个非平凡中心乘子对）。按 9、17、33
三档网格复算两组目标平均振幅 (w_xy, w_z) 的构造状态、定义级残差、平均
振幅命中与耗时，覆盖到 w_xy 约 0.033、w_z 约 0.017 的量级。

杨驰航论文的 0.033、0.017、7e-11 等算例数值属结果性数值（ADR 0055），
只作人工对照，不进脚本判定。退出码只反映门控行的收敛状态：包络外探
针与 33 乘 33 报告行如实输出结局，但不参与退出码。
"""

from __future__ import annotations

import sys
import time

from e2m2e.algorithm.dynamics import CR3BP_Dynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.torus import construct_invariant_torus_3d

#: (网格, 目标平均振幅, 是否要求收敛并计入退出码)。
#:
#: 9 乘 9 的 0.033 探针在包络外，如实输出不收敛。17 乘 17 的 0.01 走
#: 振幅阶梯后可达。33 乘 33 行是报告行：稠密最小二乘在 33 乘 33 网格上
#: 单次构造耗时以小时计，收敛状态暂不纳入退出码。
_ROWS = (
    ((9, 9), (1e-4, 1e-4), True),
    ((9, 9), (1e-3, 5e-4), True),
    ((9, 9), (0.033, 0.017), False),
    ((17, 17), (1e-3, 5e-4), True),
    ((17, 17), (0.01, 0.005), True),
    ((33, 33), (0.01, 0.005), False),
    ((33, 33), (0.033, 0.017), False),
)


def _run(
    label: str,
    orbit,
    dynamics: CR3BP_Dynamics,
    amplitudes: tuple[float, float],
    n_points: tuple[int, int],
) -> bool:
    """构造一次并打印一行标定结果，返回是否收敛。"""
    started = time.perf_counter()
    result = construct_invariant_torus_3d(orbit, amplitudes, n_points=n_points, dynamics=dynamics)
    elapsed = time.perf_counter() - started
    in_plane_error = (
        abs(result.mean_amplitudes[0] - amplitudes[0]) / amplitudes[0]
        if amplitudes[0] > 0.0
        else float("nan")
    )
    normal_error = (
        abs(result.mean_amplitudes[1] - amplitudes[1]) / amplitudes[1]
        if amplitudes[1] > 0.0
        else float("nan")
    )
    print(
        f"{label} n={n_points[0]}x{n_points[1]} "
        f"w=({amplitudes[0]:.3e}, {amplitudes[1]:.3e}) -> {result.status.value} "
        f"inv={result.invariance_residual:.2e} conj={result.conjugacy_residual:.2e} "
        f"amp=({result.mean_amplitudes[0]:.6e}, {result.mean_amplitudes[1]:.6e}) "
        f"err=({in_plane_error:.2%}, {normal_error:.2%}) "
        f"it={result.newton_iterations} {elapsed:.1f}s"
    )
    if result.status.value != "converged":
        print(f"  {result.message}")
    return result.status.value == "converged"


def main() -> int:
    dynamics = CR3BP_Dynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, 0.79188556619742, None)
    print(
        f"2:1-DRO 种子 period={float(orbit.period):.6f} TU "
        f"({float(orbit.period) * dynamics.system.TU:.2f} d)"
    )
    ok = True
    for n_points, amplitudes, in_envelope in _ROWS:
        converged = _run("dro", orbit, dynamics, amplitudes, n_points)
        if in_envelope:
            ok &= converged
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
