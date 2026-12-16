#!/usr/bin/env python
"""拟 DRO 单条设计与分支延拓的研究级标定（#897）。

人工诊断脚本，不进默认测试套件。默认运行论文量级的标定，耗时以小时计：

    .venv/bin/python scripts/calibrate_quasi_dro_design.py

快速冒烟只取小振幅与小网格：

    .venv/bin/python scripts/calibrate_quasi_dro_design.py --quick

完整标定包含两项：

1. 2:1 DRO 附近法向分支 `w_xy=0`、`w_z=0.031` LU，网格 161 点。
2. 46,000 km 平面 DRO 种子面内分支 `w_xy=1e-3` LU，网格 33 点。

脚本记录状态三元组、平均振幅、最大偏离、不变性残差、共轭残差与耗时。
默认只要调用正常完成就返回 0，`--strict` 要求两项都收敛。
"""

from __future__ import annotations

import argparse
import sys
import time
from dataclasses import dataclass

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import design_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.torus import design_quasi_dro
from e2m2e.status import ConvergenceState


@dataclass(frozen=True)
class _Case:
    """一个标定算例。"""

    name: str
    seed_amplitude_km: float
    w_xy: float
    w_z: float
    n_xy: int
    n_z: int
    sample_periods: int


_QUICK_CASES = (
    _Case("快速法向分支", 75000.0, 0.0, 1e-3, 1, 17, 1),
    _Case("快速平面分支", 46000.0, 1e-3, 0.0, 17, 1, 1),
)

_FULL_CASES = (
    _Case("论文量级 2:1 DRO 法向分支", 75000.0, 0.0, 0.031, 1, 161, 1),
    _Case("46,000 km 平面 DRO 面内分支", 46000.0, 1e-3, 0.0, 33, 1, 1),
)


def _run_case(case: _Case, dynamics: CR3BPDynamics) -> bool:
    """运行一个算例并打印定义级诊断。"""
    started = time.perf_counter()
    try:
        seed = design_dro(case.seed_amplitude_km, dynamics=dynamics)
        result = design_quasi_dro(
            seed,
            w_xy=case.w_xy,
            w_z=case.w_z,
            n_xy=case.n_xy,
            n_z=case.n_z,
            sample_periods=case.sample_periods,
            samples_per_period=100,
            dynamics=dynamics,
        )
    except Exception as error:
        print(f"{case.name}: 失败 {type(error).__name__}: {error}")
        return False
    elapsed = time.perf_counter() - started
    converged = result.status is ConvergenceState.CONVERGED
    print(
        f"{case.name}: {result.status.value} cause={result.cause.value} "
        f"w_xy={result.mean_amplitudes[0]:.6f} w_z={result.mean_amplitudes[1]:.6f} "
        f"max_xy={result.max_deviations[0]:.6f} max_z={result.max_deviations[1]:.6f} "
        f"inv={result.invariance_residual:.2e} conj={result.conjugacy_residual:.2e} "
        f"rho=({result.rotation_numbers[0]:.6f}, {result.rotation_numbers[1]:.6f}) "
        f"{elapsed:.1f}s"
    )
    if not converged:
        print(f"  {result.message}")
    if result.trajectory_states is not None:
        print(
            f"  轨迹: {len(result.trajectory_states)} 个采样 "
            f"月心距={result.lunar_distance_min_km:.0f} 至 "
            f"{result.lunar_distance_max_km:.0f} km"
        )
    return converged


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="拟 DRO 设计研究级标定")
    parser.add_argument("--quick", action="store_true", help="只运行小振幅与小网格快速冒烟")
    parser.add_argument("--strict", action="store_true", help="要求所有算例收敛")
    args = parser.parse_args(argv)
    dynamics = CR3BPDynamics(earth_moon_system())
    cases = _QUICK_CASES if args.quick else _FULL_CASES
    outcomes = [_run_case(case, dynamics) for case in cases]
    if args.strict and not all(outcomes):
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
