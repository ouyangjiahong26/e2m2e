"""二维法向拟 DRO 的验收标定（#947，ADR 0079）。

人工诊断脚本，不进默认测试套件。直接使用 .venv/bin/python 运行：

    .venv/bin/python scripts/calibrate_quasi_dro.py

内容：
1. 2:1 DRO 种子（月心近侧穿越 0.192 LU，周期约 3.397136 TU）在 33 点
   网格目标 0.029 的如实结果。研究记录该网格未收敛，通用固定阶梯构造
   的末迭代在 0.02647，新入口的自适应同伦停在约 0.025575，脚本要求它
   保持非收敛。
2. 153 点由伪弧长延拓到达 0.029，161 点由自适应同伦到达 0.029。脚本
   并列记录两者的状态三元组、不变性残差、共轭残差、达成振幅与相对
   0.029 的余量，161 点决定退出码。
3. 每个收敛结果的 10 周期采样：法向最大偏离与月心距范围。

调用方的 11184 km、73200 至 109000 km 与 3.4% 属结果性数值，按 ADR
0055 只记录并人工对照，不进断言。研究记录 161 点 0.029 的结果为
max |z| 15979 km、月心距 69203 至 118468 km，与调用方数值的差异来自
口径：``torus.amplitude`` 是截面最大法向偏离，``normal_amplitude`` 是
轨迹的瞬时 max |z|。161 点单次构造在默认传播线程下耗时以小时计，属
研究级手工标定。
"""

from __future__ import annotations

import math
import sys
import time

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.torus import (
    construct_normal_quasi_dro,
    continue_normal_quasi_dro,
    sample_normal_quasi_dro,
)
from e2m2e.data.templates.seed import _DRO_SEED_X0
from e2m2e.status import ConvergenceState

#: 调用方阴影规避算例的法向初相。
_PHASE_Z = 1.5 * math.pi

#: 验收目标振幅（月球距离单位）。
_TARGET_W_Z = 0.029

#: 161 点是默认验收网格并决定退出码，153 点并列记录。
_ACCEPTANCE_GRID = 161
_RECORD_GRID = 153

#: 33 点如实失败探针的网格。
_FAILURE_GRID = 33


def _build_seed(dynamics: CR3BPDynamics):
    standard = _correct_dro(dynamics, _DRO_SEED_X0, None)
    return _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, standard)


def _print_trajectory(torus, orbit, dynamics: CR3BPDynamics) -> None:
    trajectory = sample_normal_quasi_dro(
        torus,
        orbit,
        phase_z=_PHASE_Z,
        n_periods=10,
        dynamics=dynamics,
    )
    print(
        f"  10 周期: max|z|={trajectory.normal_amplitude_km:.0f} km "
        f"月心距={trajectory.lunar_distance_min_km:.0f} 至 "
        f"{trajectory.lunar_distance_max_km:.0f} km"
    )


def _run_construct(orbit, dynamics: CR3BPDynamics, n_points: int, label: str) -> bool:
    started = time.perf_counter()
    torus = construct_normal_quasi_dro(orbit, _TARGET_W_Z, n_points=n_points, dynamics=dynamics)
    elapsed = time.perf_counter() - started
    margin = (float(torus.amplitude) / _TARGET_W_Z - 1.0) * 100.0
    print(
        f"{label}: n={n_points} -> {torus.status.value} "
        f"cause={torus.cause.value} inv={torus.invariance_residual:.2e} "
        f"conj={torus.conjugacy_residual:.2e} amp={torus.amplitude:.6f} "
        f"margin={margin:.4f}% rho={torus.rotation_number:.6f} {elapsed:.0f}s"
    )
    if torus.status is not ConvergenceState.CONVERGED:
        print(f"  {torus.message}")
        return False
    _print_trajectory(torus, orbit, dynamics)
    return True


def _run_continuation(orbit, dynamics: CR3BPDynamics, n_points: int, label: str) -> bool:
    started = time.perf_counter()
    seed = construct_normal_quasi_dro(orbit, 0.024, n_points=n_points, dynamics=dynamics)
    if seed.status is not ConvergenceState.CONVERGED:
        print(f"{label}: 0.024 种子未收敛，{seed.message}")
        return False
    result = continue_normal_quasi_dro(
        seed,
        orbit,
        _TARGET_W_Z,
        dynamics=dynamics,
        initial_step=5e-3,
        min_step=1e-7,
        max_step=2e-2,
        max_members=200,
    )
    elapsed = time.perf_counter() - started
    margin = (float(result.achieved_w_z) / _TARGET_W_Z - 1.0) * 100.0
    print(
        f"{label}: n={n_points} -> {result.status.value} "
        f"cause={result.cause.value} achieved={result.achieved_w_z:.6f} "
        f"margin={margin:.4f}% members={len(result.members)} {elapsed:.0f}s"
    )
    if result.status is ConvergenceState.CONVERGED and result.achieved_w_z >= _TARGET_W_Z - 1e-12:
        _print_trajectory(result.members[-1], orbit, dynamics)
        return True
    print(f"  {result.message}")
    return False


def main() -> int:
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = _build_seed(dynamics)
    print(f"2:1 DRO 种子: x0={float(orbit.states[0][0]):.9f} period={float(orbit.period):.9f} TU")
    print("33 点目标 0.029 应保持非收敛，误收敛会让脚本失败")
    failure_ok = not _run_construct(orbit, dynamics, _FAILURE_GRID, "33 点失败探针")
    _run_continuation(orbit, dynamics, _RECORD_GRID, "153 点延拓记录")
    accepted = _run_construct(orbit, dynamics, _ACCEPTANCE_GRID, "161 点验收")
    return 0 if accepted and failure_ok else 1


if __name__ == "__main__":
    sys.exit(main())
