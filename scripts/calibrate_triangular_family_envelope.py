"""标定 L4/L5 李萨如族生成的振幅包络（ADR 0074）。

对给定的面内/面外振幅网格与相位组合，逐点生成单成员族，读取成员
``max_displacement_km``（非线性传播相对 L4/L5 的最大位置偏离），按
``1.5 ×（面内振幅 + 面外振幅）`` 的有界性判据判断是否通过，输出相位网格
最坏偏离比。包络上界取全网格中仍留有余量的振幅值。

用法（Rust 扩展已构建）::

    .venv/bin/python scripts/calibrate_triangular_family_envelope.py
"""

from __future__ import annotations

import sys
from itertools import product

from e2m2e.algorithm.family import design_lissajous_family
from e2m2e.status import ConvergenceState

#: 有界性判据与 Rust 三角分支一致：最大偏离不超过线性振幅和的倍数。
BOUNDEDNESS_FACTOR = 1.5

AMPLITUDES_IN_KM = (10_000.0, 20_000.0, 30_000.0, 40_000.0, 50_000.0, 60_000.0)
AMPLITUDES_OUT_KM = (7_500.0, 20_000.0, 40_000.0, 60_000.0)
PHASE_IN = (0.0, 0.25, 0.5, 0.75)
PHASE_OUT = (0.0, 0.5)
POINTS = (4, 5)


def worst_ratio(amplitude_in_km: float, amplitude_out_km: float) -> float | None:
    """相位网格组合下最坏偏离比。任一组合软失败返回 None。"""
    worst = 0.0
    for point, phase_in, phase_out in product(POINTS, PHASE_IN, PHASE_OUT):
        result = design_lissajous_family(
            point,
            amplitude_in_km,
            amplitude_out_km,
            phase_in,
            phase_out,
            n_orbits=1,
        )
        if result.status is not ConvergenceState.CONVERGED:
            return None
        displacement = result.family.orbits[0].parameters["max_displacement_km"]
        ratio = float(displacement) / (amplitude_in_km + amplitude_out_km)
        worst = max(worst, ratio)
    return worst


def main() -> int:
    print("面内 km  面外 km  最坏偏离比  判据")
    for amplitude_in_km, amplitude_out_km in product(AMPLITUDES_IN_KM, AMPLITUDES_OUT_KM):
        ratio = worst_ratio(amplitude_in_km, amplitude_out_km)
        if ratio is None:
            print(f"{amplitude_in_km:>9.0f} {amplitude_out_km:>8.0f}  软失败       未通过")
            continue
        passed = "通过" if ratio <= BOUNDEDNESS_FACTOR else "未通过"
        print(f"{amplitude_in_km:>9.0f} {amplitude_out_km:>8.0f}  {ratio:>10.3f}  {passed}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
