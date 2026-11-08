"""Lyapunov 族生成振幅包络标定（issue #860）。

手工诊断脚本，不进 pytest 集合、不被 CI 或 Makefile 调用，不作任何测试
的 oracle。对 L1、L2 与 L3 各跑一次宽窗口族生成，打印结局、成员数、最后
三个成员的振幅、周期、x0、闭合误差与 Jacobi 常数，供 ADR 0061 与 ADR 0067
的族生成振幅包络标定复跑。

用法：
    .venv/bin/python scripts/calibrate_lyapunov_family_envelope.py

默认扫描 1000 到 500000 km、400 个成员，覆盖当前公开包络之外的范围，
用来确认最后一个稳定成员与失败点。成员不足 400 条时说明延拓在到达
上界前已停止，停止原因见打印的 status 与 cause。
"""

from __future__ import annotations

import argparse

from e2m2e.algorithm.family import design_lyapunov_family
from e2m2e.integrators import orbit_family_metric_py


def _amplitude_km(orbit) -> float:
    system = orbit.system
    assert system is not None
    length = system.characteristic_length
    assert length is not None
    _, maximum = orbit_family_metric_py(
        float(system.mu),
        "y-amplitude",
        0,
        orbit.states[0],
        float(orbit.period),
        sample_count=1000,
    )
    return float(maximum) * length


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--min-amplitude-km", type=float, default=1000.0)
    parser.add_argument("--max-amplitude-km", type=float, default=500000.0)
    parser.add_argument("--n-orbits", type=int, default=400)
    args = parser.parse_args()

    for point in (1, 2, 3):
        result = design_lyapunov_family(
            point,
            args.min_amplitude_km,
            args.max_amplitude_km,
            n_orbits=args.n_orbits,
        )
        print(
            f"L{point} status={result.status.value} cause={result.cause.value} "
            f"members={result.generated_members} message={result.message}"
        )
        for orbit in result.family.orbits[-3:]:
            amplitude = _amplitude_km(orbit)
            jacobi = orbit.system.get_jacobi_constant(orbit.states[0])
            print(
                f"  amp={amplitude:.3f} km period={orbit.period:.6f} TU "
                f"x0={orbit.states[0, 0]:.9f} closure={orbit.closure_error:.3e} "
                f"jacobi={jacobi:.6f}"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
