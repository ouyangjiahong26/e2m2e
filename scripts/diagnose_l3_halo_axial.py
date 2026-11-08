"""L3 Halo 与 Axial 构型可行性诊断（issue #870）。

复现 docs/plans/l3-halo-axial-feasibility.md 的全部数字。分四段。

1. 计算地月 L3 的两个线性中心模态，给出频率比。
2. 校验两个垂直临界轨道的标定种子。临界判据是平面 Lyapunov 轨道
   monodromy 的 z-vz 块半迹 vt=1，即垂直扰动与平面运动同周期。
3. 从第一个临界轨道取 Halo 种子 (x0, 0, z0, 0, vy0, 0)，用固定 z0
   微分修正起链并延拓，报告周期、Jacobi 常数、面外振幅、闭合误差与
   分类标签。
4. 从第二个临界轨道取 Axial 种子 (x0, 0, 0, 0, vy0, vz0)，用固定 vz0
   微分修正起链并延拓，报告同样的量。

两个临界轨道由固定 x0 延拓 L3 平面 Lyapunov 族得到，标定过程见
docs/plans/l3-halo-axial-feasibility.md。L3 不能用固定半周期延拓，
该修正会收敛到平动点平凡解，这也是既有 Axial 扫描在 L3 找不到
vt=+1 穿越点的原因。

用法（构建产物齐备的开发环境）：

    .venv/bin/python scripts/diagnose_l3_halo_axial.py

脚本只读库内符号，不写仓库数据文件。全部检查通过时退出码为 0，出现
偏差时退出码为 1。
"""

from __future__ import annotations

import sys

import numpy as np

from e2m2e.algorithm.dynamics import CR3BP_Dynamics, LibrationPoint
from e2m2e.algorithm.family.axial_initial_guess import _vertical_trace
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.family.strategies import axial_fixed_vz0, halo_fixed_z0
from e2m2e.algorithm.orbit_taxonomy.classify import classify_orbit
from e2m2e.algorithm.solver.differential_correction import DifferentialCorrection
from e2m2e.data.types.orbit import Orbit
from e2m2e.integrators import collinear_center_modes_py

#: 第一个垂直临界轨道，Halo 分岔阈值。无量纲会合系，地月 DE421 质量比。
HALO_BIFURCATION_STATE = np.array([-1.696747151165, 0.0, 0.0, 0.0, 1.279560233921, 0.0])
HALO_BIFURCATION_PERIOD = 6.239147491060

#: 第二个垂直临界轨道，Axial 起链种子。
AXIAL_BIFURCATION_STATE = np.array([-1.896261950000, 0.0, 0.0, 0.0, 1.671453260000, 0.0])
AXIAL_BIFURCATION_PERIOD = 6.261619840000

#: 天文学单位换算，1 TU = 4.3424798 天。
TU_DAYS = 4.3424798

#: 固定参数延拓阶梯，无量纲。
HALO_Z0_LADDER = (1.0e-4, 1.0e-3, 5.0e-3, 1.0e-2, 5.0e-2, 1.0e-1, 2.0e-1)
AXIAL_VZ0_LADDER = (1.0e-4, 1.0e-3, 5.0e-3, 1.0e-2, 5.0e-2, 1.0e-1, 1.5e-1)

#: 闭合误差上限。Halo 用研究级 1e-12，Axial 的固定 vz0 修正以 3e-12 收敛。
CLOSURE_TOL = 1.0e-10

#: 纪要参考包络，最后一个阶梯成员的 zmax、周期与 Jacobi。
HALO_REFERENCE = {"z_max_km": 76880.0, "period": 6.238997627, "jacobi": 2.408447745}
AXIAL_REFERENCE = {"z_max_km": 108070.5, "period": 6.261946147, "jacobi": 1.738322642}


def _system(dynamics: CR3BP_Dynamics):
    dynamics.system.compute_libration_points()
    return dynamics.system


def _seed_orbit(dynamics: CR3BP_Dynamics, state: np.ndarray, period: float) -> Orbit:
    orbit = Orbit(
        states=np.asarray(state, dtype=float).reshape(1, -1),
        times=np.array([0.0]),
        system=dynamics.system,
    )
    orbit.period = float(period)
    return orbit


def _correct(
    dynamics: CR3BP_Dynamics,
    kind: str,
    fixed: float,
    period: float,
    state: np.ndarray,
):
    corrector = DifferentialCorrection(dynamics)
    if kind == "halo":
        corrector.configure(halo_fixed_z0(z0=fixed, libration_point=3))
    else:
        corrector.configure(axial_fixed_vz0(vz0=fixed, libration_point=3))
    return corrector.iterate_correction(
        initial_guess=_seed_orbit(dynamics, state, period), verbose=False
    )


def _metrics(
    dynamics: CR3BP_Dynamics, orbit: Orbit, l_positions: dict[int, np.ndarray]
) -> dict[str, float | str]:
    assert orbit.period is not None
    states = orbit.states
    characteristic_length = dynamics.system.characteristic_length
    assert characteristic_length is not None
    closure = float(np.linalg.norm(states[-1] - states[0]))
    jacobi = float(dynamics.system.get_jacobi_constant(states[0]))
    z_max_km = float(np.max(np.abs(states[:, 2]))) * characteristic_length
    y_max_km = float(np.max(np.abs(states[:, 1]))) * characteristic_length
    min_collinear = min(
        float(np.min(np.linalg.norm(states[:, :3] - position, axis=1)))
        for position in l_positions.values()
    )
    taxonomy = classify_orbit(states, period=orbit.period, mu=float(dynamics.system.mu))
    diagnostics = taxonomy.diagnostics
    return {
        "period": float(orbit.period),
        "period_days": float(orbit.period) * TU_DAYS,
        "jacobi": jacobi,
        "z_max_km": z_max_km,
        "y_max_km": y_max_km,
        "closure": closure,
        "min_collinear_du": min_collinear,
        "mean_x_rel_moon": float(diagnostics.get("mean_x_rel_moon", np.nan)),
        "all_crossings_y0": int(diagnostics.get("n_crossings_y0", -1)),
        "crossings_y0": int(diagnostics.get("n_perp_crossings_y0", -1)),
        "crossings_z0": int(diagnostics.get("n_perp_crossings_z0", -1)),
        "labels": (
            ",".join(taxonomy.canonical_labels) or f"unclassified:{taxonomy.unclassified_reason}"
        ),
    }


def _print_metrics(prefix: str, metrics: dict[str, float | str]) -> None:
    print(
        f"{prefix} T={metrics['period']:.9f} TU ({metrics['period_days']:.4f} d) "
        f"C={metrics['jacobi']:.9f} zmax={metrics['z_max_km']:.1f} km "
        f"ymax={metrics['y_max_km']:.1f} km closure={metrics['closure']:.1e} "
        f"minL={metrics['min_collinear_du']:.4f} DU "
        f"xbar={metrics['mean_x_rel_moon']:.3f} "
        f"cy={metrics['all_crossings_y0']} ny={metrics['crossings_y0']} "
        f"nz={metrics['crossings_z0']} "
        f"label={metrics['labels']}"
    )


def _matches_reference(members: list[dict[str, float | str]], reference: dict[str, float]) -> bool:
    """检查最后一个成员的包络是否与纪要参考值一致。"""
    if not members:
        return False
    last = members[-1]
    return (
        abs(float(last["z_max_km"]) - reference["z_max_km"])
        <= max(1.0, 0.01 * reference["z_max_km"])
        and abs(float(last["period"]) - reference["period"]) <= 1e-4
        and abs(float(last["jacobi"]) - reference["jacobi"]) <= 1e-4
    )


def _continue_family(
    dynamics: CR3BP_Dynamics,
    kind: str,
    bifurcation_state: np.ndarray,
    bifurcation_period: float,
    ladder: tuple[float, ...],
    l_positions: dict[int, np.ndarray],
) -> tuple[list[dict[str, float | str]], float | None]:
    """从临界轨道起链，按固定参数阶梯延拓，返回成员与中断参数。"""
    members: list[dict[str, float | str]] = []
    previous_state = bifurcation_state.copy()
    previous_period = bifurcation_period
    for fixed in ladder:
        state = previous_state.copy()
        if kind == "halo":
            state[2] = fixed
        else:
            state[5] = fixed
        result = _correct(dynamics, kind, fixed, previous_period, state)
        if result.orbit is None:
            print(f"{kind} fixed={fixed:+.4e}: FAIL {result.status.value} {result.message[:80]}")
            return members, fixed
        orbit = result.orbit
        metrics = _metrics(dynamics, orbit, l_positions)
        if float(metrics["closure"]) > CLOSURE_TOL:
            print(f"{kind} fixed={fixed:+.4e}: closure 超限，停止")
            return members, fixed
        _print_metrics(f"{kind} fixed={fixed:+.4e}:", metrics)
        members.append({"fixed": fixed, **metrics})
        previous_state = orbit.states[0].copy()
        assert orbit.period is not None
        previous_period = orbit.period
    return members, None


def main() -> int:
    dynamics = CR3BP_Dynamics(earth_moon_system())
    system = _system(dynamics)
    mu = float(system.mu)
    x_l, omega_xy, omega_z, _ = collinear_center_modes_py(mu, 3)
    print(f"mu={mu:.15f} L3 x0={x_l:.10f}")
    print(f"omega_xy={omega_xy:.10f} omega_z={omega_z:.10f} ratio={omega_z / omega_xy:.10f}")
    l_positions = {
        point: np.asarray(system.get_libration_point(LibrationPoint[f"L{point}"]))
        for point in (1, 2, 3)
    }

    failures: list[str] = []

    halo_seed = _seed_orbit(dynamics, HALO_BIFURCATION_STATE, HALO_BIFURCATION_PERIOD)
    halo_vt = _vertical_trace(dynamics, halo_seed)
    halo_c = float(system.get_jacobi_constant(HALO_BIFURCATION_STATE))
    print(
        f"halo bifurcation: x0={HALO_BIFURCATION_STATE[0]:.12f} "
        f"T={HALO_BIFURCATION_PERIOD:.12f} C={halo_c:.12f} vt={halo_vt:.12f}"
    )
    if abs(halo_vt - 1.0) > 1e-8:
        failures.append("Halo 临界轨道 vt 不为 1")

    axial_seed = _seed_orbit(dynamics, AXIAL_BIFURCATION_STATE, AXIAL_BIFURCATION_PERIOD)
    axial_vt = _vertical_trace(dynamics, axial_seed)
    axial_c = float(system.get_jacobi_constant(AXIAL_BIFURCATION_STATE))
    print(
        f"axial bifurcation: x0={AXIAL_BIFURCATION_STATE[0]:.12f} "
        f"T={AXIAL_BIFURCATION_PERIOD:.12f} C={axial_c:.12f} vt={axial_vt:.12f}"
    )
    if abs(axial_vt - 1.0) > 1e-8:
        failures.append("Axial 临界轨道 vt 不为 1")

    print("== Halo 族（第一临界轨道）==")
    halo_members, halo_stopped = _continue_family(
        dynamics,
        "halo",
        HALO_BIFURCATION_STATE,
        HALO_BIFURCATION_PERIOD,
        HALO_Z0_LADDER,
        l_positions,
    )
    if halo_stopped is not None:
        failures.append(f"Halo 阶梯在 fixed={halo_stopped:+.4e} 处中断")
    elif len(halo_members) != len(HALO_Z0_LADDER):
        failures.append("Halo 阶梯成员数与阶梯长度不一致")
    elif not _matches_reference(halo_members, HALO_REFERENCE):
        failures.append("Halo 包络与纪要参考值不符")
    if not halo_members:
        failures.append("Halo 族没有收敛成员")

    print("== Axial 族（第二临界轨道）==")
    axial_members, axial_stopped = _continue_family(
        dynamics,
        "axial",
        AXIAL_BIFURCATION_STATE,
        AXIAL_BIFURCATION_PERIOD,
        AXIAL_VZ0_LADDER,
        l_positions,
    )
    if axial_stopped is not None:
        failures.append(f"Axial 阶梯在 fixed={axial_stopped:+.4e} 处中断")
    elif len(axial_members) != len(AXIAL_VZ0_LADDER):
        failures.append("Axial 阶梯成员数与阶梯长度不一致")
    elif not _matches_reference(axial_members, AXIAL_REFERENCE):
        failures.append("Axial 包络与纪要参考值不符")
    if not axial_members:
        failures.append("Axial 族没有收敛成员")

    if halo_members:
        print(
            "halo envelope: zmax {:.1f}..{:.1f} km, T {:.6f}..{:.6f} TU".format(
                halo_members[0]["z_max_km"],
                halo_members[-1]["z_max_km"],
                halo_members[0]["period"],
                halo_members[-1]["period"],
            )
        )
    if axial_members:
        print(
            "axial envelope: zmax {:.1f}..{:.1f} km, T {:.6f}..{:.6f} TU".format(
                axial_members[0]["z_max_km"],
                axial_members[-1]["z_max_km"],
                axial_members[0]["period"],
                axial_members[-1]["period"],
            )
        )

    if failures:
        print("FAIL: " + "，".join(failures))
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
