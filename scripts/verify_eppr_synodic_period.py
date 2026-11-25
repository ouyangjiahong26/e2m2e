"""EPPR 一个会合周期的同模型验收（手工诊断）。

以地心 J2000 初值 ``[380000, 0, 0, 0, 1, 0]``（km 与 km/s）从历元 2459000.0 传播一个
会合周期，把 EPPR 末态经 ``EPPRJ2000System`` 换算到太阳系质心系，与地月日点质量三体
的直接积分比较，GM 取 ``get_gm`` 的已加载星历口径。默认配置实测位置差约 0.004 km，
阈值取 0.05 km。EPPR 一个会合周期的自收敛在 0.002 km 到 0.018 km 之间，随积分设置
变动，阈值留在底噪之上。两主星 GM 改取 CR3BP 约定 ``1 - mu``、``mu`` 的参照与默认
配置相差约 0.08 km，GM 口径是否跟随内核可由此识别，这个跨口径差值只打印不设阈值。
第三体为空时与默认参照相差 1e7 km 量级，缺项可由此识别。

直接运行：``.venv/bin/python scripts/verify_eppr_synodic_period.py``
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from e2m2e.algorithm.coordinate import EPPRJ2000System
from e2m2e.algorithm.design.design_orbit import default_kernel_dir, load_design_kernels
from e2m2e.algorithm.dynamics import EPPRDynamics, EPPRSystem
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.data.constants import SECONDS_PER_DAY, Datum
from e2m2e.data.kernels.manager import SPICEManager

ET0 = (2459000.0 - 2451545.0) * SECONDS_PER_DAY
INITIAL_J2000 = np.array([380000.0, 0.0, 0.0, 0.0, 1.0, 0.0])
TIME_UNIT = Datum.DE421.char_time_s
MU = Datum.DE421.mu
LSTAR = Datum.DE421.char_length_km
SYNODIC_TU = 29.530588 * SECONDS_PER_DAY / TIME_UNIT
THRESHOLD_KM = 0.05


def inertial_reference(
    spice: SPICEManager, tau_end: float, *, primaries_cr3bp_convention: bool = False
) -> np.ndarray:
    """太阳系质心系里地月日点质量三体的直接积分末态 (6,)。

    GM 默认取 ``get_gm`` 的已加载星历口径。``primaries_cr3bp_convention`` 为真时，
    地球与月球改取 CR3BP 约定的隐含值 ``(1 - mu) lstar^3/t_c^2`` 与 ``mu lstar^3/t_c^2``，
    用来给出跨口径差值的量级。
    """
    bodies = ("EARTH", "MOON", "SUN")
    gms = {body: spice.get_gm(body) for body in bodies}
    if primaries_cr3bp_convention:
        gms["EARTH"] = (1.0 - MU) * LSTAR**3 / TIME_UNIT**2
        gms["MOON"] = MU * LSTAR**3 / TIME_UNIT**2
    earth0 = spice.get_body_state("EARTH", ET0, "J2000", "SOLAR SYSTEM BARYCENTER")

    def rhs(t_seconds: float, state: np.ndarray) -> np.ndarray:
        acceleration = np.zeros(3)
        for body in bodies:
            body_position = spice.get_body_state(
                body, t_seconds, "J2000", "SOLAR SYSTEM BARYCENTER"
            )[:3]
            offset = state[:3] - body_position
            acceleration -= gms[body] * offset / np.linalg.norm(offset) ** 3
        return np.concatenate([state[3:], acceleration])

    solution = solve_ivp(
        rhs,
        (ET0, ET0 + tau_end * TIME_UNIT),
        earth0 + INITIAL_J2000,
        method="DOP853",
        rtol=1e-12,
        atol=1e-9,
    )
    assert solution.success
    return solution.y[:, -1]


def main() -> int:
    spice = SPICEManager()
    load_design_kernels(spice, default_kernel_dir())
    cr3bp = earth_moon_system()
    converter = EPPRJ2000System(cr3bp_system=cr3bp, spice=spice)
    state_eppr0 = converter.j2000_to_eppr(INITIAL_J2000, 0.0, ET0)
    reference = inertial_reference(spice, SYNODIC_TU)
    reference_cr3bp_gm = inertial_reference(spice, SYNODIC_TU, primaries_cr3bp_convention=True)

    for third_bodies in (("SUN",), ()):
        dynamics = EPPRDynamics(EPPRSystem(cr3bp, spice=spice, et0=ET0, third_bodies=third_bodies))
        dynamics.rtol = 1e-11
        dynamics.atol = 1e-11
        dynamics.max_step = SYNODIC_TU / 120.0
        result = dynamics.propagate(state_eppr0, (0.0, SYNODIC_TU))
        geocentric = converter.eppr_to_j2000(result["states"][-1], SYNODIC_TU, ET0)
        earth_end = spice.get_body_state(
            "EARTH",
            ET0 + SYNODIC_TU * TIME_UNIT,
            "J2000",
            "SOLAR SYSTEM BARYCENTER",
        )
        difference = float(np.linalg.norm(earth_end[:3] + geocentric[:3] - reference[:3]))
        print(f"third_bodies={third_bodies}: 一个会合周期位置差 {difference:.4f} km")
        if third_bodies:
            cross_basis = float(
                np.linalg.norm(earth_end[:3] + geocentric[:3] - reference_cr3bp_gm[:3])
            )
            print(f"两主星 GM 取 1 - mu、mu 口径的参照：位置差 {cross_basis:.4f} km（只打印）")
            if difference >= THRESHOLD_KM:
                print(f"超过阈值 {THRESHOLD_KM} km")
                return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
