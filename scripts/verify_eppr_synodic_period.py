"""EPPR 一个会合周期的同模型验收（手工诊断）。

以地心 J2000 初值 ``[380000, 0, 0, 0, 1, 0]``（km 与 km/s）传播，弧长取一个会合周期，第三组
另取 1 天与 5 天，给出三组数。

1. 同模型一致性。历元 2459000.0，把 EPPR 默认配置的末态经 ``EPPRJ2000System`` 换算到
   太阳系质心系，与地月日点质量三体的直接积分比较，GM 取 ``get_gm`` 按已加载星历给出的值。
   实测位置差约 0.004 km，阈值取 0.05 km。EPPR 一个会合周期的自收敛在 0.002 km 到
   0.018 km 之间，随积分设置变动，阈值留在噪声水平之上。两主星 GM 改取 CR3BP 约定
   ``1 - mu``、``mu`` 的参照与默认配置相差约 0.08 km，GM 取值是否跟随内核可由此识别，
   两种 GM 取值的差值只打印不设阈值。第三体为空时与默认参照相差 1e7 km 量级，缺项可由
   此识别。
2. 同列表一致性。两侧天体列表都取地月日加七颗行星，EPPR 末态换算到地心 J2000，与
   ``EphemerisDynamics`` 比较，历元取 JD 2459000.0 与 JD 2460461.5，实测 0.44 km 与
   0.31 km，阈值取 1 km，达到阈值即非零退出。质心平动加速度 ``a_bc`` 取星历地月质心的
   绝对加速度，``EphemerisDynamics`` 的原点加速度取所列天体的点质量引力之和，列表一致
   时两种定义给出同一个点质量模型，残余差值与太阳对地球的相对论修正同量级。
3. 默认列表的截断误差。默认只配太阳，未列入的行星只出现在 ``a_bc`` 里，等于在地月质心
   系叠加一个均匀加速度，大小取 ``a_bc`` 减太阳对地月质心的点质量引力，JD 2458999.5 到
   2459001.5 与 JD 2460461.0 到 2460462.0 各隔半天的八个历元上在 1.7e-10 km/s^2 到
   2.2e-10 km/s^2 之间，随弧长平方增长。位置影响取默认配置与加七颗行星配置两次 EPPR
   传播之差，八个历元上一个会合周期在 1.5e2 km 到 6.3e2 km 之间，历元 JD 2459000.0 处
   传播 1 天与 5 天分别约 0.8 km 与 19 km。本组只打印，不设阈值。

直接运行：``.venv/bin/python scripts/verify_eppr_synodic_period.py``
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from e2m2e.algorithm.coordinate import EPPRJ2000System
from e2m2e.algorithm.design.design_orbit import default_kernel_dir, load_design_kernels
from e2m2e.algorithm.dynamics import (
    CR3BPSystem,
    EphemerisDynamics,
    EphemerisSystem,
    EPPRDynamics,
    EPPRSystem,
)
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.data.constants import SECONDS_PER_DAY, Datum
from e2m2e.data.kernels.manager import SPICEManager


def _et_of_julian_day(julian_day: float) -> float:
    return (julian_day - 2451545.0) * SECONDS_PER_DAY


def _julian_day(et0: float) -> float:
    return 2451545.0 + et0 / SECONDS_PER_DAY


ET0 = _et_of_julian_day(2459000.0)
#: 同列表一致性校核的两个历元，JD 2459000.0（2020-05-30）与 JD 2460461.5（2024-05-31）。
MATCHED_LIST_EPOCHS = (ET0, _et_of_julian_day(2460461.5))
#: 默认列表截断误差随历元变化的扫描历元，JD 2458999.5 到 2459001.5 与 JD 2460461.0 到
#: 2460462.0，各隔半天。
TRUNCATION_EPOCHS = tuple(
    _et_of_julian_day(julian_day)
    for julian_day in (
        2458999.5,
        2459000.0,
        2459000.5,
        2459001.0,
        2459001.5,
        2460461.0,
        2460461.5,
        2460462.0,
    )
)
INITIAL_J2000 = np.array([380000.0, 0.0, 0.0, 0.0, 1.0, 0.0])
TIME_UNIT = Datum.DE421.char_time_s
MU = Datum.DE421.mu
LSTAR = Datum.DE421.char_length_km
SYNODIC_DAYS = 29.530588
SYNODIC_TU = SYNODIC_DAYS * SECONDS_PER_DAY / TIME_UNIT
PLANETS = ("MERCURY", "VENUS", "MARS", "JUPITER", "SATURN", "URANUS", "NEPTUNE")
#: 两侧一致的天体列表：EPPR 的第三体与 ``EphemerisDynamics`` 的天体都取太阳加七颗行星。
MATCHED_THIRD_BODIES = ("SUN", *PLANETS)
MATCHED_BODIES = ("EARTH", "MOON", "SUN", *PLANETS)
THRESHOLD_KM = 0.05
MATCHED_THRESHOLD_KM = 1.0
#: 默认列表截断误差按弧长标度打印的弧长，天，历元取 JD 2459000.0。
SHORT_ARC_DAYS = (1.0, 5.0)


def inertial_reference(
    spice: SPICEManager, tau_end: float, *, primaries_cr3bp_convention: bool = False
) -> np.ndarray:
    """太阳系质心系里地月日点质量三体的直接积分末态 (6,)。

    GM 默认取 ``get_gm`` 按已加载星历给出的值。``primaries_cr3bp_convention`` 为真时，
    地球与月球改取 CR3BP 约定的隐含值 ``(1 - mu) lstar^3/t_c^2`` 与 ``mu lstar^3/t_c^2``，
    用来给出两种 GM 取值之差的量级。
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


def eppr_geocentric(
    spice: SPICEManager,
    cr3bp: CR3BPSystem,
    converter: EPPRJ2000System,
    et0: float,
    third_bodies: tuple[str, ...],
    arc_days: float = SYNODIC_DAYS,
) -> np.ndarray:
    """``EPPRDynamics`` 从 ``et0`` 起传播 ``arc_days`` 天的地心 J2000 末态 (6,)。"""
    tau_end = arc_days * SECONDS_PER_DAY / TIME_UNIT
    system = EPPRSystem(cr3bp, spice=spice, et0=et0, third_bodies=third_bodies)
    dynamics = EPPRDynamics(system)
    dynamics.rtol = 1e-11
    dynamics.atol = 1e-11
    dynamics.max_step = SYNODIC_TU / 120.0
    state_eppr0 = converter.j2000_to_eppr(INITIAL_J2000, 0.0, et0)
    end = dynamics.propagate(state_eppr0, (0.0, tau_end))["states"][-1]
    return converter.eppr_to_j2000(end, tau_end, et0)


def uniform_acceleration(spice: SPICEManager, cr3bp: CR3BPSystem, et0: float) -> float:
    """默认配置下 ``a_bc`` 减太阳对地月质心的点质量引力之模，km/s^2。

    未列入的天体只出现在 ``a_bc`` 里，这个差就是它们在地月质心系带入的均匀加速度。
    """
    earth = spice.get_body_state("EARTH", et0, "J2000", "SOLAR SYSTEM BARYCENTER")[:3]
    moon = spice.get_body_state("MOON", et0, "J2000", "SOLAR SYSTEM BARYCENTER")[:3]
    barycenter = earth + MU * (moon - earth)
    to_sun = spice.get_body_state("SUN", et0, "J2000", "SOLAR SYSTEM BARYCENTER")[:3] - barycenter
    sun_pull = spice.get_gm("SUN") * to_sun / np.linalg.norm(to_sun) ** 3
    frame_model = EPPRSystem(cr3bp, spice=spice, et0=et0).frame_model
    barycenter_accel = frame_model.frame_state(et0).barycenter_accel
    return float(np.linalg.norm(barycenter_accel - sun_pull))


def restricted_geocentric(spice: SPICEManager, bodies: tuple[str, ...], et0: float) -> np.ndarray:
    """``EphemerisDynamics`` 从 ``et0`` 起一个会合周期的地心 J2000 末态 (6,)。"""
    system = EphemerisSystem(bodies=list(bodies), spice=spice, origin="EARTH")
    dynamics = EphemerisDynamics(system)
    dynamics.rtol = 1e-12
    dynamics.atol = 1e-9
    dynamics.max_step = 600.0
    result = dynamics.propagate(INITIAL_J2000, (et0, et0 + SYNODIC_TU * TIME_UNIT))
    return np.asarray(result["states"][-1], dtype=float)


def _separation(state_a: np.ndarray, state_b: np.ndarray) -> float:
    return float(np.linalg.norm(state_a[:3] - state_b[:3]))


def main() -> int:
    spice = SPICEManager()
    load_design_kernels(spice, default_kernel_dir())
    cr3bp = earth_moon_system()
    converter = EPPRJ2000System(cr3bp_system=cr3bp, spice=spice)
    reference = inertial_reference(spice, SYNODIC_TU)
    reference_cr3bp_gm = inertial_reference(spice, SYNODIC_TU, primaries_cr3bp_convention=True)
    failed = False

    print(f"历元 JD 2459000.0，弧长 {SYNODIC_TU * TIME_UNIT / SECONDS_PER_DAY:.6f} d")
    for third_bodies in (("SUN",), ()):
        geocentric = eppr_geocentric(spice, cr3bp, converter, ET0, third_bodies)
        earth_end = spice.get_body_state(
            "EARTH",
            ET0 + SYNODIC_TU * TIME_UNIT,
            "J2000",
            "SOLAR SYSTEM BARYCENTER",
        )[:3]
        inertial_end = earth_end + geocentric[:3]
        difference = _separation(inertial_end, reference)
        print(f"third_bodies={third_bodies}: 一个会合周期位置差 {difference:.4f} km")
        if third_bodies:
            cross_basis = _separation(inertial_end, reference_cr3bp_gm)
            print(f"两主星 GM 取 1 - mu、mu 的参照：位置差 {cross_basis:.4f} km（只打印）")
            if difference >= THRESHOLD_KM:
                print(f"超过阈值 {THRESHOLD_KM} km")
                failed = True

    print("同列表一致性（两侧天体列表都取地月日加七颗行星）")
    matched_max = 0.0
    for et0 in MATCHED_LIST_EPOCHS:
        same_model = _separation(
            eppr_geocentric(spice, cr3bp, converter, et0, MATCHED_THIRD_BODIES),
            restricted_geocentric(spice, MATCHED_BODIES, et0),
        )
        matched_max = max(matched_max, same_model)
        print(f"  JD {_julian_day(et0):.1f}：EPPR 与 EphemerisDynamics {same_model:.4f} km")
    if matched_max >= MATCHED_THRESHOLD_KM:
        print(f"同列表差值达到阈值 {MATCHED_THRESHOLD_KM} km")
        failed = True

    print("默认列表的截断误差（默认配置相对加七颗行星配置，同一实现，只打印）")
    accelerations = {}
    truncations = {}
    for et0 in TRUNCATION_EPOCHS:
        accelerations[et0] = uniform_acceleration(spice, cr3bp, et0)
        default = eppr_geocentric(spice, cr3bp, converter, et0, ("SUN",))
        extended = eppr_geocentric(spice, cr3bp, converter, et0, MATCHED_THIRD_BODIES)
        truncations[et0] = _separation(default, extended)
        print(
            f"  JD {_julian_day(et0):.1f}：均匀加速度 {accelerations[et0]:.4e} km/s^2，"
            f"一个会合周期的位置影响 {truncations[et0]:.4f} km"
        )
    print(
        f"  {len(accelerations)} 个历元的均匀加速度最小值 "
        f"{min(accelerations.values()):.4e} km/s^2，最大值 {max(accelerations.values()):.4e} km/s^2"
    )
    print(
        f"  {len(truncations)} 个历元的最小值 {min(truncations.values()):.4f} km，"
        f"最大值 {max(truncations.values()):.4f} km"
    )
    for days in SHORT_ARC_DAYS:
        default = eppr_geocentric(spice, cr3bp, converter, ET0, ("SUN",), arc_days=days)
        extended = eppr_geocentric(
            spice, cr3bp, converter, ET0, MATCHED_THIRD_BODIES, arc_days=days
        )
        print(
            f"  JD {_julian_day(ET0):.1f}：传播 {days:g} 天的位置影响 "
            f"{_separation(default, extended):.4f} km"
        )

    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
