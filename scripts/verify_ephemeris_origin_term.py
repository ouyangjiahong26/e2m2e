"""星历受限 N 体原点加速度项定义的同模型验收（手工诊断）。

``EphemerisDynamics`` 的间接项取所列摄动天体对原点天体的点质量引力之和。本脚本以地心
J2000 初值 ``[380000, 0, 0, 0, 1, 0]``（km 与 km/s）传播一个会合周期，历元取 JD 2459000.0，
受限定义的误差在 JD 2460461.5 另算，给出三组数：

1. 同定义一致性。``EphemerisDynamics`` 与太阳系质心系同一天体列表的直接积分相差
   0.44 km，阈值取 1 km，达到阈值即非零退出，两个历元都校核。残余差值与太阳对地球
   的相对论修正同量级。另核对 Rust 传播与 Python 运动方程用 scipy 求解的末态一致。
2. 受限定义的误差。天体列表只有地月日时，未列入的行星只以潮汐项进入。历元 JD 2459000.0
   处金星近下合，潮汐项 1.5e-12 km/s^2，一个会合周期的位置影响 2.9 km。历元 JD 2460461.5
   处金星远离下合，两数为 0.9e-13 km/s^2 与 0.15 km。位置影响取地月日列表与地月日加
   行星列表两次 ``EphemerisDynamics`` 传播之差。
3. 两种定义的差值。在太阳系质心系只按地月日积分、末态再减去星历地球状态，得到的不是同一
   模型，JD 2459000.0 处与 ``EphemerisDynamics`` 相差 492 km。JD 2458999.5 到 2459001.5
   与 JD 2460461.0 到 2460462.0 各隔半天的八个历元上，差值在 1.5e2 km 到 6.3e2 km
   之间。星历地球加速度与地月日点质量引力之和的残差等于未列入行星对地球的直接引力，
   这就是差值的来源。本组只打印，不设阈值。

直接运行：``.venv/bin/python scripts/verify_ephemeris_origin_term.py``
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from e2m2e.algorithm.design.design_orbit import default_kernel_dir, load_design_kernels
from e2m2e.algorithm.dynamics import EphemerisDynamics, EphemerisSystem
from e2m2e.data.constants import SECONDS_PER_DAY, SPEED_OF_LIGHT_KMS
from e2m2e.data.kernels.manager import SPICEManager


def _et_of_julian_day(julian_day: float) -> float:
    return (julian_day - 2451545.0) * SECONDS_PER_DAY


def _julian_day(et0: float) -> float:
    return 2451545.0 + et0 / SECONDS_PER_DAY


ET0 = _et_of_julian_day(2459000.0)
#: 受限定义误差与同定义残差核对的两个历元，JD 2459000.0（2020-05-30，金星近下合）与
#: JD 2460461.5（2024-05-31，金星远离下合）。
RESTRICTED_ERROR_EPOCHS = (ET0, _et_of_julian_day(2460461.5))
#: 两种定义的差值随历元变化的扫描历元，JD 2458999.5 到 2459001.5 与 JD 2460461.0 到
#: 2460462.0，各隔半天。
ANCHORED_REFERENCE_EPOCHS = tuple(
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
INITIAL_GEOCENTRIC = np.array([380000.0, 0.0, 0.0, 0.0, 1.0, 0.0])
ARC_SECONDS = 29.530588 * SECONDS_PER_DAY
EARTH_MOON_SUN = ("EARTH", "MOON", "SUN")
PLANETS = ("MERCURY", "VENUS", "MARS", "JUPITER", "SATURN", "URANUS", "NEPTUNE")
SSB = "SOLAR SYSTEM BARYCENTER"
THRESHOLD_KM = 1.0
EARTH_ACCELERATION_STEP = 60.0


def _state(spice: SPICEManager, body: str, et: float) -> np.ndarray:
    """天体相对太阳系质心的 J2000 状态 (6,)。"""
    return np.asarray(spice.get_body_state(body, et, "J2000", SSB), dtype=float)


def _pull(spice: SPICEManager, body: str, probe: np.ndarray, et: float) -> np.ndarray:
    """``body`` 对 ``probe`` 处质点的点质量引力加速度 (3,)，km/s^2。"""
    offset = probe - _state(spice, body, et)[:3]
    return -float(spice.get_gm(body)) * offset / np.linalg.norm(offset) ** 3


def _geocentric_dynamics(spice: SPICEManager, bodies: tuple[str, ...]) -> EphemerisDynamics:
    """原点在地球的 ``EphemerisDynamics``，积分容差取与包内实现相同的量级。"""
    dynamics = EphemerisDynamics(EphemerisSystem(bodies=list(bodies), spice=spice, origin="EARTH"))
    dynamics.rtol = 1e-12
    dynamics.atol = 1e-9
    dynamics.max_step = 600.0
    return dynamics


def restricted_geocentric(
    spice: SPICEManager, bodies: tuple[str, ...], et0: float = ET0
) -> np.ndarray:
    """``EphemerisDynamics``（Rust 路径）从 ``et0`` 起一个会合周期的地心末态 (6,)。"""
    dynamics = _geocentric_dynamics(spice, bodies)
    result = dynamics.propagate(INITIAL_GEOCENTRIC, (et0, et0 + ARC_SECONDS))
    return np.asarray(result["states"][-1], dtype=float)


def python_equations_geocentric(spice: SPICEManager) -> np.ndarray:
    """Python 运动方程用 scipy 求解的地心末态 (6,)，与 Rust 路径对照。"""
    dynamics = _geocentric_dynamics(spice, EARTH_MOON_SUN)
    solution = solve_ivp(
        dynamics.equations_of_motion,
        (ET0, ET0 + ARC_SECONDS),
        INITIAL_GEOCENTRIC,
        method="DOP853",
        rtol=1e-12,
        atol=1e-9,
        max_step=600.0,
    )
    assert solution.success
    return solution.y[:, -1]


def inertial_geocentric(
    spice: SPICEManager, bodies: tuple[str, ...], et0: float = ET0
) -> np.ndarray:
    """太阳系质心系里按 ``bodies`` 的点质量引力直接积分，末态减去星历地球状态 (6,)。"""
    gms = {body: float(spice.get_gm(body)) for body in bodies}

    def rhs(t_seconds: float, state: np.ndarray) -> np.ndarray:
        acceleration = np.zeros(3)
        for body in bodies:
            offset = state[:3] - _state(spice, body, t_seconds)[:3]
            acceleration -= gms[body] * offset / np.linalg.norm(offset) ** 3
        return np.concatenate([state[3:], acceleration])

    solution = solve_ivp(
        rhs,
        (et0, et0 + ARC_SECONDS),
        _state(spice, "EARTH", et0) + INITIAL_GEOCENTRIC,
        method="DOP853",
        rtol=1e-12,
        atol=1e-9,
    )
    assert solution.success
    return solution.y[:, -1] - _state(spice, "EARTH", et0 + ARC_SECONDS)


def _earth_acceleration(spice: SPICEManager) -> np.ndarray:
    """星历地球相对太阳系质心的加速度，速度中心差分，km/s^2。"""
    step = EARTH_ACCELERATION_STEP
    return (_state(spice, "EARTH", ET0 + step)[3:] - _state(spice, "EARTH", ET0 - step)[3:]) / (
        2.0 * step
    )


def origin_acceleration_residual(spice: SPICEManager) -> tuple[np.ndarray, np.ndarray]:
    """星历地球加速度减地月日点质量引力之和，与未列入行星对地球的直接引力。"""
    earth = _state(spice, "EARTH", ET0)[:3]
    listed_pull = sum(_pull(spice, body, earth, ET0) for body in EARTH_MOON_SUN[1:])
    unlisted_pull = sum(_pull(spice, body, earth, ET0) for body in PLANETS)
    return _earth_acceleration(spice) - listed_pull, unlisted_pull


def unexplained_residual(spice: SPICEManager) -> tuple[float, float, float]:
    """星历地球加速度减全部所列天体的点质量引力，与太阳一项相对论修正的对照。

    返回 ``(残差的模, 残差与太阳引力的方向余弦, 3 GM^2 / (c^2 r^3))``，加速度单位 km/s^2。
    """
    earth = _state(spice, "EARTH", ET0)[:3]
    listed_pull = sum(_pull(spice, body, earth, ET0) for body in EARTH_MOON_SUN[1:] + PLANETS)
    sun_pull = _pull(spice, "SUN", earth, ET0)
    residual = _earth_acceleration(spice) - listed_pull
    sun_distance = float(np.linalg.norm(earth - _state(spice, "SUN", ET0)[:3]))
    gm_sun = float(spice.get_gm("SUN"))
    relativistic = 3.0 * gm_sun**2 / (SPEED_OF_LIGHT_KMS**2 * sun_distance**3)
    cosine = float(
        np.dot(residual, sun_pull) / (np.linalg.norm(residual) * np.linalg.norm(sun_pull))
    )
    return float(np.linalg.norm(residual)), cosine, relativistic


def planetary_tide(spice: SPICEManager, et0: float) -> float:
    """未列入行星在初值处相对地球的潮汐加速度模，km/s^2。"""
    earth = _state(spice, "EARTH", et0)[:3]
    tide = sum(
        _pull(spice, body, earth + INITIAL_GEOCENTRIC[:3], et0) - _pull(spice, body, earth, et0)
        for body in PLANETS
    )
    return float(np.linalg.norm(tide))


def _separation(state_a: np.ndarray, state_b: np.ndarray) -> float:
    return float(np.linalg.norm(state_a[:3] - state_b[:3]))


def main() -> int:
    spice = SPICEManager()
    load_design_kernels(spice, default_kernel_dir())
    residual, unlisted_pull = origin_acceleration_residual(spice)
    cosine = float(
        np.dot(residual, unlisted_pull) / (np.linalg.norm(residual) * np.linalg.norm(unlisted_pull))
    )
    residual_norm, cosine_sun, relativistic = unexplained_residual(spice)
    restricted = {
        et0: restricted_geocentric(spice, EARTH_MOON_SUN, et0) for et0 in ANCHORED_REFERENCE_EPOCHS
    }
    restricted_plus_planets = {
        et0: restricted_geocentric(spice, EARTH_MOON_SUN + PLANETS, et0)
        for et0 in RESTRICTED_ERROR_EPOCHS
    }
    inertial_full = {
        et0: inertial_geocentric(spice, EARTH_MOON_SUN + PLANETS, et0)
        for et0 in RESTRICTED_ERROR_EPOCHS
    }
    anchored_reference = {
        et0: inertial_geocentric(spice, EARTH_MOON_SUN, et0) for et0 in ANCHORED_REFERENCE_EPOCHS
    }
    listed = restricted[ET0]
    reference_listed = anchored_reference[ET0]

    print(f"历元 JD 2459000.0，弧长 {ARC_SECONDS / SECONDS_PER_DAY:.6f} d")
    print(f"星历地球加速度减地月日点质量引力之和: {np.linalg.norm(residual):.4e} km/s^2")
    print(
        f"未列入行星对地球的直接引力: {np.linalg.norm(unlisted_pull):.4e} km/s^2，"
        f"两者方向余弦 {cosine:.7f}，"
        f"模差 {np.linalg.norm(residual - unlisted_pull):.3e} km/s^2"
    )
    print(
        f"星历地球加速度减全部所列天体点质量引力之和: {residual_norm:.4e} km/s^2，"
        f"与太阳引力的方向余弦 {cosine_sun:.4f}，"
        f"太阳一项相对论修正 3 GM^2 / (c^2 r^3) 为 {relativistic:.4e} km/s^2"
    )
    print(f"同定义一致性（两侧天体列表相同，阈值 {THRESHOLD_KM} km）")
    same_model_max = 0.0
    for et0 in RESTRICTED_ERROR_EPOCHS:
        same_model = _separation(restricted_plus_planets[et0], inertial_full[et0])
        same_model_max = max(same_model_max, same_model)
        print(
            f"  JD {_julian_day(et0):.1f}：EphemerisDynamics(地月日加行星) "
            f"与同列表的太阳系质心系参照 {same_model:.4f} km"
        )
    print(
        f"  EphemerisDynamics(地月日) 的 Rust 传播与 Python 运动方程: "
        f"{_separation(listed, python_equations_geocentric(spice)):.4f} km"
    )
    print("受限定义的误差（地月日列表相对地月日加行星列表，同一实现）")
    for et0 in RESTRICTED_ERROR_EPOCHS:
        print(
            f"  JD {_julian_day(et0):.1f}：行星潮汐项 {planetary_tide(spice, et0):.4e} km/s^2，"
            f"一个会合周期的位置影响 "
            f"{_separation(restricted[et0], restricted_plus_planets[et0]):.4f} km"
        )
    print("两种定义的差值（只打印，不作误差或验收指标）")
    cross_gaps = {
        et0: _separation(restricted[et0], anchored_reference[et0])
        for et0 in ANCHORED_REFERENCE_EPOCHS
    }
    for et0, gap in cross_gaps.items():
        print(
            f"  JD {_julian_day(et0):.1f}：EphemerisDynamics(地月日) "
            f"与只按地月日积分再减星历地球状态的参照 {gap:.4f} km"
        )
    print(
        f"  {len(cross_gaps)} 个历元的最小值 {min(cross_gaps.values()):.4f} km，"
        f"最大值 {max(cross_gaps.values()):.4f} km"
    )
    print(
        f"  JD {_julian_day(ET0):.1f}：只按地月日积分再减星历地球状态的参照 "
        f"与全部行星的太阳系质心系参照 "
        f"{_separation(reference_listed, inertial_full[ET0]):.4f} km"
    )
    print(
        f"  JD {_julian_day(ET0):.1f}：EphemerisDynamics(地月日) "
        f"与全部行星的太阳系质心系参照 {_separation(listed, inertial_full[ET0]):.4f} km"
    )

    if same_model_max >= THRESHOLD_KM:
        print(f"同定义差值达到阈值 {THRESHOLD_KM} km")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
