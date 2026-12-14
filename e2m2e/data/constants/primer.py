"""Primer 常数集（Rosengren et al. 2026 §5 自洽集合，供通用尺度与分区分析共用）。

论文《The Astrodynamics Primer on Cislunar and Translunar Space》的分区尺度
（Laplace 半径、Hill 球、SOI 族、共振梯、tidal parity）全部以下列常数复现。
这些数值构成一套自洽的已发表集合：GM 取 JPL/NAIF SPICE，月球平均轨道
根数取 Simon et al. 1994，$J_2$ 与参考半径取 GGM02 归一。

与 ``universal``/``datum`` 的取值刻意不同（例如月球平均半长轴 383397.7725 km
是轨道根数意义下的量，不同于 DE421 特征长度 384400 km）。分区计算必须整套
使用本节常数，不得与其他来源混搭，否则复算值系统性漂移。见 ADR 0041。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import cast

from ._loader import _load_section
from .bodies import MOON
from .sources import ConstantSource
from .universal import AU_KM

_PRIMER: dict[str, dict[str, object]] = cast(dict[str, dict[str, object]], _load_section("primer"))


def _value(key: str) -> float:
    try:
        entry = _PRIMER[key]
    except KeyError as exc:
        raise KeyError(f"constants.toml 中 [primer] 缺少 {key!r}") from exc
    if isinstance(entry, dict):
        return float(entry["value"])  # type: ignore[arg-type]
    return float(entry)  # type: ignore[arg-type]


def _source(key: str) -> ConstantSource:
    entry = _PRIMER[key]
    if isinstance(entry, dict):
        return ConstantSource(entry.get("source", "NAIF"))
    return ConstantSource.NAIF


# 地球二阶带谐系数 J2。GGM02 重力场归一（Tapley et al. 2005）。
PRIMER_EARTH_J2: float = _value("earth_j2")
PRIMER_EARTH_J2_SOURCE: ConstantSource = _source("earth_j2")

# 月球二阶带谐系数 J2。Legnaro & Efthymiopoulos 2024 采用值。
PRIMER_MOON_J2: float = _value("moon_j2")
PRIMER_MOON_J2_SOURCE: ConstantSource = _source("moon_j2")

# 月球平均轨道半长轴（km）。Simon et al. 1994。
PRIMER_MOON_A_KM: float = _value("moon_a_km")
PRIMER_MOON_A_KM_SOURCE: ConstantSource = _source("moon_a_km")

# 月球平均轨道偏心率。Simon et al. 1994。
PRIMER_MOON_ECC: float = _value("moon_ecc")
PRIMER_MOON_ECC_SOURCE: ConstantSource = _source("moon_ecc")

# 月球平均轨道倾角（deg，相对黄道）。Simon et al. 1994。
PRIMER_MOON_INC_DEG: float = _value("moon_inc_deg")
PRIMER_MOON_INC_DEG_SOURCE: ConstantSource = _source("moon_inc_deg")

# 太阳视地心轨道半长轴（au）。Simon et al. 1994。
PRIMER_SUN_A_AU: float = _value("sun_a_au")
PRIMER_SUN_A_AU_SOURCE: ConstantSource = _source("sun_a_au")

# 太阳视地心轨道偏心率。Simon et al. 1994。
PRIMER_SUN_ECC: float = _value("sun_ecc")
PRIMER_SUN_ECC_SOURCE: ConstantSource = _source("sun_ecc")

# 地球引力参数 GM_earth（km^3/s^2）。JPL/NAIF SPICE 内核值（论文 §5 引用）。
PRIMER_EARTH_GM: float = _value("earth_gm")
PRIMER_EARTH_GM_SOURCE: ConstantSource = _source("earth_gm")

# 月球引力参数 GM_moon（km^3/s^2）。JPL/NAIF SPICE 内核值（论文 §5 引用）。
PRIMER_MOON_GM: float = _value("moon_gm")
PRIMER_MOON_GM_SOURCE: ConstantSource = _source("moon_gm")

# 太阳引力参数 GM_sun（km^3/s^2）。JPL/NAIF SPICE 内核值（论文 §5 引用）。
PRIMER_SUN_GM: float = _value("sun_gm")
PRIMER_SUN_GM_SOURCE: ConstantSource = _source("sun_gm")

# 地球参考半径 R_earth（km）。GGM02 归一（论文 §5 采用，Tapley et al. 2005）。
PRIMER_EARTH_REF_RADIUS_KM: float = _value("earth_ref_radius_km")
PRIMER_EARTH_REF_RADIUS_KM_SOURCE: ConstantSource = _source("earth_ref_radius_km")

# 地球恒星日（s）。IERS 平恒星日，供 GEO 半径等派生量使用。
PRIMER_EARTH_SIDEREAL_DAY_S: float = _value("earth_sidereal_day_s")
PRIMER_EARTH_SIDEREAL_DAY_S_SOURCE: ConstantSource = _source("earth_sidereal_day_s")

# 常数集出处（用于工具响应与文档引用）。
PRIMER_CITATION = (
    "Rosengren et al. 2026, The Astrodynamics Primer on Cislunar and "
    "Translunar Space, §5 (GM: JPL/NAIF SPICE; lunar elements: Simon et al. "
    "1994; J2/R_earth: GGM02)"
)


@dataclass(frozen=True)
class PrimerConstants:
    """Primer 常数集（Rosengren et al. 2026 §5，物理单位）。

    Attributes:
        earth_j2: 地球二阶带谐系数（GGM02）。
        moon_j2: 月球二阶带谐系数（Legnaro & Efthymiopoulos 2024）。
        moon_a_km: 月球平均轨道半长轴，km（Simon et al. 1994）。
        moon_ecc: 月球平均轨道偏心率。
        moon_inc_deg: 月球平均轨道倾角，deg（相对黄道）。
        sun_a_au: 太阳视地心轨道半长轴，au（Simon et al. 1994）。
        sun_ecc: 太阳视地心轨道偏心率。
        earth_gm: GM_earth，km^3/s^2（JPL/NAIF SPICE）。
        moon_gm: GM_moon，km^3/s^2（JPL/NAIF SPICE）。
        sun_gm: GM_sun，km^3/s^2（JPL/NAIF SPICE）。
        earth_ref_radius_km: 地球参考半径 R_earth，km（GGM02 归一）。
        moon_radius_km: 月球参考半径 R_moon，km（IAU2015，与论文反推值一致）。
        earth_sidereal_day_s: 地球恒星日，s（IERS，供 GEO 派生线）。
        au_km: 天文单位，km（IAU2012，太阳视轨道换算用）。
    """

    earth_j2: float
    moon_j2: float
    moon_a_km: float
    moon_ecc: float
    moon_inc_deg: float
    sun_a_au: float
    sun_ecc: float
    earth_gm: float
    moon_gm: float
    sun_gm: float
    earth_ref_radius_km: float
    moon_radius_km: float
    earth_sidereal_day_s: float
    au_km: float

    @property
    def moon_mass_parameter(self) -> float:
        """地月 CR3BP 质量参数 mu_bar = GM_moon / (GM_earth + GM_moon)。"""
        return self.moon_gm / (self.earth_gm + self.moon_gm)

    @property
    def sun_a_km(self) -> float:
        """太阳视轨道半长轴，km（au 换算，IAU2012 au）。"""
        return self.sun_a_au * self.au_km

    @property
    def moon_mean_motion_rad_s(self) -> float:
        """月球（地心 Kepler，绕 mu_earth）平均运动 n_moon = sqrt(GM_earth / a_moon^3)，rad/s。

        注意：这是 Table 1 周期列 T = 2 pi/n 的定义（绕地球二体）。与 CR3BP
        会合系旋转角速度（绕 GM_earth+GM_moon）相差约 0.4%，两者不可混用。
        """
        return (self.earth_gm / self.moon_a_km**3) ** 0.5

    @property
    def moon_period_days(self) -> float:
        """月球轨道恒星周期 T_moon = 2 pi/n_moon，天。

        由常数解析派生（约 27.34460 天）。禁止硬编码 27.346：Table 1
        周期列的逐位复现依赖本派生值（论文校验结论，见 ADR 0041）。
        """
        import math

        return 2.0 * math.pi / self.moon_mean_motion_rad_s / 86400.0

    @property
    def cr3bp_mean_motion_rad_s(self) -> float:
        """地月 CR3BP 会合系角速度 n = sqrt((GM_earth+GM_moon)/a_moon^3)，rad/s。"""
        return ((self.earth_gm + self.moon_gm) / self.moon_a_km**3) ** 0.5


PRIMER_DEFAULTS = PrimerConstants(
    earth_j2=PRIMER_EARTH_J2,
    moon_j2=PRIMER_MOON_J2,
    moon_a_km=PRIMER_MOON_A_KM,
    moon_ecc=PRIMER_MOON_ECC,
    moon_inc_deg=PRIMER_MOON_INC_DEG,
    sun_a_au=PRIMER_SUN_A_AU,
    sun_ecc=PRIMER_SUN_ECC,
    earth_gm=PRIMER_EARTH_GM,
    moon_gm=PRIMER_MOON_GM,
    sun_gm=PRIMER_SUN_GM,
    earth_ref_radius_km=PRIMER_EARTH_REF_RADIUS_KM,
    moon_radius_km=MOON.require_mean_radius_km(),
    earth_sidereal_day_s=PRIMER_EARTH_SIDEREAL_DAY_S,
    au_km=AU_KM,
)

__all__ = [
    "PRIMER_CITATION",
    "PRIMER_DEFAULTS",
    "PRIMER_EARTH_GM",
    "PRIMER_EARTH_GM_SOURCE",
    "PRIMER_EARTH_J2",
    "PRIMER_EARTH_J2_SOURCE",
    "PRIMER_EARTH_REF_RADIUS_KM",
    "PRIMER_EARTH_REF_RADIUS_KM_SOURCE",
    "PRIMER_EARTH_SIDEREAL_DAY_S",
    "PRIMER_EARTH_SIDEREAL_DAY_S_SOURCE",
    "PRIMER_MOON_A_KM",
    "PRIMER_MOON_A_KM_SOURCE",
    "PRIMER_MOON_ECC",
    "PRIMER_MOON_ECC_SOURCE",
    "PRIMER_MOON_GM",
    "PRIMER_MOON_GM_SOURCE",
    "PRIMER_MOON_INC_DEG",
    "PRIMER_MOON_INC_DEG_SOURCE",
    "PRIMER_MOON_J2",
    "PRIMER_MOON_J2_SOURCE",
    "PRIMER_SUN_A_AU",
    "PRIMER_SUN_A_AU_SOURCE",
    "PRIMER_SUN_ECC",
    "PRIMER_SUN_ECC_SOURCE",
    "PRIMER_SUN_GM",
    "PRIMER_SUN_GM_SOURCE",
    "PrimerConstants",
]
