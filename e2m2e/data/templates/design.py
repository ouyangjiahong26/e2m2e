"""design_orbit 任务模板：星历修正方法的族级分派。

数据模板层（ADR 0011）：``OrbitDesignTaskRequest`` 的请求校验与算法层
``design_orbit`` 的防御检查共用此表，保证族对应方法的映射与近地类别边界
的事实来源唯一。
"""

from __future__ import annotations

from collections.abc import Mapping
from types import MappingProxyType

#: 星历修正强制 segmented 的不稳定轨道族：two_level/standard 的
#: “修正 1 圈 + 自由外推”对不稳定轨道必发散，只有 segmented（全程
#: 分段打靶）能产出不发散的标称参考轨道。圈间漂移是固有拟周期特征，
#: 由 station_keeping 处理。
SEGMENTED_CORRECTION_ORBIT_TYPES: frozenset[str] = frozenset(
    {"halo", "nrho", "direct_prograde_orbit", "lyapunov"}
)

#: 共振方向闭值集：顺行为航天器惯性运动与月球公转同向。
RO_RESONANCE_DIRECTIONS: tuple[str, str] = ("prograde", "retrograde")

#: 支持设计的恒星共振比 (p, q, direction)。p:q = 航天器惯性圈数绝对值:
#: 月球圈数（Vaquero & Howell 2014 式（7），与 orbit_taxonomy 的
#: resonant_p_q 标签同支，p:q 与净卷绕约定照 resonant.csv 目录族），
#: 会合系周期 ``T = 2 pi q``。方向是独立修饰，顺行净卷绕 ``w = p-q``，逆行
#: ``w = -(p+q)``。
#:
#: 五个顺行内共振比值（2:1、3:1、3:2、4:1、4:3）锚定偏心族，近圆 w=1 支
#: 仅在 |p-q|=1 时与目录族重合。顺行外共振 1:2 与逆行 2:1 由固定半
#: 周期对称修正上族：两者成员均接近圆（r_max/r_min 约 1.15 与 1.01），
#: 因此近圆伪支闸只对顺行内共振生效。#862 的单成员探测显示外共振
#: 1:3、1:4、逆行 3:1、4:1 等也能由同一入口收敛，但族级振幅窗口、
#: 种子稳健性与振幅包络未标定，暂不纳入。1:1 两个方向都不收敛。未纳入
#: 的组合一律确定性拒绝。
RO_SUPPORTED_RESONANCES: frozenset[tuple[int, int, str]] = frozenset(
    {
        (2, 1, "prograde"),
        (3, 1, "prograde"),
        (3, 2, "prograde"),
        (4, 1, "prograde"),
        (4, 3, "prograde"),
        (1, 2, "prograde"),
        (2, 1, "retrograde"),
    }
)


def ro_supported_text() -> str:
    """按方向分组列出现支持集，供报错文本使用。"""
    prograde = sorted(
        (p, q) for p, q, direction in RO_SUPPORTED_RESONANCES if direction == "prograde"
    )
    retrograde = sorted(
        (p, q) for p, q, direction in RO_SUPPORTED_RESONANCES if direction == "retrograde"
    )
    parts: list[str] = []
    if prograde:
        parts.append("顺行 " + "/".join(f"{p}:{q}" for p, q in prograde))
    if retrograde:
        parts.append("逆行 " + "/".join(f"{p}:{q}" for p, q in retrograde))
    return "，".join(parts)


def ro_direction_name(retrograde: bool) -> str:
    """布尔逆行标记转换为方向闭值字符串。"""
    return "retrograde" if retrograde else "prograde"


#: 近地类别的设计边界与分类判据共用同一组常量（ADR 0068 决策 2）。
#: 2000 km 是 Vallado 2013 与 IADC 空间碎片减缓指南选定的约定值，不是
#: 物理边界。请求校验与分类器都按这组值判定，避免两侧判据漂移。
LEO_APOGEE_ALTITUDE_MAX_KM = 2000.0
HEO_ECCENTRICITY_GATE = 0.25
EARTH_ORBIT_MIN_PERIGEE_ALTITUDE_KM = 200.0

#: 高度分档的浮点容差（km），只吸收同一物理边界的舍入噪声。
ORBIT_CLASS_ALTITUDE_TOL_KM = 1e-6

LOW_EARTH_ORBIT = "low_earth_orbit"
MEDIUM_EARTH_ORBIT = "medium_earth_orbit"
HIGHLY_ELLIPTICAL_ORBIT = "highly_elliptical_orbit"

#: 设计 orbit_type 到实测 orbit_class 的期望映射。请求校验用它拒绝明显
#: 不属于目标类别的根数组合，算法层用它决定是否发出类别不符告警。
EARTH_ORBIT_CLASS_BY_TYPE: Mapping[str, str] = MappingProxyType(
    {
        "low_earth_orbit": LOW_EARTH_ORBIT,
        "medium_earth_orbit": MEDIUM_EARTH_ORBIT,
        "highly_elliptical_orbit": HIGHLY_ELLIPTICAL_ORBIT,
    }
)


def earth_orbit_class(eccentricity: float, apogee_altitude_km: float) -> str:
    """按密切偏心率与远地点高度判定近地类别。

    先按偏心率判高椭圆，再按远地点高度分低地与中地。分类器对传播
    轨迹的平均根数调用本函数，请求校验对输入根数调用同一函数。

    Args:
        eccentricity: 偏心率。
        apogee_altitude_km: 远地点高度（km，相对 WGS84 地球半径）。

    Returns:
        ``low_earth_orbit``、``medium_earth_orbit`` 或
        ``highly_elliptical_orbit``。
    """
    if eccentricity >= HEO_ECCENTRICITY_GATE:
        return HIGHLY_ELLIPTICAL_ORBIT
    if apogee_altitude_km <= LEO_APOGEE_ALTITUDE_MAX_KM + ORBIT_CLASS_ALTITUDE_TOL_KM:
        return LOW_EARTH_ORBIT
    return MEDIUM_EARTH_ORBIT
