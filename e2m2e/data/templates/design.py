"""design_orbit 任务模板：星历修正方法的族级分派。

数据模板层（ADR 0011）：``DesignOrbitRequest`` 的请求校验与算法层
``design_orbit`` 的防御检查共用此表，保证族→方法映射唯一事实源。
"""

from __future__ import annotations

#: 星历修正强制 segmented 的不稳定轨道族：two_level/standard 的
#: “修正 1 圈 + 自由外推”对不稳定轨道必发散，只有 segmented（全程
#: 分段打靶）能产出不发散的标称参考轨道。圈间漂移是固有准周期特征，
#: 由 station_keeping 处理。
SEGMENTED_CORRECTION_ORBIT_TYPES: frozenset[str] = frozenset({"HALO", "NRHO", "DPO", "LYAPUNOV"})

#: 共振方向闭值集：顺行为航天器惯性运动与月球公转同向。
RO_RESONANCE_DIRECTIONS: tuple[str, str] = ("prograde", "retrograde")

#: 支持设计的恒星共振比 (p, q, direction)。p:q = 航天器惯性圈数绝对值:
#: 月球圈数（Vaquero & Howell 2014 式（7），与 orbit_taxonomy 的
#: resonant_p_q 标签同支，p:q 与净卷绕约定照 resonant.csv 目录族），
#: 会合系周期 ``T = 2πq``；方向是独立修饰，顺行净卷绕 ``w = p−q``，逆行
#: ``w = −(p+q)``。
#:
#: 五个顺行内共振比值（2:1、3:1、3:2、4:1、4:3）锚定偏心族，近圆 w=1 支
#: 仅在 |p−q|=1 时与目录族重合。顺行外共振 1:2 与逆行 2:1 由固定半
#: 周期对称修正上族：两者成员均接近圆（r_max/r_min 约 1.15 与 1.01），
#: 因此近圆伪支闸只对顺行内共振生效。#862 的单成员探测显示外共振
#: 1:3、1:4、逆行 3:1、4:1 等也能由同一入口收敛，但族级振幅窗口、
#: 种子稳健性与振幅包络未标定，暂不纳入；1:1 两个方向都不收敛。未纳入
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
