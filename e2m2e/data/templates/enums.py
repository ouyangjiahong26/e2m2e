"""领域枚举：轨道族类型、参考系、单位系统等。

枚举是数据，归 data/templates/（ADR 0011 迁移，源：``core/enums.py`` +
``mbse/data/enums.py``）。算法层/接口层引用此处；旧路径已删除。
"""

from __future__ import annotations

import enum


class ReferenceFrame(enum.Enum):
    """参考坐标系"""

    ROTATING = "rotating"  # CR3BP 旋转坐标系
    INERTIAL = "inertial"  # 惯性坐标系
    BARYCENTRIC = "barycentric"  # 质心坐标系
    PRIMARY_CENTERED = "primary_centered"  # 主天体中心坐标系
    SECONDARY_CENTERED = "secondary_centered"  # 次天体中心坐标系
    SYNODIC = "synodic"  # 会合坐标系
    J2000 = "J2000"  # J2000 惯性系
    EPPR = "eppr"  # 星历脉动旋转坐标系（Earth-Moon EPPR）


class LVLHReference(enum.Enum):
    """LVLH 轴的参考体。

    决定径向从哪个参考点量起，以及构造法向角动量所用的相对位置，不改变
    相对状态自身的参考原点。``synodic_barycentric_nd`` 目标帧下 ``PRIMARY`` 与
    ``SECONDARY`` 的位置按 CR3BP 会合系常数取 (-μ, 0, 0) 与
    (1-μ, 0, 0)。``gcrs_km`` 目标帧下位置由星历系统给出，``PRIMARY`` 为
    原点地球的零矢量，``SECONDARY`` 为月球位置，``BARYCENTER`` 为按 GM
    加权的地月质心位置（ADR 0068 决策 7）。
    """

    BARYCENTER = "barycenter"  # 地月质心（默认，径向从质心量起）
    PRIMARY = "primary"  # 主天体（地月系为地球）
    SECONDARY = "secondary"  # 次天体（地月系为月球）


class UnitSystem(enum.Enum):
    """单位系统"""

    DIMENSIONLESS = "dimensionless"  # 无量纲单位（如 CR3BP）
    SI = "si"  # 国际单位制（km, s, km/s）


class LibrationPoint(enum.Enum):
    """CR3BP 模型的五个平动点。"""

    L1 = 1
    L2 = 2
    L3 = 3
    L4 = 4
    L5 = 5


class ProjectionPlane(enum.Enum):
    """投影平面"""

    XY = "xy"
    XZ = "xz"
    YZ = "yz"


class TransferType(enum.Enum):
    """转移类型"""

    DIRECT = "direct"
    LGA = "lga"  # Lunar Gravity Assist
    WSB = "wsb"  # Weak Stability Boundary (sun-perturbed indirect transfer)
    EXTERNAL = "external"
    UNKNOWN = "unknown"  # 传播失败/轨迹为空，无法分类


class BoundaryMode(enum.Enum):
    """两层多重打靶的边界条件。"""

    FIXED_ENDPOINTS = "fixed_endpoints"


class OrbitFamilyType(enum.Enum):
    """轨道族类型"""

    HALO = "halo"
    LYAPUNOV = "lyapunov"
    VERTICAL = "vertical"  # 垂直 Lyapunov 族（#864）
    AXIAL = "axial"
    BUTTERFLY = "butterfly"  # 待实现
    DRAGONFLY = "dragonfly"  # 待实现
    FIGURE_EIGHT = "figure_eight"  # L2 halo 周期倍化 8 字形族（#821）
    RING = "ring"  # L2 halo 周期倍化 0 形族（#821）
    DRO = "dro"  # Distant Retrograde Orbit
    DIRECT_PROGRADE_ORBIT = "direct_prograde_orbit"
    SHORT_PERIOD_ORBIT = "short_period_orbit"
    LONG_PERIOD_ORBIT = "long_period_orbit"
    TADPOLE = "tadpole"  # 待实现
    HORSESHOE = "horseshoe"
    RESONANT_ORBIT = "resonant_orbit"
    NRHO = "nrho"  # Near Rectilinear Halo Orbit
    LISSAJOUS = "lissajous"


class TransferPhase(enum.Enum):
    """转移设计阶段（用于状态机图）"""

    CONFIGURED = "configured"
    SEARCHING = "searching"
    CANDIDATES_FOUND = "candidates_found"
    OPTIMIZING = "optimizing"
    COMPLETE = "complete"
    FAILED = "failed"
