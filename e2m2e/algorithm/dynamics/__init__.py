"""动力学：System（数据上下文）+ Dynamics（传播编排）。

System + Dynamics 都归 algorithm/dynamics/（源：
``core/system.py``、``core/cr3bp_system.py``、``core/ephemeris_system.py``、
``core/dynamics.py``、``core/bcr4bp_system.py``、``core/bcr4bp_dynamics.py``、
``core/ephemeris_dynamics.py``、``core/potential.py``）。System 描述模型
（坐标系、单位、引力参数、天体列表），Dynamics 用 system 传播（模板方法
模式）。标准参数数据（mu/DU/TU 与月球半径）在
``e2m2e.data.templates.seed``，物理常数在 ``e2m2e.data.constants``。

公开类名采用 PEP 8 对 CapWords 中缩写的写法，缩写全大写并直接接驼峰词。
"""

from __future__ import annotations

from ...data.templates.enums import LibrationPoint
from .bcr4bp_dynamics import BCR4BPDynamics
from .bcr4bp_system import BCR4BPSystem
from .cr3bp_system import CR3BPSystem
from .dynamics import CR3BPDynamics, Dynamics, propagate_state_at_orbit_time
from .ephemeris_dynamics import EphemerisDynamics
from .ephemeris_system import EphemerisSystem
from .eppr_dynamics import EPPRDynamics
from .eppr_system import EPPRSystem
from .ertbp_dynamics import ERTBPDynamics
from .ertbp_system import EllipticPhase, ERTBPSystem
from .potential import pseudo_potential_hessian
from .qbcp_dynamics import QBCPDynamics
from .qbcp_system import QBCPSystem
from .rotating_pulsating import RotatingPulsatingDynamics, RPFCoefficients
from .system import System

__all__ = [
    "System",
    "CR3BPSystem",
    "LibrationPoint",
    "Dynamics",
    "CR3BPDynamics",
    "EphemerisSystem",
    "EphemerisDynamics",
    "EPPRSystem",
    "EPPRDynamics",
    "ERTBPSystem",
    "ERTBPDynamics",
    "EllipticPhase",
    "BCR4BPSystem",
    "BCR4BPDynamics",
    "QBCPSystem",
    "QBCPDynamics",
    "propagate_state_at_orbit_time",
    "pseudo_potential_hessian",
    "RPFCoefficients",
    "RotatingPulsatingDynamics",
]
