"""相对运动（交会对接，主题 3）。

领域算法与 station_keeping/family 同类（源：``proximity/``）：
relative_dynamics（RLM/Encke/LVLH）、floquet_modes（Floquet 模态基础解集
与有界性判据）、phasing（调相）、multi_impulse（多脉冲编排与参考几何）、
safety（保持点安全）、crlb（编队距离观测设计期 CRLB）、formation（远距离
有界编队设计）。

算法层保留完整的邻域相对运动与编队能力。任务级的相对运动轨道设计经
``Facade.design_orbit(kind="relative_motion_design")`` 暴露，覆盖名义轨道与
相对位置节点的多脉冲轨迹设计；更细的传播、编队、调相、安全分析与 CRLB
继续在算法层直接 import 使用。
"""

from __future__ import annotations

from .crlb import CrlbError, FormationCrlbResult, formation_crlb
from .floquet_modes import (
    FloquetModeError,
    FloquetModeSet,
    FloquetPair,
    FloquetPairKind,
    build_nominal_orbit,
    dual_basis,
    floquet_modes,
    invert_modal_basis,
    modal_basis_at,
)
from .formation import (
    BoundedFormationDesign,
    FormationError,
    FormationPair,
    FormationSatellite,
    TorusReference,
    design_bounded_formation,
    relative_distance_tier,
)
from .multi_impulse import (
    MultiImpulseSolution,
    RelativeManeuver,
    circular_reference_nodes,
    multi_impulse_relative,
    safe_transfer_reference_nodes,
)
from .phasing import PhasingManeuver, PhasingSolution, phasing_search
from .relative_dynamics import RelativeDynamics, RelativeState, TargetFrame, TargetOrbit
from .safety import (
    KeepingPoint,
    SafetyRegion,
    SafetyReport,
    check_passive_safety,
    max_collision_probability,
)

__all__ = [
    "BoundedFormationDesign",
    "CrlbError",
    "FormationError",
    "FormationPair",
    "FormationSatellite",
    "TorusReference",
    "design_bounded_formation",
    "relative_distance_tier",
    "FloquetModeError",
    "FormationCrlbResult",
    "FloquetModeSet",
    "FloquetPair",
    "FloquetPairKind",
    "RelativeDynamics",
    "RelativeState",
    "TargetFrame",
    "TargetOrbit",
    "KeepingPoint",
    "MultiImpulseSolution",
    "PhasingManeuver",
    "PhasingSolution",
    "RelativeManeuver",
    "SafetyRegion",
    "SafetyReport",
    "circular_reference_nodes",
    "check_passive_safety",
    "build_nominal_orbit",
    "dual_basis",
    "floquet_modes",
    "formation_crlb",
    "max_collision_probability",
    "invert_modal_basis",
    "modal_basis_at",
    "multi_impulse_relative",
    "phasing_search",
    "safe_transfer_reference_nodes",
]
