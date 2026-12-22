"""转移轨道设计。

按数学类型组织：脉冲路径（lambert/three_body_lambert/
multi_impulse）、自然动力学路径（LGA/WSB 与共享截面）、低推力路径和
任务层编排。

编排器在 ``orchestrator.py``（接收 transfer_type：hohmann/
lunar_gravity_assist/weak_stability_boundary/low_thrust/patched_conic，
按枚举选路径组合底层数学模块）。结果接口 dataclass 与
top-N / state_frame 常量在 ``contracts.py``。包入口是纯 re-export 惰性
门面：子模块按首次访问加载，导入本包不触发全部子模块的急切加载。

已实现：hohmann 霍曼转移、lunar_gravity_assist 月球引力辅助、
weak_stability_boundary 弱稳定边界转移、小推力转移、patched_conic 目标参数化
（月心 B 平面 / 双曲渐近线）。
"""

from __future__ import annotations

__all__ = [
    "StateTerminal",
    "LambertSolution",
    "solve_lambert",
    "solve_lambert_batch",
    "ThreeBodyLambert",
    "TransferArc",
    "TransferSolution",
    "CoastArc",
    "Impulse",
    "MultiImpulseTransfer",
    "PrimerVectorReport",
    "EngineConfig",
    "LowThrustSegment",
    "LowThrustShooting",
    "LowThrustShootingSolution",
    "LowThrustCollocation",
    "ConvexSCPSolver",
    "ConvexSolverUnavailableError",
    "HomotopyConfig",
    "HomotopyStep",
    "MinimumDistanceConfig",
    "SCPSolution",
    "SundmanConfig",
    "sundman_time_map",
    "ThrustArc",
    "ThrustArcSequence",
    "DEFAULT_THRUST_LEVELS",
    "sequence_from_controls",
    "controls_from_sequence",
    "qlaw_guess",
    "rv_to_keplerian",
    "TliParams",
    "construct_departure_state",
    "hohmann_delta_v",
    "hohmann_tof",
    "scan_lambert_delta_v",
    "ephemeris_shoot_transfer",
    "HmnTransferDetails",
    "LgaTransferDetails",
    "LgaSearchParams",
    "LgaCandidate",
    "CandidateSearchResult",
    "WsbTransferDetails",
    "WsbSearchParams",
    "WsbCandidate",
    "LowThrustTransferDetails",
    "ManeuverEvent",
    "TransferCandidate",
    "DEFAULT_TOP_N",
    "STATE_FRAME_SYNODIC_BARYCENTRIC_KM",
    "STATE_FRAME_FORCE_MODEL_STATE",
    "STATE_FRAME_GCRS_KM",
    "AsymptoteParams",
    "BPlaneParams",
    "PcnBplaneTarget",
    "PcnSearchParams",
    "PcnSolution",
    "PcnTransferDetails",
    "asymptote_from_vinf_vector",
    "bplane_from_state",
    "bplane_jacobian_from_state",
    "hyperbolic_time_to_periapsis",
    "perilune_radius_closed_form",
    "perilune_state_from_bplane",
    "state_from_bplane",
    "vinf_vector_from_asymptote",
    "solve_pcn",
    "transfer_orbit",
]

#: 惰性导出：名字对应定义所在子模块（相对本包）。经 PEP 562 在首次访问时
#: 加载，包导入保持轻量（issue #749 前的急切导入 importtime 累计 326 ms）。
#: 覆盖 ``__all__`` 全部名字、``G0_MPS2``（不在 ``__all__`` 但被测试导入）
#: 与编排器及结果接口的私有助手。
_LAZY_EXPORTS = {
    # contracts：结果接口与常量
    "ManeuverEvent": "contracts",
    "TransferCandidate": "contracts",
    "TransferDesignResult": "contracts",
    "HmnTransferDetails": "contracts",
    "LgaTransferDetails": "contracts",
    "WsbTransferDetails": "contracts",
    "LowThrustTransferDetails": "contracts",
    "PcnTransferDetails": "contracts",
    "DEFAULT_TOP_N": "contracts",
    "STATE_FRAME_SYNODIC_BARYCENTRIC_KM": "contracts",
    "STATE_FRAME_FORCE_MODEL_STATE": "contracts",
    "STATE_FRAME_GCRS_KM": "contracts",
    # orchestrator：编排器入口与编排私有助手
    "transfer_orbit": "orchestrator",
    "_extract_target_state": "orchestrator",
    "_propagate_synodic_leg": "orchestrator",
    "_join_transfer_legs": "orchestrator",
    "_synodic_to_gcrs": "orchestrator",
    "_gcrs_to_synodic": "orchestrator",
    "_moon_state_gcrs": "orchestrator",
    "_propagate_two_body_checked": "orchestrator",
    "_equivalent_delta_v": "orchestrator",
    "_transfer_orbit_pcn": "orchestrator",
    "_pcn_details": "orchestrator",
    "_pcn_stages": "orchestrator",
    "_transfer_orbit_lga": "orchestrator",
    "_transfer_orbit_wsb": "orchestrator",
    "_transfer_orbit_low_thrust": "orchestrator",
    "_transfer_orbit_hmn": "orchestrator",
    # 数学内核与任务层子模块
    "AsymptoteParams": "bplane",
    "BPlaneParams": "bplane",
    "asymptote_from_vinf_vector": "bplane",
    "bplane_from_state": "bplane",
    "bplane_jacobian_from_state": "bplane",
    "hyperbolic_time_to_periapsis": "bplane",
    "perilune_radius_closed_form": "bplane",
    "perilune_state_from_bplane": "bplane",
    "state_from_bplane": "bplane",
    "vinf_vector_from_asymptote": "bplane",
    "TransferArc": "config",
    "TransferSolution": "config",
    "MU_EARTH": "hohmann",
    "R_EARTH": "hohmann",
    "TliParams": "hohmann",
    "construct_departure_state": "hohmann",
    "eci_to_synodic_display": "hohmann",
    "ephemeris_shoot_transfer": "hohmann",
    "hohmann_delta_v": "hohmann",
    "hohmann_tof": "hohmann",
    "hohmann_transfer_states": "hohmann",
    "scan_lambert_delta_v": "hohmann",
    "LambertSolution": "lambert",
    "solve_lambert": "lambert",
    "solve_lambert_batch": "lambert",
    "LgaCandidate": "lga",
    "LgaSearchParams": "lga",
    "search_lga_trajectories": "lga",
    "LowThrustCollocation": "lowthrust_collocation",
    "ConvexSCPSolver": "convex_scp",
    "ConvexSolverUnavailableError": "convex_scp",
    "HomotopyConfig": "convex_scp",
    "HomotopyStep": "convex_scp",
    "MinimumDistanceConfig": "convex_scp",
    "SCPSolution": "convex_scp",
    "SundmanConfig": "convex_scp",
    "sundman_time_map": "convex_scp",
    "EngineConfig": "lowthrust_shooting",
    "LowThrustSegment": "lowthrust_shooting",
    "LowThrustShooting": "lowthrust_shooting",
    "LowThrustShootingSolution": "lowthrust_shooting",
    "CoastArc": "multi_impulse",
    "Impulse": "multi_impulse",
    "MultiImpulseTransfer": "multi_impulse",
    "PrimerVectorReport": "multi_impulse",
    "propagate_two_body": "multi_impulse",
    "PcnBplaneTarget": "pcn",
    "PcnSearchParams": "pcn",
    "PcnSolution": "pcn",
    "solve_pcn": "pcn",
    "qlaw_guess": "qlaw",
    "rv_to_keplerian": "qlaw",
    "StateTerminal": "terminal",
    "ThreeBodyLambert": "three_body_lambert",
    "DEFAULT_THRUST_LEVELS": "thrust_arcs",
    "G0_MPS2": "thrust_arcs",
    "ThrustArc": "thrust_arcs",
    "ThrustArcSequence": "thrust_arcs",
    "controls_from_sequence": "thrust_arcs",
    "sequence_from_controls": "thrust_arcs",
    "WsbCandidate": "wsb",
    "WsbSearchParams": "wsb",
    "search_wsb_trajectories": "wsb",
}

#: 惰性导出到包外定义模块的名字（``__all__`` 里的 ``CandidateSearchResult``
#: 原从 ``algorithm.results`` re-export，映射到绝对模块名）。
_EXTERNAL_LAZY_EXPORTS = {
    "CandidateSearchResult": "e2m2e.algorithm.results",
}


def __getattr__(name: str):  # PEP 562
    from importlib import import_module

    if name in _LAZY_EXPORTS:
        module = import_module(f"{__name__}.{_LAZY_EXPORTS[name]}")
    elif name in _EXTERNAL_LAZY_EXPORTS:
        module = import_module(_EXTERNAL_LAZY_EXPORTS[name])
    else:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    value = getattr(module, name)
    globals()[name] = value
    return value
