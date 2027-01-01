"""命名空间布局的架构门禁（#919）。

进程内接口按能力域重组为 e2m2e.orbit、e2m2e.coordinate 与 e2m2e.catalog，
调用方不需要的共享基础设施移入包根不导出的内部包 e2m2e._core，e2m2e.api
层删除。本文件把这条约定固定下来：包根导出三个命名空间、旧层不再可导入、
迁移前 e2m2e.api 与 e2m2e.api.models 导出的每个名字都能从它所属域的命名
空间导入，且不泄漏到别的域。
"""

from __future__ import annotations

import importlib
import importlib.util

import pytest

pytestmark = pytest.mark.aux

_NAMESPACES = ("orbit", "coordinate", "catalog")

_ORBIT_EXPORTS = (
    "AxialFamilyShape",
    "AxialOrbitShape",
    "BplaneInfo",
    "BplaneTarget",
    "BuiltinDroSeed",
    "BuiltinFamilyStart",
    "CatalogOrbitSource",
    "CircularRelativeOrbit",
    "ControlOrbitRequest",
    "ControlOrbitResponse",
    "DepartureAsymptote",
    "DesignOrbitRequest",
    "DesignOrbitResponse",
    "DesignOrbitResult",
    "DesignResultFamilyStart",
    "DesignWindow",
    "DirectProgradeOrbitFamilyShape",
    "DirectProgradeOrbitShape",
    "DroFamilyShape",
    "DroOrbitShape",
    "EarthOrbitShape",
    "EllipticalLunarFrozenOrbitShape",
    "FamilyStart",
    "FamilyStopReason",
    "FigureEightFamilyShape",
    "GenericTransferShape",
    "HaloFamilyShape",
    "HaloOrbitShape",
    "HohmannTransferShape",
    "HorseshoeFamilyShape",
    "InlineOrbitSource",
    "LissajousFamilyShape",
    "LissajousOrbitShape",
    "LongPeriodOrbitFamilyShape",
    "LowLunarOrbitFamilyShape",
    "LowLunarOrbitShape",
    "LowThrustTransferShape",
    "LunarGravityAssistTransferShape",
    "LyapunovFamilyShape",
    "LyapunovOrbitShape",
    "ManeuverEvent",
    "NominalOrbitSource",
    "NrhoFamilyShape",
    "NrhoOrbitShape",
    "NumericRange",
    "OrbitDesignAdvanced",
    "OrbitDesignMember",
    "OrbitDesignTaskRequest",
    "OrbitDesignTaskResponse",
    "OrbitDesignTrajectory",
    "OrbitFamilyDesignResponse",
    "OrbitFamilyShape",
    "OrbitFamilySpec",
    "OrbitFamilyTaskRequest",
    "OrbitShape",
    "OrbitSweepDesignResponse",
    "OrbitSweepPointOutcome",
    "OrbitSweepTaskRequest",
    "PatchedConicTransferShape",
    "PropagationRequest",
    "PropagationResponse",
    "QuasiDroBranch",
    "QuasiDroContinuationRequest",
    "QuasiDroContinuationResponse",
    "QuasiDroDesignRequest",
    "QuasiDroDesignResponse",
    "QuasiDroSeedSource",
    "QuasiDroStopReason",
    "QuasiDroTorus",
    "RelativeManeuver",
    "RelativeMotionDesignRequest",
    "RelativeMotionDesignResponse",
    "ResonantOrbitFamilyShape",
    "ResonantOrbitShape",
    "RingFamilyShape",
    "ShortPeriodOrbitFamilyShape",
    "SingleOrbitDesignResponse",
    "TrajectoryOptimizationHomotopyStep",
    "TrajectoryOptimizationRequest",
    "TrajectoryOptimizationResponse",
    "TransferCandidate",
    "TransferDesignRequest",
    "TransferDesignResponse",
    "TransferShape",
    "TransferWindow",
    "TriangularLissajousOrbitShape",
    "TriangularPeriodicOrbitShape",
    "VerticalFamilyShape",
    "VerticalOrbitShape",
    "WeakStabilityBoundaryTransferShape",
    "control_orbit",
    "design_orbit",
    "optimize_trajectory",
    "orbit_propagation",
)

_COORDINATE_EXPORTS = (
    "EBCRSToGCRSRequest",
    "EBCRSToGCRSResponse",
    "EPPRToJ2000Request",
    "EPPRToJ2000Response",
    "GCRSToEBCRSRequest",
    "GCRSToEBCRSResponse",
    "J2000ToEPPRRequest",
    "J2000ToEPPRResponse",
    "J2000ToSynodicRequest",
    "J2000ToSynodicResponse",
    "SynodicToJ2000Request",
    "SynodicToJ2000Response",
    "TimeFrameSystem",
)

_CATALOG_EXPORTS = (
    "Catalog",
    "CatalogDeleteRequest",
    "CatalogDeleteResponse",
    "CatalogExportRequest",
    "CatalogExportResponse",
    "CatalogGetRequest",
    "CatalogQueryRequest",
    "CatalogQueryResponse",
    "CatalogRecordResponse",
    "CatalogRecordSummary",
    "CatalogTagRequest",
    "CatalogTagResponse",
    "CatalogTerminologyResponse",
)

_SHARED_EXPORTS = (
    "OrbitError",
    "ResultResponse",
    "propagation_failure_details",
)

_DOMAIN_EXPORTS = {
    "orbit": _ORBIT_EXPORTS,
    "coordinate": _COORDINATE_EXPORTS,
    "catalog": _CATALOG_EXPORTS,
}


def test_package_root_exports_the_three_namespaces() -> None:
    """包根导出 orbit、coordinate 与 catalog 三个命名空间。"""
    import e2m2e

    for name in _NAMESPACES:
        assert name in e2m2e.__all__, f"包根 __all__ 缺少 {name}"
        assert hasattr(e2m2e, name), f"包根没有 {name} 命名空间"


def test_api_layer_module_is_gone() -> None:
    """e2m2e.api 层不再存在。"""
    assert importlib.util.find_spec("e2m2e.api") is None


def test_internal_package_is_not_exported_by_the_root() -> None:
    """共享基础设施在 e2m2e._core 里，包根不导出它。"""
    import e2m2e

    assert "_core" not in e2m2e.__all__
    for module in ("config", "serialization", "progress", "models.shared"):
        assert importlib.util.find_spec(f"e2m2e._core.{module}") is not None


@pytest.mark.parametrize("namespace", _NAMESPACES)
def test_domain_exports_are_importable_from_their_namespace(namespace: str) -> None:
    """迁移前导出的每个名字都能从它所属域的命名空间导入。"""
    module = importlib.import_module(f"e2m2e.{namespace}")
    for name in _DOMAIN_EXPORTS[namespace]:
        assert name in module.__all__, f"e2m2e.{namespace}.__all__ 缺少 {name}"
        assert hasattr(module, name), f"e2m2e.{namespace} 没有 {name}"


@pytest.mark.parametrize("namespace", _NAMESPACES)
def test_domain_exports_do_not_leak_into_other_namespaces(namespace: str) -> None:
    """属于一个域的名字不出现在别的域的导出面里。"""
    for other in (name for name in _NAMESPACES if name != namespace):
        module = importlib.import_module(f"e2m2e.{other}")
        leaked = [name for name in _DOMAIN_EXPORTS[namespace] if name in module.__all__]
        assert not leaked, f"e2m2e.{other} 导出了属于 {namespace} 域的名字：{leaked}"


@pytest.mark.parametrize("namespace", _NAMESPACES)
def test_shared_models_are_importable_from_every_namespace(namespace: str) -> None:
    """统一错误模型与响应基类在三个命名空间里都能导入。"""
    module = importlib.import_module(f"e2m2e.{namespace}")
    for name in _SHARED_EXPORTS:
        assert name in module.__all__, f"e2m2e.{namespace}.__all__ 缺少 {name}"
        assert hasattr(module, name), f"e2m2e.{namespace} 没有 {name}"
