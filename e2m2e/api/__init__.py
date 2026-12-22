"""接口层：任务入口、独立能力类、配置、Pydantic 模型、MCP、CLI。

第 4 层，依赖方向：algorithm/ + data/。Pydantic 只在 api/ 边界，
算法层用 numpy/dataclass。

公开入口按地月空间任务与能力并列组织：

- 任务函数：``design_orbit``、``orbit_propagation``、``control_orbit``、
  ``optimize_trajectory``、``valid_ranges``。
- 独立类：``TimeFrameSystem``（时空系统）与 ``Catalog``（轨道库）。
- 工具发现：``ToolInfo``、``tool_inventory`` 与 ``default_tool_providers``。

MCP、CLI、sidecar 与 worker 从同一份工具清单派生工具面，不维护第二份清单。
"""

from .catalog import Catalog
from .control_orbit import control_orbit
from .design_orbit import design_orbit
from .models import (
    ControlOrbitRequest,
    ControlOrbitResponse,
    DesignOrbitRequest,
    DesignOrbitResponse,
    EBCRSToGCRSRequest,
    EBCRSToGCRSResponse,
    EPPRToJ2000Request,
    EPPRToJ2000Response,
    FamilyStopReason,
    GCRSToEBCRSRequest,
    GCRSToEBCRSResponse,
    J2000ToEPPRRequest,
    J2000ToEPPRResponse,
    J2000ToSynodicRequest,
    J2000ToSynodicResponse,
    NumericRange,
    OrbitDesignTaskRequest,
    OrbitError,
    OrbitFamilyTaskRequest,
    OrbitSweepTaskRequest,
    PropagationRequest,
    PropagationResponse,
    QuasiDroBranch,
    QuasiDroContinuationRequest,
    QuasiDroContinuationResponse,
    QuasiDroDesignRequest,
    QuasiDroDesignResponse,
    QuasiDroStopReason,
    QuasiDroTorus,
    RangeSpec,
    RelativeMotionDesignRequest,
    RelativeMotionDesignResponse,
    SynodicToJ2000Request,
    SynodicToJ2000Response,
    TrajectoryOptimizationHomotopyStep,
    TrajectoryOptimizationRequest,
    TrajectoryOptimizationResponse,
    TransferDesignRequest,
    TransferDesignResponse,
    ValidRangesResponse,
)
from .optimize_trajectory import optimize_trajectory
from .orbit_propagation import orbit_propagation
from .time_frame_system import TimeFrameSystem
from .tooling import ToolInfo, mcp_tools, tool_inventory
from .toolset import default_tool_providers
from .valid_ranges import valid_ranges

__all__ = [
    "Catalog",
    "TimeFrameSystem",
    "control_orbit",
    "design_orbit",
    "optimize_trajectory",
    "orbit_propagation",
    "valid_ranges",
    "default_tool_providers",
    "ToolInfo",
    "mcp_tools",
    "tool_inventory",
    "OrbitError",
    "NumericRange",
    "RangeSpec",
    "ValidRangesResponse",
    "OrbitDesignTaskRequest",
    "OrbitFamilyTaskRequest",
    "OrbitSweepTaskRequest",
    "DesignOrbitRequest",
    "DesignOrbitResponse",
    "FamilyStopReason",
    "TransferDesignRequest",
    "TransferDesignResponse",
    "QuasiDroBranch",
    "QuasiDroContinuationRequest",
    "QuasiDroContinuationResponse",
    "QuasiDroDesignRequest",
    "QuasiDroDesignResponse",
    "QuasiDroStopReason",
    "QuasiDroTorus",
    "RelativeMotionDesignRequest",
    "RelativeMotionDesignResponse",
    "ControlOrbitRequest",
    "ControlOrbitResponse",
    "PropagationRequest",
    "PropagationResponse",
    "TrajectoryOptimizationRequest",
    "TrajectoryOptimizationResponse",
    "TrajectoryOptimizationHomotopyStep",
    "SynodicToJ2000Request",
    "SynodicToJ2000Response",
    "J2000ToSynodicRequest",
    "J2000ToSynodicResponse",
    "J2000ToEPPRRequest",
    "J2000ToEPPRResponse",
    "EPPRToJ2000Request",
    "EPPRToJ2000Response",
    "GCRSToEBCRSRequest",
    "GCRSToEBCRSResponse",
    "EBCRSToGCRSRequest",
    "EBCRSToGCRSResponse",
]
