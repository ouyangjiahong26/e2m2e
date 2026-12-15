"""接口层：任务级入口、领域接口类、配置、Pydantic 模型、MCP、CLI。

第 4 层，依赖方向：algorithm/ + data/。Pydantic 只在 api/ 边界，
算法层用 numpy/dataclass。

- ``facade.py``：Facade 任务级入口与组合根（任务方法经
  ``.catalog`` 交出轨道库类）。
- ``catalog.py``：Catalog 轨道库类（记录查询与管理，并承接 design_orbit 的族延拓与扫描编排）。
- ``config.py``：配置（只管运行环境：内核路径/精度阈值/日志）。
- ``models/``：公开数据模型子包（Pydantic，全手写，按主题分模块，经 ``__init__`` re-export）。
- ``mcp/``：MCP 服务（create_server(facade) 进程内 + CLI mcp-serve 薄包装）。
- ``cli/``：命令行（子命令 = 工具清单 implemented 条目）。

MCP 工具 = 各暴露类 ``mcp_exposed`` 方法并集，单一清单
（``tool_inventory``，扫描根覆盖全部暴露类）。

沿一条任务轨道逐层阅读仓库的说明见 docs/guide/concepts.md 的仓库导读一节。
"""

from .catalog import Catalog
from .facade import Facade, ToolInfo, mcp_tools, tool_inventory
from .models import (
    ControlOrbitRequest,
    ControlOrbitResponse,
    DesignOrbitRequest,
    DesignOrbitResponse,
    FamilyStopReason,
    NumericRange,
    OrbitDesignTaskRequest,
    OrbitError,
    OrbitFamilyTaskRequest,
    OrbitSweepTaskRequest,
    RangeSpec,
    RelativeMotionDesignRequest,
    RelativeMotionDesignResponse,
    TransferDesignRequest,
    TransferDesignResponse,
    ValidRangesResponse,
)

__all__ = [
    "Facade",
    "Catalog",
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
    "RelativeMotionDesignRequest",
    "RelativeMotionDesignResponse",
    "ControlOrbitRequest",
    "ControlOrbitResponse",
]
