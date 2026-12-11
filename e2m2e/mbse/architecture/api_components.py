"""接口层组件目录。

登记接口层的全部对外表面：进程内入口、工具执行核心、三种传输适配器、
轨道库与分区分析。新增接口层组件时同步补这里，生成文件由 ``make mbse`` 重新生成。
"""

from .components import Component

API_COMPONENTS = [
    Component(
        name="OrbitDesignFacade",
        module_path="e2m2e.api.facade",
        dependencies=["Catalog", "Spatiography"],
        layer="api",
        description="Task-level orbit design facade",
    ),
    Component(
        name="ToolExecutionCore",
        module_path="e2m2e.api.execution",
        dependencies=["OrbitDesignFacade"],
        layer="api",
        description="Shared tool dispatch, validation and error translation",
    ),
    Component(
        name="Catalog",
        module_path="e2m2e.api.catalog",
        layer="api",
        description="Orbit record catalog and index",
    ),
    Component(
        name="Spatiography",
        module_path="e2m2e.api.spatiography",
        layer="api",
        description="Cislunar region partition analysis",
    ),
    Component(
        name="CLI",
        module_path="e2m2e.api.cli",
        dependencies=["ToolExecutionCore"],
        layer="api",
        description="Command-line interface",
    ),
    Component(
        name="MCPServer",
        module_path="e2m2e.api.mcp",
        dependencies=["ToolExecutionCore"],
        layer="api",
        description="MCP server interface",
    ),
    Component(
        name="SidecarTransport",
        module_path="e2m2e.api.sidecar",
        dependencies=["ToolExecutionCore"],
        layer="api",
        description="GUI sidecar stdio transport",
    ),
]
