"""传输层默认工具集合。

工具由独立的顶层函数与接口类实例组成。传输层用同一份提供者集合派生
CLI、MCP、sidecar 与 worker 的工具清单，并把 ``Config`` 与共享的 ``Catalog``
注入需要它们任务函数。
"""

from __future__ import annotations

import dataclasses
from typing import Any

from .catalog import Catalog
from .config import Config
from .control_orbit import control_orbit
from .design_orbit import design_orbit
from .optimize_trajectory import optimize_trajectory
from .orbit_propagation import orbit_propagation
from .time_frame_system import TimeFrameSystem
from .valid_ranges import valid_ranges

__all__ = ["ToolContext", "build_tool_context", "default_tool_providers"]


@dataclasses.dataclass(frozen=True)
class ToolContext:
    """一次会话的配置、共享轨道库与独立工具提供者集合。"""

    config: Config
    catalog: Catalog
    providers: tuple[Any, ...]


def build_tool_context(config: Config | None = None) -> ToolContext:
    """按运行配置构造独立工具集合。"""
    resolved = config or Config()
    catalog = Catalog(resolved)
    time_frame_system = TimeFrameSystem(resolved)
    providers = (
        design_orbit,
        orbit_propagation,
        optimize_trajectory,
        control_orbit,
        valid_ranges,
        catalog,
        time_frame_system,
    )
    return ToolContext(config=resolved, catalog=catalog, providers=providers)


def default_tool_providers(config: Config | None = None) -> tuple[Any, ...]:
    """返回默认工具提供者集合，供进程内工具发现与测试使用。"""
    return build_tool_context(config).providers
