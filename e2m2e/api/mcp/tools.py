"""MCP 工具注册：由独立工具提供者自动派生。

纯派生 + 元数据标记：凡带 ``mcp_exposed=True`` 的顶层函数或接口类方法都
注册。清单单一来源是 ``tool_inventory()``，本模块只使用它，不维护第二份
工具列表。

placeholder 状态的工具不注册：Agent 不应调到空实现，待其状态变为
implemented 后由清单单一来源自动出现在 server 上。
"""

from __future__ import annotations

import dataclasses
from collections.abc import Callable
from typing import Any

from ..tooling import resolve_tool, tool_inventory

__all__ = ["ToolSpec", "tool_spec", "tool_specs"]


@dataclasses.dataclass(frozen=True)
class ToolSpec:
    """一个可注册的 MCP 工具规格。"""

    name: str
    description: str
    input_schema: dict[str, Any]
    method: Callable[..., Any]


def tool_spec(providers: Any, name: str) -> ToolSpec | None:
    """单个工具的规格：按需构造 schema，不重建全量清单（#601）。

    属主解析覆盖顶层函数与独立接口类实例。未知工具或 placeholder 返回 None。
    placeholder 不注册，调用它与调用未知工具同义。
    """
    attr = resolve_tool(providers, name)
    if attr is None or attr.tool_status != "implemented":
        return None
    return _build_spec(attr, name)


def tool_specs(providers: Any) -> list[ToolSpec]:
    """由独立工具提供者纯派生工具规格（placeholder 不注册）。"""
    return [
        _build_spec(_resolve_method(providers, info.name), info.name)
        for info in tool_inventory(providers)
        if info.status == "implemented"
    ]


def _resolve_method(providers: Any, name: str) -> Any:
    """把清单条目解析为顶层函数或绑定方法。无属主是清单与实现不同源的信号。"""
    attr = resolve_tool(providers, name)
    if attr is None:  # pragma: no cover - 清单与方法同源，防御分支
        raise LookupError(f"工具清单条目无属主：{name}")
    return attr


def _build_spec(method: Any, name: str) -> ToolSpec:
    info_request_model = getattr(method, "request_model", None)
    if info_request_model is not None:
        schema = info_request_model.model_json_schema()
    else:
        schema = {"type": "object", "properties": {}, "additionalProperties": False}
    return ToolSpec(
        name=name,
        description=(method.__doc__ or name).strip().splitlines()[0],
        input_schema=schema,
        method=method,
    )
