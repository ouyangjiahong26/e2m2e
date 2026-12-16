"""公开工具元数据、进度回调与工具发现。

工具提供者可以是顶层函数，也可以是带 ``@mcp_exposed`` 方法的独立接口类
实例。MCP、CLI、sidecar 与 worker 都经这里派生同一份工具清单，不维护
第二份工具列表。
"""

from __future__ import annotations

import contextlib
import dataclasses
from collections.abc import Callable
from typing import Any, Literal

__all__ = [
    "ProgressCallback",
    "ToolInfo",
    "emit_progress",
    "mcp_exposed",
    "mcp_tools",
    "resolve_tool",
    "tool_inventory",
]


@dataclasses.dataclass(frozen=True)
class ToolInfo:
    """工具的机器可读元数据。"""

    name: str
    mcp_exposed: bool
    status: Literal["implemented", "placeholder"]
    request_model: type[Any] | None = None
    long_running: bool = False


def mcp_exposed(
    func: Callable[..., Any] | None = None,
    *,
    status: Literal["implemented", "placeholder"] = "implemented",
    request_model: type[Any] | None = None,
    long_running: bool = False,
) -> Callable[..., Any]:
    """标记顶层函数或接口方法对 MCP 暴露并记录元数据。

    ``long_running`` 标记分钟级任务（worker 子进程执行策略，与
    ``execution.LONG_RUNNING_TOOLS`` 对账见 ``tests/_meta``）。
    """

    def decorate(function: Callable[..., Any]) -> Callable[..., Any]:
        function.mcp_exposed = True  # type: ignore[attr-defined]
        function.tool_status = status  # type: ignore[attr-defined]
        function.request_model = request_model  # type: ignore[attr-defined]
        function.long_running = long_running  # type: ignore[attr-defined]
        return function

    return decorate(func) if func is not None else decorate


def _is_exposed_callable(value: Any) -> bool:
    """判断值本身是否是带工具标记的顶层函数。"""
    return callable(value) and getattr(value, "mcp_exposed", False) is True


def _providers(apis: Any) -> tuple[Any, ...]:
    """把单个提供者或提供者集合规范为元组。"""
    if isinstance(apis, (tuple, list, set, frozenset)):
        return tuple(apis)
    return (apis,)


#: 长任务进度回调形状：``cb(fraction, message=None)``，fraction 位于 [0, 1]。
ProgressCallback = Callable[[float, str | None], None]


def emit_progress(
    callback: ProgressCallback | None, fraction: float, message: str | None = None
) -> None:
    """进度上报安全垫：无回调直通，回调异常吞掉（进度失败不中断计算）。"""
    if callback is None:
        return
    with contextlib.suppress(Exception):
        callback(fraction, message)


def mcp_tools(api: Any) -> list[str]:
    """返回单个工具提供者上对 MCP 暴露的名字。

    顶层函数按自身名字返回，类实例按公开方法扫描。名称排序跟随 ``dir``
    的稳定顺序，传输层的清单顺序由此统一派生。
    """
    if _is_exposed_callable(api):
        return [api.__name__]
    names: list[str] = []
    for name in dir(api):
        if name.startswith("_"):
            continue
        attr = getattr(api, name)
        if callable(attr) and getattr(attr, "mcp_exposed", False):
            names.append(name)
    return names


def _tool_method(api: Any, name: str) -> Any:
    """取提供者上的工具可调用对象。"""
    if _is_exposed_callable(api):
        return api
    return getattr(api, name)


def tool_inventory(apis: Any) -> list[ToolInfo]:
    """返回对 MCP 暴露的工具及其元数据。

    ``apis`` 可以是单个顶层函数、单个接口类实例，或由它们组成的元组。
    同名工具只允许一个属主，发现重复直接报错，避免传输层静默遮蔽。
    """
    inventory: list[ToolInfo] = []
    seen: set[str] = set()
    for api in _providers(apis):
        for name in mcp_tools(api):
            if name in seen:
                raise ValueError(f"工具名重复：{name}")
            seen.add(name)
            method = _tool_method(api, name)
            inventory.append(
                ToolInfo(
                    name=name,
                    mcp_exposed=True,
                    status=method.tool_status,
                    request_model=method.request_model,
                    long_running=getattr(method, "long_running", False),
                )
            )
    return inventory


def resolve_tool(apis: Any, name: str) -> Any | None:
    """把工具名解析为顶层函数或接口类实例上的绑定方法。

    与 :func:`tool_inventory` 使用同一组提供者和暴露规则。无属主返回 None。
    """
    for api in _providers(apis):
        if _is_exposed_callable(api) and api.__name__ == name:
            return api
        attr = getattr(api, name, None)
        if callable(attr) and getattr(attr, "mcp_exposed", False):
            return attr
    return None
