"""MCP 服务：LLM 工具入口。

进程内库为主体 + CLI 薄包装 mcp-serve：``create_server(context)`` 函数
（进程内、可测试）+ ``e2m2e mcp-serve`` 子命令。一个工具集合实例 = 一个
server。本模块是薄适配器：工具面、执行策略、二进制帧约定的单一来源在执行核心
``e2m2e.api.execution``（#601），这里只做 MCP 形状转换（信封转为
``CallToolResult``）与 worker 子进程的异步泵。

依赖 ``[mcp]`` extra：本模块在缺 ``mcp`` 库时导入即失败，调用方（CLI）负责
给出安装提示。
"""

from __future__ import annotations

import asyncio
import contextlib
import json
import subprocess
import time
from typing import TYPE_CHECKING, Any

import anyio.to_thread
from mcp.server import Server
from mcp.types import (
    CallToolRequestParams,
    CallToolResult,
    ListToolsResult,
    PaginatedRequestParams,
    TextContent,
    Tool,
)

from .. import execution
from . import envelope, tools

if TYPE_CHECKING:
    from collections.abc import AsyncIterator

    from anyio.abc import ByteReceiveStream

    from ..toolset import ToolContext

__all__ = [
    "create_server",
    "handle_list_tools",
    "handle_call_tool",
    "make_progress_reporter",
    "run_tool_in_worker",
]

# 中间通知的最小发送间隔（秒）：高粒度回调（WSB 网格搜索可达数千次）
# 节流成客户端可消化的节奏。fraction=1.0 收尾通知永不节流。
_PROGRESS_MIN_INTERVAL_SEC = 0.1
# 单次投递等待事件循环的上限（秒）：事件循环停摆/已关时不无限阻塞
# worker 线程。超时按投递失败处理（静默降级为无进度）。
_PROGRESS_SEND_TIMEOUT_SEC = 5.0

# 长任务工具清单（LONG_RUNNING_TOOLS）在执行核心 e2m2e.api.execution：
# 两个传输层共用的单一来源（#601）。本模块只负责何时 spawn。

# worker 子进程命令与 kill 收尸时限同样来自执行核心（#607、#890）。测试
# 注入 fake worker 时 patch 前者。


def make_progress_reporter(context: Any) -> Any:
    """把 MCP 请求上下文包成线程安全的进度回调（签名 ``(fraction, message)``）。

    客户端未在请求 meta 带 ``progressToken`` 时返回 None，零开销直通。
    工具本体在 anyio worker 线程执行，而算法层回调可能从任意线程触发
    （WSB 网格搜索的 Rust drainer 线程，见 ``spawn_progress_drainer``），
    因此投递走创建时捕获的 asyncio 事件循环（``run_coroutine_threadsafe``）。
    ``e2m2e mcp-serve`` 经 ``anyio.run`` 默认 asyncio 后端，无运行中
    asyncio 事件循环时同样返回 None。阻塞等待投递完成以施加背压并保持
    通知顺序。投递失败静默吞掉，进度失败不得影响计算。
    """
    meta = getattr(context, "meta", None)
    if getattr(meta, "progress_token", None) is None:
        return None
    try:
        loop = asyncio.get_running_loop()
    except RuntimeError:
        return None
    session = context.session
    last_sent = 0.0

    def reporter(fraction: float, message: str | None = None) -> None:
        nonlocal last_sent
        now = time.monotonic()
        if fraction < 1.0 and now - last_sent < _PROGRESS_MIN_INTERVAL_SEC:
            return
        last_sent = now
        with contextlib.suppress(Exception):
            asyncio.run_coroutine_threadsafe(
                session.report_progress(fraction, 1.0, message), loop
            ).result(timeout=_PROGRESS_SEND_TIMEOUT_SEC)

    return reporter


def handle_list_tools(context: ToolContext) -> list[Tool]:
    """列出工具（纯函数，便于测试）。"""
    return [
        Tool(
            name=spec.name,
            description=spec.description,
            input_schema=spec.input_schema,
        )
        for spec in tools.tool_specs(context.providers)
    ]


def _to_result(env: envelope.Envelope) -> CallToolResult:
    """把信封转为 MCP CallToolResult（JSON 文本 + isError 标志）。"""
    return CallToolResult(
        content=[TextContent(type="text", text=json.dumps(env, ensure_ascii=False))],
        is_error=env["status"] == "error",
    )


async def _iter_lines(stream: ByteReceiveStream) -> AsyncIterator[bytes]:
    """从字节流逐行产出（不含换行符）。EOF（EndOfStream）自然结束。"""
    buffer = bytearray()
    while True:
        try:
            chunk = await stream.receive()
        except anyio.EndOfStream:
            return
        buffer += chunk
        while (newline := buffer.find(b"\n")) >= 0:
            line = bytes(buffer[:newline])
            del buffer[: newline + 1]
            yield line


async def run_tool_in_worker(
    tool_context: ToolContext, tool_name: str, arguments: dict[str, Any], context: Any
) -> CallToolResult:
    """在 worker 子进程中执行长任务工具（#588 子进程隔离）。

    请求经 stdin 一行 JSON 下发，进度/结果行经 stdout 回流（协议见
    worker.py）。注入的 Config 经 :func:`execution.worker_request_payload`
    随请求下发（#601），子进程用它重建独立工具集合。等待全部走可取消的 await：
    MCP 请求取消（interrupt 模式取消 handler 作用域）与客户端断连（EOF
    取消任务组）在此汇成同一处理：kill 子进程、shield 内收尸、重抛取消。
    kill 只丢当前任务：catalog 写入文件是一次性原子写（tmp + os.replace），
    已入库记录不受影响。worker 异常退出（无结果行）译为 WORKER_CRASHED
    结构化错误。
    """
    proc = await anyio.open_process(
        execution.WORKER_ARGV, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=None
    )
    result_env: envelope.Envelope | None = None
    try:
        assert proc.stdin is not None and proc.stdout is not None  # PIPE 已请求
        request = execution.worker_request_payload(tool_name, arguments, tool_context.config)
        await proc.stdin.send(json.dumps(request, ensure_ascii=True).encode("ascii") + b"\n")
        await proc.stdin.aclose()

        meta = getattr(context, "meta", None)
        token = getattr(meta, "progress_token", None)
        session = getattr(context, "session", None)
        async for line in _iter_lines(proc.stdout):
            message = execution.parse_worker_line(line)
            if message is None:
                continue  # 非法行忽略：worker 崩溃即无结果行
            if message.get("type") == "progress" and token is not None and session is not None:
                # 事件循环内直投（与线程路径的 make_progress_reporter 互斥：
                # 那个经 run_coroutine_threadsafe，在循环线程内会死锁）。
                # worker 侧已节流，收到即转发。
                with contextlib.suppress(Exception):
                    await session.report_progress(
                        message.get("fraction", 0.0), 1.0, message.get("message")
                    )
            elif message.get("type") == "result":
                result_env = message.get("envelope")
        await proc.wait()
    except BaseException:
        # 取消（或传输层异常）：kill + 受限时收尸后重抛。shield 保证外层
        # 取消不打断收尾。kill 是唯一可靠打断长计算的手段（线程不可杀）。
        # 范围从 spawn 之后开始：下发请求与关闭 stdin 阶段的取消同样回收。
        with anyio.CancelScope(shield=True):
            with contextlib.suppress(TimeoutError):
                with anyio.fail_after(execution.WORKER_KILL_TIMEOUT_SEC):
                    proc.kill()
                    await proc.wait()
        raise
    if result_env is None:
        result_env = execution.worker_crashed_envelope(proc.returncode)
    return _to_result(result_env)


def handle_call_tool(
    context: ToolContext,
    name: str,
    arguments: dict[str, Any],
    extra_kwargs: dict[str, Any] | None = None,
) -> CallToolResult:
    """调用工具并包信封（纯函数，便于测试）。

    执行委托执行核心（#601）。``extra_kwargs`` 是传输层注入的额外协作者
    （如进度回调），核心按方法签名过滤，未接受的工具零影响。
    """
    progress_callback = (extra_kwargs or {}).get("progress_callback")
    env, _frames = execution.execute_tool(
        context, name, arguments, progress_callback=progress_callback
    )
    return _to_result(env)


def create_server(context: ToolContext) -> Server:
    """创建 MCP 服务器（绑定传入的独立工具集合）。

    一个工具集合实例 = 一个 server。工具清单在每次 tools/list 时由提供者
    纯派生，与 ``tool_inventory()`` 单一同源。注册走
    ``add_request_handler`` （mcp 1.x/2.x 兼容：2.0 移除了装饰器 API）。

    Args:
        context: 配置、共享轨道库与独立工具提供者集合。

    Returns:
        ``mcp.server.Server`` 对象（配合 ``mcp.server.stdio.stdio_server`` 运行）。
    """
    server: Server = Server("e2m2e")

    async def _list_tools(request_context: Any, params: Any) -> ListToolsResult:
        # 纯派生不走工具函数本体，直接在事件循环里做即可。
        return ListToolsResult(tools=handle_list_tools(context))

    async def _call_tool(request_context: Any, params: Any) -> CallToolResult:
        # 工具函数是同步计算，放线程池避免阻塞事件循环。客户端请求进度时
        # 把线程安全回调作为额外协作者注入（未请求时 None）。长任务工具
        # 例外：改跑 worker 子进程（路由清单在执行核心），使取消/断连可靠
        # 传播为进程 kill（#588）。
        arguments = dict(params.arguments or {})
        if execution.requires_worker(params.name, params.arguments or {}):
            return await run_tool_in_worker(context, params.name, arguments, request_context)
        reporter = make_progress_reporter(request_context)
        extra = {"progress_callback": reporter} if reporter is not None else None
        return await anyio.to_thread.run_sync(
            lambda: handle_call_tool(context, params.name, arguments, extra_kwargs=extra)
        )

    server.add_request_handler("tools/list", PaginatedRequestParams, _list_tools)
    server.add_request_handler("tools/call", CallToolRequestParams, _call_tool)
    return server
