"""e2m2e 命令入口。

工具子命令与 MCP 工具面对称（#602）：每个
``mcp_exposed`` 且已实现的顶层函数或接口方法都有一个同名子命令（下划线
转连字符），参数从同一份 Pydantic 请求模型生成，输出是同一个统一信封。
部署入口：mcp-serve（MCP 部署薄包装）、serve-stdio（GUI sidecar 入口）。

约定：信封 JSON 写 stdout。进度与 argparse 用法错误写 stderr。信封
`status=ok` 退出码 0，`error` 非 0。长任务工具改跑 worker 子进程
（路由清单在执行核心 LONG_RUNNING_TOOLS，#601），Ctrl-C kill 子进程。
"""

from __future__ import annotations

import argparse
import enum
import json
import subprocess
import sys
import types
import typing
from collections.abc import Sequence
from typing import Any

from pydantic import RootModel

from e2m2e.api import execution
from e2m2e.api.config import Config
from e2m2e.api.execution import execute_tool, requires_worker, worker_request_payload
from e2m2e.api.mcp import envelope
from e2m2e.api.tooling import ToolInfo, resolve_tool, tool_inventory
from e2m2e.api.toolset import ToolContext, build_tool_context

__all__ = ["main", "build_parser", "tool_subcommands"]


def tool_subcommands(tool_context: ToolContext) -> dict[str, ToolInfo]:
    """CLI 子命令清单：连字符命名对应工具元数据（placeholder 不注册）。"""
    return {
        info.name.replace("_", "-"): info
        for info in tool_inventory(tool_context.providers)
        if info.status == "implemented"
    }


def _unwrap_optional(annotation: Any) -> Any:
    """拆出可选注解的唯一非空成员（Optional[X] 与 X | None 两种写法）。其余原样返回。

    Python 3.14 起两种写法的 origin 统一为 typing.Union，更早版本的
    X | None 是 types.UnionType，二者都要识别。
    """
    if typing.get_origin(annotation) in (typing.Union, types.UnionType):
        args = [a for a in typing.get_args(annotation) if a is not type(None)]
        if len(args) == 1:
            return args[0]
    return annotation


def _add_field_option(parser: argparse.ArgumentParser, name: str, field: Any) -> None:
    """把请求模型字段映射为命令行选项。

    标量按类型。bool 用 --x/--no-x。Enum 与 Literal 用 choices。容器/
    任意类型（epoch、target_ephemeris 等）无法自然扁平化，接受 JSON
    字符串（--help 中注明），Pydantic 校验仍由模型负责。必填性与默认
    值、类型名写进帮助文本（--help 约定，#602 故事 2）。
    """
    flag = "--" + name.replace("_", "-")
    description = (field.description or "").strip()
    ann = _unwrap_optional(field.annotation)
    type_name = getattr(ann, "__name__", "") or ""
    if field.is_required():
        hint = f"（{type_name}，必填）" if type_name else "（必填）"
    elif field.default is not None:
        default_repr = repr(field.default)
        hint = f"（{type_name}，默认 {default_repr}）" if type_name else f"（默认 {default_repr}）"
    else:
        hint = f"（{type_name}）" if type_name else ""
    if ann is bool:
        parser.add_argument(
            flag,
            action=argparse.BooleanOptionalAction,
            default=None,
            help=f"{description}{hint}",
        )
    elif ann in (str, int, float):
        parser.add_argument(
            flag,
            type=ann,
            default=None,
            help=f"{description}{hint}",
        )
    elif isinstance(ann, type) and issubclass(ann, enum.Enum):
        parser.add_argument(
            flag,
            choices=[member.value for member in ann],
            default=None,
            help=f"{description}{hint}",
        )
    elif typing.get_origin(ann) is typing.Literal:
        parser.add_argument(
            flag,
            choices=list(typing.get_args(ann)),
            default=None,
            help=f"{description}{hint}",
        )
    else:
        parser.add_argument(
            flag,
            type=json.loads,
            default=None,
            metavar="JSON",
            help=f"{description}{hint}（JSON 值）",
        )


def _build_tool_subparser(
    sub: argparse._SubParsersAction,
    tool_context: ToolContext,
    command: str,
    info: ToolInfo,
) -> None:
    # 属主解析跨独立提供者：工具可以是顶层函数或接口类方法。
    method = resolve_tool(tool_context.providers, info.name)
    if method is None:  # pragma: no cover - 清单与方法同源，防御分支
        raise LookupError(f"工具清单条目无属主：{info.name}")
    help_text = (method.__doc__ or info.name).strip().splitlines()[0]
    tool_parser = sub.add_parser(command, help=help_text, description=help_text)
    if info.request_model is not None:
        if issubclass(info.request_model, RootModel):
            tool_parser.add_argument(
                "--request-json",
                required=True,
                type=json.loads,
                metavar="JSON",
                help="带 kind 字段的任务请求对象（JSON）",
            )
        else:
            for field_name, field in info.request_model.model_fields.items():
                _add_field_option(tool_parser, field_name, field)


def build_parser(tool_context: ToolContext | None = None) -> argparse.ArgumentParser:
    """构建命令行解析器。

    Args:
        tool_context: 工具子命令从它的独立提供者集合派生。None 时只注册
            部署子命令。
    """
    parser = argparse.ArgumentParser(
        prog="e2m2e",
        description="e2m2e 命令行（地月空间工具集）。工具子命令与 MCP 工具面同源对称",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser(
        "mcp-serve",
        help="启动 MCP 服务器（stdio 传输），把 e2m2e 工具暴露给 LLM Agent",
    )
    sub.add_parser(
        "serve-stdio",
        help="启动 GUI sidecar（stdio JSON 行 + 二进制帧），供 Tauri 壳驱动",
    )

    if tool_context is not None:
        for command, info in tool_subcommands(tool_context).items():
            _build_tool_subparser(sub, tool_context, command, info)
    return parser


def _emit_progress_to_stderr(fraction: float, message: str | None = None) -> None:
    """短任务进程内执行的进度回调：写 stderr，不影响 stdout 的信封。"""
    percent = round(fraction * 100)
    print(f"progress: {percent}%{(' ' + message) if message else ''}", file=sys.stderr)


def _run_via_worker(
    tool_context: ToolContext,
    tool_name: str,
    arguments: dict,
    progress_callback=None,
) -> envelope.Envelope:
    """长任务工具经 worker 子进程执行（#601 同款协议，同步泵）。

    进度行转发 stderr。KeyboardInterrupt（Ctrl-C）kill 子进程后重抛。
    进程 kill 是打断 GIL 释放下 Rust 长计算的唯一可靠手段。
    """
    proc = subprocess.Popen(
        execution.WORKER_ARGV, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=None, text=True
    )
    assert proc.stdin is not None and proc.stdout is not None  # PIPE 已请求
    request = worker_request_payload(tool_name, arguments, tool_context.config)
    proc.stdin.write(json.dumps(request, ensure_ascii=True) + "\n")
    proc.stdin.close()
    env: envelope.Envelope | None = None
    try:
        for raw in proc.stdout:
            message = execution.parse_worker_line(raw)
            if message is None:
                continue  # 非法行忽略：worker 崩溃即无结果行
            if message.get("type") == "progress":
                if progress_callback is not None:
                    progress_callback(message.get("fraction", 0.0), message.get("message"))
            elif message.get("type") == "result":
                env = message.get("envelope")
        proc.wait()
    except KeyboardInterrupt:
        proc.kill()
        proc.wait()
        raise
    if env is None:
        env = execution.worker_crashed_envelope(proc.returncode)
    return env


def _run_tool_command(tool_context: ToolContext, command: str, args: argparse.Namespace) -> int:
    """执行一个工具子命令：信封写 stdout，退出码按信封状态。"""
    info = tool_subcommands(tool_context)[command]
    arguments = {
        key: value for key, value in vars(args).items() if key != "command" and value is not None
    }
    if info.request_model is not None and issubclass(info.request_model, RootModel):
        arguments = arguments["request_json"]
    if requires_worker(info.name, arguments):
        env = _run_via_worker(tool_context, info.name, arguments, _emit_progress_to_stderr)
    else:
        env, _frames = execute_tool(
            tool_context, info.name, arguments, progress_callback=_emit_progress_to_stderr
        )
    print(json.dumps(env, ensure_ascii=False))
    return 0 if env["status"] == "ok" else 1


def _run_mcp_serve(tool_context: ToolContext) -> int:
    try:
        from e2m2e.api.mcp import create_server
    except ImportError as exc:
        print(
            f'MCP 协议层未安装（{exc}）。请安装 [mcp] extra：uv pip install "e2m2e[mcp]"',
            file=sys.stderr,
        )
        return 1

    import anyio
    from mcp.server.stdio import stdio_server

    server = create_server(tool_context)

    async def _serve() -> None:
        options = server.create_initialization_options()
        async with stdio_server() as (read, write):
            await server.run(read, write, options, raise_exceptions=True)

    anyio.run(_serve)
    return 0


def _run_serve_stdio(tool_context: ToolContext) -> int:
    from e2m2e.api.sidecar import run_loop

    run_loop(tool_context, sys.stdin.buffer, sys.stdout.buffer)
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    # 工具子命令从独立工具集合派生。构造廉价（存配置），--help 与部署子命令
    # 也顺带获得完整工具清单。
    tool_context = build_tool_context(Config())
    args = build_parser(tool_context).parse_args(argv)
    if args.command == "mcp-serve":
        return _run_mcp_serve(tool_context)
    if args.command == "serve-stdio":
        return _run_serve_stdio(tool_context)
    try:
        return _run_tool_command(tool_context, args.command, args)
    except KeyboardInterrupt:
        return 130


if __name__ == "__main__":
    sys.exit(main())
