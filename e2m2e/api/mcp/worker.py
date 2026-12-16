"""长任务工具 worker 子进程（#588 / #576 Phase 2，子进程隔离架构）。

``python -m e2m2e.api.mcp.worker`` 一次性执行一个工具调用，供传输层把
``@mcp_exposed(long_running=True)`` 标记的分钟级长计算隔离到可 kill 的
子进程，清单以执行核心的 ``LONG_RUNNING_TOOLS`` 为准，本模块不列举：

- stdin 读一行 JSON 请求 ``{"tool": name, "arguments": {...}, "config":
  {...}, "binary_dtype": "f32"|"f64"}``。config 缺省时从环境变量重建
  （见 config.py），存在时经 ``Config.from_payload`` 还原：注入的配置
  穿透子进程，未知字段报错而非静默降级（#601）。声明 binary_dtype 且
  工具在帧清单内时大数组以二进制帧传输（#607）
- stdout 按行输出 ``{"type": "progress", "fraction": ..., "message":
  ...}``（节流，见 ``_PROGRESS_MIN_INTERVAL_SEC``）与最终一行
  ``{"type": "result", "envelope": {...}, "binary_frames": N}``（统一
  信封，见 envelope.py。N>0 时行后紧跟 N 个原始帧字节，帧格式同
  ``frames.py``）
- stderr 原样传递到父进程日志。正常路径退出码 0（工具失败以信封表达）

取消 = 父进程 kill 本进程：Rust 族生成在 GIL 释放下整段运行，协作式
检查点失效，Python 工作线程不可杀，进程 kill 是唯一可靠打断手段。
数据安全：记录写入是原子写（tmp + os.replace），逐点入库的任务（如
`design_orbit` 的扫描任务）在循环内逐点写入文件，kill 只丢当前任务与当前点，不
损坏已入库记录。

不 import mcp SDK：worker 只依赖执行核心、独立工具集合与 Config（与 sidecar
同款约束，缺 ``[mcp]`` extra 也能跑）。
"""

from __future__ import annotations

import json
import sys
import threading
import time
from collections.abc import Callable
from typing import Any

__all__ = ["run_request", "restore_config", "main"]

# 进度行最小发送间隔（秒）：与 server._PROGRESS_MIN_INTERVAL_SEC 同值同义。
# 高粒度回调（WSB 网格搜索可达数千次）节流成管道可消化的节奏。
# fraction>=1.0 的收尾行永不节流。
_PROGRESS_MIN_INTERVAL_SEC = 0.1


def restore_config(request: dict[str, Any]) -> tuple[Any, Any]:
    """把请求的 config 载荷还原为 Config。缺省从环境重建，坏载荷给错误信封。"""
    from ..config import Config
    from . import envelope

    payload = request.get("config")
    if payload is None:
        return Config(), None
    try:
        return Config.from_payload(payload), None
    except (TypeError, ValueError) as exc:
        return None, envelope.error_envelope("INVALID_PARAMS", f"worker 配置还原失败：{exc}")


def run_request(
    request: dict[str, Any],
    emit_line: Callable[[bytes], None],
    tool_context: Any = None,
) -> None:
    """执行一个工具请求，进度行与结果行经 ``emit_line`` 输出。

    纯进程内逻辑（可测）：``emit_line`` 收到不含换行符的完整 JSON 行
    （字节）。结果行后按声明追加原始帧字节。进度回调可能从算法层线程
    触发（Rust drainer），输出以锁串行化。结果行与帧始终在进度行之后，
    且彼此原子（同一锁内写出）。任何失败都翻译成错误信封，不向 stderr
    抛 traceback、不泄漏细节（api/ 层的边界约定）。

    ``tool_context`` 是测试注入接口：缺省由 ``build_tool_context(Config())``
    构造与父进程相同的独立工具集合。
    """
    from ..execution import execute_tool
    from ..toolset import build_tool_context
    from . import envelope

    lock = threading.Lock()
    last_sent = 0.0

    def emit_progress(fraction: float, message: str | None = None) -> None:
        nonlocal last_sent
        now = time.monotonic()
        if fraction < 1.0 and now - last_sent < _PROGRESS_MIN_INTERVAL_SEC:
            return
        last_sent = now
        line = json.dumps(
            {"type": "progress", "fraction": fraction, "message": message}, ensure_ascii=True
        )
        with lock:
            emit_line((line + "\n").encode("ascii"))

    def emit_result(env: envelope.Envelope, frames: list[bytes]) -> None:
        payload: dict[str, Any] = {"type": "result", "envelope": env}
        if frames:
            payload["binary_frames"] = len(frames)
        with lock:
            emit_line((json.dumps(payload, ensure_ascii=True) + "\n").encode("ascii"))
            for frame in frames:
                emit_line(frame)

    tool = request.get("tool")
    arguments = request.get("arguments") or {}
    if not isinstance(tool, str) or not isinstance(arguments, dict):
        emit_result(
            envelope.error_envelope("INVALID_PARAMS", "worker 请求形状错误（tool/arguments）"),
            [],
        )
        return
    config, err = restore_config(request)
    if err is not None:
        emit_result(err, [])
        return
    tool_context = tool_context if tool_context is not None else build_tool_context(config)
    env, frames = execute_tool(
        tool_context,
        tool,
        arguments,
        progress_callback=emit_progress,
        binary_dtype=request.get("binary_dtype"),
    )
    emit_result(env, frames)


def main() -> int:
    """从 stdin 读一行请求，向 stdout 写进度行与结果行（加帧），然后退出。"""

    def emit_line(line: bytes) -> None:
        sys.stdout.buffer.write(line)
        sys.stdout.buffer.flush()

    try:
        request: Any = json.loads(sys.stdin.readline())
    except ValueError:
        request = None
    if not isinstance(request, dict):
        request = {}
    run_request(request, emit_line)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
