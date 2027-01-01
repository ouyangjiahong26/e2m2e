"""长任务进度回调的类型与安全上报。

进程内调用方给任务入口传进度回调时使用。回调失败不中断计算。
"""

from __future__ import annotations

import contextlib
from collections.abc import Callable

__all__ = ["ProgressCallback", "emit_progress"]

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
