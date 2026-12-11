"""api 测试共享辅助。

假 worker 脚本、替换 ``execution.WORKER_ARGV`` 的夹具与进程存活探测都只
在这里各有一份：CLI、MCP worker 与 sidecar 三个测试共用同一套行为，按
模式参数化（``ok`` / ``sleep`` / ``crash`` / ``quiet`` / ``noisy`` / ``frame``）。
"""

from __future__ import annotations

import errno
import inspect
import os
import sys
from types import SimpleNamespace

import pytest

from e2m2e.api import execution

# 假 worker：先写 pidfile 报到，再输出进度行，最后按 FAKE_WORKER_MODE 收场。
# ok：结果行后退出。sleep：睡 60s。crash：exit(3)，quiet：不产出任何行。
# noisy：先写一行非 JSON 噪声。frame：结果行后追加一个 E2M2 二进制帧。
_FAKE_WORKER_SCRIPT = """
import json, os, struct, sys, time

pidfile = os.environ.get("FAKE_WORKER_PIDFILE")
if pidfile:
    with open(pidfile, "w") as f:
        f.write(str(os.getpid()))
mode = os.environ.get("FAKE_WORKER_MODE", "ok")
out = sys.stdout.buffer


def emit(obj):
    out.write((json.dumps(obj) + "\\n").encode())
    out.flush()


if mode == "quiet":
    time.sleep(60)
if mode == "noisy":
    out.write(b"alpha progress 1/10\\n")
    out.flush()
emit({"type": "progress", "fraction": 0.5, "message": "half"})
if mode == "sleep":
    time.sleep(60)
if mode == "crash":
    sys.exit(3)
if mode == "frame":
    frame = struct.pack("<IBB", 0x324D3245, 0, 1) + struct.pack("<I", 2)
    frame += struct.pack("<2f", 1.0, 2.0)
    emit({"type": "result", "envelope": {"status": "ok", "data": {}, "error": None,
          "meta": {}}, "binary_frames": 1})
    out.write(frame)
    out.flush()
    sys.exit(0)
emit({"type": "result", "envelope": {"status": "ok", "data": {"mode": mode},
      "error": None, "meta": {}}})
"""


@pytest.fixture(autouse=True)
def _isolated_catalog_dir(monkeypatch, tmp_path):
    """默认 Facade 的库行为重定向到每测试独立的临时目录（ADR 0031）。

    入库开关随 ADR 0047 默认关。api 层测试库行为沿用默认开语义，
    显式关/默认关的用例在 test_facade_catalog.py 自行清理环境。
    """
    monkeypatch.setenv("E2M2E_CATALOG_DIR", str(tmp_path / "catalog"))
    monkeypatch.setenv("E2M2E_CATALOG_ENABLED", "1")


@pytest.fixture
def fake_worker(monkeypatch, tmp_path):
    """把 ``execution.WORKER_ARGV`` 换成假 worker 脚本，可切模式。

    返回对象带 ``pidfile`` 与 ``use(mode)``：``pidfile`` 由脚本写入自身
    pid，供取消与回收用例轮询进程是否仍存活。
    """
    pidfile = tmp_path / "fake-worker.pid"

    def use(mode: str) -> None:
        monkeypatch.setenv("FAKE_WORKER_MODE", mode)
        monkeypatch.setenv("FAKE_WORKER_PIDFILE", str(pidfile))
        monkeypatch.setattr(execution, "WORKER_ARGV", [sys.executable, "-c", _FAKE_WORKER_SCRIPT])

    use("ok")
    return SimpleNamespace(pidfile=pidfile, use=use)


def pid_alive(pid: int) -> bool:
    """探测进程是否仍在运行（跨平台，不发送信号）。"""
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        kernel32 = ctypes.windll.kernel32
        handle = kernel32.OpenProcess(0x1000, False, pid)  # PROCESS_QUERY_LIMITED_INFORMATION
        if not handle:
            return False
        try:
            code = wintypes.DWORD()
            if not kernel32.GetExitCodeProcess(handle, ctypes.byref(code)):
                return False
            return code.value == 259  # STILL_ACTIVE
        finally:
            kernel32.CloseHandle(handle)
    try:
        os.kill(pid, 0)
    except OSError as exc:
        return exc.errno == errno.EPERM
    return True


def control_orbit_business_parameters() -> dict[str, inspect.Parameter]:
    """返回 control_orbit 中应由 API 模型表达的业务参数。"""
    from e2m2e.algorithm.station_keeping import control_orbit

    runtime_parameters = {"spice", "kernel_dir", "n_workers", "seed"}
    return {
        name: parameter
        for name, parameter in inspect.signature(control_orbit).parameters.items()
        if name != "input_ephemeris" and name not in runtime_parameters
    }
