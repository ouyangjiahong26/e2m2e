"""sidecar stdio 协议层测试。

进程内驱动 ``handle_request`` / ``run_loop``，不起真进程：输出字节块序列
（JSON 行 + 原始帧）即协议流，从请求到响应断言帧流之后 JSON 行正确恢复。
"""

from __future__ import annotations

import io
import json
import os
import threading

import numpy as np
import pytest

pytestmark = [pytest.mark.interface]

from api.conftest import pid_alive  # noqa: E402
from e2m2e.api import Catalog  # noqa: E402
from e2m2e.api.config import Config  # noqa: E402
from e2m2e.api.frames import decode_frame  # noqa: E402
from e2m2e.api.mcp import envelope  # noqa: E402
from e2m2e.api.models import (  # noqa: E402
    CatalogGetRequest,
    CatalogQueryRequest,
    CatalogQueryResponse,
    CatalogRecordResponse,
    DesignOrbitRequest,
    OrbitDesignMember,
    OrbitFamilyDesignResponse,
    SingleOrbitDesignResponse,
)
from e2m2e.api.sidecar import handle_request, run_loop  # noqa: E402
from e2m2e.api.tooling import mcp_exposed  # noqa: E402
from e2m2e.api.toolset import ToolContext  # noqa: E402
from e2m2e.data.types.orbit import Orbit  # noqa: E402
from e2m2e.status import ConvergenceState, FailureCause  # noqa: E402

_ARGS = {
    "kind": "orbit_family",
    "orbit_type": "halo",
    "libration_point": 1,
}  # 满足族任务校验的最小参数


def _orbit(seed: float, n: int = 3, period: float | None = None) -> Orbit:
    states = np.arange(n * 6, dtype=float).reshape(n, 6) + seed
    orbit = Orbit(states=states, times=np.linspace(0.0, 1.0, n))
    orbit.period = period
    return orbit


class _System:
    """鸭子类型 system：仅供 sidecar 映射读取 mu。"""

    mu = 1.215e-2


def _context(provider) -> ToolContext:
    config = Config()
    return ToolContext(config=config, catalog=Catalog(config), providers=(provider,))


@pytest.fixture
def tool_context(tmp_path, monkeypatch) -> ToolContext:
    monkeypatch.setenv("E2M2E_CATALOG_DIR", str(tmp_path / "catalog"))

    class _StubProvider:
        @mcp_exposed(request_model=DesignOrbitRequest)
        def design_orbit(self, request: DesignOrbitRequest) -> OrbitFamilyDesignResponse:
            return OrbitFamilyDesignResponse(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="ok",
                members=[
                    OrbitDesignMember(
                        status=ConvergenceState.CONVERGED,
                        cause=FailureCause.NONE,
                        message="ok",
                        orbit_type="halo",
                        orbit={
                            "states": _orbit(0.0, period=2.5).states,
                            "times": [0.0, 0.5, 1.0],
                            "period": 2.5,
                        },
                    ),
                    OrbitDesignMember(
                        status=ConvergenceState.CONVERGED,
                        cause=FailureCause.NONE,
                        message="ok",
                        orbit_type="halo",
                        orbit={
                            "states": _orbit(10.0).states,
                            "times": [0.0, 0.5, 1.0],
                            "period": None,
                        },
                    ),
                ],
                family_type="halo",
                system={"mu": _System.mu},
                requested_members=2,
                generated_members=2,
                failed_members=0,
            )

        @mcp_exposed(request_model=CatalogQueryRequest)
        def catalog_query(self, **params) -> CatalogQueryResponse:
            return CatalogQueryResponse(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="查询完成：0 条记录",
                records=[],
            )

        @mcp_exposed(request_model=CatalogGetRequest)
        def catalog_get(self, **params) -> CatalogRecordResponse:
            if getattr(self, "_broken_response", False):
                rec = _record()
                object.__setattr__(rec, "scalars", object())  # 不可 JSON 化的标量段
                return rec
            return _record()

    return _context(_StubProvider())


def _record() -> CatalogRecordResponse:
    """含 ndarray 数组段的轨道记录（catalog_get 响应形状）。"""
    return CatalogRecordResponse(
        record_id="r1",
        created_at="2026-01-01T00:00:00Z",
        source_tool="orbit_family_generation",
        source_record_id=None,
        orbit_family="halo_n",
        libration_point=1,
        jacobi=None,
        amplitude=None,
        has_cr3bp=True,
        has_ephemeris=False,
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message="ok",
        family_id="run-1",
        member_index=0,
        tags=[],
        note="",
        scalars={"mu": 0.1},
        request={"orbit_type": "halo"},
        arrays={
            "cr3bp/members/0/states": np.arange(18.0).reshape(3, 6),
            "cr3bp/members/1/states": np.arange(18.0).reshape(3, 6) + 10.0,
        },
    )


def _lines_and_frames(chunks: list[bytes]):
    """把输出字节块切回 JSON 行与帧（按 binary_frames 声明的数量读取）。"""
    stream = b"".join(chunks)
    pos = 0
    lines = []
    while pos < len(stream):
        nl = stream.index(b"\n", pos)
        line = json.loads(stream[pos:nl])
        frames = []
        pos = nl + 1
        for _ in range(line.get("binary_frames", 0)):
            _, _, consumed = decode_frame(memoryview(stream)[pos:])
            frames.append(stream[pos : pos + consumed])
            pos += consumed
        lines.append((line, frames))
    return lines


def test_orbit_family_binary_roundtrip(tool_context):
    """二进制帧约定：族状态数组走二进制帧，JSON 行占位 None + binary_frames 计数。"""
    chunks = handle_request(
        tool_context,
        {"tool": "design_orbit", "arguments": _ARGS, "binary_dtype": "f32"},
    )
    (progress, _), (line, frames) = _lines_and_frames(chunks)
    assert progress["status"] == "progress"
    assert line["status"] == "ok"
    assert line["binary_frames"] == 2
    orbits = [member["orbit"] for member in line["data"]["members"]]
    assert [o["states"] for o in orbits] == [None, None]
    assert len(orbits[0]["times"]) == 3  # 小数组留 JSON
    # 周期原值原样传递（归一化单位）：成员缺失或非有限时为 null
    assert [o["period"] for o in orbits] == [2.5, None]
    # 重采样方程需要 mu：响应级原值原样传递
    assert line["data"]["system"]["mu"] == pytest.approx(1.215e-2)
    # 帧内容 = 成员状态数组，dtype 按请求方声明
    arr0, dtype0, _ = decode_frame(frames[0])
    assert dtype0 == "f32"
    np.testing.assert_allclose(arr0, np.arange(18, dtype=float).reshape(3, 6).astype(np.float32))


def test_orbit_family_requires_binary_dtype_for_sidecar_frames(tool_context):
    """sidecar 的含数组工具必须声明帧类型。"""
    chunks = handle_request(tool_context, {"tool": "design_orbit", "arguments": _ARGS})
    [line] = [json.loads(c) for c in chunks]
    assert line["status"] == "error"
    assert line["error"]["code"] == "INVALID_PARAMS"


def test_single_design_can_return_inline_json_without_binary_dtype():
    class _SingleProvider:
        @mcp_exposed(request_model=DesignOrbitRequest)
        def design_orbit(self, request: DesignOrbitRequest) -> SingleOrbitDesignResponse:
            return SingleOrbitDesignResponse(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="ok",
                members=[
                    OrbitDesignMember(
                        status=ConvergenceState.CONVERGED,
                        cause=FailureCause.NONE,
                        message="ok",
                        orbit_type="dro",
                    )
                ],
            )

    chunks = handle_request(
        _context(_SingleProvider()),
        {
            "tool": "design_orbit",
            "arguments": {"kind": "orbit_design", "orbit_type": "dro"},
        },
    )
    lines = [json.loads(chunk) for chunk in chunks]
    assert len(lines) == 2
    line = lines[-1]
    assert line["status"] == "ok"
    assert line["data"]["kind"] == "orbit_design"


def test_error_envelope_for_unknown_tool_and_bad_dtype(tool_context):
    # 未知工具与 TOOL_NOT_FOUND 统一编码（#601：两个传输层单一来源）
    for request, expected in (
        ({"tool": "no_such_tool", "arguments": {}}, "TOOL_NOT_FOUND"),
        (
            {"tool": "design_orbit", "arguments": _ARGS, "binary_dtype": "f16"},
            "INVALID_PARAMS",
        ),
        (
            {"tool": "design_orbit", "arguments": _ARGS, "binary_dtype": 0},
            "INVALID_PARAMS",
        ),
    ):
        chunks = handle_request(tool_context, request)
        assert len(chunks) == 1
        line = json.loads(chunks[0])
        assert line["status"] == "error"
        assert line["error"]["code"] == expected


def test_progress_line_then_response(tool_context):
    """进度行先于响应行：status=progress、meta 携带 job_id/percent/message。"""
    chunks = handle_request(
        tool_context,
        {
            "tool": "design_orbit",
            "arguments": _ARGS,
            "binary_dtype": "f32",
            "job_id": "job-1",
        },
    )
    progress = json.loads(chunks[0])
    assert progress["status"] == "progress"
    assert progress["data"] is None and progress["error"] is None
    assert progress["meta"]["job_id"] == "job-1"
    assert progress["meta"]["percent"] == 0.0
    assert isinstance(progress["meta"]["message"], str)


def test_run_loop_end_to_end(tool_context):
    """run_loop：短工具的请求行之后依次得到进度行、响应行与帧，坏 JSON 行得到错误信封
    但不中断。长任务（族生成等）自 #607 起走 worker 子进程线程，由取消的完整流程
    测试覆盖。本测试用短工具保持字节顺序确定性。
    """
    requests = (
        b'{"tool": "catalog_get", "arguments": {"record_id": "r1"}, '
        b'"binary_dtype": "f64"}\n'
        b"this is not json\n"
    )
    stdout = io.BytesIO()
    run_loop(tool_context, io.BytesIO(requests), stdout)
    lines = _lines_and_frames([stdout.getvalue()])
    assert lines[0][0]["status"] == "progress"
    assert lines[1][0]["status"] == "ok" and lines[1][0]["binary_frames"] == 2
    assert len(lines[1][1]) == 2
    assert lines[2][0]["status"] == "error" and lines[2][0]["error"]["code"] == "INVALID_PARAMS"


def test_run_loop_empty_input(tool_context):
    stdout = io.BytesIO()
    run_loop(tool_context, io.BytesIO(b""), stdout)
    assert stdout.getvalue() == b""


def test_cli_serve_stdio_registered(capsys):
    """`e2m2e serve-stdio --help` 可用。"""
    import pytest as _pytest

    from e2m2e.api.cli.main import build_parser, main

    args = build_parser().parse_args(["serve-stdio"])
    assert args.command == "serve-stdio"
    with _pytest.raises(SystemExit) as exc_info:
        main(["serve-stdio", "--help"])
    assert exc_info.value.code == 0
    assert "serve-stdio" in capsys.readouterr().out


def test_catalog_get_binary_roundtrip(tool_context):
    """记录数组段的 ndarray 出帧，JSON 行 null 占位，帧序=占位序。"""
    chunks = handle_request(
        tool_context,
        {"tool": "catalog_get", "arguments": {"record_id": "r1"}, "binary_dtype": "f32"},
    )
    (progress, _), (line, frames) = _lines_and_frames(chunks)
    assert progress["status"] == "progress"
    assert line["status"] == "ok"
    assert line["binary_frames"] == 2
    arrays = line["data"]["arrays"]
    assert arrays == {"cr3bp/members/0/states": None, "cr3bp/members/1/states": None}
    assert line["data"]["scalars"] == {"mu": 0.1}  # 非数组段留 JSON
    arr1, dtype, _ = decode_frame(frames[1])
    assert dtype == "f32"
    np.testing.assert_allclose(arr1, (np.arange(18.0).reshape(3, 6) + 10.0).astype(np.float32))


def test_catalog_get_requires_binary_dtype(tool_context):
    """未声明 binary_dtype 时结构化错误而非 PydanticSerializationError 崩溃。"""
    chunks = handle_request(tool_context, {"tool": "catalog_get", "arguments": {"record_id": "r1"}})
    [line] = [json.loads(c) for c in chunks]
    assert line["status"] == "error"
    assert line["error"]["code"] == "INVALID_PARAMS"


def test_run_loop_survives_envelope_serialization_failure(tool_context):
    """信封化异常不得使进程崩溃，返回 INTERNAL_ERROR 信封并继续循环。"""
    tool_context.providers[0]._broken_response = True
    try:
        requests = (
            b'{"tool": "catalog_get", "arguments": {"record_id": "r1"}, '
            b'"binary_dtype": "f32"}\n'
            b'{"tool": "catalog_query", "arguments": {}}\n'
        )
        stdout = io.BytesIO()
        run_loop(tool_context, io.BytesIO(requests), stdout)  # 不应抛异常
        lines = _lines_and_frames([stdout.getvalue()])
        # 坏请求得到 INTERNAL_ERROR 信封（进度行随失败丢弃），循环存活
        assert lines[0][0]["status"] == "error"
        assert lines[0][0]["error"]["code"] == "INTERNAL_ERROR"
        # 第二个请求正常处理：进度行 + ok 响应
        assert lines[1][0]["status"] == "progress"
        assert lines[2][0]["status"] == "ok"
    finally:
        tool_context.providers[0]._broken_response = False


def test_invoke_tool_serializes_ndarray_inline():
    """结果含 ndarray 时信封层降级内联为嵌套 list 而非 INTERNAL_ERROR
    （sidecar 大数组仍首选二进制帧，见帧映射）。
    """
    from e2m2e.api.models import CatalogRecordResponse
    from e2m2e.status import ConvergenceState, FailureCause

    record = CatalogRecordResponse(
        record_id="r",
        created_at="2026-01-01T00:00:00Z",
        source_tool="t",
        source_record_id=None,
        orbit_family=None,
        libration_point=1,
        jacobi=None,
        amplitude=None,
        has_cr3bp=True,
        has_ephemeris=False,
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message="",
        family_id=None,
        member_index=None,
        tags=[],
        note="",
        scalars={},
        request={},
        arrays={"cr3bp/states": np.zeros((3, 6))},
    )

    class _Method:
        request_model = None

        def __call__(self, **kw):
            return record

    env = envelope.invoke_tool(_Method(), {})
    assert env["status"] == "ok"
    assert env["data"]["arrays"]["cr3bp/states"] == [[0.0] * 6] * 3
    assert "Traceback" not in json.dumps(env)


def test_catalog_query_unchanged_by_binary_mapping(tool_context):
    """不进帧映射的工具走原信封化路径，无帧、无 binary_frames。"""
    chunks = handle_request(tool_context, {"tool": "catalog_query", "arguments": {}})
    lines = [json.loads(c) for c in chunks]
    assert len(lines) == 2  # 进度行 + 响应行，无帧
    assert lines[0]["status"] == "progress"
    assert lines[1]["status"] == "ok"
    assert "binary_frames" not in lines[1]
    assert lines[1]["data"]["message"] == "查询完成：0 条记录"


# ---------------------------------------------------------------------------
# 长任务 worker 路由与线级取消（#607）
#
# 假 worker 与 pid 探测见 tests/api/conftest.py（三个 api 测试共用一套模式）。
# ---------------------------------------------------------------------------


def test_long_tool_streams_progress_and_result(fake_worker, tool_context):
    """长任务经 worker：真实进度行（fraction）与结果行依次流出。"""
    stdin_r, stdin_w = os.pipe()
    stdout_r, stdout_w = os.pipe()
    worker = threading.Thread(
        target=run_loop,
        args=(tool_context, os.fdopen(stdin_r, "rb"), os.fdopen(stdout_w, "wb")),
        daemon=True,
    )
    worker.start()
    os.write(
        stdin_w,
        b'{"tool": "design_orbit", "arguments": {"kind": "orbit_family", "orbit_type": "halo", '
        b'"libration_point": 1}, "binary_dtype": "f32", "job_id": "j1"}\n',
    )
    import time as _time

    deadline = _time.monotonic() + 15
    collected = bytearray()
    collector = threading.Thread(
        target=lambda: [collected.extend(os.read(stdout_r, 4096)) for _ in iter(int, 1)],
        daemon=True,
    )
    collector.start()
    while _time.monotonic() < deadline and b'"mode"' not in bytes(collected):
        _time.sleep(0.05)
    os.close(stdin_w)
    worker.join(timeout=10)
    text = collected.decode("utf-8", errors="replace")
    assert '"status": "progress"' in text and "half" in text, "worker 进度应带真实 fraction 转发"
    assert '"status": "ok"' in text


def test_cancel_line_kills_worker_and_emits_cancelled(fake_worker, tool_context):
    """取消行使子进程被 kill 并回 cancelled 状态行。循环存活可继续服务。"""
    fake_worker.use("sleep")
    stdin_r, stdin_w = os.pipe()
    stdout_r, stdout_w = os.pipe()
    worker = threading.Thread(
        target=run_loop,
        args=(tool_context, os.fdopen(stdin_r, "rb"), os.fdopen(stdout_w, "wb")),
        daemon=True,
    )
    worker.start()
    os.write(
        stdin_w,
        b'{"tool": "design_orbit", "arguments": {"kind": "orbit_family", "orbit_type": "halo", '
        b'"libration_point": 1}, "binary_dtype": "f32", "job_id": "j1"}\n',
    )
    import time as _time

    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and not fake_worker.pidfile.exists():
        _time.sleep(0.05)
    pid = int(fake_worker.pidfile.read_text(encoding="ascii").strip())
    os.write(stdin_w, b'{"cancel": "j1"}\n')
    collected = bytearray()
    collector = threading.Thread(
        target=lambda: [collected.extend(os.read(stdout_r, 4096)) for _ in iter(int, 1)],
        daemon=True,
    )
    collector.start()
    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and b'"cancelled"' not in bytes(collected):
        _time.sleep(0.05)
    assert b'"cancelled"' in bytes(collected), "取消后必须回 cancelled 状态行"
    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and pid_alive(pid):
        _time.sleep(0.1)
    assert not pid_alive(pid), "取消后 worker 子进程应已被终止"
    # 循环存活：后续请求照常处理
    os.write(stdin_w, b'{"tool": "catalog_query", "arguments": {}}\n')
    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and b'"records"' not in bytes(collected):
        _time.sleep(0.05)
    os.close(stdin_w)
    assert b'"cancelled"' in bytes(collected)


def test_cancel_unknown_job_is_idempotent(fake_worker, tool_context):
    """对未知 job 的取消：幂等回 cancelled 行，不崩溃。"""
    stdin_r, stdin_w = os.pipe()
    stdout_r, stdout_w = os.pipe()
    worker = threading.Thread(
        target=run_loop,
        args=(tool_context, os.fdopen(stdin_r, "rb"), os.fdopen(stdout_w, "wb")),
        daemon=True,
    )
    worker.start()
    os.write(stdin_w, b'{"cancel": "no-such-job"}\n')
    import time as _time

    collected = bytearray()
    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and b'"cancelled"' not in bytes(collected):
        chunk = os.read(stdout_r, 4096)
        if chunk:
            collected.extend(chunk)
        else:
            _time.sleep(0.05)
    os.close(stdin_w)
    line = json.loads(bytes(collected).splitlines()[0])
    assert line["status"] == "cancelled"
    assert line["meta"]["job_id"] == "no-such-job"


def test_worker_frames_pass_through(fake_worker, tool_context):
    """worker 结果行声明的二进制帧原样传递（帧序 = 声明序）。"""
    fake_worker.use("frame")
    stdin_r, stdin_w = os.pipe()
    stdout_r, stdout_w = os.pipe()
    worker = threading.Thread(
        target=run_loop,
        args=(tool_context, os.fdopen(stdin_r, "rb"), os.fdopen(stdout_w, "wb")),
        daemon=True,
    )
    worker.start()
    os.write(
        stdin_w,
        b'{"tool": "design_orbit", "arguments": {"kind": "orbit_family", "orbit_type": "halo", '
        b'"libration_point": 1}, "binary_dtype": "f32", "job_id": "j2"}\n',
    )
    import time as _time

    collected = bytearray()
    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and len(bytes(collected)) < 120:
        chunk = os.read(stdout_r, 4096)
        if chunk:
            collected.extend(chunk)
        else:
            _time.sleep(0.05)
    os.close(stdin_w)
    worker.join(timeout=10)
    lines = _lines_and_frames([bytes(collected)])
    result_line, frames = next(line for line in lines if line[0].get("binary_frames"))
    assert result_line["status"] == "ok" and result_line["binary_frames"] == 1
    arr, dtype, _ = decode_frame(frames[0])
    assert dtype == "f32"
    np.testing.assert_allclose(arr, np.array([1.0, 2.0], dtype=np.float32))


def test_non_json_worker_line_is_skipped(fake_worker, tool_context):
    """worker 标准输出夹带非 JSON 文本行时跳过该行，结果照常转发（#890）。"""
    fake_worker.use("noisy")
    stdin_r, stdin_w = os.pipe()
    stdout_r, stdout_w = os.pipe()
    worker = threading.Thread(
        target=run_loop,
        args=(tool_context, os.fdopen(stdin_r, "rb"), os.fdopen(stdout_w, "wb")),
        daemon=True,
    )
    worker.start()
    os.write(
        stdin_w,
        b'{"tool": "design_orbit", "arguments": {"kind": "orbit_family", "orbit_type": "halo", '
        b'"libration_point": 1}, "binary_dtype": "f32", "job_id": "j1"}\n',
    )
    import time as _time

    collected = bytearray()
    collector = threading.Thread(
        target=lambda: [collected.extend(os.read(stdout_r, 4096)) for _ in iter(int, 1)],
        daemon=True,
    )
    collector.start()
    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and b'"mode"' not in bytes(collected):
        _time.sleep(0.05)
    os.close(stdin_w)
    worker.join(timeout=10)
    text = bytes(collected).decode("utf-8", errors="replace")
    assert '"mode": "noisy"' in text, "非 JSON 行之后的正常结果行必须被转发"
    assert "WORKER_CRASHED" not in text, "坏行不是 EOF，不得上报 worker 崩溃"


def test_stdin_eof_reaps_inflight_worker(fake_worker, tool_context):
    """标准输入结束后 run_loop 终止并等待在飞 worker，不遗留进程（#890）。"""
    fake_worker.use("sleep")
    stdin_r, stdin_w = os.pipe()
    stdout_r, stdout_w = os.pipe()
    worker = threading.Thread(
        target=run_loop,
        args=(tool_context, os.fdopen(stdin_r, "rb"), os.fdopen(stdout_w, "wb")),
        daemon=True,
    )
    worker.start()
    os.write(
        stdin_w,
        b'{"tool": "design_orbit", "arguments": {"kind": "orbit_family", "orbit_type": "halo", '
        b'"libration_point": 1}, "binary_dtype": "f32", "job_id": "j1"}\n',
    )
    import time as _time

    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and not fake_worker.pidfile.exists():
        _time.sleep(0.05)
    pid = int(fake_worker.pidfile.read_text(encoding="ascii").strip())
    os.close(stdin_w)
    worker.join(timeout=15)
    assert not worker.is_alive(), "标准输入结束后 run_loop 必须返回"
    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and pid_alive(pid):
        _time.sleep(0.1)
    assert not pid_alive(pid), "标准输入结束后在飞 worker 应被终止"


def test_completed_job_released_from_registry(fake_worker, tool_context, monkeypatch):
    """任务正常完成后登记表不持有 _Job，常驻 sidecar 不随任务数泄漏（#890）。"""
    import gc
    import time as _time
    import weakref

    from e2m2e.api import sidecar as sidecar_module

    refs: list = []
    base = sidecar_module._Job

    class _TrackedJob(base):
        def __init__(self) -> None:
            super().__init__()
            refs.append(weakref.ref(self))

    monkeypatch.setattr(sidecar_module, "_Job", _TrackedJob)
    stdin_r, stdin_w = os.pipe()
    stdout_r, stdout_w = os.pipe()
    worker = threading.Thread(
        target=run_loop,
        args=(tool_context, os.fdopen(stdin_r, "rb"), os.fdopen(stdout_w, "wb")),
        daemon=True,
    )
    worker.start()
    os.write(
        stdin_w,
        b'{"tool": "design_orbit", "arguments": {"kind": "orbit_family", "orbit_type": "halo", '
        b'"libration_point": 1}, "binary_dtype": "f32", "job_id": "j1"}\n',
    )
    collected = bytearray()
    collector = threading.Thread(
        target=lambda: [collected.extend(os.read(stdout_r, 4096)) for _ in iter(int, 1)],
        daemon=True,
    )
    collector.start()
    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and b'"mode"' not in bytes(collected):
        _time.sleep(0.05)
    deadline = _time.monotonic() + 10
    released = False
    while _time.monotonic() < deadline:
        gc.collect()
        if refs and all(ref() is None for ref in refs):
            released = True
            break
        _time.sleep(0.05)
    os.close(stdin_w)
    worker.join(timeout=10)
    assert refs, "run_loop 应构造 _Job"
    assert released, "正常完成的任务仍留在登记表里"


def test_worker_crash_still_reports_error(fake_worker, tool_context):
    """worker 异常退出（EOF 且无结果行）仍译为 WORKER_CRASHED（#890 回归）。"""
    fake_worker.use("crash")
    stdin_r, stdin_w = os.pipe()
    stdout_r, stdout_w = os.pipe()
    worker = threading.Thread(
        target=run_loop,
        args=(tool_context, os.fdopen(stdin_r, "rb"), os.fdopen(stdout_w, "wb")),
        daemon=True,
    )
    worker.start()
    os.write(
        stdin_w,
        b'{"tool": "design_orbit", "arguments": {"kind": "orbit_family", "orbit_type": "halo", '
        b'"libration_point": 1}, "binary_dtype": "f32", "job_id": "j1"}\n',
    )
    import time as _time

    collected = bytearray()
    collector = threading.Thread(
        target=lambda: [collected.extend(os.read(stdout_r, 4096)) for _ in iter(int, 1)],
        daemon=True,
    )
    collector.start()
    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and b"WORKER_CRASHED" not in bytes(collected):
        _time.sleep(0.05)
    os.close(stdin_w)
    worker.join(timeout=10)
    env = next(
        line
        for line in _lines_and_frames([bytes(collected)])
        if line[0].get("error") and line[0]["error"].get("code") == "WORKER_CRASHED"
    )
    assert "exit=3" in env[0]["error"]["message"]


def test_stdin_eof_reaps_job_without_id(fake_worker, tool_context):
    """无 job_id 的长任务不在取消索引里，标准输入结束仍须回收（#890）。"""
    fake_worker.use("sleep")
    stdin_r, stdin_w = os.pipe()
    stdout_r, stdout_w = os.pipe()
    worker = threading.Thread(
        target=run_loop,
        args=(tool_context, os.fdopen(stdin_r, "rb"), os.fdopen(stdout_w, "wb")),
        daemon=True,
    )
    worker.start()
    os.write(
        stdin_w,
        b'{"tool": "design_orbit", "arguments": {"kind": "orbit_family", "orbit_type": "halo", '
        b'"libration_point": 1}, "binary_dtype": "f32"}\n',
    )
    import time as _time

    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and not fake_worker.pidfile.exists():
        _time.sleep(0.05)
    pid = int(fake_worker.pidfile.read_text(encoding="ascii").strip())
    os.close(stdin_w)
    worker.join(timeout=15)
    assert not worker.is_alive(), "标准输入结束后 run_loop 必须返回"
    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and pid_alive(pid):
        _time.sleep(0.1)
    assert not pid_alive(pid), "无 job_id 的在飞 worker 同样应被终止"


def test_stdin_eof_reaps_overwritten_jobs(fake_worker, tool_context, monkeypatch, tmp_path):
    """同名 job_id 在飞覆盖后，两个 worker 都要随标准输入结束被终止（#890）。"""
    fake_worker.use("sleep")
    second_pidfile = tmp_path / "second-worker.pid"
    stdin_r, stdin_w = os.pipe()
    stdout_r, stdout_w = os.pipe()
    worker = threading.Thread(
        target=run_loop,
        args=(tool_context, os.fdopen(stdin_r, "rb"), os.fdopen(stdout_w, "wb")),
        daemon=True,
    )
    worker.start()
    request = (
        b'{"tool": "design_orbit", "arguments": {"kind": "orbit_family", "orbit_type": "halo", '
        b'"libration_point": 1}, "binary_dtype": "f32", "job_id": "j1"}\n'
    )
    os.write(stdin_w, request)
    import time as _time

    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and not fake_worker.pidfile.exists():
        _time.sleep(0.05)
    first_pid = int(fake_worker.pidfile.read_text(encoding="ascii").strip())
    monkeypatch.setenv("FAKE_WORKER_PIDFILE", str(second_pidfile))
    os.write(stdin_w, request)
    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and not second_pidfile.exists():
        _time.sleep(0.05)
    second_pid = int(second_pidfile.read_text(encoding="ascii").strip())
    os.close(stdin_w)
    worker.join(timeout=15)
    assert not worker.is_alive(), "标准输入结束后 run_loop 必须返回"
    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and (pid_alive(first_pid) or pid_alive(second_pid)):
        _time.sleep(0.1)
    assert not pid_alive(first_pid), "被同名覆盖的在飞 worker 应被终止"
    assert not pid_alive(second_pid), "登记表里的在飞 worker 应被终止"


def test_stdout_failure_still_reaps_inflight_worker(fake_worker, tool_context):
    """输出通道断开时 run_loop 异常退出，收尾仍须回收在飞 worker（#890）。"""
    fake_worker.use("quiet")
    stdin_r, stdin_w = os.pipe()
    stdout_r, stdout_w = os.pipe()
    errors: list[BaseException] = []

    def drive() -> None:
        try:
            run_loop(tool_context, os.fdopen(stdin_r, "rb"), os.fdopen(stdout_w, "wb"))
        except BaseException as exc:  # noqa: BLE001 - 断言异常类型与收尾
            errors.append(exc)

    worker = threading.Thread(target=drive, daemon=True)
    worker.start()
    os.write(
        stdin_w,
        b'{"tool": "design_orbit", "arguments": {"kind": "orbit_family", "orbit_type": "halo", '
        b'"libration_point": 1}, "binary_dtype": "f32", "job_id": "j1"}\n',
    )
    import time as _time

    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and not fake_worker.pidfile.exists():
        _time.sleep(0.05)
    pid = int(fake_worker.pidfile.read_text(encoding="ascii").strip())
    os.close(stdout_r)
    os.write(stdin_w, b"not json\n")
    worker.join(timeout=15)
    os.close(stdin_w)
    assert not worker.is_alive(), "输出通道断开后 run_loop 应退出"
    assert errors and isinstance(errors[0], OSError), "输出通道断开的异常应向外传播"
    deadline = _time.monotonic() + 15
    while _time.monotonic() < deadline and pid_alive(pid):
        _time.sleep(0.1)
    assert not pid_alive(pid), "异常退出时在飞 worker 同样应被终止"
