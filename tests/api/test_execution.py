"""执行核心测试（#601）：单一入口的信封/帧/配置语义。

只走接口外部行为：给核心一个工具集合和一份参数，断言信封与帧内容。
本文件不依赖 ``[mcp]`` extra，因为执行核心是 sidecar 与 worker 的共同依赖。
"""

from __future__ import annotations

import json

import numpy as np
import pytest

from e2m2e.api import Catalog, execution, orbit_propagation
from e2m2e.api.config import Config
from e2m2e.api.frames import decode_frame
from e2m2e.api.models import (
    CatalogGetRequest,
    CatalogQueryRequest,
    CatalogQueryResponse,
    CatalogRecordResponse,
    DesignOrbitRequest,
    OrbitDesignMember,
    OrbitFamilyDesignResponse,
)
from e2m2e.api.tooling import mcp_exposed
from e2m2e.api.toolset import ToolContext, build_tool_context
from e2m2e.data.types.orbit import Orbit
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.interface

_ARGS = {
    "kind": "orbit_family",
    "orbit_type": "halo",
    "libration_point": 1,
}  # 能过族任务校验的最小参数


class _System:
    """鸭子类型 system：仅供二进制帧约定读取 mu。"""

    mu = 1.215e-2


def _orbit(seed: float, n: int = 3, period: float | None = None) -> Orbit:
    states = np.arange(n * 6, dtype=float).reshape(n, 6) + seed
    orbit = Orbit(states=states, times=np.linspace(0.0, 1.0, n))
    orbit.period = period
    return orbit


@pytest.fixture
def tool_context(tmp_path, monkeypatch) -> ToolContext:
    monkeypatch.setenv("E2M2E_CATALOG_DIR", str(tmp_path / "catalog"))

    class _StubProvider:
        @mcp_exposed(request_model=DesignOrbitRequest)
        def design_orbit(self, request: DesignOrbitRequest) -> OrbitFamilyDesignResponse:
            states = [] if getattr(self, "_empty_states", False) else _orbit(0.0).states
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
                            "states": states,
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
                            "states": (
                                states
                                if getattr(self, "_empty_states", False)
                                else _orbit(10.0).states
                            ),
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
                members=[{"index": 0}, {"index": 1}],
                arrays={
                    "cr3bp/members/0/states": np.arange(18.0).reshape(3, 6),
                    "cr3bp/members/1/states": np.arange(18.0).reshape(3, 6) + 10.0,
                },
            )

    config = Config()
    provider = _StubProvider()
    return ToolContext(
        config=config,
        catalog=Catalog(config),
        providers=(provider, orbit_propagation),
    )


def test_unknown_tool_yields_tool_not_found(tool_context):
    """未知工具（含 placeholder）统一 TOOL_NOT_FOUND（#601 单一编码）。"""
    env, frames = execution.execute_tool(tool_context, "no_such_tool", {})
    assert env["status"] == "error"
    assert env["error"]["code"] == "TOOL_NOT_FOUND"
    assert frames == []


def test_preflight_unknown_tool_and_bad_dtype(tool_context):
    assert execution.preflight(tool_context, "no_such_tool") is not None
    assert execution.preflight(tool_context, "catalog_query", "f16") is not None
    assert execution.preflight(tool_context, "catalog_query", "f32") is None
    assert execution.preflight(tool_context, "catalog_query", None) is None


def test_binary_tool_frames_and_placeholder(tool_context):
    """声明 dtype 且工具在帧清单内：数组出帧，信封字段 None 占位。"""
    env, frames = execution.execute_tool(tool_context, "design_orbit", _ARGS, binary_dtype="f32")
    assert env["status"] == "ok"
    assert len(frames) == 2
    # binary_frames 计数是 sidecar 协议字段，核心不掺入
    assert "binary_frames" not in env
    orbits = [member["orbit"] for member in env["data"]["members"]]
    assert [orbit["states"] for orbit in orbits] == [None, None]
    assert [orbit["period"] for orbit in orbits] == [2.5, None]
    assert env["data"]["system"]["mu"] == pytest.approx(1.215e-2)
    arr0, dtype, _ = decode_frame(frames[0])
    assert dtype == "f32"
    np.testing.assert_allclose(arr0, np.arange(18, dtype=float).reshape(3, 6).astype(np.float32))


def test_binary_payload_skips_empty_state_arrays(tool_context):
    tool_context.providers[0]._empty_states = True
    env, frames = execution.execute_tool(tool_context, "design_orbit", _ARGS, binary_dtype="f32")

    assert env["status"] == "ok"
    first_states = env["data"]["members"][0]["orbit"]["states"]
    assert first_states == []
    assert all(member["orbit"]["states"] == [] for member in env["data"]["members"])


def test_dtype_on_non_frame_tool_is_ignored(tool_context):
    """dtype 声明对不在帧清单的工具无影响：照常内联信封，无帧。"""
    env, frames = execution.execute_tool(tool_context, "catalog_query", {}, binary_dtype="f32")
    assert env["status"] == "ok"
    assert frames == []
    assert env["data"]["message"] == "查询完成：0 条记录"


def test_invalid_params_yields_error_envelope(tool_context):
    env, frames = execution.execute_tool(
        tool_context, "design_orbit", {**_ARGS, "libration_point": 99}
    )
    assert env["status"] == "error"
    assert env["error"]["code"] == "INVALID_PARAMS"
    assert frames == []


def test_orbit_propagation_failure_details_carry_cause(tool_context, monkeypatch):
    """#677 的检验（真实调用链）：orbit_propagation 传播失败的 cause 进信封 details。
    #892 后 details 同时携带异常类型名。"""
    from e2m2e.exceptions import PropagationFailure

    diagnostic = (
        "propagation truncated: got 1 of 5 time points (t_span=(0.000, 3600.000)); "
        "cause: SPICE ephemeris query failed (insufficient kernel coverage or missing data)"
    )

    def boom(**kwargs):
        raise PropagationFailure(diagnostic)

    monkeypatch.setattr("e2m2e.algorithm.propagation.propagate_orbit", boom)
    env, frames = execution.execute_tool(
        tool_context,
        "orbit_propagation",
        {
            "initial_state": [7000.0, 0.0, 0.0, 0.0, 7.5, 0.0],
            "epoch": "2025-06-21T11:00:00",
            "duration": 3600.0,
        },
    )
    assert env["status"] == "error"
    assert env["error"]["code"] == "PROPAGATION_FAILED"
    assert env["error"]["details"] == {
        "status": "failed",
        "cause": "unknown",
        "diagnostic": diagnostic,
        "exception": "PropagationFailure",
    }
    json.dumps(env)  # details 全为枚举取值，信封必须可直接 JSON 序列化
    assert frames == []


def test_progress_callback_forwarded_only_when_accepted(tool_context):
    """回调按方法签名过滤：未声明 progress_callback 形参的工具不注入。"""
    seen: list[float] = []

    env, _ = execution.execute_tool(
        tool_context,
        "catalog_query",
        {},
        progress_callback=lambda fraction, message=None: seen.append(fraction),
    )
    assert env["status"] == "ok"
    assert seen == [], "未声明形参的工具不得收到回调"


def test_progress_callback_reaches_accepting_method(tmp_path, monkeypatch):
    """声明了 progress_callback 形参的任务函数确实收到核心注入的回调。

    族生成的回调是 ``design_orbit`` 阶段级使用，起止两端上报，不向算法层
    原样传递，因此直接观测回调被触发（先例：tests/api/test_design_orbit_progress.py）。
    """
    import e2m2e.algorithm.catalog_sweep as family_sweep
    from e2m2e.algorithm.results import FamilyGenerationResult

    class _FakeFamily:
        family_type = "dro"
        system = None
        metadata: dict = {}

        def __init__(self) -> None:
            self.orbits: list = []

        def __iter__(self):
            return iter(self.orbits)

        def __len__(self) -> int:
            return len(self.orbits)

    def fake_family(*args, **kwargs):
        return FamilyGenerationResult(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="ok",
            family=_FakeFamily(),
            requested_members=0,
            generated_members=0,
        )

    monkeypatch.setitem(family_sweep._ENTRIES, "dro", fake_family)
    seen: list[float] = []
    tool_context = build_tool_context(Config(catalog_dir=str(tmp_path / "catalog")))
    env, _ = execution.execute_tool(
        tool_context,
        "design_orbit",
        {"kind": "orbit_family", "orbit_type": "dro", "n_orbits": 2},
        progress_callback=lambda fraction, message=None: seen.append(fraction),
    )
    assert env["status"] == "ok"
    assert seen == [0.0, 1.0], "声明的工具应收到核心注入的回调并触发它"


def test_config_payload_roundtrip():
    """Config 载荷往返保真（#601 跨进程约定）。"""
    config = Config(catalog_dir="somewhere", catalog_enabled=False)
    restored = Config.from_payload(config.to_payload())
    assert restored == config


def test_config_payload_rejects_unknown_field():
    """未知字段抛 ValueError：跨进程配置不静默降级（#601）。"""
    with pytest.raises(ValueError, match="bogus"):
        Config.from_payload({"bogus_field": 1})
    with pytest.raises(ValueError, match="必须是对象"):
        Config.from_payload([1, 2])


def test_config_fields_limited_to_runtime_environment():
    """Config 只承载运行环境字段：容差与日志级别不进 Config（#898）。"""
    with pytest.raises(TypeError):
        Config(rtol=1e-3, atol=1e-3, log_level="DEBUG")
    assert set(Config().to_payload()) == {"kernel_dir", "catalog_dir", "catalog_enabled"}


def test_config_payload_rejects_missing_field():
    """缺字段的载荷被拒绝：跨进程配置不由 worker 环境补值（#898）。"""
    with pytest.raises(ValueError, match="catalog_enabled"):
        Config.from_payload({"kernel_dir": "kernels", "catalog_dir": None})


def test_config_payload_rejects_wrong_field_types():
    """字段类型错误抛 ValueError：字符串真值不得静默改变开关语义（#898）。"""
    complete = {"kernel_dir": "kernels", "catalog_dir": None, "catalog_enabled": True}
    with pytest.raises(ValueError, match=r"catalog_enabled.*str"):
        Config.from_payload({**complete, "catalog_enabled": "false"})
    with pytest.raises(ValueError, match="catalog_enabled"):
        Config.from_payload({**complete, "catalog_enabled": 1})
    with pytest.raises(ValueError, match="kernel_dir"):
        Config.from_payload({**complete, "kernel_dir": 5})
    with pytest.raises(ValueError, match="catalog_dir"):
        Config.from_payload({**complete, "catalog_dir": 3})


def test_worker_request_payload_carries_config():
    """worker 请求载荷形状：tool/arguments/config 三键（#601）。"""
    config = Config(catalog_dir="d")
    payload = execution.worker_request_payload("catalog_query", {"a": 1}, config)
    assert set(payload) == {"tool", "arguments", "config"}
    assert payload["tool"] == "catalog_query"
    assert payload["arguments"] == {"a": 1}
    assert Config.from_payload(payload["config"]) == config
    json.dumps(payload)  # 载荷必须可 JSON 行传输
