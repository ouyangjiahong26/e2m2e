r"""CLI 工具子命令测试（#602）：与 MCP 工具面对称。

从 main(argv) 入口进，断言 stdout 的信封与退出码，不断言 argparse 内部
结构。派生一致性对照 \`tool_inventory\`（先例：test_registered_tools_
match_inventory）。长任务走 worker 子进程（复用 #588 fake worker 模式）。
"""

from __future__ import annotations

import json

import pytest

pytestmark = pytest.mark.interface

from api.conftest import pid_alive  # noqa: E402
from e2m2e.api.cli import main as cli_main  # noqa: E402
from e2m2e.api.cli.main import main, tool_subcommands  # noqa: E402
from e2m2e.api.config import Config  # noqa: E402
from e2m2e.api.facade import Facade, tool_inventory  # noqa: E402


@pytest.fixture
def facade() -> Facade:
    # tests/api/conftest.py 已把 E2M2E_CATALOG_DIR 重定向到独立临时目录
    return Facade(Config())


# ---------------------------------------------------------------------------
# 派生一致性（单一来源，不漂移）
# ---------------------------------------------------------------------------


def test_tool_subcommands_match_inventory(facade):
    """子命令集合 = tool_inventory 中 implemented 的连字符命名（单一来源）。"""
    expected = {
        i.name.replace("_", "-") for i in tool_inventory(facade) if i.status == "implemented"
    }
    assert set(tool_subcommands(facade)) == expected


def test_top_help_lists_tools_and_deployments(capsys):
    """`e2m2e --help` 同时列出工具子命令与两个部署入口。"""
    with pytest.raises(SystemExit) as exc_info:
        main(["--help"])
    assert exc_info.value.code == 0
    out = capsys.readouterr().out
    assert "catalog-query" in out
    assert "design-orbit" in out
    assert "mcp-serve" in out
    assert "serve-stdio" in out


def _option_help_block(out: str, option: str) -> str:
    """取某个选项的帮助块，跨过 argparse 按列宽折出的续行。"""
    lines = out.splitlines()
    start = next(
        (i for i, line in enumerate(lines) if line.startswith(f"  {option} ")),
        None,
    )
    assert start is not None, f"帮助输出里没有选项 {option}"
    block = [lines[start]]
    for line in lines[start + 1 :]:
        if line.startswith("  --"):
            break
        block.append(line)
    return "\n".join(block)


def test_tool_help_shows_options(capsys):
    """`design-orbit` 接受三种任务共用的判别式 JSON 对象。"""
    with pytest.raises(SystemExit) as exc_info:
        main(["design-orbit", "--help"])
    assert exc_info.value.code == 0
    out = capsys.readouterr().out
    assert "--request-json" in out
    assert "带 kind 字段的任务请求对象" in out
    assert "JSON" in out


def test_design_orbit_cli_validates_json_without_starting_a_worker(monkeypatch, capsys):
    def fail_worker(*args, **kwargs):
        raise AssertionError("单轨与非法请求不应进入 worker")

    monkeypatch.setattr(cli_main, "_run_via_worker", fail_worker)
    rc = main(["design-orbit", "--request-json", "[]"])

    assert rc == 1
    env = json.loads(capsys.readouterr().out)
    assert env["error"]["code"] == "INVALID_PARAMS"


@pytest.mark.parametrize("kind", ["orbit_family", "orbit_sweep"])
def test_design_orbit_cli_routes_batch_tasks_to_worker(fake_worker, kind, capsys):
    fake_worker.use("ok")
    request = {"kind": kind, "orbit_type": "dro"}
    if kind == "orbit_sweep":
        request = {
            "kind": kind,
            "family_requests": [{"orbit_type": "dro", "n_orbits": 1}],
        }

    rc = main(["design-orbit", "--request-json", json.dumps(request)])

    captured = capsys.readouterr()
    assert rc == 0
    assert json.loads(captured.out)["data"]["mode"] == "ok"
    assert "half" in captured.err


# ---------------------------------------------------------------------------
# 可选标量与闭值字段的命令行形态（#889）
# ---------------------------------------------------------------------------


def test_tool_help_shows_closed_value_choices(capsys):
    """可选枚举与 Literal 字段的 --help 显示 choices（#889）。"""
    with pytest.raises(SystemExit) as exc_info:
        main(["catalog-query", "--help"])
    assert exc_info.value.code == 0
    out = capsys.readouterr().out
    assert "--status {iterating,converged,diverged" in out
    with pytest.raises(SystemExit) as exc_info:
        main(["low-thrust-preliminary", "--help"])
    assert exc_info.value.code == 0
    out = capsys.readouterr().out
    assert "--backend {conic,ephemeris}" in out


# ---------------------------------------------------------------------------
# 全流程：便宜工具真调用（ADR 0037 决策 2 的最小真实调用）
# ---------------------------------------------------------------------------


def test_catalog_query_end_to_end(capsys):
    """`e2m2e catalog-query` 对空库：退出码 0，stdout 是 ok 信封。"""
    rc = main(["catalog-query"])
    assert rc == 0
    env = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert env["status"] == "ok"
    assert env["data"]["records"] == []


def test_catalog_get_error_exit_code(capsys):
    """查询不存在的记录：退出码 1，stdout 是结构化错误信封。"""
    rc = main(["catalog-get", "--record-id", "no-such-record"])
    assert rc == 1
    env = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert env["status"] == "error"
    assert env["error"]["code"] == "RECORD_NOT_FOUND"


def test_invalid_params_exit_code(capsys):
    """非法参数值：执行层校验不过，信封为 INVALID_PARAMS，退出码 1。"""
    rc = main(["catalog-query", "--libration-point", "99"])
    assert rc == 1
    env = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert env["error"]["code"] == "INVALID_PARAMS"


def test_optional_str_option_accepts_bare_value(capsys):
    """`catalog-query --orbit-family dro`：可选 str 接收裸值，不再要求 JSON 引号（#889）。"""
    rc = main(["catalog-query", "--orbit-family", "dro"])
    assert rc == 0
    env = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert env["status"] == "ok"
    assert env["data"]["records"] == []


def test_optional_bool_option_has_flag_forms(capsys):
    """`--has-cr3bp` 与 `--no-has-cr3bp`：可选 bool 恢复标志形式（#889）。"""
    for argv in (["catalog-query", "--has-cr3bp"], ["catalog-query", "--no-has-cr3bp"]):
        rc = main(argv)
        assert rc == 0
        env = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
        assert env["status"] == "ok"


def test_optional_enum_option_validates_choices(capsys):
    """`--status converged` 按枚举成员校验：成员值通过，闭值外退出码 2（#889）。"""
    rc = main(["catalog-query", "--status", "converged"])
    assert rc == 0
    env = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert env["status"] == "ok"
    with pytest.raises(SystemExit) as exc_info:
        main(["catalog-query", "--status", "bogus"])
    assert exc_info.value.code == 2


def test_unknown_command_exits_2():
    with pytest.raises(SystemExit) as exc_info:
        main(["no-such-command"])
    assert exc_info.value.code == 2


# ---------------------------------------------------------------------------
# 长任务：worker 子进程路由（fake worker 与 pid 探测见 tests/api/conftest.py）
# ---------------------------------------------------------------------------


def test_long_tool_routes_via_worker(fake_worker, facade, capsys):
    """长任务工具改跑 worker 子进程：进度进 stderr，信封进 stdout，退出码 0。"""
    fake_worker.use("ok")
    rc = main(
        [
            "transfer-design",
            "--transfer-type",
            "hohmann",
            "--tli-epoch",
            "2460800.5",
            "--target-orbit-radius-km",
            "384405.0",
        ]
    )
    captured = capsys.readouterr()
    assert rc == 0
    env = json.loads(captured.out.strip().splitlines()[-1])
    assert env["status"] == "ok"
    assert env["data"]["mode"] == "ok"
    assert "half" in captured.err, "worker 进度行应转发到 stderr"


def test_mission_architecture_routes_via_worker(fake_worker, facade, capsys):
    """#723：mission_architecture_search 属长任务，CLI 经 worker 子进程执行。"""
    fake_worker.use("ok")
    rc = main(
        [
            "mission-architecture-search",
            "--body-sequence",
            '["EARTH", "VENUS"]',
            "--launch-window",
            "[2461041.5, 2461049.5]",
            "--leg-tof-ranges",
            "[[100.0, 110.0]]",
        ]
    )
    captured = capsys.readouterr()
    assert rc == 0
    env = json.loads(captured.out.strip().splitlines()[-1])
    assert env["status"] == "ok"
    assert env["data"]["mode"] == "ok"
    assert "half" in captured.err, "worker 进度行应转发到 stderr"


def test_low_thrust_preliminary_routes_via_worker(fake_worker, facade, capsys):
    """#725：low_thrust_preliminary 属长任务，CLI 经 worker 子进程执行。"""
    fake_worker.use("ok")
    rc = main(
        [
            "low-thrust-preliminary",
            "--backend",
            "conic",
            "--guess",
            "edelbaum",
            "--departure-state",
            "[149597870.7, 0.0, 0.0, 0.0, 29.7847, 0.0]",
            "--nodes",
            '[{"kind": "rendezvous", "state": [-224396806.05, 0.0, 0.0, 0.0, -24.3193, 0.0]}]',
            "--leg-tofs-s",
            "[22064000.0]",
            "--mu-km3-s2",
            "1.32712440018e11",
            "--initial-mass-kg",
            "1000.0",
            "--propulsion",
            '{"isp_s": 3000.0, "t_max_n": 5.0}',
        ]
    )
    captured = capsys.readouterr()
    assert rc == 0
    env = json.loads(captured.out.strip().splitlines()[-1])
    assert env["status"] == "ok"
    assert env["data"]["mode"] == "ok"
    assert "half" in captured.err, "worker 进度行应转发到 stderr"


def test_worker_crash_yields_error_exit(fake_worker, capsys):
    fake_worker.use("crash")
    rc = main(["transfer-design", "--transfer-type", "hohmann", "--tli-epoch", "2460800.5"])
    assert rc == 1
    env = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert env["error"]["code"] == "WORKER_CRASHED"


def test_interrupt_kills_worker(fake_worker, facade, tmp_path):
    """Ctrl-C（KeyboardInterrupt）传播：worker 子进程被 kill，不残留。"""
    fake_worker.use("sleep")
    with open(tmp_path / "raise.pid", "w") as f:
        f.write("")  # 占位：pidfile 由 fake worker 写

    def raising_progress(fraction, message=None):
        raise KeyboardInterrupt

    with pytest.raises(KeyboardInterrupt):
        cli_main._run_via_worker(facade, "transfer_design", {}, progress_callback=raising_progress)
    pid = int(fake_worker.pidfile.read_text(encoding="ascii").strip())
    import time

    deadline = time.monotonic() + 15
    while time.monotonic() < deadline and pid_alive(pid):
        time.sleep(0.1)
    assert not pid_alive(pid), "KeyboardInterrupt 后 worker 子进程应已被终止"
