"""bot 评审门禁脚本的自测（``scripts/check_bot_approval.py``）。

守护门禁的纯函数判定：流水线 SHA、MR head、分支、草稿状态、bot 审批与最新结论
评论逐项核对，任一不符都要拒绝。结论评论按创建时间绑定 head，审批记录本身
不随 push 更新。``scripts/`` 不是包，用 ``importlib`` 按文件路径加载。
"""

from __future__ import annotations

import importlib.util
import pathlib

import pytest

pytestmark = pytest.mark.aux

_REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
_SCRIPT = _REPO_ROOT / "scripts" / "check_bot_approval.py"


def _load_gate():
    spec = importlib.util.spec_from_file_location("check_bot_approval", _SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_GATE = _load_gate()
BOT = "cislunarspace-bot"
HEAD = "a" * 40
COMMIT_TIME = "2026-12-07T16:00:00+08:00"
APPROVED_TIME = "2026-12-07T16:10:00+08:00"


def _mr(**overrides):
    data = {
        "state": "opened",
        "draft": False,
        "sha": HEAD,
        "source_branch": "feature/x",
        "diff_refs": {"head_sha": HEAD},
    }
    data.update(overrides)
    return data


def _approvals(login: str = BOT):
    return {"approved_by": [{"user": {"username": login}}]}


def _notes(
    summary: str = "可以合并。",
    created_at: str = APPROVED_TIME,
    login: str = BOT,
):
    return [
        {
            "author": {"username": login},
            "body": f"## 结论\n\n{summary}",
            "created_at": created_at,
        }
    ]


def _commit(committed_date: str = COMMIT_TIME):
    return {"id": HEAD, "committed_date": committed_date}


def _check(**overrides):
    kwargs = {
        "commit_sha": HEAD,
        "branch": "feature/x",
        "mr_iid": "9",
        "head_sha": HEAD,
        "mr": _mr(),
        "approvals": _approvals(),
        "notes": _notes(),
        "head_commit": _commit(),
        "bot": BOT,
    }
    kwargs.update(overrides)
    return _GATE.evaluate(**kwargs)


def test_current_head_approved_passes():
    _check()


def test_pipeline_sha_must_match_dispatched_head():
    with pytest.raises(_GATE.GateError, match="流水线 SHA"):
        _check(commit_sha="b" * 40)


def test_moved_mr_head_is_rejected():
    with pytest.raises(_GATE.GateError, match="MR head"):
        _check(mr=_mr(sha="b" * 40))


def test_missing_bot_approval_is_rejected():
    with pytest.raises(_GATE.GateError, match="没有 cislunarspace-bot 的批准"):
        _check(approvals={"approved_by": []})


def test_other_bot_approval_does_not_count():
    with pytest.raises(_GATE.GateError, match="没有 cislunarspace-bot 的批准"):
        _check(approvals=_approvals(login="someone-else"))


def test_blocking_conclusion_is_rejected():
    with pytest.raises(_GATE.GateError, match="不是可合并"):
        _check(notes=_notes(summary="改掉 1 条应改后可合并。"))


def test_missing_conclusion_is_rejected():
    with pytest.raises(_GATE.GateError, match="没有找到 cislunarspace-bot 的结论评论"):
        _check(notes=[])


def test_other_bot_conclusion_does_not_count():
    with pytest.raises(_GATE.GateError, match="没有找到 cislunarspace-bot 的结论评论"):
        _check(notes=_notes(login="someone-else"))


def test_newer_blocking_conclusion_wins_regardless_of_order():
    notes = [
        {
            "author": {"username": BOT},
            "body": "## 结论\n\n可以合并。",
            "created_at": "2026-12-07T16:10:00+08:00",
        },
        {
            "author": {"username": BOT},
            "body": "## 结论\n\n改掉 1 条应改后可合并。",
            "created_at": "2026-12-07T16:20:00+08:00",
        },
    ]
    with pytest.raises(_GATE.GateError, match="不是可合并"):
        _check(notes=notes)


def test_newer_mergeable_conclusion_wins_regardless_of_order():
    notes = [
        {
            "author": {"username": BOT},
            "body": "## 结论\n\n改掉 1 条应改后可合并。",
            "created_at": "2026-12-07T16:10:00+08:00",
        },
        {
            "author": {"username": BOT},
            "body": "## 结论\n\n可以合并。",
            "created_at": "2026-12-07T16:20:00+08:00",
        },
    ]
    _check(notes=notes)


def test_conclusion_before_head_commit_is_rejected():
    with pytest.raises(_GATE.GateError, match="不晚于 head 提交时间"):
        _check(notes=_notes(created_at="2026-12-07T15:00:00+08:00"))


def test_draft_mr_is_rejected():
    with pytest.raises(_GATE.GateError, match="草稿"):
        _check(mr=_mr(draft=True))


def test_closed_mr_is_rejected():
    with pytest.raises(_GATE.GateError, match="不是打开状态"):
        _check(mr=_mr(state="merged"))


def test_branch_must_match_mr_source():
    with pytest.raises(_GATE.GateError, match="源分支"):
        _check(branch="other-branch")


def test_invalid_head_sha_is_rejected():
    with pytest.raises(_GATE.GateError, match="40 位"):
        _check(head_sha="not-a-sha")
