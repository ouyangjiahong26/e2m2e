"""合并请求 CI 的评审门禁。

GitLab 没有评审通过事件，门禁流水线由 bot 在批准 MR 后创建。流水线启动后，本脚本
在 ``.pre`` 阶段重新核对：流水线 SHA 就是 MR head，MR 仍打开且非草稿，分支与源分支
一致，bot 在审批人名单，并且 bot 的最新结论评论为可合并且晚于 head 提交时间。
任一条件不满足即失败，后续作业不会开始。

环境变量：``CI_API_V4_URL``、``CI_PROJECT_ID``、``CI_COMMIT_SHA``、
``CI_COMMIT_REF_NAME``、``MR_IID``、``HEAD_SHA``，以及 ``BOT_GATE_TOKEN``
（``read_api`` 令牌）或 ``CI_JOB_TOKEN``。批准人固定为
``cislunarspace-bot``，不从流水线变量读取。head 绑定取 bot 的最新结论评论：
``/merge_requests/:iid/notes`` 的 ``created_at`` 由服务端写入，审批记录不随
push 更新，不能用来绑定 head。

``evaluate`` 是纯函数，供 ``tests/_meta/test_check_bot_approval.py`` 直接调用。
"""

from __future__ import annotations

import json
import os
import re
import sys
from datetime import datetime, timezone
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen

DEFAULT_BOT_LOGIN = "cislunarspace-bot"
_SHA = re.compile(r"^[0-9a-f]{40}$")


class GateError(RuntimeError):
    """门禁条件不满足。"""


def _parse_time(value: str, label: str) -> datetime:
    text = value.strip()
    if not text:
        raise GateError(f"{label} 为空")
    if text.endswith("Z"):
        text = text[:-1] + "+00:00"
    try:
        parsed = datetime.fromisoformat(text)
    except ValueError as exc:
        raise GateError(f"{label} 不是 ISO 8601 时间: {value!r}") from exc
    return parsed if parsed.tzinfo is not None else parsed.replace(tzinfo=timezone.utc)


def _has_bot_approval(approvals: dict[str, Any], bot: str) -> bool:
    for row in approvals.get("approved_by") or []:
        if not isinstance(row, dict):
            continue
        user = row.get("user")
        login = str(user.get("username") if isinstance(user, dict) else "")
        if login.lower() == bot.lower():
            return True
    return False


def _latest_conclusion(notes: list[dict[str, Any]], bot: str) -> tuple[str, str]:
    # 审批记录不随 push 更新，不能用来绑定 head。结论评论是 bot 对某一 head 的
    # 评审记录，created_at 由服务端写入，每轮评审都会产生新的一条。接口顺序不作
    # 保证，这里按时间取最新。
    latest: tuple[datetime, str, str] | None = None
    for note in notes:
        if not isinstance(note, dict):
            continue
        author = note.get("author")
        login = str(author.get("username") if isinstance(author, dict) else "")
        if login.lower() != bot.lower():
            continue
        body = str(note.get("body") or "")
        lines = [line.strip() for line in body.splitlines() if line.strip()]
        if len(lines) < 2 or lines[0] != "## 结论":
            continue
        created = str(note.get("created_at") or "")
        if not created:
            continue
        when = _parse_time(created, "结论评论 created_at")
        if latest is None or when > latest[0]:
            latest = (when, lines[1], created)
    if latest is None:
        raise GateError(f"没有找到 {bot} 的结论评论")
    return latest[1], latest[2]


def evaluate(
    *,
    commit_sha: str,
    branch: str,
    mr_iid: str,
    head_sha: str,
    mr: dict[str, Any],
    approvals: dict[str, Any],
    notes: list[dict[str, Any]],
    head_commit: dict[str, Any],
    bot: str = DEFAULT_BOT_LOGIN,
) -> None:
    """核对流水线、MR head、审批人名单与 bot 结论评论。不满足时抛 :class:`GateError`。"""
    if not _SHA.fullmatch(commit_sha):
        raise GateError(f"CI_COMMIT_SHA 不是 40 位小写十六进制: {commit_sha!r}")
    if not _SHA.fullmatch(head_sha):
        raise GateError(f"HEAD_SHA 不是 40 位小写十六进制: {head_sha!r}")
    if commit_sha != head_sha:
        raise GateError(f"流水线 SHA {commit_sha} 与派发的 head {head_sha} 不一致")
    if not mr_iid.isdigit():
        raise GateError(f"MR_IID 不是数字: {mr_iid!r}")

    state = str(mr.get("state") or "").lower()
    if state != "opened":
        raise GateError(f"MR !{mr_iid} 不是打开状态: {state or '未知'}")
    if bool(mr.get("draft")) or bool(mr.get("work_in_progress")):
        raise GateError(f"MR !{mr_iid} 仍是草稿")

    diff_refs = mr.get("diff_refs")
    refs = diff_refs if isinstance(diff_refs, dict) else {}
    current = str(mr.get("sha") or refs.get("head_sha") or "")
    if current != head_sha:
        raise GateError(f"MR head 已从 {head_sha} 移到 {current or '未知'}")

    source = str(mr.get("source_branch") or "")
    if branch and source and source != branch:
        raise GateError(f"流水线分支 {branch} 与 MR 源分支 {source} 不一致")

    if not _has_bot_approval(approvals, bot):
        raise GateError(f"MR 的当前 head 没有 {bot} 的批准")
    summary, noted_at = _latest_conclusion(notes, bot)
    if not summary.startswith("可以合并"):
        raise GateError(f"{bot} 的最新结论不是可合并: {summary}")
    committed = str(head_commit.get("committed_date") or head_commit.get("created_at") or "")
    if not committed:
        raise GateError("head 提交缺少 committed_date")
    note_time = _parse_time(noted_at, "结论评论 created_at")
    head_time = _parse_time(committed, "committed_date")
    if note_time <= head_time:
        raise GateError(
            f"{bot} 的结论时间 {noted_at} 不晚于 head 提交时间 {committed}，结论不适用于当前 head"
        )


def _env(name: str) -> str:
    value = os.environ.get(name, "").strip()
    if not value:
        raise GateError(f"缺少环境变量 {name}")
    return value


def _auth_headers() -> dict[str, str]:
    token = os.environ.get("BOT_GATE_TOKEN", "").strip()
    if token:
        return {"PRIVATE-TOKEN": token}
    return {"JOB-TOKEN": _env("CI_JOB_TOKEN")}


def _api_json(api: str, project: str, path: str, headers: dict[str, str]) -> Any:
    url = f"{api.rstrip('/')}/projects/{quote(project, safe='')}{path}"
    request = Request(url, headers={**headers, "Accept": "application/json"})
    try:
        with urlopen(request, timeout=30) as response:  # noqa: S310
            return json.loads(response.read().decode("utf-8"))
    except HTTPError as exc:
        detail = exc.read().decode("utf-8", "replace")[:300]
        raise GateError(f"GitLab API {exc.code}: {detail}") from exc
    except URLError as exc:
        raise GateError(f"GitLab API 不可达: {exc.reason}") from exc
    except json.JSONDecodeError as exc:
        raise GateError(f"GitLab API 返回了无效 JSON: {exc}") from exc


def _api_get(api: str, project: str, path: str, headers: dict[str, str]) -> dict[str, Any]:
    payload = _api_json(api, project, path, headers)
    if not isinstance(payload, dict):
        raise GateError("GitLab API 返回了非对象 JSON")
    return payload


def _api_get_list(
    api: str, project: str, path: str, headers: dict[str, str]
) -> list[dict[str, Any]]:
    payload = _api_json(api, project, path, headers)
    if not isinstance(payload, list):
        raise GateError("GitLab API 返回了非数组 JSON")
    return [item for item in payload if isinstance(item, dict)]


def main() -> int:
    try:
        api = _env("CI_API_V4_URL")
        project = _env("CI_PROJECT_ID")
        commit_sha = _env("CI_COMMIT_SHA")
        branch = os.environ.get("CI_COMMIT_REF_NAME", "").strip()
        mr_iid = _env("MR_IID")
        head_sha = _env("HEAD_SHA")
        bot = DEFAULT_BOT_LOGIN

        if not _SHA.fullmatch(commit_sha):
            raise GateError(f"CI_COMMIT_SHA 不是 40 位小写十六进制: {commit_sha!r}")
        if not _SHA.fullmatch(head_sha):
            raise GateError(f"HEAD_SHA 不是 40 位小写十六进制: {head_sha!r}")
        if commit_sha != head_sha:
            raise GateError(f"流水线 SHA {commit_sha} 与派发的 head {head_sha} 不一致")
        if not mr_iid.isdigit():
            raise GateError(f"MR_IID 不是数字: {mr_iid!r}")

        headers = _auth_headers()
        mr = _api_get(api, project, f"/merge_requests/{mr_iid}", headers)
        approvals = _api_get(api, project, f"/merge_requests/{mr_iid}/approvals", headers)
        notes = _api_get_list(
            api,
            project,
            f"/merge_requests/{mr_iid}/notes?sort=desc&order_by=created_at&per_page=100",
            headers,
        )
        head_commit = _api_get(api, project, f"/repository/commits/{head_sha}", headers)
        evaluate(
            commit_sha=commit_sha,
            branch=branch,
            mr_iid=mr_iid,
            head_sha=head_sha,
            mr=mr,
            approvals=approvals,
            notes=notes,
            head_commit=head_commit,
            bot=bot,
        )
    except GateError as exc:
        print(f"bot 门禁未通过: {exc}", file=sys.stderr)
        return 1
    print(f"bot 已批准 MR !{mr_iid} 的 head {head_sha}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
