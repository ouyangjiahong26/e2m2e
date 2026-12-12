"""把派发流水线的作业结果写成当前提交的检查状态。

api 流水线属于源分支的 ref，不进入 MR 的流水线列表，MR 页面看不到它的结论。
本脚本在流水线末尾读取各必需作业的状态，逐个写成当前提交的 commit status，
让 MR 页面的检查区显示派发运行的结论，而不是靠人点进源分支的流水线里翻。

必需作业清单是本脚本的约定，作业改名时要同步。

环境变量：CI_API_V4_URL、CI_PROJECT_ID、CI_COMMIT_SHA、CI_PIPELINE_ID，令牌取
CI_STATUS_TOKEN，即 api 范围的项目访问令牌。写提交状态需要 api 范围，
BOT_GATE_TOKEN 是 read_api，CI_JOB_TOKEN 没有这个权限且只认 JOB-TOKEN 头，
两者都不能用。未配置 CI_STATUS_TOKEN 时 CI 按规则跳过本作业，不伪造状态。
"""

from __future__ import annotations

import json
import os
import sys
from typing import Any
from urllib.error import HTTPError
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen

CHECK_JOBS = (
    "fmt",
    "clippy",
    "ruff",
    "gates",
    "tests-meta",
    "typecheck",
    "docs-check",
    "rust-test-windows",
)

_STATE = {
    "success": "success",
    "failed": "failed",
    "canceled": "canceled",
    "skipped": "skipped",
    "manual": "pending",
    "created": "pending",
    "pending": "pending",
    "running": "running",
}


class StatusError(RuntimeError):
    """读取作业或写状态失败。"""


def commit_statuses(
    jobs: list[dict[str, Any]], required: tuple[str, ...] = CHECK_JOBS
) -> list[dict[str, str]]:
    """按必需作业清单折算成提交状态，作业缺失按失败报出。"""
    by_name = {
        str(job.get("name")): job for job in jobs if isinstance(job, dict) and job.get("name")
    }
    statuses: list[dict[str, str]] = []
    for name in required:
        job = by_name.get(name)
        if job is None:
            statuses.append(
                {
                    "name": name,
                    "state": "failed",
                    "description": "作业未出现在流水线中",
                    "target_url": "",
                }
            )
            continue
        raw = str(job.get("status") or "")
        statuses.append(
            {
                "name": name,
                "state": _STATE.get(raw, "failed"),
                "description": f"作业状态 {raw or 'unknown'}",
                "target_url": str(job.get("web_url") or ""),
            }
        )
    return statuses


def _env(name: str) -> str:
    value = os.environ.get(name, "").strip()
    if not value:
        raise StatusError(f"缺少环境变量 {name}")
    return value


def _token() -> str:
    """取 api 范围的项目访问令牌，提交状态写接口只接受它。"""
    token = os.environ.get("CI_STATUS_TOKEN", "").strip()
    if not token:
        raise StatusError("缺少 CI_STATUS_TOKEN：写提交状态需要 api 范围的项目访问令牌")
    return token


def _call(method: str, path: str, token: str, form: dict[str, str] | None = None) -> Any:
    api = _env("CI_API_V4_URL").rstrip("/")
    project = quote(_env("CI_PROJECT_ID"), safe="")
    url = f"{api}/projects/{project}{path}"
    data = urlencode(form).encode("utf-8") if form is not None else None
    headers = {"PRIVATE-TOKEN": token}
    if form is not None:
        headers["Content-Type"] = "application/x-www-form-urlencoded"
    request = Request(url, data=data, headers=headers, method=method)
    try:
        with urlopen(request, timeout=60) as response:  # noqa: S310
            body = response.read().decode("utf-8")
    except HTTPError as exc:
        detail = exc.read().decode("utf-8", "replace")[:300]
        raise StatusError(f"GitLab API {method} {path} 返回 {exc.code}：{detail}") from exc
    if not body.strip():
        return None
    return json.loads(body)


def pipeline_jobs(token: str) -> list[dict[str, Any]]:
    """读流水线的全部作业，带重试的那一份以最后一次为准。"""
    pipeline = _env("CI_PIPELINE_ID")
    jobs: list[dict[str, Any]] = []
    for page in range(1, 11):
        payload = _call(
            "GET",
            f"/pipelines/{pipeline}/jobs?per_page=100&include_retried=false&page={page}",
            token,
        )
        if not isinstance(payload, list) or not payload:
            break
        jobs.extend(item for item in payload if isinstance(item, dict))
        if len(payload) < 100:
            break
    if not jobs:
        raise StatusError(f"流水线 {pipeline} 没有作业")
    return jobs


def main() -> int:
    try:
        token = _token()
        sha = _env("CI_COMMIT_SHA")
        statuses = commit_statuses(pipeline_jobs(token))
        for status in statuses:
            _call("POST", f"/statuses/{quote(sha, safe='')}", token, form=status)
            print(f"{status['name']}: {status['state']}（{status['description']}）")
    except (StatusError, json.JSONDecodeError) as exc:
        print(f"写提交状态失败：{exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
