"""发布收尾：上传 wheel、创建或更新 GitLab Release，并支持受控回滚。

可重入是硬要求。包仓库同一版本号不能重复上传，本脚本先查包仓库已有的文件，
已存在的 wheel 跳过，未存在的再交给 twine 上传，因此同一 tag 连跑两次不会
产生重复上传错误。Release 已存在时更新标题与正文，不存在时创建，随后读回
核验正文与 docs/releases/<tag>.md 逐字相同。上传先于 Release 创建：中途失败
时 Release 尚未创建，重跑即可补齐，最终状态与一次跑通相同。

用法：
  python3 ci/release/publish.py --tag v5.12.1
  python3 ci/release/publish.py --tag v5.12.1 --dry-run
  python3 ci/release/publish.py --tag v5.12.1 --rollback

环境变量：CI_API_V4_URL、CI_PROJECT_ID 与令牌（CI_JOB_TOKEN 或 GITLAB_TOKEN）。
--dry-run 不访问网络，也不需要令牌。--rollback 只撤回 Release，保留 Git tag
与包仓库里已上传的 wheel。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
import subprocess
import sys
from typing import Any
from urllib.error import HTTPError
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen

ROOT = pathlib.Path(__file__).resolve().parents[2]
PACKAGE_NAME = "e2m2e"


class PublishError(RuntimeError):
    """发布步骤失败。"""


def sha256_of(path: pathlib.Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def wheel_paths(dist: pathlib.Path) -> list[pathlib.Path]:
    """按文件名排序返回 dist 里的 wheel，空目录视为错误输入。"""
    wheels = sorted(dist.glob("*.whl"))
    if not wheels:
        raise PublishError(f"{dist}: 没有 wheel 可上传")
    return wheels


def parse_package_files(payload: list[dict[str, Any]]) -> dict[str, set[str]]:
    """把包仓库的 packages 响应折算成 版本 到 文件名集合 的映射。"""
    available: dict[str, set[str]] = {}
    for package in payload:
        if not isinstance(package, dict):
            continue
        if package.get("name") != PACKAGE_NAME:
            continue
        version = str(package.get("version") or "")
        if not version:
            continue
        files = available.setdefault(version, set())
        for entry in package.get("files") or []:
            if isinstance(entry, dict):
                name = str(entry.get("file_name") or "")
                if name:
                    files.add(name)
    return available


def plan_uploads(
    wheels: list[pathlib.Path], available: dict[str, set[str]], version: str
) -> tuple[list[pathlib.Path], list[pathlib.Path]]:
    """拆出待上传与已上传两份清单，已上传的按文件名判定。"""
    present = available.get(version, set())
    to_upload = [path for path in wheels if path.name not in present]
    skipped = [path for path in wheels if path.name in present]
    return to_upload, skipped


def release_payload(tag: str, notes: str) -> dict[str, str]:
    """创建 Release 的表单字段，正文原样取发版说明源文件。"""
    return {
        "tag_name": tag,
        "name": tag.lstrip("v"),
        "description": notes,
    }


def credentials() -> tuple[str, dict[str, str]]:
    """取 API 凭据，返回令牌与请求头。

    GITLAB_TOKEN 是个人或项目访问令牌，用 PRIVATE-TOKEN 头，本地补发与手工
    重入都走这一条。CI_JOB_TOKEN 只认 JOB-TOKEN 头，放进 PRIVATE-TOKEN 会被
    判为无效凭据。job token 可以读写本项目的包仓库与 Release，本脚本的 API
    调用都在它的权限内。
    """
    pat = os.environ.get("GITLAB_TOKEN", "").strip()
    if pat:
        return pat, {"PRIVATE-TOKEN": pat}
    job = os.environ.get("CI_JOB_TOKEN", "").strip()
    if job:
        return job, {"JOB-TOKEN": job}
    raise PublishError("缺少令牌：设置 GITLAB_TOKEN（api 范围）或使用 CI_JOB_TOKEN")


def _env(name: str) -> str:
    value = os.environ.get(name, "").strip()
    if not value:
        raise PublishError(f"缺少环境变量 {name}")
    return value


def api(
    method: str,
    path: str,
    *,
    headers: dict[str, str],
    form: dict[str, str] | None = None,
) -> tuple[int, Any]:
    """调用项目 API，返回状态码与解析后的正文，非 2xx 时状态码原样返回。"""
    api_root = _env("CI_API_V4_URL").rstrip("/")
    project = quote(_env("CI_PROJECT_ID"), safe="")
    url = f"{api_root}/projects/{project}{path}"
    data = urlencode(form).encode("utf-8") if form is not None else None
    request_headers = dict(headers)
    if form is not None:
        request_headers["Content-Type"] = "application/x-www-form-urlencoded"
    request = Request(url, data=data, headers=request_headers, method=method)
    try:
        with urlopen(request, timeout=60) as response:  # noqa: S310
            body = response.read().decode("utf-8")
            status = response.status
    except HTTPError as exc:
        body = exc.read().decode("utf-8", "replace")
        if exc.code == 404:
            return 404, None
        raise PublishError(f"GitLab API {method} {path} 返回 {exc.code}：{body[:300]}") from exc
    if not body.strip():
        return status, None
    try:
        return status, json.loads(body)
    except json.JSONDecodeError as exc:
        raise PublishError(f"GitLab API {method} {path} 返回了无效 JSON") from exc


def existing_files(headers: dict[str, str]) -> dict[str, set[str]]:
    """读包仓库里本项目的全部 pypi 包，按版本归并文件名。"""
    payload: list[dict[str, Any]] = []
    for page in range(1, 21):
        path = f"/packages?package_type=pypi&package_name={PACKAGE_NAME}&per_page=100&page={page}"
        _, body = api("GET", path, headers=headers)
        if not isinstance(body, list) or not body:
            break
        payload.extend(item for item in body if isinstance(item, dict))
        if len(body) < 100:
            break
    return parse_package_files(payload)


def _repository_url() -> str:
    api_root = _env("CI_API_V4_URL").rstrip("/")
    project = quote(_env("CI_PROJECT_ID"), safe="")
    return f"{api_root}/projects/{project}/packages/pypi"


def upload(wheel: pathlib.Path, token: str) -> None:
    """用 twine 上传单个 wheel，上传失败即中止，不做静默降级。"""
    command = [
        sys.executable,
        "-m",
        "twine",
        "upload",
        "--non-interactive",
        "--disable-progress-bar",
        "--repository-url",
        _repository_url(),
        "--username",
        "gitlab-ci-token",
        "--password",
        token,
        str(wheel),
    ]
    result = subprocess.run(command, check=False, capture_output=True, text=True)
    if result.returncode != 0:
        detail = (result.stderr or result.stdout).strip().splitlines()
        raise PublishError(f"上传 {wheel.name} 失败：{detail[-1] if detail else '无输出'}")


def upsert_release(tag: str, notes: str, headers: dict[str, str]) -> str:
    """创建或更新 Release，返回实际执行的动作。"""
    payload = release_payload(tag, notes)
    status, _ = api("GET", f"/releases/{quote(tag, safe='')}", headers=headers)
    if status == 404:
        api("POST", "/releases", headers=headers, form=payload)
        return "创建"
    api("PUT", f"/releases/{quote(tag, safe='')}", headers=headers, form=payload)
    return "更新"


def verify_release(tag: str, notes: str, headers: dict[str, str]) -> None:
    """读回 Release，正文必须与源文件逐字相同。"""
    status, body = api("GET", f"/releases/{quote(tag, safe='')}", headers=headers)
    if status != 200 or not isinstance(body, dict):
        raise PublishError(f"读回 Release {tag} 失败")
    actual = str(body.get("description") or "")
    if actual != notes:
        raise PublishError(
            f"Release {tag} 的正文与 docs/releases/{tag}.md 不一致："
            f"远端 {len(actual)} 字符，源文件 {len(notes)} 字符"
        )


def rollback(tag: str, headers: dict[str, str]) -> str:
    """撤回 Release，保留 Git tag。"""
    status, _ = api("DELETE", f"/releases/{quote(tag, safe='')}", headers=headers)
    if status == 404:
        return f"Release {tag} 不存在，无需回滚"
    return f"已撤回 Release {tag}，Git tag {tag} 与已上传的 wheel 保留"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="上传 wheel 并创建或更新 GitLab Release")
    parser.add_argument("--tag", required=True, help="发版 tag，例如 v5.12.1")
    parser.add_argument("--dist", type=pathlib.Path, default=ROOT / "dist", help="wheel 所在目录")
    parser.add_argument(
        "--notes",
        type=pathlib.Path,
        default=None,
        help="发版说明源文件，缺省取 docs/releases/<tag>.md",
    )
    parser.add_argument("--root", type=pathlib.Path, default=ROOT, help="仓库根目录")
    parser.add_argument("--dry-run", action="store_true", help="只打印计划，不访问网络也不上传")
    parser.add_argument(
        "--rollback", action="store_true", help="撤回该 tag 的 Release，保留 Git tag"
    )
    args = parser.parse_args(argv)

    tag = args.tag.strip()
    if not tag.startswith("v"):
        print(f"tag {tag!r} 缺少 v 前缀", file=sys.stderr)
        return 1
    try:
        if args.rollback:
            if args.dry_run:
                print(f"dry-run：将撤回 Release {tag}，保留 Git tag")
                return 0
            print(rollback(tag, credentials()[1]))
            return 0

        notes_path = args.notes or (args.root / "docs" / "releases" / f"{tag}.md")
        try:
            notes = notes_path.read_text(encoding="utf-8")
        except OSError as exc:
            raise PublishError(f"{notes_path}: 读取失败：{exc}") from exc
        if not notes.strip():
            raise PublishError(f"{notes_path}: 发版说明为空")
        wheels = wheel_paths(args.dist)

        if args.dry_run:
            print(f"dry-run：{len(wheels)} 个 wheel")
            for wheel in wheels:
                print(f"  {wheel.name} sha256 {sha256_of(wheel)[:12]}")
            print(f"dry-run：将创建或更新 Release {tag}，正文 {len(notes)} 字符")
            return 0

        token, headers = credentials()
        to_upload, skipped = plan_uploads(wheels, existing_files(headers), tag[1:])
        for wheel in skipped:
            print(f"已存在，跳过：{wheel.name}")
        for wheel in to_upload:
            print(f"上传：{wheel.name}")
            upload(wheel, token)
        action = upsert_release(tag, notes, headers)
        verify_release(tag, notes, headers)
        print(f"Release {tag} 已{action}，正文与源文件一致")
        return 0
    except PublishError as exc:
        print(f"发布收尾失败：{exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
