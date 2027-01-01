"""发布收尾：判定 PyPI 上传、创建或更新 GitHub Release，并支持受控回滚。

两个动作分开，因为上传要交给 Trusted Publishing 的动作，本脚本只做判定与收尾。

--plan：读 PyPI 的 JSON 索引。版本不存在时写出 needs-upload=true；版本存在且
文件集合与本次构建完全相同时写出 false，工作流据此跳过上传；版本存在但集合
不同时报错退出，不把缺平台的版本当作已完成。PyPI 的版本号不可覆盖，文件集合
必须一次凑齐。

--release：用 docs/releases/<tag>.md 作为正文创建或更新 Release，随后读回核验
正文与源文件逐字相同。

--rollback：撤回 Release，保留 Git tag 与 PyPI 上的文件。

可重入是硬要求：同一 tag 连跑两次，第二次跳过上传并只更新 Release。

用法：
  python3 ci/release/publish.py --plan --tag v5.13.0 --dist dist
  python3 ci/release/publish.py --release --tag v5.13.0
  python3 ci/release/publish.py --rollback --tag v5.13.0

环境变量：--plan 只读公开 JSON 索引，不需要凭据。--release 与 --rollback 需要
GH_TOKEN 或 GITHUB_TOKEN。GITHUB_REPOSITORY 与 GITHUB_API_URL 在 Actions 里
自带，本地运行时用 --repo 给出仓库。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
import sys
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

ROOT = pathlib.Path(__file__).resolve().parents[2]
PACKAGE_NAME = "e2m2e"
PYPI_JSON = f"https://pypi.org/pypi/{PACKAGE_NAME}/json"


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


def parse_pypi_files(payload: dict[str, Any], version: str) -> set[str] | None:
    """把 PyPI 的 JSON 索引折算成某版本的文件名集合，版本不存在时返回 None。"""
    releases = payload.get("releases")
    if not isinstance(releases, dict):
        raise PublishError("PyPI 返回的 JSON 缺少 releases 字段")
    files = releases.get(version)
    if files is None:
        return None
    if not isinstance(files, list):
        raise PublishError(f"PyPI 的 releases[{version}] 不是数组")
    names: set[str] = set()
    for entry in files:
        if isinstance(entry, dict):
            name = str(entry.get("filename") or "")
            if name:
                names.add(name)
    return names


def plan_uploads(wheels: list[pathlib.Path], present: set[str] | None) -> bool:
    """返回是否需要上传，文件集合不一致时抛错。

    版本不存在时上传。版本存在且文件集合与本次构建完全相同时跳过。版本存在
    但集合不同时，说明上一次上传不完整或本地平台矩阵变了，两者都不能靠重传
    补齐，因此报错交给人工判断。
    """
    if present is None:
        return True
    expected = {wheel.name for wheel in wheels}
    if present == expected:
        return False
    missing = sorted(expected - present)
    extra = sorted(present - expected)
    detail = []
    if missing:
        detail.append("缺少 " + ", ".join(missing))
    if extra:
        detail.append("多出 " + ", ".join(extra))
    raise PublishError(
        "PyPI 上该版本的文件集合与本次构建不一致：" + "；".join(detail or ["集合不同"])
    )


def release_payload(tag: str, notes: str) -> dict[str, Any]:
    """创建 Release 的字段，正文原样取发版说明源文件。"""
    return {
        "tag_name": tag,
        "name": tag.lstrip("v"),
        "body": notes,
        "draft": False,
        "prerelease": False,
    }


def _env(name: str, *, default: str = "") -> str:
    return os.environ.get(name, default).strip()


def _token() -> str:
    token = _env("GH_TOKEN") or _env("GITHUB_TOKEN")
    if not token:
        raise PublishError("缺少凭据：设置 GH_TOKEN 或 GITHUB_TOKEN")
    return token


def _repo(explicit: str) -> str:
    repo = explicit.strip() or _env("GITHUB_REPOSITORY")
    if not repo or "/" not in repo:
        raise PublishError("缺少仓库：用 --repo 或在 GITHUB_REPOSITORY 里给出 所有者/仓库")
    return repo


def github_api(
    method: str,
    path: str,
    *,
    token: str,
    repo: str,
    payload: dict[str, Any] | None = None,
) -> tuple[int, Any]:
    """调用 GitHub REST API，返回状态码与解析后的正文。

    GET 的 404 原样返回，表示资源不存在。写入类请求的 404 是端点或权限问题，
    按错误抛出，避免打错的端点被当成成功。
    """
    api_root = _env("GITHUB_API_URL", default="https://api.github.com").rstrip("/")
    url = f"{api_root}/repos/{repo}{path}"
    data = json.dumps(payload).encode("utf-8") if payload is not None else None
    request = Request(
        url,
        data=data,
        headers={
            "Authorization": f"Bearer {token}",
            "Accept": "application/vnd.github+json",
            "X-GitHub-Api-Version": "2022-11-28",
            "Content-Type": "application/json",
        },
        method=method,
    )
    try:
        with urlopen(request, timeout=60) as response:  # noqa: S310
            body = response.read().decode("utf-8")
            status = response.status
    except HTTPError as exc:
        body = exc.read().decode("utf-8", "replace")
        if exc.code == 404 and method == "GET":
            return 404, None
        raise PublishError(f"GitHub API {method} {path} 返回 {exc.code}：{body[:300]}") from exc
    except URLError as exc:
        raise PublishError(f"GitHub API 不可达：{exc.reason}") from exc
    if not body.strip():
        return status, None
    try:
        return status, json.loads(body)
    except json.JSONDecodeError as exc:
        raise PublishError(f"GitHub API {method} {path} 返回了无效 JSON") from exc


def pypi_files(version: str) -> set[str] | None:
    """读 PyPI 的公开 JSON 索引，取某版本的文件名集合。"""
    try:
        with urlopen(PYPI_JSON, timeout=60) as response:  # noqa: S310
            payload = json.loads(response.read().decode("utf-8"))
    except HTTPError as exc:
        if exc.code == 404:
            # 项目整体不存在时同样按版本不存在处理，首次发布走这一条。
            return None
        raise PublishError(f"PyPI 索引返回 {exc.code}") from exc
    except (URLError, json.JSONDecodeError) as exc:
        raise PublishError(f"读取 PyPI 索引失败：{exc}") from exc
    if not isinstance(payload, dict):
        raise PublishError("PyPI 索引不是对象")
    return parse_pypi_files(payload, version)


def upsert_release(tag: str, notes: str, *, token: str, repo: str) -> str:
    """创建或更新 Release，返回实际执行的动作。"""
    payload = release_payload(tag, notes)
    status, existing = github_api("GET", f"/releases/tags/{tag}", token=token, repo=repo)
    if status == 404:
        github_api("POST", "/releases", token=token, repo=repo, payload=payload)
        return "创建"
    release_id = existing.get("id") if isinstance(existing, dict) else None
    if not isinstance(release_id, int):
        raise PublishError(f"Release {tag} 没有 id，无法更新")
    github_api("PATCH", f"/releases/{release_id}", token=token, repo=repo, payload=payload)
    return "更新"


def verify_release(tag: str, notes: str, *, token: str, repo: str) -> None:
    """读回 Release，正文必须与源文件逐字相同。"""
    status, body = github_api("GET", f"/releases/tags/{tag}", token=token, repo=repo)
    if status != 200 or not isinstance(body, dict):
        raise PublishError(f"读回 Release {tag} 失败")
    actual = str(body.get("body") or "")
    if actual != notes:
        raise PublishError(
            f"Release {tag} 的正文与 docs/releases/{tag}.md 不一致："
            f"远端 {len(actual)} 字符，源文件 {len(notes)} 字符"
        )


def rollback(tag: str, *, token: str, repo: str) -> str:
    """撤回 Release，保留 Git tag 与已上传的文件。"""
    status, body = github_api("GET", f"/releases/tags/{tag}", token=token, repo=repo)
    if status == 404 or not isinstance(body, dict):
        return f"Release {tag} 不存在，无需回滚"
    release_id = body.get("id")
    if not isinstance(release_id, int):
        raise PublishError(f"Release {tag} 没有 id")
    github_api("DELETE", f"/releases/{release_id}", token=token, repo=repo)
    return f"已撤回 Release {tag}，Git tag {tag} 与已上传的文件保留"


def _read_notes(path: pathlib.Path) -> str:
    try:
        notes = path.read_text(encoding="utf-8")
    except OSError as exc:
        raise PublishError(f"{path}: 读取失败：{exc}") from exc
    if not notes.strip():
        raise PublishError(f"{path}: 发版说明为空")
    return notes


def _write_output(name: str, value: str) -> None:
    target = _env("GITHUB_OUTPUT")
    if not target:
        print(f"{name}={value}")
        return
    with open(target, "a", encoding="utf-8") as handle:
        handle.write(f"{name}={value}\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="判定 PyPI 上传并创建或更新 GitHub Release")
    parser.add_argument("--tag", required=True, help="发版 tag，例如 v5.13.0")
    parser.add_argument("--dist", type=pathlib.Path, default=ROOT / "dist", help="wheel 所在目录")
    parser.add_argument(
        "--notes",
        type=pathlib.Path,
        default=None,
        help="发版说明源文件，缺省取 docs/releases/<tag>.md",
    )
    parser.add_argument("--repo", default="", help="所有者/仓库，缺省取 GITHUB_REPOSITORY")
    parser.add_argument("--root", type=pathlib.Path, default=ROOT, help="仓库根目录")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--plan", action="store_true", help="判定是否需要上传到 PyPI")
    mode.add_argument("--release", action="store_true", help="创建或更新 Release")
    mode.add_argument("--rollback", action="store_true", help="撤回 Release，保留 Git tag")
    parser.add_argument("--dry-run", action="store_true", help="只打印计划，不访问网络也不改动")
    args = parser.parse_args(argv)

    tag = args.tag.strip()
    if not tag.startswith("v"):
        print(f"tag {tag!r} 缺少 v 前缀", file=sys.stderr)
        return 1
    try:
        if args.plan:
            wheels = wheel_paths(args.dist)
            present = None if args.dry_run else pypi_files(tag[1:])
            if args.dry_run:
                print(f"dry-run：{len(wheels)} 个 wheel 需要判定")
                for wheel in wheels:
                    print(f"  {wheel.name} sha256 {sha256_of(wheel)[:12]}")
            needs_upload = plan_uploads(wheels, present)
            _write_output("needs-upload", "true" if needs_upload else "false")
            print("需要上传" if needs_upload else "PyPI 已有同名文件集合，跳过上传")
            return 0

        notes_path = args.notes or (args.root / "docs" / "releases" / f"{tag}.md")
        notes = _read_notes(notes_path)

        if args.rollback:
            if args.dry_run:
                print(f"dry-run：将撤回 Release {tag}，保留 Git tag")
                return 0
            print(rollback(tag, token=_token(), repo=_repo(args.repo)))
            return 0

        if args.dry_run:
            print(f"dry-run：将创建或更新 Release {tag}，正文 {len(notes)} 字符")
            return 0

        token = _token()
        repo = _repo(args.repo)
        action = upsert_release(tag, notes, token=token, repo=repo)
        verify_release(tag, notes, token=token, repo=repo)
        print(f"Release {tag} 已{action}，正文与源文件一致")
        return 0
    except PublishError as exc:
        print(f"发布收尾失败：{exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
