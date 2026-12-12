"""发版校验：五处版本、CHANGELOG 小节与发版说明源文件。

tag 流水线的第一道门禁。tag、pyproject.toml、Cargo.toml 的 workspace 版本、
Cargo.lock 里各 workspace 成员的版本与 uv.lock 里 editable 项目 e2m2e 的版本
必须一致，CHANGELOG.md 要有对应该版本的非空小节，docs/releases/<tag>.md 要
存在且非空。任一条件不满足即非零退出，并逐条给出具体原因。

用法：python3 ci/release/validate.py --tag v5.12.1 [--root DIR]。
--root 供测试指定合成源码树。脚本只读文本，不导入 e2m2e，也不访问网络。
"""

from __future__ import annotations

import argparse
import pathlib
import re
import sys

import tomllib

ROOT = pathlib.Path(__file__).resolve().parents[2]

_TAG = re.compile(r"^v(\d+)\.(\d+)\.(\d+)$")
_CHANGELOG_HEADING = re.compile(r"^## \[(?P<version>[^\]]+)\]")


def _load_toml(path: pathlib.Path, problems: list[str]) -> dict:
    """读取 TOML，失败时记录问题并返回空映射，避免异常穿透到调用方。"""
    try:
        return tomllib.loads(path.read_text(encoding="utf-8"))
    except OSError as exc:
        problems.append(f"{path}: 读取失败：{exc}")
    except tomllib.TOMLDecodeError as exc:
        problems.append(f"{path}: 不是合法 TOML：{exc}")
    return {}


def _member_names(root: pathlib.Path, cargo: dict, problems: list[str]) -> list[str]:
    """按 [workspace] members 取各成员的包名。"""
    names: list[str] = []
    for member in cargo.get("workspace", {}).get("members", []):
        manifest = root / member / "Cargo.toml"
        package = _load_toml(manifest, problems).get("package", {})
        name = package.get("name")
        if not isinstance(name, str) or not name:
            problems.append(f"{manifest}: 缺少 [package] name")
            continue
        names.append(name)
    return names


def changelog_section(text: str, version: str) -> str:
    """取出 CHANGELOG 中某版本小节的正文，小节不存在时返回空串。"""
    body: list[str] = []
    inside = False
    for line in text.splitlines():
        heading = _CHANGELOG_HEADING.match(line)
        if heading is not None:
            if inside:
                break
            inside = heading.group("version").strip() == version
            continue
        if inside:
            body.append(line)
    return "\n".join(body).strip()


def uv_lock_version(root: pathlib.Path, problems: list[str]) -> str | None:
    """取 uv.lock 中 editable 项目 e2m2e 的版本，缺失时记录问题。"""
    lock = _load_toml(root / "uv.lock", problems)
    for package in lock.get("package", []):
        if not isinstance(package, dict) or package.get("name") != "e2m2e":
            continue
        source = package.get("source")
        if not isinstance(source, dict) or "editable" not in source:
            problems.append("uv.lock: e2m2e 不是 editable 项目，锁文件结构异常")
            return None
        version = package.get("version")
        if not isinstance(version, str) or not version:
            problems.append("uv.lock: e2m2e 缺少 version")
            return None
        return version
    problems.append("uv.lock: 缺少 e2m2e 条目，请运行 uv lock 重新生成")
    return None


def problems(root: pathlib.Path = ROOT, tag: str = "") -> list[str]:
    """返回全部不一致项，空列表表示发版校验通过。"""
    found: list[str] = []
    match = _TAG.match(tag.strip())
    if match is None:
        found.append(f"tag {tag!r} 不是 vX.Y.Z 形式")
        return found
    version = tag.strip()[1:]

    pyproject = _load_toml(root / "pyproject.toml", found)
    cargo = _load_toml(root / "Cargo.toml", found)
    py_version = pyproject.get("project", {}).get("version")
    cargo_version = cargo.get("workspace", {}).get("package", {}).get("version")
    if not isinstance(py_version, str) or not py_version:
        found.append("pyproject.toml: 缺少 [project] version")
    if not isinstance(cargo_version, str) or not cargo_version:
        found.append("Cargo.toml: 缺少 [workspace.package] version")
    if found:
        return found

    for label, actual in (
        ("pyproject.toml", py_version),
        ("Cargo.toml", cargo_version),
    ):
        if actual != version:
            found.append(f"{label}: 版本 {actual}，tag 为 {version}")

    lock = _load_toml(root / "Cargo.lock", found)
    locked = {
        package.get("name"): package.get("version")
        for package in lock.get("package", [])
        if isinstance(package, dict) and "source" not in package
    }
    for member in _member_names(root, cargo, found):
        actual = locked.get(member)
        if actual is None:
            found.append(f"Cargo.lock: 缺少 workspace 成员 {member}，请重新生成锁文件")
        elif actual != version:
            found.append(f"Cargo.lock: {member} 版本 {actual}，tag 为 {version}")

    uv_version = uv_lock_version(root, found)
    if uv_version is not None and uv_version != version:
        found.append(f"uv.lock: e2m2e 版本 {uv_version}，tag 为 {version}")

    changelog_path = root / "CHANGELOG.md"
    try:
        changelog_text = changelog_path.read_text(encoding="utf-8")
    except OSError as exc:
        found.append(f"{changelog_path}: 读取失败：{exc}")
    else:
        if not changelog_section(changelog_text, version):
            found.append(f"CHANGELOG.md: 缺少 {version} 小节或小节正文为空")

    notes_path = root / "docs" / "releases" / f"{tag.strip()}.md"
    try:
        notes = notes_path.read_text(encoding="utf-8")
    except OSError as exc:
        found.append(f"{notes_path}: 读取失败：{exc}，按 docs/releases/README.md 编写")
    else:
        if not notes.strip():
            found.append(f"{notes_path}: 发版说明为空，按 docs/releases/README.md 编写")
    return found


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="校验发版 tag 的版本源、CHANGELOG 小节与发版说明源文件"
    )
    parser.add_argument("--tag", default="", help="发版 tag，通常取 CI_COMMIT_TAG")
    parser.add_argument("--root", type=pathlib.Path, default=ROOT, help="仓库根目录")
    args = parser.parse_args(argv)

    found = problems(args.root, args.tag)
    if found:
        for problem in found:
            print(problem, file=sys.stderr)
        print("发版校验失败", file=sys.stderr)
        return 1
    print(f"发版校验通过：{args.tag.strip()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
