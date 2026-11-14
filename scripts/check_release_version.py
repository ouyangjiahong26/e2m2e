"""发版版本一致性门禁（issue #900）。

版本号的权威来源分散在四处：发布 tag、``pyproject.toml`` 的
``[project] version``、``Cargo.toml`` 的 ``[workspace.package] version`` 与
``Cargo.lock`` 里各 workspace 成员的版本。锁文件入库后构建一律带 ``--locked``，
改版本号却漏更新锁文件会让发版构建在 tag 上直接失败。本脚本不导入
``e2m2e``，只解析文本，接入 ``make check`` 与 CI 的 lint 作业，使这种遗漏在
合并前暴露。

用法：``python scripts/check_release_version.py [期望版本]``。期望版本通常取
``CI_COMMIT_TAG``，可带 ``v`` 前缀，省略时以 ``pyproject.toml`` 的版本为准。
``--root`` 供测试指定合成源码树。
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import tomllib

ROOT = pathlib.Path(__file__).resolve().parents[1]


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
    """按 ``[workspace] members`` 取各成员的包名。"""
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


def violations(root: pathlib.Path = ROOT, expect: str | None = None) -> list[str]:
    """返回不一致项，空列表表示通过。"""
    problems: list[str] = []
    pyproject = _load_toml(root / "pyproject.toml", problems)
    cargo = _load_toml(root / "Cargo.toml", problems)

    py_version = pyproject.get("project", {}).get("version")
    cargo_version = cargo.get("workspace", {}).get("package", {}).get("version")
    if not isinstance(py_version, str) or not py_version:
        problems.append("pyproject.toml: 缺少 [project] version")
    if not isinstance(cargo_version, str) or not cargo_version:
        problems.append("Cargo.toml: 缺少 [workspace.package] version")
    if problems:
        return problems

    want = expect[1:] if expect and expect.startswith("v") else (expect or py_version)
    for label, actual in (("pyproject.toml", py_version), ("Cargo.toml", cargo_version)):
        if actual != want:
            problems.append(f"{label}: 版本 {actual}，期望 {want}")
    if py_version != cargo_version:
        problems.append(f"pyproject.toml 与 Cargo.toml 版本不一致：{py_version} 对 {cargo_version}")

    before = len(problems)
    lock = _load_toml(root / "Cargo.lock", problems)
    if len(problems) > before:
        return problems

    locked = {
        package.get("name"): package.get("version")
        for package in lock.get("package", [])
        if "source" not in package
    }
    for member in _member_names(root, cargo, problems):
        actual = locked.get(member)
        if actual is None:
            problems.append(f"Cargo.lock: 缺少 workspace 成员 {member}，请重新生成锁文件")
        elif actual != want:
            problems.append(
                f"Cargo.lock: {member} 版本 {actual}，期望 {want}。"
                "改版本号后请重新生成并提交 Cargo.lock"
            )
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="核对 tag、pyproject.toml、Cargo.toml 与 Cargo.lock 的版本一致"
    )
    parser.add_argument(
        "expect", nargs="?", default=None, help="期望版本，通常取 tag，缺省以 pyproject.toml 为准"
    )
    parser.add_argument("--root", type=pathlib.Path, default=ROOT, help="仓库根目录")
    args = parser.parse_args(argv)

    problems = violations(args.root, args.expect)
    if problems:
        for problem in problems:
            print(problem, file=sys.stderr)
        print("发版版本一致性检查失败", file=sys.stderr)
        return 1
    print("发版版本一致性检查通过")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
