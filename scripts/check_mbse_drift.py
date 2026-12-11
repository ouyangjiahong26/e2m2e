#!/usr/bin/env python3
"""MBSE 受管生成文件漂移门禁。

``docs/reference/mbse/generated`` 下的生成文件由 ``make mbse`` 生成，漂移清单
记录生成时刻的模型源文件哈希与生成文件哈希。本脚本只用标准库重算两边哈希再比对：
模型改动后忘了重新生成、生成文件被手改、清单缺席或残留旧的生成文件，都返回非零。

``make check`` 与 CI 的 lint 作业共用这一入口，而 lint 作业用
``uv sync --group dev --no-install-project``，项目本体与 Rust 扩展都不在，
因此本脚本不得 import ``e2m2e``。
"""

from __future__ import annotations

import hashlib
import json
import pathlib
import sys

PROJECT_ROOT = pathlib.Path(__file__).resolve().parents[1]
ARTIFACTS_DIR = PROJECT_ROOT / "docs" / "reference" / "mbse" / "generated"
MODEL_SOURCE_DIR = "e2m2e/mbse"
GENERATOR_SOURCE = "scripts/generate_mbse_diagrams.py"
MANIFEST_NAME = "manifest.json"
REGENERATE_HINT = "运行 make mbse 重新生成"


def sha256_file(path: pathlib.Path) -> str:
    """返回文件的 sha256 十六进制摘要。"""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 16), b""):
            digest.update(chunk)
    return digest.hexdigest()


def model_sources(project_root: pathlib.Path) -> dict[str, str]:
    """模型源文件相对路径到 sha256 的映射。"""
    source_dir = project_root / MODEL_SOURCE_DIR
    paths = [*sorted(source_dir.rglob("*.py")), project_root / GENERATOR_SOURCE]
    return {path.relative_to(project_root).as_posix(): sha256_file(path) for path in paths}


def artifact_files(artifacts_dir: pathlib.Path) -> dict[str, str]:
    """生成文件名到 sha256 的映射，清单本身除外。"""
    return {
        path.name: sha256_file(path)
        for path in sorted(artifacts_dir.iterdir())
        if path.is_file() and path.name != MANIFEST_NAME
    }


def _compare(kind: str, expected: dict[str, str], actual: dict[str, str]) -> list[str]:
    problems: list[str] = []
    for name in sorted(set(expected) | set(actual)):
        if name not in actual:
            problems.append(f"{kind}缺失: {name}，{REGENERATE_HINT}")
        elif name not in expected:
            problems.append(f"{kind}不在漂移清单中: {name}，{REGENERATE_HINT}")
        elif expected[name] != actual[name]:
            problems.append(f"{kind}已变更: {name}，{REGENERATE_HINT}")
    return problems


def check(
    project_root: pathlib.Path = PROJECT_ROOT,
    artifacts_dir: pathlib.Path = ARTIFACTS_DIR,
) -> list[str]:
    """返回漂移问题列表，空列表表示生成文件与模型一致。"""
    manifest_path = artifacts_dir / MANIFEST_NAME
    if not manifest_path.is_file():
        return [f"缺少漂移清单 {manifest_path}，{REGENERATE_HINT}"]
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        return [f"漂移清单无法解析: {manifest_path}（{exc.msg}），{REGENERATE_HINT}"]

    problems = _compare("模型源文件", manifest.get("sources", {}), model_sources(project_root))
    problems += _compare("生成文件", manifest.get("artifacts", {}), artifact_files(artifacts_dir))
    return problems


def main() -> int:
    """运行门禁，漂移时返回 1。"""
    problems = check()
    if problems:
        print("MBSE 受管生成文件已漂移：")
        for problem in problems:
            print(f"  {problem}")
        return 1
    print("MBSE 受管生成文件与模型一致")
    return 0


if __name__ == "__main__":
    sys.exit(main())
