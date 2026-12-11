#!/usr/bin/env python3
"""生成默认 MBSE 模型的受管参考文档。

生成文件目录 ``docs/reference/mbse/generated`` 的源文件全部由本脚本生成，手工
编辑会在 ``make check`` 的漂移门禁里报出。生成结束后写出漂移清单
``manifest.json``，记录模型源文件与生成文件哈希，供 ``scripts/check_mbse_drift.py``
比对。

用法:
    make mbse
    python scripts/generate_mbse_diagrams.py
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from e2m2e.mbse import register_default_model
from e2m2e.mbse.architecture import ComponentRegistry
from e2m2e.mbse.diagrams import DiagramGenerator
from e2m2e.mbse.requirements import RequirementRegistry

PROJECT_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = PROJECT_ROOT / "docs" / "reference" / "mbse" / "generated"
MODEL_SOURCE_DIR = "e2m2e/mbse"
GENERATOR = "scripts/generate_mbse_diagrams.py"
MANIFEST_NAME = "manifest.json"


def _sha256(path: Path) -> str:
    """返回文件的 sha256 十六进制摘要。"""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 16), b""):
            digest.update(chunk)
    return digest.hexdigest()


def build_model() -> tuple[RequirementRegistry, ComponentRegistry]:
    """装配官方注册表，调用方负责生命周期。"""
    requirements = RequirementRegistry()
    components = ComponentRegistry()
    requirements.clear()
    components.clear()
    register_default_model(requirements, components)
    return requirements, components


def _generate_with(
    requirements: RequirementRegistry,
    components: ComponentRegistry,
    output_dir: Path,
) -> list[str]:
    """用给定注册表生成受管文档，并清掉目录里的残留文件。"""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    generated = DiagramGenerator(requirements=requirements, components=components).generate_all(
        str(output_dir)
    )

    keep = {Path(path).name for path in generated}
    for path in output_dir.iterdir():
        if path.is_file() and path.name not in keep and path.name != MANIFEST_NAME:
            path.unlink()
    return generated


def generate(output_dir: Path = OUTPUT_DIR) -> list[str]:
    """装配官方模型并生成受管文档，返回生成的文件路径。"""
    requirements, components = build_model()
    try:
        return _generate_with(requirements, components, output_dir)
    finally:
        requirements.clear()
        components.clear()


def _model_sources(project_root: Path) -> list[Path]:
    """模型源文件列表：mbse 子树的 Python 文件与生成器自身。"""
    return [
        *sorted((project_root / MODEL_SOURCE_DIR).rglob("*.py")),
        project_root / GENERATOR,
    ]


def write_manifest(output_dir: Path = OUTPUT_DIR, project_root: Path = PROJECT_ROOT) -> Path:
    """写出漂移清单，返回清单路径。"""
    output_dir = Path(output_dir)
    project_root = Path(project_root)
    manifest = {
        "generator": GENERATOR,
        "sources": {
            path.relative_to(project_root).as_posix(): _sha256(path)
            for path in _model_sources(project_root)
        },
        "artifacts": {
            path.name: _sha256(path)
            for path in sorted(output_dir.iterdir())
            if path.is_file() and path.name != MANIFEST_NAME
        },
    }
    manifest_path = output_dir / MANIFEST_NAME
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return manifest_path


def main() -> int:
    """生成受管文档与清单，打印需求覆盖与文件列表。"""
    requirements, components = build_model()
    try:
        report = requirements.coverage_report()
        component_count = len(components)
        generated = _generate_with(requirements, components, OUTPUT_DIR)
    finally:
        requirements.clear()
        components.clear()

    manifest_path = write_manifest()

    print(f"已注册 {report['total']} 条需求")
    print(f"已注册 {component_count} 个组件")
    print(f"追溯元数据完整率: {report['coverage_rate']:.1%}")
    for path in generated:
        print(f"已生成 {path}")
    print(f"已写入 {manifest_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
