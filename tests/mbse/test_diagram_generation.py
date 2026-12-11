"""MBSE 图表与受管生成文档的测试。"""

from __future__ import annotations

from pathlib import Path

import pytest

from e2m2e.mbse.architecture import ComponentRegistry
from e2m2e.mbse.diagrams import DiagramGenerator
from e2m2e.mbse.requirements import RequirementRegistry

pytestmark = pytest.mark.aux

GENERATED_DOCUMENTS = {
    "bdd-data.md",
    "bdd-numerical.md",
    "bdd-algorithm.md",
    "bdd-api.md",
    "bdd-tools.md",
    "requirements.md",
    "traceability-matrix.md",
}


def test_generator_preserves_explicit_empty_registries(tmp_path):
    """显式传入的空模型不会被默认注册表替换。"""
    requirements = RequirementRegistry()
    components = ComponentRegistry()

    generator = DiagramGenerator(requirements=requirements, components=components)

    assert generator.requirements is requirements
    assert generator.components is components
    assert generator.generate_all(str(tmp_path)) == []


def test_default_model_generates_documented_artifacts(mbse_model, tmp_path):
    """默认模型生成带标题的 Mermaid 图表和追溯矩阵。"""
    requirements, components = mbse_model
    generator = DiagramGenerator(requirements=requirements, components=components)

    generated = {Path(path).name for path in generator.generate_all(str(tmp_path))}

    assert generated == GENERATED_DOCUMENTS
    for filename in generated:
        content = (tmp_path / filename).read_text(encoding="utf-8")
        assert content.startswith("---\ntitle: ")
        assert "\n# " in content
    assert "classDiagram" in (tmp_path / "bdd-data.md").read_text(encoding="utf-8")
    assert "requirementDiagram" in (tmp_path / "requirements.md").read_text(encoding="utf-8")
    assert "| Requirement ID |" in (tmp_path / "traceability-matrix.md").read_text(encoding="utf-8")


def test_regeneration_is_byte_identical(mbse_model, tmp_path):
    """同一模型两次生成同名文件，内容逐字节一致。"""
    requirements, components = mbse_model
    first, second = tmp_path / "first", tmp_path / "second"

    for target in (first, second):
        DiagramGenerator(requirements=requirements, components=components).generate_all(str(target))

    names = sorted(path.name for path in first.iterdir())
    assert names == sorted(path.name for path in second.iterdir())
    for name in names:
        assert (first / name).read_bytes() == (second / name).read_bytes()


def test_api_block_definition_lists_every_interface_surface(mbse_model):
    """接口层 BDD 列出执行核心、三种传输、轨道库与分区分析。"""
    requirements, components = mbse_model

    diagram = DiagramGenerator(requirements=requirements, components=components).generate_bdd("api")

    for name in ("OrbitDesignFacade", "ToolExecutionCore", "Catalog", "Spatiography"):
        assert f"class {name} {{" in diagram
    assert "OrbitDesignFacade --> Catalog : uses" in diagram
    assert "OrbitDesignFacade --> Spatiography : uses" in diagram
    assert "ToolExecutionCore --> OrbitDesignFacade : uses" in diagram
    for transport in ("CLI", "MCPServer", "SidecarTransport"):
        assert f"{transport} --> ToolExecutionCore : uses" in diagram
