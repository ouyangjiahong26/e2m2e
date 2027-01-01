"""参考层生成约定测试。

参考层由 ``scripts/gen_docs.py`` 在构建时从源码 docstring 与
``Field(description=...)`` 静态生成。本文件固定三件事：每个字段描述都能静态
取到、生成的页面带真实签名与字段说明、文档字符串里的 reST 角色转成行内代码。
"""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
from types import ModuleType

import pytest

pytestmark = pytest.mark.aux

_REPO = Path(__file__).resolve().parents[2]
_GENERATOR = _REPO / "scripts" / "gen_docs.py"
_MODEL_ROOTS = (
    _REPO / "e2m2e" / "orbit" / "models",
    _REPO / "e2m2e" / "coordinate" / "models",
    _REPO / "e2m2e" / "catalog" / "models",
    _REPO / "e2m2e" / "_core" / "models",
)


def _load_generator() -> ModuleType:
    spec = importlib.util.spec_from_file_location("gen_docs", _GENERATOR)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _field_declared_classes() -> dict[str, list[str]]:
    """静态列出模型源码里用 ``Field(...)`` 声明的字段。"""
    classes: dict[str, list[str]] = {}
    paths = [path for root in _MODEL_ROOTS for path in sorted(root.rglob("*.py"))]
    for path in paths:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if not isinstance(node, ast.ClassDef):
                continue
            fields = [
                statement.target.id
                for statement in node.body
                if isinstance(statement, ast.AnnAssign)
                and isinstance(statement.target, ast.Name)
                and isinstance(statement.value, ast.Call)
                and getattr(statement.value.func, "id", getattr(statement.value.func, "attr", ""))
                == "Field"
            ]
            classes.setdefault(node.name, []).extend(fields)
    return classes


def test_every_field_declaration_has_static_description():
    """模型源码里每个 ``Field(...)`` 声明都能静态取到描述。"""
    generator = _load_generator()
    descriptions: dict[str, dict[str, str | None]] = {}
    for root in _MODEL_ROOTS:
        for class_name, fields in generator.collect_field_descriptions(root).items():
            descriptions.setdefault(class_name, {}).update(fields)
    classes = _field_declared_classes()
    assert classes, "模型源码里没有找到模型类"

    missing = [
        f"{class_name}.{field_name}"
        for class_name, field_names in classes.items()
        for field_name in field_names
        if descriptions.get(class_name, {}).get(field_name) is None
    ]
    assert not missing, "字段声明缺少可静态解析的 Field(description=...)：\n" + "\n".join(missing)


def test_generated_reference_contains_signatures_and_field_descriptions(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """生成结果带真实函数签名与模型字段描述，而不是空壳页面。"""
    generator = _load_generator()
    output = tmp_path / "api"
    monkeypatch.setattr(generator, "OUTPUT", output)
    monkeypatch.setattr(generator, "GLOSSARY_PAGE", tmp_path / "glossary.md")

    generator.main()

    page = output / "e2m2e" / "orbit" / "models" / "design.md"
    text = page.read_text(encoding="utf-8")
    assert "## `OrbitDesignTaskRequest`" in text
    assert "`amplitude_out`" in text
    assert "面外振幅" in text

    design_page = (output / "e2m2e" / "orbit" / "design_orbit.md").read_text(encoding="utf-8")
    assert "def design_orbit(" in design_page


def test_rst_roles_become_inline_code():
    generator = _load_generator()
    rendered = generator._docstring_to_markdown("见 :class:`TimeFrameSystem` 与 ``design_orbit``。")

    assert rendered == "见 `TimeFrameSystem` 与 `design_orbit`。"
