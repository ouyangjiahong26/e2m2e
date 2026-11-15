"""参考层字段描述的构建期注入契约测试（#923）。

ADR 0073 决策 5：站点参考层的字段语义由构建期扩展静态解析
``Field(description=...)`` 注入，不手写。本文件钉住四件事：每个公开请求
模型的字段都有字面量描述、注入只写目标字段条目、缺描述的字段被列出而不是
静默跳过、docutils 告警过滤只放过手写页面。
"""

from __future__ import annotations

import ast
import importlib.util
import logging
from pathlib import Path
from types import ModuleType

import pytest

pytestmark = pytest.mark.aux

_REPO = Path(__file__).resolve().parents[2]
_EXTENSION = _REPO / "docs" / "_ext" / "e2m2e_docs.py"
_MODELS_ROOT = _REPO / "e2m2e" / "api" / "models"

# 取自 autoapi 3.8.1 对 e2m2e.api.models.design 的真实输出（保留原缩进与空行）。
_SAMPLE_PAGE = """.. py:class:: DesignOrbitRequest(/, **data: Any)

   Bases: :py:obj:`e2m2e.api.models.shared._ApiModel`


   任务轨道设计输入。

   duration 统一用秒。


   .. py:attribute:: orbit_type
      :type:  str
      :value: None



   .. py:attribute:: amplitude
      :type:  float | None
      :value: None
"""


def _load_extension() -> ModuleType:
    spec = importlib.util.spec_from_file_location("e2m2e_docs", _EXTENSION)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _field_declared_classes() -> dict[str, list[str]]:
    """静态列出模型源码里用 ``Field(...)`` 声明的字段。"""
    classes: dict[str, list[str]] = {}
    for path in sorted(_MODELS_ROOT.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if not isinstance(node, ast.ClassDef):
                continue
            fields = [
                stmt.target.id
                for stmt in node.body
                if isinstance(stmt, ast.AnnAssign)
                and isinstance(stmt.target, ast.Name)
                and isinstance(stmt.value, ast.Call)
                and getattr(stmt.value.func, "id", getattr(stmt.value.func, "attr", "")) == "Field"
            ]
            classes.setdefault(node.name, []).extend(fields)
    return classes


def test_every_field_declaration_has_static_description():
    """模型源码里每个 ``Field(...)`` 声明都能被静态取到描述，请求与响应一视同仁。"""
    module = _load_extension()
    descriptions = module.collect_field_descriptions(_MODELS_ROOT)
    classes = _field_declared_classes()
    assert classes, "模型源码里没有找到模型类"

    missing = [
        f"{class_name}.{field_name}"
        for class_name, field_names in classes.items()
        for field_name in field_names
        if descriptions.get(class_name, {}).get(field_name) is None
    ]
    assert not missing, "字段声明缺少可静态解析的 Field(description=...)：\n" + "\n".join(missing)


def test_collect_resolves_module_constant_fstrings(tmp_path: Path):
    """描述由同模块常量拼成的 f-string 时仍能静态取到取值集合。"""
    module = _load_extension()
    models_root = tmp_path / "models"
    models_root.mkdir()
    (models_root / "sample.py").write_text(
        "from pydantic import BaseModel, Field\n"
        '_VALUES = "dro/halo"\n'
        "class SampleRequest(BaseModel):\n"
        '    orbit_type: str = Field(description=f"设计类型：{_VALUES}")\n'
        '    literal: str = Field(description="字面量")\n',
        encoding="utf-8",
    )

    descriptions = module.collect_field_descriptions(models_root)

    assert descriptions["SampleRequest"]["orbit_type"] == "设计类型：dro/halo"
    assert descriptions["SampleRequest"]["literal"] == "字面量"


def test_collect_registers_class_with_unresolvable_descriptions(tmp_path: Path):
    """描述取不到时字段登记为 None，调用方据此告警而不是静默跳过。"""
    module = _load_extension()
    models_root = tmp_path / "models"
    models_root.mkdir()
    (models_root / "sample.py").write_text(
        "from pydantic import BaseModel, Field\n"
        "def _text() -> str:\n"
        '    return "动态"\n'
        "class SampleRequest(BaseModel):\n"
        "    orbit_type: str = Field(description=_text())\n",
        encoding="utf-8",
    )

    descriptions = module.collect_field_descriptions(models_root)

    assert descriptions == {"SampleRequest": {"orbit_type": None}}


def test_injection_writes_description_under_attribute():
    """描述写进对应属性条目，原有类型与取值行保留。"""
    module = _load_extension()
    descriptions = {
        "DesignOrbitRequest": {
            "orbit_type": "轨道类型（``dro``／``halo``）",
            "amplitude": "振幅（km）",
        }
    }

    text, missing = module.inject_field_descriptions(_SAMPLE_PAGE, descriptions)

    assert not missing
    assert ":type:  str" in text
    assert "轨道类型（``dro``／``halo``）" in text
    block = text.split(".. py:attribute:: orbit_type", 1)[1].split(".. py:attribute::", 1)[0]
    assert ":type:  str" in block
    assert "轨道类型" in block


def test_injection_skips_undeclared_fields():
    """属性不在描述表里时原样保留，也不登记，纯注解字段属这一类。"""
    module = _load_extension()
    text, missing = module.inject_field_descriptions(
        _SAMPLE_PAGE, {"DesignOrbitRequest": {"orbit_type": "轨道类型"}}
    )

    assert missing == []
    assert text.count("py:attribute::") == _SAMPLE_PAGE.count("py:attribute::")


def test_injection_accepts_qualified_attribute_name():
    """写成 ``类名.字段`` 的属性指令同样能注入，且不改其它类的条目。"""
    module = _load_extension()
    page = _SAMPLE_PAGE.replace(
        ".. py:attribute:: amplitude",
        ".. py:attribute:: DesignOrbitRequest.amplitude",
    ).replace(
        ".. py:attribute:: orbit_type",
        ".. py:attribute:: OtherRequest.orbit_type",
    )

    text, missing = module.inject_field_descriptions(
        page, {"DesignOrbitRequest": {"amplitude": "振幅（km）", "orbit_type": "轨道类型"}}
    )

    assert "振幅（km）" in text
    assert "轨道类型" not in text
    assert missing == []


def test_injection_reports_fields_without_description_value():
    """字段声明了却没有可求值的描述时，登记为缺失。"""
    module = _load_extension()

    text, missing = module.inject_field_descriptions(
        _SAMPLE_PAGE, {"DesignOrbitRequest": {"orbit_type": None, "amplitude": None}}
    )

    assert text == _SAMPLE_PAGE
    assert missing == ["DesignOrbitRequest.orbit_type", "DesignOrbitRequest.amplitude"]


def test_injection_reports_response_fields_and_skips_config():
    """响应模型的缺失字段同样登记，pydantic 的类级属性不登记。"""
    module = _load_extension()
    page = (
        ".. py:class:: SampleResponse\n\n"
        "   .. py:attribute:: items\n"
        "      :type:  list\n"
        "      :value: None\n\n"
        "   .. py:attribute:: model_config\n"
        "      :type:  dict\n"
        "      :value: None\n"
    )

    text, missing = module.inject_field_descriptions(page, {"SampleResponse": {"items": None}})

    assert text == page
    assert missing == ["SampleResponse.items"]


def test_injection_ignores_unknown_classes():
    """不在描述表里的类原样保留，不产生缺失记录。"""
    module = _load_extension()
    text, missing = module.inject_field_descriptions(
        _SAMPLE_PAGE, {"OtherModel": {"orbit_type": "x"}}
    )

    assert text == _SAMPLE_PAGE
    assert missing == []


def test_injection_escapes_substitution_marks():
    """描述里的竖线转义，避免被解析成 reST 替换引用。"""
    module = _load_extension()

    text, _ = module.inject_field_descriptions(
        _SAMPLE_PAGE,
        {"DesignOrbitRequest": {"amplitude": "一个周期内 max|y|", "orbit_type": "轨道类型"}},
    )

    assert r"max\|y\|" in text
    assert "max|y|" not in text


def _record(tmp_path: Path, location: Path, warning_type: str = "docutils") -> logging.LogRecord:
    record = logging.LogRecord("sphinx", logging.WARNING, __file__, 1, "问题", None, None)
    record.type = warning_type
    record.location = str(location)
    return record


def test_warning_filter_drops_generated_pages_only(tmp_path: Path):
    """生成页的 docutils 告警被丢弃，手写页面照常报告。"""
    module = _load_extension()
    generated_root = tmp_path / "autoapi"
    generated_page = generated_root / "e2m2e" / "algorithm" / "index.rst"
    handwritten_page = tmp_path / "guide" / "concepts.rst"
    handwritten_page.parent.mkdir(parents=True, exist_ok=True)
    handwritten_page.write_text("", encoding="utf-8")
    generated_page.parent.mkdir(parents=True, exist_ok=True)
    generated_page.write_text("", encoding="utf-8")

    warning_filter = module.GeneratedPageDocutilsFilter(generated_root)

    assert warning_filter.filter(_record(tmp_path, generated_page)) is False
    assert warning_filter.filter(_record(tmp_path, handwritten_page)) is True
    assert warning_filter.filter(_record(tmp_path, generated_page, warning_type="autoapi")) is True
