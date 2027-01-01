"""请求值域接口已移除的架构门禁（#918）。

`valid_ranges` 及其响应模型、序列化模型删除后，包里不再有对应模块与导出，
只服务导出的类方法一并移除，调用方文档也不再把它当作接口。本文件把这条
约定固定下来，防止删除后被重新引入。
"""

from __future__ import annotations

import importlib
import importlib.util
from pathlib import Path

import pytest

pytestmark = pytest.mark.aux

_REPO = Path(__file__).resolve().parents[2]

_NAMESPACES = ("e2m2e.orbit", "e2m2e.coordinate", "e2m2e.catalog")

_REMOVED_MODULES = tuple(f"{namespace}.valid_ranges" for namespace in _NAMESPACES)

_REMOVED_EXPORTS = {
    "e2m2e.orbit": ("valid_ranges", "RangeSpec", "ValidRangesResponse"),
    "e2m2e.orbit.models": ("RangeSpec", "ValidRangesResponse"),
    "e2m2e.coordinate": ("valid_ranges", "RangeSpec", "ValidRangesResponse"),
    "e2m2e.coordinate.models": ("RangeSpec", "ValidRangesResponse"),
    "e2m2e.catalog": ("valid_ranges", "RangeSpec", "ValidRangesResponse"),
    "e2m2e.catalog.models": ("RangeSpec", "ValidRangesResponse"),
}

_REMOVED_METHODS = {
    "e2m2e.orbit.models.design": {
        "ResolvedOrbitDesignRequest": ("valid_range_contexts",),
        "OrbitDesignTaskRequest": ("valid_range_contexts",),
    },
    "e2m2e.orbit.models.family": {
        "ResolvedOrbitFamilySpec": ("valid_range_contexts",),
        "OrbitFamilySpec": ("valid_range_contexts",),
    },
    "e2m2e.orbit.models.orbit_design": {
        "OrbitFamilyTaskRequest": ("valid_range_contexts",),
    },
    "e2m2e.orbit.models.quasi_dro": {
        "BuiltinDroSeed": ("valid_ranges",),
        "QuasiDroDesignRequest": (
            "valid_ranges",
            "valid_options",
            "valid_ranges_for_branch",
            "field_units",
        ),
        "QuasiDroContinuationRequest": (
            "valid_ranges",
            "valid_options",
            "valid_ranges_for_branch",
            "field_units",
        ),
    },
}

# 校验器仍然调用的范围接口，删除导出时不得一并删掉。
_KEPT_METHODS = {
    "e2m2e.orbit.models.design": {
        "ResolvedOrbitDesignRequest": ("valid_ranges", "field_units"),
    },
    "e2m2e.orbit.models.family": {
        "ResolvedOrbitFamilySpec": ("valid_ranges", "valid_options", "field_units"),
    },
}

_CALLER_DOCS = (
    *sorted((_REPO / "docs" / "guide").glob("*.md")),
    _REPO / "docs" / "reference" / "index.md",
    *sorted(_REPO.glob("README*.md")),
)


@pytest.mark.parametrize("module", _REMOVED_MODULES)
def test_valid_ranges_module_is_gone(module: str) -> None:
    """值域导出模块在三个命名空间下都不再可导入。"""
    assert importlib.util.find_spec(module) is None


@pytest.mark.parametrize("module", sorted(_REMOVED_EXPORTS))
def test_valid_ranges_names_are_not_exported(module: str) -> None:
    """接口层与模型包不再导出值域函数与它的两个模型。"""
    imported = importlib.import_module(module)
    for name in _REMOVED_EXPORTS[module]:
        assert name not in imported.__all__, f"{module}.__all__ 仍列 {name}"
        assert not hasattr(imported, name), f"{module} 仍暴露 {name}"


@pytest.mark.parametrize("module", sorted(_REMOVED_METHODS))
def test_export_only_methods_are_gone(module: str) -> None:
    """只服务导出的类方法不再存在。"""
    imported = importlib.import_module(module)
    for class_name, methods in _REMOVED_METHODS[module].items():
        owner = getattr(imported, class_name)
        for method in methods:
            assert not hasattr(owner, method), f"{class_name} 仍有 {method}"


@pytest.mark.parametrize("module", sorted(_KEPT_METHODS))
def test_validator_range_methods_stay(module: str) -> None:
    """校验器调用的范围接口保留。"""
    imported = importlib.import_module(module)
    for class_name, methods in _KEPT_METHODS[module].items():
        owner = getattr(imported, class_name)
        for method in methods:
            assert hasattr(owner, method), f"{class_name} 缺少 {method}"


@pytest.mark.parametrize("path", _CALLER_DOCS, ids=lambda path: str(path.relative_to(_REPO)))
def test_caller_docs_do_not_present_valid_ranges(path: Path) -> None:
    """调用方文档不再把值域清单当作接口。"""
    assert "valid_ranges" not in path.read_text(encoding="utf-8"), (
        f"{path.name} 仍提到 valid_ranges"
    )
