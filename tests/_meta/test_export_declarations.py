"""导出声明的架构约定测试（#797、#905）。

公共模块维护显式 ``__all__`` 是 AGENTS.md 的公共面约定：星号导入与
``__init__`` re-export 都以它为准，漏列名字会让调用方拿到残缺的面。
本文件固定曾经有缺口的约定：包根共享内核叶的导出声明，
``e2m2e.api.models`` 子包逐名 re-export 与 ``__all__`` 的一致性，以及
接口层导出约定模块的声明与实际使用是否一致。
"""

from __future__ import annotations

import ast
import importlib
import importlib.util
import pkgutil
from pathlib import Path

import pytest

from e2m2e import exceptions, integrators, spice_ext, status
from e2m2e.api import frames, models, tooling
from e2m2e.api.mcp import worker
from e2m2e.tools import logging as tools_logging

pytestmark = pytest.mark.aux

_SHARED_KERNEL_LEAVES = (exceptions, status, spice_ext, integrators)

# 接口层导出约定模块（#905）：这些模块的名字被传输层与任务入口跨模块导入，
# 声明漏列会让星号导入与再导出拿到残缺的面。
_EXPORT_CONTRACT_MODULES = (tooling, frames, worker, tools_logging)

# 只被本模块内部使用的约定模块：worker 的入口是子进程协议，包内没有地方
# 从它导入名字，跨模块扫描对它恒为空，改由“模块自定义的公开名字都在
# __all__ 里”覆盖。
_INTRAMURAL_MODULES = frozenset({worker.__name__})

_EXPECTED_EXPORTS = {
    tooling: {
        "ProgressCallback",
        "ToolInfo",
        "emit_progress",
        "mcp_exposed",
        "mcp_tools",
        "resolve_tool",
        "tool_inventory",
    },
    frames: {"FrameError", "MAGIC", "decode_frame", "encode_frame", "read_raw_frame"},
    worker: {"main", "restore_config", "run_request"},
    tools_logging: {"KeyValueFormatter", "configure_logging"},
}

_PACKAGE_ROOT = Path(__file__).resolve().parents[2] / "e2m2e"


def test_export_modules_declare_defined_names():
    """导出约定模块都显式声明 ``__all__``，且声明的名字都在模块里。"""
    for module in (*_SHARED_KERNEL_LEAVES, *_EXPORT_CONTRACT_MODULES):
        declared = getattr(module, "__all__", None)
        assert declared is not None, f"{module.__name__} 缺少 __all__"
        assert declared, f"{module.__name__} 的 __all__ 为空"
        for name in declared:
            assert hasattr(module, name), f"{module.__name__}.__all__ 含未定义名字 {name}"


def test_export_contract_modules_export_expected_names():
    """约定模块的 ``__all__`` 逐名固定，漏列或多列都会失败。"""
    for module, expected in _EXPECTED_EXPORTS.items():
        assert set(module.__all__) == expected, module.__name__


def test_cross_module_imports_are_declared():
    """包内跨模块导入的公开名字必须在来源模块的 ``__all__`` 里。

    期望值来自调用方实际导入的名字，而非被检查模块自身的声明，漏列
    会在真实导入点暴露，不需要逐模块手写名单。没有跨模块导入的模块按
    ``_INTRAMURAL_MODULES`` 改断言模块自定义的公开名字都在声明里。
    """
    imported = _imported_names()
    assert imported, f"跨模块导入扫描结果为空，未能读取 {_PACKAGE_ROOT}"
    for module in _EXPORT_CONTRACT_MODULES:
        declared = set(module.__all__)
        public = {name for name in vars(module) if not name.startswith("_")}
        if module.__name__ in _INTRAMURAL_MODULES:
            defined = {
                name
                for name, value in vars(module).items()
                if not name.startswith("_")
                and getattr(value, "__module__", None) == module.__name__
            }
            assert defined <= declared, (
                f"{module.__name__} 自定义的公开名字未在 __all__ 声明：{sorted(defined - declared)}"
            )
            continue
        undeclared = (imported.get(module.__name__, set()) & public) - declared
        assert not undeclared, (
            f"{module.__name__} 的名字被跨模块导入但未在 __all__ 声明：{sorted(undeclared)}"
        )


def test_exceptions_exports_exception_hierarchy():
    """exceptions 叶导出异常层次的三个公共类。"""
    assert set(exceptions.__all__) == {
        "E2M2EError",
        "RustExtensionUnavailableError",
        "PropagationFailure",
    }


def test_models_reexports_match_declared_exports():
    """models 子包的每个公开名字都在包级 ``__all__`` 里，且声明齐全。

    ``e2m2e.api.models`` 的约定是逐名 re-export 子模块公开面（模块
    docstring），子模块 ``__all__`` 与包级 ``__all__`` 任何一侧漏列都会
    让 ``from e2m2e.api.models import *`` 拿到残缺的面（#797）。
    """
    for info in pkgutil.iter_modules(models.__path__):
        submodule = importlib.import_module(f"{models.__name__}.{info.name}")
        for name in getattr(submodule, "__all__", []):
            assert name in models.__all__, f"{submodule.__name__} 的 {name} 未进包级 __all__"
    for name in models.__all__:
        assert name in vars(models), f"e2m2e.api.models.__all__ 含未定义名字 {name}"


def test_facade_class_and_module_are_removed():
    """公开面不再暴露门面类或门面模块。"""
    import e2m2e.api as api

    assert "Facade" not in api.__all__
    assert not hasattr(api, "Facade")
    assert importlib.util.find_spec("e2m2e.api.facade") is None


def _module_and_package(path: Path) -> tuple[str, str]:
    """由文件路径得到（模块名，所属包名）。``__init__.py`` 的模块名就是包名。"""
    parts = list(path.relative_to(_PACKAGE_ROOT.parent).with_suffix("").parts)
    if parts[-1] == "__init__":
        parts.pop()
        return ".".join(parts), ".".join(parts)
    return ".".join(parts), ".".join(parts[:-1])


def _imported_names() -> dict[str, set[str]]:
    """扫描包内全部 ``from ... import name``，按来源模块归集被导入的名字。"""
    imported: dict[str, set[str]] = {}
    for path in _PACKAGE_ROOT.rglob("*.py"):
        _, package = _module_and_package(path)
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if not isinstance(node, ast.ImportFrom) or node.module is None:
                continue
            if node.level:
                base = package.split(".")
                target = ".".join([*base[: len(base) - node.level + 1], node.module])
            else:
                target = node.module
            imported.setdefault(target, set()).update(
                alias.name for alias in node.names if alias.name != "*"
            )
    return imported
