"""e2m2e.integrators 扩展符号单一来源的架构元测试（#911）。

装载表是扩展符号的唯一来源：装载循环、公共面与模块属性都从它派生。
本文件固定三件事：表内名字都能解析、公共面与表一致、模块内直接调用的
动态名字都进过表。
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

from e2m2e import integrators

pytestmark = pytest.mark.aux

_SOURCE = Path(integrators.__file__)


def test_extension_table_has_no_duplicates():
    """表内名字唯一，重复项说明新增符号时抄错了一处。"""
    names = integrators._EXTENSION_SYMBOLS
    assert len(names) == len(set(names))


def test_every_extension_symbol_resolves():
    """扩展可导入时，表内每个名字都绑定到非 None 对象。"""
    pytest.importorskip("e2m2e._integrators")
    missing = [
        name for name in integrators._EXTENSION_SYMBOLS if getattr(integrators, name, None) is None
    ]
    assert not missing, f"扩展缺少符号或表内名字拼写有误：{missing}"


def test_public_surface_matches_table():
    """``__all__`` 恰好是表内公开名字加上模块自己定义的入口。"""
    expected = {
        name
        for name in integrators._EXTENSION_SYMBOLS
        if not name.startswith("_") and name not in integrators._RAW_ONLY_SYMBOLS
    } | set(integrators._PYTHON_EXPORTS)
    assert set(integrators.__all__) == expected
    assert len(integrators.__all__) == len(expected)


def test_public_names_are_defined():
    """``__all__`` 里每个名字都能取到，模块级 ``__getattr__`` 不掩盖漏装载。"""
    assert [name for name in integrators.__all__ if not hasattr(integrators, name)] == []


def test_raw_only_symbols_stay_out_of_public_surface():
    """算法层按属性读取的原始符号不进公共面。"""
    assert not set(integrators._RAW_ONLY_SYMBOLS) & set(integrators.__all__)


def test_normalized_bindings_are_public_extension_symbols():
    """规范化绑定的名字来自装载表，绑定后保留原名与文档。"""
    for symbol, doc, _transform in integrators._NORMALIZED_BINDINGS:
        assert symbol in integrators._EXTENSION_SYMBOLS
        assert symbol in integrators.__all__
        bound = getattr(integrators, symbol)
        assert bound.__name__ == symbol
        assert bound.__doc__ == doc


def test_module_locals_dynamic_names_come_from_table():
    """模块内直接调用的动态符号都由装载表提供。"""
    tree = ast.parse(_SOURCE.read_text(encoding="utf-8"))
    declared: set[str] = set()
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.If)
            and isinstance(node.test, ast.Name)
            and node.test.id == "TYPE_CHECKING"
        ):
            declared = {stmt.target.id for stmt in node.body if isinstance(stmt, ast.AnnAssign)}
    assert declared, "缺少模块内动态符号的类型声明块"
    undeclared = declared - set(integrators._EXTENSION_SYMBOLS)
    assert not undeclared, f"类型声明块里的名字没有进装载表：{undeclared}"


def _module_name(path: Path, root: Path) -> str:
    """文件对应的模块名（``__init__.py`` 归到包本身）。"""
    parts = list(path.relative_to(root.parent).with_suffix("").parts)
    if parts[-1] == "__init__":
        parts.pop()
    return ".".join(parts)


def _absolute_module(node: ast.ImportFrom, module: str, is_package: bool) -> str:
    """把 ``ImportFrom`` 的模块解析成绝对模块名。

    相对 import 按文件所在包换算 ``level``，避免子包里 ``from ..integrators``
    指向别处时被误判成门面引用。
    """
    if node.level == 0:
        return node.module or ""
    package = module if is_package else module.rpartition(".")[0]
    parts = package.split(".") if package else []
    up = node.level - 1
    if up:
        parts = parts[:-up] if up < len(parts) else []
    if node.module:
        parts = [*parts, node.module]
    return ".".join(parts)


def _integrators_aliases(tree: ast.Module, module: str, is_package: bool) -> set[str]:
    """文件里绑定到 ``e2m2e.integrators`` 模块的名字。"""
    names: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name == "e2m2e.integrators" and alias.asname:
                    names.add(alias.asname)
        elif isinstance(node, ast.ImportFrom):
            target = _absolute_module(node, module, is_package)
            if target != "e2m2e":
                continue
            for alias in node.names:
                if alias.name == "integrators":
                    names.add(alias.asname or "integrators")
    return names


def _is_integrators_attribute(node: ast.Attribute) -> bool:
    """``e2m2e.integrators.<name>`` 或别名 ``<alias>.<name>`` 两种形态。"""
    if isinstance(node.value, ast.Name):
        return False
    return (
        isinstance(node.value, ast.Attribute)
        and isinstance(node.value.value, ast.Name)
        and node.value.value.id == "e2m2e"
        and node.value.attr == "integrators"
    )


def test_package_references_stay_inside_the_table():
    """包内对门面的导入名与属性名都落在装载表或本模块入口里。

    模块级 ``__getattr__`` 让公共名字对类型检查器一律取 ``Any``，导入侧的
    拼写错误不再有静态检查，这条扫描把该检查补回来。绝对 import、包内相对
    import 与 ``from ... import integrators`` 三种写法都要覆盖。
    """
    allowed = set(integrators._EXTENSION_SYMBOLS) | set(integrators._PYTHON_EXPORTS)
    root = Path(integrators.__file__).parent
    problems: list[str] = []
    checked = 0
    for path in sorted(root.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        module = _module_name(path, root)
        is_package = path.name == "__init__.py"
        aliases = _integrators_aliases(tree, module, is_package)
        for node in ast.walk(tree):
            if (
                isinstance(node, ast.ImportFrom)
                and _absolute_module(node, module, is_package) == "e2m2e.integrators"
            ):
                for alias in node.names:
                    if alias.name == "*":
                        continue
                    checked += 1
                    if alias.name not in allowed:
                        problems.append(f"{path}: 导入 {alias.name}")
            elif isinstance(node, ast.Attribute):
                is_alias = isinstance(node.value, ast.Name) and node.value.id in aliases
                if not (is_alias or _is_integrators_attribute(node)):
                    continue
                checked += 1
                if node.attr not in allowed:
                    problems.append(f"{path}:{node.lineno} 访问 {node.attr}")
    assert checked, "扫描没有命中任何门面引用，用例失去意义"
    assert not problems, problems
