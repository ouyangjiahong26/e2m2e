"""生成在线文档的参考层与术语表。

参考层由源码 docstring 与 Pydantic 字段描述静态生成，构建机不导入 e2m2e 本体，
也不执行任何模块代码。生成的文件写入 ``docs/reference/api/`` 与 ``docs/glossary.md``，
两者都在 ``.gitignore`` 里，每次构建前重新生成，不存在站点与源码两份事实。

用法：``python scripts/gen_docs.py``。
"""

from __future__ import annotations

import ast
import re
import shutil
import textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "e2m2e"
OUTPUT = ROOT / "docs" / "reference" / "api"
GLOSSARY = ROOT / "GLOSSARY.md"
GLOSSARY_PAGE = ROOT / "docs" / "glossary.md"

# 站点收录范围与 Sphinx 时期一致：mbse 是独立子系统，data 是常数与内核目录。
SKIP_PARTS = {"mbse", "data", "__pycache__"}
SKIP_FILES = {"_rust_abi.py"}

_ROLE_RE = re.compile(r":(?:class|meth|func|mod|attr|data|exc|obj|doc|ref):`([^`]+)`")
_CODE_DIRECTIVE_RE = re.compile(r"^\.\.\s+code-block::\s*(\w+)\s*$")
_ADMONITION_RE = re.compile(r"^\.\.\s+(note|warning|tip|important)::\s*(.*)$")


# ---------------------------------------------------------------------------
# 静态字符串求值：模型描述里大量使用模块常量与 f-string。
# ---------------------------------------------------------------------------

_StaticValue = str | tuple[str, ...] | dict[str, str]


def _static_value(node: ast.expr, constants: dict[str, _StaticValue]) -> _StaticValue | None:
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    if isinstance(node, ast.Name):
        return constants.get(node.id)
    if isinstance(node, ast.Tuple | ast.List):
        items: list[str] = []
        for element in node.elts:
            resolved = _static_value(element, constants)
            if not isinstance(resolved, str):
                return None
            items.append(resolved)
        return tuple(items)
    if isinstance(node, ast.Dict):
        mapping: dict[str, str] = {}
        for key, item in zip(node.keys, node.values, strict=True):
            if key is None:
                return None
            resolved_key = _static_value(key, constants)
            if not isinstance(resolved_key, str):
                return None
            resolved_item = _static_value(item, constants)
            mapping[resolved_key] = resolved_item if isinstance(resolved_item, str) else ""
        return mapping
    if isinstance(node, ast.Call):
        func = node.func
        if (
            isinstance(func, ast.Attribute)
            and func.attr == "join"
            and isinstance(func.value, ast.Constant)
            and isinstance(func.value.value, str)
            and len(node.args) == 1
        ):
            joined = _static_value(node.args[0], constants)
            if isinstance(joined, dict):
                joined = tuple(joined)
            if isinstance(joined, tuple):
                return func.value.value.join(joined)
            return None
        if isinstance(func, ast.Name) and func.id == "MappingProxyType" and len(node.args) == 1:
            return _static_value(node.args[0], constants)
        return None
    if isinstance(node, ast.JoinedStr):
        parts: list[str] = []
        for value in node.values:
            if isinstance(value, ast.Constant) and isinstance(value.value, str):
                parts.append(value.value)
                continue
            if isinstance(value, ast.FormattedValue):
                resolved = _static_value(value.value, constants)
                if not isinstance(resolved, str):
                    return None
                parts.append(resolved)
                continue
            return None
        return "".join(parts)
    return None


def _module_constants(tree: ast.Module) -> dict[str, _StaticValue]:
    constants: dict[str, _StaticValue] = {}
    for node in tree.body:
        if isinstance(node, ast.Assign):
            targets = [target for target in node.targets if isinstance(target, ast.Name)]
            value = node.value
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            targets = [node.target]
            value = node.value
        else:
            continue
        if value is None:
            continue
        resolved = _static_value(value, constants)
        if resolved is None:
            continue
        for target in targets:
            constants[target.id] = resolved
    return constants


def _field_description(call: ast.Call, constants: dict[str, _StaticValue]) -> str | None:
    for keyword in call.keywords:
        if keyword.arg != "description":
            continue
        resolved = _static_value(keyword.value, constants)
        if isinstance(resolved, str):
            text = " ".join(resolved.split())
            return text or None
    return None


def collect_field_descriptions(models_root: Path) -> dict[str, dict[str, str | None]]:
    """静态解析模型源码，返回 ``{类名: {字段名: 描述或 None}}``。

    与生成器使用同一套静态求值，供 ``tests/_meta`` 核对每个 ``Field(...)``
    声明的描述都能取到，不导入任何模型。
    """
    descriptions: dict[str, dict[str, str | None]] = {}
    for path in sorted(models_root.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        constants = _module_constants(tree)
        for node in ast.walk(tree):
            if not isinstance(node, ast.ClassDef):
                continue
            fields: dict[str, str | None] = {}
            for statement in node.body:
                if not isinstance(statement, ast.AnnAssign):
                    continue
                if not isinstance(statement.target, ast.Name):
                    continue
                value = statement.value
                if not isinstance(value, ast.Call):
                    continue
                callee = getattr(value.func, "id", None) or getattr(value.func, "attr", None)
                if callee != "Field":
                    continue
                fields[statement.target.id] = _field_description(value, constants)
            if fields:
                descriptions.setdefault(node.name, {}).update(fields)
    return descriptions


# ---------------------------------------------------------------------------
# 源码模型
# ---------------------------------------------------------------------------


class Module:
    """一个源码模块的静态视图。"""

    def __init__(self, path: Path) -> None:
        self.path = path
        self.relative = path.relative_to(SOURCE)
        self.tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        self.constants = _module_constants(self.tree)
        self.name = self._module_name()

    def _module_name(self) -> str:
        parts = list(self.relative.with_suffix("").parts)
        if parts[-1] == "__init__":
            parts.pop()
        return ".".join(["e2m2e", *parts])

    @property
    def output_path(self) -> Path:
        parts = list(self.relative.parts)
        if parts[-1] == "__init__.py":
            parts[-1] = "index.md"
        else:
            parts[-1] = parts[-1].replace(".py", ".md")
        return OUTPUT / "e2m2e" / Path(*parts)


def _iter_modules() -> list[Module]:
    modules: list[Module] = []
    for path in sorted(SOURCE.rglob("*.py")):
        relative = path.relative_to(SOURCE)
        if any(part in SKIP_PARTS for part in relative.parts):
            continue
        if path.name in SKIP_FILES:
            continue
        modules.append(Module(path))
    return modules


class ClassInfo:
    def __init__(self, module: Module, node: ast.ClassDef) -> None:
        self.module = module
        self.node = node
        self.name = node.name
        self.fields = _class_fields(module, node)


def _class_fields(
    module: Module, node: ast.ClassDef
) -> list[tuple[str, str | None, str, str | None]]:
    fields: list[tuple[str, str | None, str, str | None]] = []
    for statement in node.body:
        if not isinstance(statement, ast.AnnAssign):
            continue
        if not isinstance(statement.target, ast.Name):
            continue
        name = statement.target.id
        annotation = ast.unparse(statement.annotation)
        value = statement.value
        if isinstance(value, ast.Call) and getattr(value.func, "id", None) == "Field":
            positional = [
                arg
                for arg in value.args
                if not isinstance(arg, ast.Constant) or arg.value is not Ellipsis
            ]
            default_node = positional[0] if positional else None
            for keyword in value.keywords:
                if keyword.arg == "default":
                    default_node = keyword.value
            description = _field_description(value, module.constants)
            if default_node is None:
                factory = next(
                    (keyword for keyword in value.keywords if keyword.arg == "default_factory"),
                    None,
                )
                default = f"工厂 {ast.unparse(factory.value)}" if factory is not None else "必填"
            else:
                default = ast.unparse(default_node)
        else:
            description = None
            default = ast.unparse(value) if value is not None else "必填"
        fields.append((name, annotation, default, description))
    return fields


def _collect_classes(modules: list[Module]) -> dict[str, ClassInfo]:
    classes: dict[str, ClassInfo] = {}
    for module in modules:
        for node in module.tree.body:
            if isinstance(node, ast.ClassDef):
                classes[node.name] = ClassInfo(module, node)
    return classes


def _all_fields(
    info: ClassInfo,
    classes: dict[str, ClassInfo],
    seen: set[str] | None = None,
) -> list[tuple[str, str | None, str, str | None]]:
    seen = set() if seen is None else seen
    if info.name in seen:
        return []
    seen.add(info.name)
    merged: list[tuple[str, str | None, str, str | None]] = []
    for base in info.node.bases:
        base_name = ast.unparse(base)
        base_info = classes.get(base_name)
        if base_info is not None:
            merged.extend(_all_fields(base_info, classes, seen))
    existing = {field[0] for field in merged}
    merged.extend(field for field in info.fields if field[0] not in existing)
    return merged


# ---------------------------------------------------------------------------
# Markdown 渲染
# ---------------------------------------------------------------------------


def _escape_vue(text: str) -> str:
    """代码块之外转义 Vue 插值语法，避免 docstring 里的 ``{{`` 被当成模板。"""
    parts = text.split("```")
    for index in range(0, len(parts), 2):
        parts[index] = parts[index].replace("{{", "&#123;&#123;")
    return "```".join(parts)


def _is_block_line(line: str) -> bool:
    return not line.strip() or line.startswith((" ", "\t"))


def _docstring_to_markdown(docstring: str | None) -> str:
    if not docstring:
        return ""
    text = textwrap.dedent(docstring).strip()
    lines = text.splitlines()
    rendered: list[str] = []
    index = 0
    while index < len(lines):
        line = lines[index]
        code = _CODE_DIRECTIVE_RE.match(line.strip())
        if code is not None:
            index += 1
            block: list[str] = []
            while index < len(lines) and _is_block_line(lines[index]):
                block.append(lines[index])
                index += 1
            body = textwrap.dedent("\n".join(block)).strip("\n")
            rendered.append(f"```{code.group(1)}")
            rendered.append(body)
            rendered.append("```")
            continue
        admonition = _ADMONITION_RE.match(line.strip())
        if admonition is not None:
            kind = {"note": "tip", "warning": "warning", "tip": "tip", "important": "tip"}[
                admonition.group(1)
            ]
            title = admonition.group(2).strip()
            index += 1
            block = []
            while index < len(lines) and _is_block_line(lines[index]):
                block.append(lines[index])
                index += 1
            body = textwrap.dedent("\n".join(block)).strip()
            rendered.append(f"::: {kind}{(' ' + title) if title else ''}")
            rendered.append(body)
            rendered.append(":::")
            rendered.append("")
            continue
        rendered.append(line)
        index += 1
    text = "\n".join(rendered)
    text = _ROLE_RE.sub(lambda match: f"`{match.group(1)}`", text)
    text = re.sub(r"``([^`]+)``", r"`\1`", text)
    return text.strip()


def _signature(node: ast.FunctionDef | ast.AsyncFunctionDef) -> str:
    prefix = "async def" if isinstance(node, ast.AsyncFunctionDef) else "def"
    args = ast.unparse(node.args)
    returns = f" -> {ast.unparse(node.returns)}" if node.returns is not None else ""
    return f"{prefix} {node.name}({args}){returns}"


def _is_public(name: str) -> bool:
    return not name.startswith("_")


def _render_function(node: ast.FunctionDef | ast.AsyncFunctionDef) -> list[str]:
    lines = [f"## `{node.name}`", "", "```python", _signature(node), "```", ""]
    docstring = _docstring_to_markdown(ast.get_docstring(node))
    if docstring:
        lines.extend([docstring, ""])
    return lines


def _render_class(info: ClassInfo, classes: dict[str, ClassInfo]) -> list[str]:
    bases = [ast.unparse(base) for base in info.node.bases]
    lines: list[str] = [f"## `{info.name}`", ""]
    if bases:
        lines.extend([f"继承：{', '.join(f'`{base}`' for base in bases)}", ""])
    docstring = _docstring_to_markdown(ast.get_docstring(info.node))
    if docstring:
        lines.extend([docstring, ""])
    fields = _all_fields(info, classes)
    if fields:
        lines.extend(["**字段**", ""])
        for name, annotation, default, description in fields:
            detail = f"`{name}`"
            if annotation:
                suffix = f"`{annotation}`"
                if default == "必填":
                    detail += f"（{suffix}，必填）"
                else:
                    detail += f"（{suffix}，缺省 `{default}`）"
            if description:
                detail += f"：{description}"
            lines.append(f"- {detail}")
        lines.append("")
    methods = [
        node
        for node in info.node.body
        if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef) and _is_public(node.name)
    ]
    for method in methods:
        lines.extend([f"### `{method.name}`", "", "```python", _signature(method), "```", ""])
        method_doc = _docstring_to_markdown(ast.get_docstring(method))
        if method_doc:
            lines.extend([method_doc, ""])
    return lines


def _render_module(module: Module, classes: dict[str, ClassInfo]) -> str:
    lines: list[str] = [
        "---",
        f"title: {module.name}",
        "---",
        "",
        f"# `{module.name}`",
        "",
    ]
    docstring = _docstring_to_markdown(ast.get_docstring(module.tree))
    if docstring:
        lines.extend([docstring, ""])
    for node in module.tree.body:
        if isinstance(node, ast.ClassDef) and _is_public(node.name):
            lines.extend(_render_class(ClassInfo(module, node), classes))
        elif isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef) and _is_public(node.name):
            lines.extend(_render_function(node))
    return "\n".join(lines).rstrip() + "\n"


# ---------------------------------------------------------------------------
# 术语表与入口
# ---------------------------------------------------------------------------


def _write_glossary() -> None:
    text = GLOSSARY.read_text(encoding="utf-8").strip()
    lines = text.splitlines()
    if lines and lines[0].startswith("# "):
        title = lines[0][2:].strip()
        lines = lines[1:]
    else:
        title = "术语表"
    body = "\n".join(lines).lstrip()
    GLOSSARY_PAGE.write_text(f"---\ntitle: {title}\n---\n\n{body}\n", encoding="utf-8")


def main() -> None:
    modules = _iter_modules()
    classes = _collect_classes(modules)
    if OUTPUT.exists():
        shutil.rmtree(OUTPUT)
    for module in modules:
        path = module.output_path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(_escape_vue(_render_module(module, classes)), encoding="utf-8")
    _write_glossary()
    print(f"参考层 {len(modules)} 个模块写入 {OUTPUT}")


if __name__ == "__main__":
    main()
