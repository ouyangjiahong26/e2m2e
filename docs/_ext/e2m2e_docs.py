"""文档构建扩展：注入 Pydantic 字段描述，并把 docutils 告警限定在生成页之外。

参考层由 sphinx-autoapi 静态生成（ADR 0073）。autoapi 渲染模型时只输出类
docstring、字段名与类型标注，``Field(description=...)`` 的文本不进页面，单位
与取值因此缺失。本扩展在 ``source-read`` 阶段改写 autoapi 生成的 rst，把描述
补到字段条目下。构建机不安装项目本体，解析走源码 AST，不导入任何模块。

docutils 告警有两类来源：手写页面里的 reST 缺陷，以及 autoapi 直接渲染
algorithm 层 Google 风格 docstring 造成的断行。前者必须暴露，后者属 docstring
内容问题，改写范围是算法层的几十个源文件，不属于本站配置。全局压制会让手写
页面的缺陷一并消失，因此改为按路径过滤：只丢弃生成页的 docutils 告警。
"""

from __future__ import annotations

import ast
import logging
import re
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from sphinx.application import Sphinx

try:  # 构建时走 Sphinx 的告警管线，-W 与 suppress_warnings 才看得到
    from sphinx.util import logging as _sphinx_logging

    logger = _sphinx_logging.getLogger(__name__)
except ImportError:  # 单元测试不装 Sphinx
    logger = logging.getLogger(__name__)

_CLASS_DIRECTIVE = re.compile(r"^(?P<indent>[ ]*)\.\. py:class:: (?P<name>[A-Za-z_][\w.]*)")
# autoapi 3.8 对类字段写裸名，个别版本与手写页会写成 ``类名.字段``，两种都认。
_ATTRIBUTE_DIRECTIVE = re.compile(
    r"^(?P<indent>[ ]*)\.\. py:attribute:: (?P<qualified>[A-Za-z_][\w.]*)\s*$"
)
_ATTRIBUTE_OPTIONS = (":type:", ":value:")

_DESCRIPTIONS_ATTR = "_e2m2e_field_descriptions"
_MISSING_ATTR = "_e2m2e_missing_descriptions"


def _field_call(node: ast.stmt) -> tuple[str, ast.Call] | None:
    """模型类体内形如 ``name: T = Field(...)`` 的字段声明。"""
    if not isinstance(node, ast.AnnAssign) or not isinstance(node.target, ast.Name):
        return None
    call = node.value
    if not isinstance(call, ast.Call):
        return None
    func = call.func
    callee = func.id if isinstance(func, ast.Name) else getattr(func, "attr", None)
    if callee != "Field":
        return None
    return node.target.id, call


def _string_keyword(call: ast.Call, keyword: str, constants: dict[str, str]) -> str | None:
    """取调用处关键字参数的字符串字面量，非字面量返回 ``None``。"""
    for item in call.keywords:
        if item.arg != keyword:
            continue
        return _static_text(item.value, constants)
    return None


_StaticValue = str | tuple[str, ...] | dict[str, str]


def _static_text(node: ast.expr, constants: dict[str, _StaticValue]) -> str | None:
    """静态求值一个字符串表达式，求不出返回 ``None``。"""
    value = _static_value(node, constants)
    if isinstance(value, str):
        text = value.strip()
        return text or None
    return None


def _static_value(node: ast.expr, constants: dict[str, _StaticValue]) -> _StaticValue | None:
    """静态求值描述表达式，求不出返回 ``None``。

    覆盖字面量、同模块常量、只用这两类拼成的 f-string，以及取值集合的两种
    写法：``"/".join(_VALUES)`` 与 ``MappingProxyType({...})`` 的键。模型里
    ``description=f"设计类型：{_ORBIT_TYPE_VALUES_TEXT}"`` 依赖它们。
    """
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
            # 只用到键（join 的取值集合），值不可静态求值时留空，不让整张表失效。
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
    """模块顶层的静态常量，供描述表达式求值。"""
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


def collect_field_descriptions(models_root: Path) -> dict[str, dict[str, str | None]]:
    """静态解析模型源码，返回 ``{类名: {字段名: 描述或 None}}``。

    只登记用 ``Field(...)`` 声明的字段，值取不到时为 ``None``，注入侧据此把
    缺描述的字段报出来。纯注解字段（不写 ``Field``）不进表，那类字段的描述
    回填是独立工作，见 #904 对请求模型的处理。
    """
    descriptions: dict[str, dict[str, str | None]] = {}
    for path in sorted(models_root.rglob("*.py")):
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        except SyntaxError:  # pragma: no cover - 源码不可解析时由其他门禁暴露
            logger.warning("解析模型源码失败：%s", path, exc_info=True)
            continue
        constants = _module_constants(tree)
        for node in ast.walk(tree):
            if not isinstance(node, ast.ClassDef):
                continue
            fields: dict[str, str | None] = {}
            for stmt in node.body:
                extracted = _field_call(stmt)
                if extracted is None:
                    continue
                field_name, call = extracted
                fields[field_name] = _string_keyword(call, "description", constants)
            if fields:
                descriptions.setdefault(node.name, {}).update(fields)
    return descriptions


def _escape_description(text: str) -> str:
    """描述按 reST 段落注入，竖线会被解析成替换引用，转义后按字面显示。

    模型描述里有 ``max|y|``、``|z|`` 这类写法，不转义时生成页出现
    ``Undefined substitution`` 报告，而这类告警正被生成页过滤器丢弃。
    """
    return text.replace("|", r"\|")


def inject_field_descriptions(
    text: str,
    descriptions: dict[str, dict[str, str | None]],
) -> tuple[str, list[str]]:
    """把字段描述写进 autoapi 生成的 rst，返回改写结果与缺描述的字段。

    属性指令与所属类靠缩进与出现顺序关联。描述插在 ``:type:``／``:value:``
    选项之后、原有空行之前。
    """
    lines = text.splitlines()
    rewritten: list[str] = []
    missing: list[str] = []
    current_class: str | None = None
    index = 0
    while index < len(lines):
        line = lines[index]
        class_match = _CLASS_DIRECTIVE.match(line)
        if class_match:
            current_class = class_match.group("name").rsplit(".", 1)[-1]
            rewritten.append(line)
            index += 1
            continue
        attribute_match = _ATTRIBUTE_DIRECTIVE.match(line)
        if attribute_match is None or current_class is None:
            rewritten.append(line)
            index += 1
            continue

        qualified = attribute_match.group("qualified")
        owner, _, field_name = qualified.rpartition(".")
        if owner and owner.rsplit(".", 1)[-1] != current_class:
            rewritten.append(line)
            index += 1
            continue

        block = [line]
        lookahead = index + 1
        while lookahead < len(lines) and lines[lookahead].strip().startswith(_ATTRIBUTE_OPTIONS):
            block.append(lines[lookahead])
            lookahead += 1

        indent = f"{attribute_match.group('indent')}   "
        known = descriptions.get(current_class)
        if known is None or field_name not in known:
            # 纯注解字段与 pydantic 的类级属性不在表里，本扩展管不到，不算缺失。
            rewritten.extend(block)
            index = lookahead
            continue
        description = known[field_name]
        if description is not None:
            block.extend(["", f"{indent}{_escape_description(description)}", ""])
        else:
            missing.append(f"{current_class}.{field_name}")

        rewritten.extend(block)
        index = lookahead

    result = "\n".join(rewritten)
    if text.endswith("\n"):
        result += "\n"
    return result, missing


class GeneratedPageDocutilsFilter(logging.Filter):
    """丢弃生成页产生的 docutils 告警，手写页面照常报告。"""

    def __init__(self, generated_root: Path) -> None:
        super().__init__()
        self._generated_root = generated_root.resolve()

    def filter(self, record: logging.LogRecord) -> bool:
        if getattr(record, "type", "") != "docutils":
            return True
        location = getattr(record, "location", "") or ""
        if not location:
            return True
        candidate = Path(location)
        if not candidate.is_absolute():
            candidate = self._generated_root.parent / candidate
        try:
            resolved = candidate.resolve()
        except OSError:  # pragma: no cover - 路径不可解析时按手写页处理
            return True
        return self._generated_root not in resolved.parents


def _resolve_path(app: Sphinx, configured: str) -> Path:
    path = Path(configured)
    return path if path.is_absolute() else Path(app.confdir) / path


def _load_descriptions(app: Sphinx) -> None:
    configured = app.config.e2m2e_models_root
    if not configured:
        setattr(app, _DESCRIPTIONS_ATTR, {})
        return
    models_root = _resolve_path(app, configured)
    setattr(app, _DESCRIPTIONS_ATTR, collect_field_descriptions(models_root))


def _attach_warning_filter(app: Sphinx) -> None:
    generated_root = Path(app.srcdir) / "autoapi"
    warning_filter = GeneratedPageDocutilsFilter(generated_root)
    for handler in logging.getLogger("sphinx").handlers:
        if any(isinstance(item, GeneratedPageDocutilsFilter) for item in handler.filters):
            continue
        # 放在最前面：`-W` 时 Sphinx 会先挂 _RaiseOnWarningFilter，排在其后
        # 就永远轮不到过滤，告警在到达本过滤器前已经抛出。
        handler.filters.insert(0, warning_filter)


def _on_source_read(app: Sphinx, docname: str, source: list[str]) -> None:
    # 只在模型页注入：类名是描述表的键，跨包同名类会被误注入。
    if not docname.startswith("autoapi/e2m2e/api/models/"):
        return
    descriptions = getattr(app, _DESCRIPTIONS_ATTR, None)
    if not descriptions:
        return
    text, missing = inject_field_descriptions(source[0], descriptions)
    if missing:
        seen = getattr(app, _MISSING_ATTR, None)
        if seen is None:
            seen = set()
            setattr(app, _MISSING_ATTR, seen)
        seen.update(missing)
    source[0] = text


def _report_missing(app: Sphinx, exception: Exception | None) -> None:
    missing = getattr(app, _MISSING_ATTR, None)
    if not missing:
        return
    logger.warning(
        "以下字段没有 Field(description=...) 字面量，参考页只显示类型：%s",
        ", ".join(sorted(missing)),
    )


def setup(app: Sphinx) -> dict[str, object]:
    app.add_config_value("e2m2e_models_root", "", "env")
    app.connect("builder-inited", _load_descriptions)
    app.connect("builder-inited", _attach_warning_filter)
    app.connect("source-read", _on_source_read)
    app.connect("build-finished", _report_missing)
    # source-read 会把缺失字段累积在 app 上供 build-finished 汇总，并行读时
    # 各 worker 的累积不回传，因此声明不并行读。构建规模不需要 -j。
    return {"version": "1.0", "parallel_read_safe": False, "parallel_write_safe": True}
