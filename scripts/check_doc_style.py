"""技术文本的用词检查：生活化比喻、管理与流程语汇和术语表弃用的写法（issue #933）。

判据见 AGENTS.md 的写作要求与 CONTRIBUTING.md 的 Body writing conventions：技术文本不用生活化
比喻，概念按 GLOSSARY.md 的术语用词，必要时直接叙述技术关系。词表是独立数据文件
``scripts/doc_style_terms.json``，每条给出不再使用的词、按语境区分的技术替代与一句
说明，准入规则写在文件的 ``policy`` 里。

扫描范围与 ``check_doc_quotes.py``、``check_math_symbols.py`` 的 ``SCAN_GLOBS`` 相同，
元测试守护三处保持一致。``scripts/`` 不是包，各门禁脚本自持扫描面，不跨脚本导入。
``CHANGELOG.md`` 只检查 ``## [Unreleased]`` 段，已发布条目是不可变历史。

豁免四类：行内代码（反引号围起的片段）、中文弯引号内的引述、英文原文（词表只收
中文词，英文文本不产生命中）与已发布段。引述在同一段落内可以跨行，到空行为止。
围栏代码块与源码文件逐行检查整行，命中一律失败，不设告警级别。

``violations_for`` 为纯函数，供 ``tests/_meta/test_check_doc_style.py`` 直接调用。
"""

from __future__ import annotations

import json
import pathlib
import re
import sys
from typing import NamedTuple

ROOT = pathlib.Path(__file__).resolve().parents[1]

# 词表数据文件（相对仓库根）。
TERMS_REL = "scripts/doc_style_terms.json"

# 扫描面（相对仓库根）。与 check_doc_quotes.py 的 SCAN_GLOBS 保持一致。
SCAN_GLOBS: tuple[str, ...] = (
    "*.md",
    "NOTICE",
    "docs/**/*.md",
    "docs/**/*.rst",
    "docs/**/*.py",
    ".out-of-scope/**/*.md",
    "e2m2e/**/*.py",
    "tests/**/*.py",
    "scripts/**/*.py",
    "crates/**/*.rs",
    "crates/**/README.md",
    "examples/**/*.py",
    "tools/**/*.md",
    "tools/**/*.mjs",
    ".github/**/*.md",
    ".github/workflows/*.yml",
    "ci/**/*.md",
    "ci/**/*.py",
    "ci/**/*.sh",
)

# 不参与扫描的目录名（构建输出与依赖安装目录），逐段比对。
SKIP_DIRS: frozenset[str] = frozenset({"_build", "node_modules"})

# 只检查未发布段的文件：已发布条目不可变。
SECTION_LIMIT: dict[str, str] = {"CHANGELOG.md": "## [Unreleased]"}


class Term(NamedTuple):
    """一条词表条目：不再使用的词、按语境区分的技术替代与说明。"""

    term: str
    replacements: tuple[str, ...]
    note: str


def load_terms(path: pathlib.Path) -> list[Term]:
    """读取词表数据文件，返回按文件顺序排列的条目。

    词表残缺时报 ``ValueError`` 并指出条目：缺少 ``terms`` 列表或条目不是对象，缺少
    用词、技术替代或说明，用词不是中文词或重复出现，或某个技术替代仍含词表用词，
    照它改写会再次命中。
    """
    data = json.loads(path.read_text(encoding="utf-8"))
    entries = data.get("terms") if isinstance(data, dict) else None
    if not isinstance(entries, list):
        raise ValueError("词表缺少 terms 列表")
    terms: list[Term] = []
    for entry in entries:
        if not isinstance(entry, dict):
            raise ValueError(f"词表第 {len(terms) + 1} 条不是对象：{entry!r}")
        term = entry.get("term", "")
        where = f"词表第 {len(terms) + 1} 条 {term!r}"
        if not isinstance(term, str) or not term.strip():
            raise ValueError(f"{where} 缺少用词")
        if not all("\u4e00" <= char <= "\u9fff" for char in term):
            raise ValueError(f"{where} 用词须是中文词")
        if term in [item.term for item in terms]:
            raise ValueError(f"{where} 用词重复")
        replacements = entry.get("replacements", [])
        if not isinstance(replacements, list) or not replacements:
            raise ValueError(f"{where} 缺少技术替代")
        bad = [item for item in replacements if not isinstance(item, str) or not item.strip()]
        if bad:
            raise ValueError(f"{where} 的技术替代含非字符串或空白项 {bad!r}")
        note = entry.get("note", "")
        if not isinstance(note, str) or not note.strip():
            raise ValueError(f"{where} 缺少说明")
        terms.append(Term(term, tuple(replacements), note))
    listed = [item.term for item in terms]
    for item in terms:
        bad = [repl for repl in item.replacements if any(term in repl for term in listed)]
        if bad:
            raise ValueError(f"词表条目 {item.term!r} 的技术替代 {bad} 仍含词表用词")
    return terms


TERMS: list[Term] = load_terms(ROOT / TERMS_REL)


def _scan_lines(rel: str, text: str) -> list[tuple[int, str]]:
    """返回参与检查的 (行号, 行内容)，行号从 1 起，按文件原样。"""
    lines = text.splitlines()
    heading = SECTION_LIMIT.get(rel)
    if heading is None:
        return list(enumerate(lines, 1))
    start = next((i for i, line in enumerate(lines) if line.strip() == heading), None)
    if start is None:
        return list(enumerate(lines, 1))
    end = next(
        (i for i in range(start + 1, len(lines)) if lines[i].startswith("## [")),
        len(lines),
    )
    return [(i + 1, lines[i]) for i in range(start, end)]


# 行内代码：反引号串围起的片段，结束串与开始串等长（Markdown 与 RST 字面量同形）。
_INLINE_CODE = re.compile(r"(?<!`)(`+)(?!`)(.+?)(?<!`)\1(?!`)")
# 引述：中文弯引号成对，弯单引号可以嵌在弯双引号内。
_QUOTES: dict[str, str] = {"“": "”", "‘": "’"}


def _prose_lines(lines: list[str]) -> list[str]:
    """返回去掉行内代码与引述后的各行，供词表匹配。

    引述在同一段落内可以跨行，硬折行的正文因此不会把跨行的引述当成命中。引述到
    空行为止，未闭合的引述只影响它所在的段落。
    """
    prose: list[str] = []
    closing = ""
    for line in lines:
        if not line.strip():
            closing = ""
        masked: list[str] = []
        for char in _INLINE_CODE.sub(" ", line):
            if closing:
                if char == closing:
                    closing = ""
            elif char in _QUOTES:
                closing = _QUOTES[char]
            else:
                masked.append(char)
        prose.append("".join(masked))
    return prose


def violations_for(rel: str, text: str) -> list[str]:
    """返回 ``rel`` 内容的违规行列表（``相对路径:行号: 标签 内容``）。"""
    scanned = _scan_lines(rel, text)
    # 全文不含词表用词的文件直接跳过，逐字符处理只留给少数文件。
    if not any(entry.term in text for entry in TERMS):
        return []
    violations: list[str] = []
    for (lineno, line), masked in zip(
        scanned, _prose_lines([line for _, line in scanned]), strict=True
    ):
        for entry in TERMS:
            if entry.term in masked:
                label = f"{entry.term}（改用 {'、'.join(entry.replacements)}）"
                violations.append(f"{rel}:{lineno}: {label} {line.strip()}")
    return violations


def check_file(path: pathlib.Path) -> list[str]:
    """返回该文件违规行列表（``相对路径:行号: 标签 内容``）。"""
    rel = path.relative_to(ROOT).as_posix()
    return violations_for(rel, path.read_text(encoding="utf-8"))


def scan_paths() -> list[pathlib.Path]:
    """返回扫描面内待检文件（绝对路径，排序去重）。"""
    paths: set[pathlib.Path] = set()
    for pattern in SCAN_GLOBS:
        paths.update(ROOT.glob(pattern))
    return sorted(p for p in paths if p.is_file() and not SKIP_DIRS.intersection(p.parts))


def main() -> int:
    violations: list[str] = []
    for path in scan_paths():
        violations.extend(check_file(path))
    if violations:
        print("文档与注释的用词违规（判据见 AGENTS.md 写作要求）：")
        for violation in violations:
            print(f"  {violation}")
        print(f"整改规则见 AGENTS.md 写作要求，词表与准入规则在 {TERMS_REL}。")
        return 1
    print("文档用词检查通过（词表内用词无残留）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
