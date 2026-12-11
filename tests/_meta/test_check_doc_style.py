"""技术文本用词门禁的自测（issue #933）。

词表收三类词：生活化比喻与口语、说人与进度的管理与流程语汇、术语表各条“避免”行里
明确不再使用的写法。

守护 ``scripts/check_doc_style.py``：合成违规文本要能按 ``相对路径:行号`` 逐条定位，
并带命中词与建议替代，行内代码、中文弯引号内的引述与 ``CHANGELOG.md`` 已发布段
不命中，命令行命中时以非零码退出，扫描面与 ``check_doc_quotes.py``、
``check_math_symbols.py`` 一致，词表每条完整，全仓库当前状态必须通过门禁（``main()``
返回 0）。fixture 里的词表用词一律由码点构造，本文件自身也在门禁扫描范围内。
``scripts/`` 不是包，故用 ``importlib`` 按文件路径加载脚本。
"""

from __future__ import annotations

import importlib.util
import json
import pathlib
import shutil
import subprocess
import sys

import pytest

pytestmark = pytest.mark.aux

_REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
_SCRIPT = _REPO_ROOT / "scripts" / "check_doc_style.py"
_TERMS = _REPO_ROOT / "scripts" / "doc_style_terms.json"

# issue 点名的触发词由码点构造，替代写法与期望的报告标签按任务要求写成字面量。
LEDGER = chr(0x8BB0) + chr(0x8D26)
LEDGER_LABEL = LEDGER + "（改用 簿记、登记、坐标表示、坐标变换、换算项）"


def _load(path: pathlib.Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_GATE = _load(_SCRIPT, "check_doc_style")


def test_clean_text_reports_nothing():
    text = (
        "内核池在持锁簿记之前完成登记，随后释放锁。\n"
        "坐标表示经坐标变换换到目标帧，换算项逐项相加。\n"
    )
    assert _GATE.violations_for("docs/clean.md", text) == []


def test_reports_term_with_line_number_and_replacements():
    line = f"Python 侧 furnsh 发生在持锁{LEDGER}之前，簿记末位可能晚于池里实际生效的末位"
    text = f"第一行正常\n{line}\n"
    assert _GATE.violations_for("docs/adr/x.md", text) == [
        f"docs/adr/x.md:2: {LEDGER_LABEL} {line}"
    ]


def test_inline_code_and_quotation_are_exempt():
    """行内代码与中文弯引号内的引述是指称用词，不是使用它。"""
    for rel in ("docs/clean.md", "e2m2e/api/models/design.py"):
        text = (
            f"写成 `{LEDGER}` 时指称用词本身。\n"
            f"docstring 字面量 ``{LEDGER}`` 同样是指称。\n"
            f"引述他人原话：“这一步先{LEDGER}”。\n"
            f"嵌套引述：“外层‘先{LEDGER}’”。\n"
        )
        assert _GATE.violations_for(rel, text) == []

    # 同一行里豁免片段之外的命中照常上报，原文按整行打印。
    line = f"这一步做{LEDGER}，写成 `{LEDGER}` 或“{LEDGER}”只是指称"
    assert _GATE.violations_for("docs/x.md", line + "\n") == [f"docs/x.md:1: {LEDGER_LABEL} {line}"]


def test_ascii_quotes_are_not_quotation():
    """ASCII 直引号在源码里是字符串定界符，豁免它等于放过所有文案。"""
    line = f'message = "{LEDGER}失败"'
    assert _GATE.violations_for("e2m2e/api/models/design.py", line + "\n") == [
        f"e2m2e/api/models/design.py:1: {LEDGER_LABEL} {line}"
    ]


def test_quotation_may_wrap_across_lines():
    """硬折行的段落里引述可以跨行，到空行为止。"""
    wrapped = f"引述他人原话：“这一步先\n{LEDGER}，再登记”。\n"
    assert _GATE.violations_for("docs/x.md", wrapped) == []

    # 未闭合的引述到空行为止，空行之后的命中照常上报。
    line = f"另起一段写{LEDGER}"
    unclosed = f"引述开头：“没有收尾\n\n{line}\n"
    assert _GATE.violations_for("docs/x.md", unclosed) == [f"docs/x.md:3: {LEDGER_LABEL} {line}"]


def test_changelog_checks_unreleased_section_only():
    text = (
        "# Changelog\n"
        "\n"
        "## [Unreleased]\n"
        "\n"
        "### CLEANUP\n"
        f"- 未发布条目写{LEDGER}\n"
        "\n"
        "## [5.10.0] - 2026-11-15\n"
        "\n"
        "### FIX\n"
        f"- 已发布条目保留{LEDGER}写法\n"
    )
    assert _GATE.violations_for("CHANGELOG.md", text) == [
        f"CHANGELOG.md:6: {LEDGER_LABEL} - 未发布条目写{LEDGER}"
    ]


def test_cli_exits_nonzero_on_hit_and_zero_when_clean(tmp_path):
    """命令行是 make check 与 CI 调用的入口，调用方依赖的是它的退出码与报告。"""
    scripts = tmp_path / "scripts"
    scripts.mkdir()
    shutil.copy(_SCRIPT, scripts / _SCRIPT.name)
    shutil.copy(_TERMS, scripts / _TERMS.name)
    doc = tmp_path / "docs" / "x.md"
    doc.parent.mkdir()
    command = [sys.executable, str(scripts / _SCRIPT.name)]

    doc.write_text(f"第一行正常\n这一步先{LEDGER}\n", encoding="utf-8")
    run = subprocess.run(command, capture_output=True, text=True, encoding="utf-8")
    assert run.returncode == 1
    assert f"docs/x.md:2: {LEDGER_LABEL} 这一步先{LEDGER}" in run.stdout

    doc.write_text("这一步先做簿记\n", encoding="utf-8")
    run = subprocess.run(command, capture_output=True, text=True, encoding="utf-8")
    assert run.returncode == 0
    assert "通过" in run.stdout


def test_scan_surface_matches_sibling_gates():
    """扫描面、跳过目录与未发布段的判定规则同既有两个门禁逐项相等。"""
    scripts = _REPO_ROOT / "scripts"
    quotes = _load(scripts / "check_doc_quotes.py", "check_doc_quotes")
    math = _load(scripts / "check_math_symbols.py", "check_math_symbols")
    for sibling in (quotes, math):
        assert _GATE.SCAN_GLOBS == sibling.SCAN_GLOBS
        assert _GATE.SKIP_DIRS == sibling.SKIP_DIRS
    assert _GATE.SECTION_LIMIT == math.SECTION_LIMIT


def test_scan_surface_covers_rule_carriers():
    """写作要求落在这些文件里，扫描面漏掉它们条款就静默失效。"""
    rels = {p.relative_to(_REPO_ROOT).as_posix() for p in _GATE.scan_paths()}
    for required in (
        "AGENTS.md",
        "CONTRIBUTING.md",
        "CHANGELOG.md",
        "docs/agents/issue-tracker.md",
        "e2m2e/api/models/design.py",
        "crates/e2m2e-integrators/src/lib.rs",
        ".gitlab/merge_request_templates/default.md",
    ):
        assert required in rels, f"门禁扫描面缺 {required}"


def test_word_list_is_complete():
    """词表每条有用词、技术替代与说明，替代不再含词表用词，用词只收中文词。"""
    data = json.loads(_TERMS.read_text(encoding="utf-8"))
    terms = [entry["term"] for entry in data["terms"]]
    assert len(terms) == len(set(terms))
    for entry in data["terms"]:
        assert all("\u4e00" <= char <= "\u9fff" for char in entry["term"])
        assert entry["replacements"]
        assert entry["note"].strip()
        assert not any(term in repl for term in terms for repl in entry["replacements"])

    # issue 点名的触发词与五个替代写法都在词表里。
    ledger = next(entry for entry in data["terms"] if entry["term"] == LEDGER)
    assert {"簿记", "登记", "坐标表示", "坐标变换", "换算项"} <= set(ledger["replacements"])

    # 管理与流程语汇与术语表弃用的写法各至少一条在词表里，用码点构造以免本文件自命中。
    engineering = chr(0x53E3) + chr(0x5F84)
    terminology = chr(0x51C6) + chr(0x5468) + chr(0x671F)
    assert {engineering, terminology} <= set(terms)


def test_invalid_word_list_is_rejected(tmp_path):
    """词表残缺时门禁在加载期报出条目，不带着坏词表静默放行。"""
    ledger = json.loads(_TERMS.read_text(encoding="utf-8"))["terms"][0]
    broken = [
        (
            {"terms": [{**ledger, "replacements": [*ledger["replacements"], ledger["term"]]}]},
            "替代",
        ),
        ({"terms": [ledger, ledger]}, "重复"),
        ({"terms": [{**ledger, "note": " "}]}, "说明"),
        ({"terms": [{**ledger, "term": "bookkeeping"}]}, "中文"),
        ({}, "terms"),
        ({"terms": ["not-an-object"]}, "不是对象"),
        ({"terms": [{**ledger, "replacements": [*ledger["replacements"], 5]}]}, "替代"),
    ]
    for data, hint in broken:
        path = tmp_path / "terms.json"
        path.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")
        with pytest.raises(ValueError, match=hint):
            _GATE.load_terms(path)


def test_repo_tree_passes_gate():
    assert _GATE.main() == 0
