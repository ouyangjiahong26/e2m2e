"""数学符号写法门禁的自测（issue #929）。

守护 ``scripts/check_math_symbols.py``：合成违规文本要能按 ``相对路径:行号: 标签``
逐条定位，放行字符不得误报，``CHANGELOG.md`` 只查未发布段，扫描面与
``scripts/check_doc_quotes.py`` 一致，全仓库当前状态必须过门（``main()`` 返回 0）。
fixture 中的被禁字符一律用 ``chr()`` 由码点构造，本文件自身也在门禁扫描范围内。
``scripts/`` 不是包，故用 ``importlib`` 按文件路径加载脚本。
"""

from __future__ import annotations

import importlib.util
import pathlib

import pytest

pytestmark = pytest.mark.aux

_REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
_SCRIPT = _REPO_ROOT / "scripts" / "check_math_symbols.py"
_QUOTES_SCRIPT = _REPO_ROOT / "scripts" / "check_doc_quotes.py"

GREEK_DELTA = chr(0x0394)
MINUS = chr(0x2212)
SUP_TWO = chr(0x00B2)
SUB_ZERO = chr(0x2080)
COMBINING_DOT = chr(0x0307)
MOON = chr(0x263E)
NORM = chr(0x2016)

ALLOWED = (
    chr(0x00B7)
    + chr(0x00D7)
    + chr(0x00B1)  # 中点、乘号、正负号
    + chr(0x2192)
    + chr(0x2014)
    + chr(0x2460)
    + chr(0x00BD)
    + chr(0x00B0)
)


def _load(path: pathlib.Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_GATE = _load(_SCRIPT, "check_math_symbols")


def test_clean_text_reports_nothing():
    text = (
        "Alpha 写 alpha，Delta v 写 Delta v，偏导写 partial，上下标写 _0 与 ^2。\n"
        f"放行字符：{ALLOWED}\n"
        'ASCII 直引号 "quoted" 与 ``code`` 也不是被禁字符。\n'
    )
    assert _GATE.violations_for("docs/clean.md", text) == []


def test_reports_symbols_with_line_numbers():
    text = (
        "第一行正常\n"
        f"希腊字母 {GREEK_DELTA} 与减号 {MINUS}\n"
        f"上标 {SUP_TWO} 与下标 {SUB_ZERO}\n"
        f"组合附标 x{COMBINING_DOT} 与天体符号 {MOON}\n"
        f"范数 {NORM}v{NORM}\n"
    )
    assert _GATE.violations_for("docs/x.md", text) == [
        f"docs/x.md:2: 希腊字母、数学运算符 希腊字母 {GREEK_DELTA} 与减号 {MINUS}",
        f"docs/x.md:3: 上下标、上标 上标 {SUP_TWO} 与下标 {SUB_ZERO}",
        f"docs/x.md:4: 组合附标、天体符号 组合附标 x{COMBINING_DOT} 与天体符号 {MOON}",
        f"docs/x.md:5: 范数符号 范数 {NORM}v{NORM}",
    ]


def test_orthographic_accented_letters_pass():
    # 法语与葡语的正字法字母，不是矢量记号。
    text = "".join(chr(cp) for cp in (0x00E2, 0x00EA, 0x00EE, 0x00F4, 0x00FB, 0x00FF))
    assert _GATE.violations_for("README_fr.md", text + "\n") == []


def test_precomposed_marked_letters_still_fail():
    for codepoint in (0x1E8B, 0x0177, 0x0125, 0x0117):
        violations = _GATE.violations_for("README.md", chr(codepoint) + "\n")
        assert violations, f"U+{codepoint:04X} 应命中"
        assert "拉丁附标字母" in violations[0]


def test_allowed_characters_pass_everywhere():
    text = f"叙述里的记号：{ALLOWED}\n"
    for rel in ("README.md", "docs/guide/transfer.md", "e2m2e/api/models/design.py"):
        assert _GATE.violations_for(rel, text) == []


def test_changelog_checks_unreleased_section_only():
    text = (
        "# Changelog\n"
        "\n"
        "## [Unreleased]\n"
        "\n"
        f"### CLEANUP\n"
        f"- 未发布条目用 {GREEK_DELTA} 写法\n"
        "\n"
        "## [5.10.0] - 2026-11-15\n"
        "\n"
        f"### FIX\n"
        f"- 已发布条目保留 {GREEK_DELTA} 写法\n"
    )
    assert _GATE.violations_for("CHANGELOG.md", text) == [
        f"CHANGELOG.md:6: 希腊字母 - 未发布条目用 {GREEK_DELTA} 写法",
    ]


def test_scan_surface_matches_quote_gate():
    quotes = _load(_QUOTES_SCRIPT, "check_doc_quotes")
    assert _GATE.SCAN_GLOBS == quotes.SCAN_GLOBS
    assert _GATE.SKIP_DIRS == quotes.SKIP_DIRS


def test_scan_surface_covers_named_carriers():
    rels = {p.relative_to(_REPO_ROOT).as_posix() for p in _GATE.scan_paths()}
    for required in (
        "CHANGELOG.md",
        "GLOSSARY.md",
        ".out-of-scope/stability-bifurcation-analysis.md",
        "docs/adr/0048-ephemeris-datum-gm-pairing.md",
        "e2m2e/algorithm/transfer/sims_flanagan.py",
        "tests/algorithm/transfer/test_sep.py",
        "scripts/diagnose_admissible_domain.py",
        "crates/e2m2e-integrators/src/multiple_shooting.rs",
        "examples/main_propagate.py",
        "tools/assets/README.md",
        "tools/assets/build-assets.mjs",
    ):
        assert required in rels, f"门禁扫描面缺 {required}"


def test_repo_tree_passes_gate():
    assert _GATE.main() == 0
