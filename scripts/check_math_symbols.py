"""代码与文档的数学符号写法检查（issue #929）。

判据见 GLOSSARY.md 的符号写法一节：注释、docstring、文档注释与运行期文案里的
数学符号改用 ASCII 名称，例如希腊字母写名称、偏导写 partial、上下标写 _ 与 ^、
天体符号写 earth / moon / sun。放行中文叙述里作记号的乘号（U+00D7）、中点
（U+00B7）、正负号（U+00B1）、箭头、破折号与上标数字之外的单位符号。

扫描范围与 ``scripts/check_doc_quotes.py`` 的 ``SCAN_GLOBS`` 相同，元测试守护
两处保持一致。``CHANGELOG.md`` 只检查 ``## [Unreleased]`` 段，已发布条目是不可
变历史。``violations_for`` 为纯函数，供 ``tests/_meta/test_check_math_symbols.py``
直接调用。

被禁字符在本脚本内一律用码点构造（脚本自身也在扫描范围内），标签按字符区划分
为希腊字母、数学运算符、上下标、组合附标、拉丁附标字母、天体符号与微符号。

拉丁附标字母一条只收加点、加横与字母上加号的预组合字母，用于记号时改写成
`x_dot`、`Y_bar`、`h_hat`。带抑扬符的拉丁字母（U+00E2、U+00EA、U+00EE、
U+00F4、U+00FB 及其大写 U+00C2、U+00CA、U+00CE、U+00D4、U+00DB）与带分音符的
U+00FF 不在此列：它们既是法语与葡语等语言的正字法字母，也不出现在矢量帽记号的
常用写法中，公式里的帽仍由组合附标 U+0302 与 U+0125、U+015C、U+0177 一类预组合
字母承载。
"""

from __future__ import annotations

import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]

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

# 拉丁附标字母（导数、矢量记号，如 x 加点、z 加横）。按码点列出。只收拉丁扩展
# 附加字母，带抑扬符与分音符的拉丁字母属法语、葡语等语言的正字法，不收。
_LATIN_MARKED_CODEPOINTS: tuple[int, ...] = (
    0x1E02,
    0x1E0B,
    0x1E1F,
    0x1E41,
    0x1E57,
    0x1E58,
    0x1E59,
    0x1E60,
    0x1E86,
    0x1E8B,
    0x1E8C,
    0x1E8D,
    0x1E8E,
    0x1E8F,
    0x1E91,
    0x017C,
    0x0177,
    0x015C,
    0x0125,
    0x0121,
    0x010A,
    0x0232,
    0x0117,
)


def _build_banned() -> dict[str, str]:
    banned: dict[str, str] = {}

    def add_range(lo: int, hi: int, label: str) -> None:
        for codepoint in range(lo, hi + 1):
            banned[chr(codepoint)] = label

    add_range(0x0370, 0x03FF, "希腊字母")
    banned[chr(0x00B5)] = "微符号"
    add_range(0x2200, 0x22FF, "数学运算符")
    add_range(0x2070, 0x209F, "上下标")
    for codepoint in (0x00B2, 0x00B3, 0x00B9):
        banned[chr(codepoint)] = "上标"
    add_range(0x1D2C, 0x1D6A, "上下标")
    banned[chr(0x2C7C)] = "上下标"
    banned[chr(0x00F7)] = "数学运算符"
    banned[chr(0x02B2)] = "上下标"
    add_range(0x0300, 0x036F, "组合附标")
    add_range(0x20D0, 0x20FF, "组合附标")
    for codepoint in _LATIN_MARKED_CODEPOINTS:
        banned[chr(codepoint)] = "拉丁附标字母"
    for codepoint in (0x263E, 0x2609):
        banned[chr(codepoint)] = "天体符号"
    banned[chr(0x2016)] = "范数符号"
    return banned


BANNED: dict[str, str] = _build_banned()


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


def violations_for(rel: str, text: str) -> list[str]:
    """返回 ``rel`` 内容的违规行列表（``相对路径:行号: 标签 内容``）。"""
    violations: list[str] = []
    for lineno, line in _scan_lines(rel, text):
        labels: list[str] = []
        for char, label in BANNED.items():
            if char in line and label not in labels:
                labels.append(label)
        if labels:
            violations.append(f"{rel}:{lineno}: {'、'.join(labels)} {line.strip()}")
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
        print("数学符号写法违规（改用 ASCII 名称，判据见 GLOSSARY.md 符号写法）：")
        for violation in violations:
            print(f"  {violation}")
        print("改写规则见 GLOSSARY.md 符号写法一节。")
        return 1
    print("数学符号检查通过（禁用字符集无残留）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
