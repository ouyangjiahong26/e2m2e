"""许可证声明门禁的自测（issue #885）。

守护 ``scripts/check_licenses.py``：核对 LICENSE、NOTICE 与 pyproject.toml 的
许可声明一致，检查运行时直接依赖、可选 extra、Rust workspace 直接依赖与
内嵌组件的声明覆盖。用例在临时目录复制仓库的许可文件与清单后构造正反例，
并核对门禁已接入 Makefile、CI 的 gates 作业与维护者文档。
"""

from __future__ import annotations

import ast
import importlib.util
import pathlib
import re
import shutil
import subprocess
import sys

import pytest
import tomllib

pytestmark = pytest.mark.aux

_REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
_SCRIPT = _REPO_ROOT / "scripts" / "check_licenses.py"
_TREE_FILES = ("LICENSE", "NOTICE", "pyproject.toml", "Cargo.toml")


def _load_gate():
    spec = importlib.util.spec_from_file_location("check_licenses", _SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_GATE = _load_gate()


def _copy_tree(root: pathlib.Path) -> None:
    for name in _TREE_FILES:
        shutil.copy2(_REPO_ROOT / name, root / name)
    cargo = tomllib.loads((_REPO_ROOT / "Cargo.toml").read_text(encoding="utf-8"))
    for member in cargo["workspace"]["members"]:
        source = _REPO_ROOT / member / "Cargo.toml"
        target = root / member / "Cargo.toml"
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)


def _replace(path: pathlib.Path, old: str, new: str) -> None:
    text = path.read_text(encoding="utf-8")
    assert old in text
    path.write_text(text.replace(old, new, 1), encoding="utf-8")


def _without_notice_section(root: pathlib.Path, title: str) -> None:
    path = root / "NOTICE"
    text = path.read_text(encoding="utf-8")
    pattern = re.compile(
        r"^" + re.escape(title) + r"\n-+\n.*?(?=^[^\n]+\n-+\n|\Z)", re.MULTILINE | re.DOTALL
    )
    updated, count = pattern.subn("", text)
    assert count == 1
    path.write_text(updated, encoding="utf-8")


def test_repository_passes_the_gate():
    """当前仓库的 LICENSE、NOTICE、清单与依赖声明一致。"""
    assert _GATE.violations(_REPO_ROOT) == []


def test_clean_synthetic_tree_passes(tmp_path):
    _copy_tree(tmp_path)
    assert _GATE.violations(tmp_path) == []


def test_missing_runtime_dependency_is_reported(tmp_path):
    _copy_tree(tmp_path)
    _replace(
        tmp_path / "pyproject.toml",
        '"r2s2>=0.1.0",',
        '"r2s2>=0.1.0",\n    "requests>=2.31",',
    )

    problems = _GATE.violations(tmp_path)

    assert any("requests" in problem and "NOTICE" in problem for problem in problems)
    assert any("pyproject.toml [project] dependencies" in problem for problem in problems)


def test_missing_optional_extra_dependency_is_reported(tmp_path):
    _copy_tree(tmp_path)
    _replace(
        tmp_path / "pyproject.toml",
        '"sympy>=1.12",',
        '"sympy>=1.12",\n    "rich>=13",',
    )

    problems = _GATE.violations(tmp_path)

    assert any(
        "rich" in problem and "orbit-characterization" in problem and "NOTICE" in problem
        for problem in problems
    )


def test_missing_rust_workspace_dependency_is_reported(tmp_path):
    _copy_tree(tmp_path)
    _replace(
        tmp_path / "Cargo.toml",
        'num-complex = "0.4"',
        'num-complex = "0.4"\nserde = "1"',
    )

    problems = _GATE.violations(tmp_path)

    assert any(
        "serde" in problem and "[workspace.dependencies]" in problem and "NOTICE" in problem
        for problem in problems
    )


def test_missing_target_specific_dependency_is_reported(tmp_path):
    _copy_tree(tmp_path)
    manifest = tmp_path / "crates" / "e2m2e-dyn" / "Cargo.toml"
    manifest.write_text(
        manifest.read_text(encoding="utf-8")
        + "\n[target.'cfg(windows)'.dependencies]\nwinapi = \"0.3\"\n",
        encoding="utf-8",
    )

    problems = _GATE.violations(tmp_path)

    assert any(
        "winapi" in problem
        and "target.cfg(windows).dependencies" in problem
        and "NOTICE" in problem
        for problem in problems
    )


def test_missing_required_component_is_reported(tmp_path):
    _copy_tree(tmp_path)
    _without_notice_section(tmp_path, "Lambert 求解器")

    problems = _GATE.violations(tmp_path)

    assert any("Lambert 求解器" in problem and "NOTICE" in problem for problem in problems)


def test_missing_license_line_is_reported(tmp_path):
    _copy_tree(tmp_path)
    _replace(
        tmp_path / "NOTICE",
        "许可证：BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0",
        "许可：BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0",
    )

    problems = _GATE.violations(tmp_path)

    assert any("numpy" in problem and "许可证：" in problem for problem in problems)


def test_wrong_license_value_is_reported(tmp_path):
    _copy_tree(tmp_path)
    _replace(
        tmp_path / "NOTICE",
        "许可证：BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0",
        "许可证：MIT",
    )

    problems = _GATE.violations(tmp_path)

    assert any("numpy" in problem and "BSD-3-Clause" in problem for problem in problems)


def test_missing_source_and_obtain_lines_are_reported(tmp_path):
    _copy_tree(tmp_path)
    text = (tmp_path / "NOTICE").read_text(encoding="utf-8")
    section = re.search(
        r"^r2s2\n-+\n.*?(?=^[^\n]+\n-+\n|\Z)",
        text,
        re.MULTILINE | re.DOTALL,
    )
    assert section is not None
    body = section.group(0)
    body = re.sub(r"^来源：.*(?:\n(?!\n).*)*\n?", "", body, flags=re.MULTILINE)
    body = re.sub(r"^获取方式：.*(?:\n(?!\n).*)*\n?", "", body, flags=re.MULTILINE)
    (tmp_path / "NOTICE").write_text(text.replace(section.group(0), body, 1), encoding="utf-8")

    problems = _GATE.violations(tmp_path)

    assert any("r2s2" in problem and "来源：" in problem for problem in problems)
    assert any("r2s2" in problem and "获取方式：" in problem for problem in problems)


def test_dace_third_party_notice_is_required(tmp_path):
    _copy_tree(tmp_path)
    path = tmp_path / "NOTICE"
    path.write_text(path.read_text(encoding="utf-8").replace("Cephes", "Ceph"), encoding="utf-8")

    problems = _GATE.violations(tmp_path)

    assert any("Cephes" in problem and "NOTICE" in problem for problem in problems)


def test_pyproject_license_mismatch_is_reported(tmp_path):
    _copy_tree(tmp_path)
    _replace(tmp_path / "pyproject.toml", 'license = "Apache-2.0"', 'license = "MIT"')

    problems = _GATE.violations(tmp_path)

    assert any("pyproject.toml" in problem and "Apache-2.0" in problem for problem in problems)


def test_license_files_must_include_notice(tmp_path):
    _copy_tree(tmp_path)
    _replace(
        tmp_path / "pyproject.toml",
        'license-files = ["LICENSE", "NOTICE"]',
        'license-files = ["LICENSE"]',
    )

    problems = _GATE.violations(tmp_path)

    assert any("license-files" in problem and "NOTICE" in problem for problem in problems)


def test_acm_exception_residue_is_reported(tmp_path):
    _copy_tree(tmp_path)
    (tmp_path / "LICENSE-ToolboxLS").write_text("历史例外文件\n", encoding="utf-8")
    notice = (tmp_path / "NOTICE").read_text(encoding="utf-8")
    (tmp_path / "NOTICE").write_text(notice + "\nACM 非商业条款\n", encoding="utf-8")

    problems = _GATE.violations(tmp_path)

    assert any("LICENSE-ToolboxLS" in problem for problem in problems)
    assert any("非商业" in problem for problem in problems)


def test_cli_exit_code_and_actionable_error(tmp_path):
    _copy_tree(tmp_path)
    command = [sys.executable, str(_SCRIPT), "--root", str(tmp_path)]

    clean = subprocess.run(command, capture_output=True, text=True, encoding="utf-8")
    assert clean.returncode == 0
    assert "通过" in clean.stdout

    _without_notice_section(tmp_path, "r2s2")
    broken = subprocess.run(command, capture_output=True, text=True, encoding="utf-8")
    assert broken.returncode == 1
    assert "r2s2" in broken.stderr
    assert "NOTICE" in broken.stderr
    assert "失败" in broken.stderr


def test_script_is_stdlib_only_and_offline():
    tree = ast.parse(_SCRIPT.read_text(encoding="utf-8"))
    imported: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imported.update(alias.name.split(".")[0] for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            imported.add(node.module.split(".")[0])
    assert imported <= set(sys.stdlib_module_names)
    assert not imported & {"subprocess", "urllib", "http", "socket", "requests", "httpx"}


def test_gate_is_registered_in_makefile_ci_and_docs():
    makefile = (_REPO_ROOT / "Makefile").read_text(encoding="utf-8")
    ci_text = (_REPO_ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
    assert "$(UV) python scripts/check_licenses.py" in makefile
    assert ".venv/bin/python scripts/check_licenses.py" in ci_text
    for rel in (
        "docs/release.rst",
        "ci/README.md",
        "AGENTS.md",
    ):
        text = (_REPO_ROOT / rel).read_text(encoding="utf-8")
        assert "check_licenses.py" in text, rel
