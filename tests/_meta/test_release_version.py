"""发版版本一致性门禁自测（#900）。

守护 ``scripts/check_release_version.py``：tag、``pyproject.toml``、
``Cargo.toml`` 的 workspace 版本、``Cargo.lock`` 里各 workspace 成员的版本
必须一致。用例只解析文本，不导入 ``e2m2e``，也不要求扩展已编译。
"""

from __future__ import annotations

import importlib.util
import pathlib

import pytest

pytestmark = pytest.mark.aux

_REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
_SCRIPT = _REPO_ROOT / "scripts" / "check_release_version.py"

_MEMBERS = ("e2m2e-integrators", "e2m2e-propagation")


def _load_gate():
    spec = importlib.util.spec_from_file_location("check_release_version", _SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _write_tree(
    root: pathlib.Path,
    *,
    py: str = "5.9.13",
    cargo: str = "5.9.13",
    lock: str | None = "5.9.13",
) -> None:
    (root / "pyproject.toml").write_text(
        f'[project]\nname = "e2m2e"\nversion = "{py}"\n', encoding="utf-8"
    )
    (root / "Cargo.toml").write_text(
        "[workspace]\n"
        'members = ["crates/e2m2e-integrators", "crates/e2m2e-propagation"]\n\n'
        "[workspace.package]\n"
        f'version = "{cargo}"\n',
        encoding="utf-8",
    )
    for member in _MEMBERS:
        crate = root / "crates" / member
        crate.mkdir(parents=True)
        (crate / "Cargo.toml").write_text(
            f'[package]\nname = "{member}"\nversion.workspace = true\n', encoding="utf-8"
        )
    if lock is not None:
        body = "".join(f'[[package]]\nname = "{name}"\nversion = "{lock}"\n' for name in _MEMBERS)
        (root / "Cargo.lock").write_text("version = 4\n\n" + body, encoding="utf-8")


def test_repository_is_consistent():
    """当前仓库的 tag 版本源与锁文件一致，门禁通过。"""
    assert _load_gate().violations(_REPO_ROOT) == []


def test_expected_version_accepts_tag_prefix(tmp_path):
    """显式给出期望版本时按它核对，v 前缀与裸版本都可接受。"""
    _write_tree(tmp_path, py="9.9.9", cargo="9.9.9", lock="9.9.9")
    gate = _load_gate()

    assert gate.violations(tmp_path, expect="9.9.9") == []
    assert gate.violations(tmp_path, expect="v9.9.9") == []


def test_lockfile_drift_is_reported(tmp_path):
    """锁文件版本落后于 workspace 版本时逐成员报出，不静默通过。"""
    _write_tree(tmp_path, lock="5.9.12")

    problems = _load_gate().violations(tmp_path)

    assert len(problems) == len(_MEMBERS)
    assert all("Cargo.lock" in problem for problem in problems)
    assert any("5.9.12" in problem and "5.9.13" in problem for problem in problems)


def test_missing_lockfile_is_reported(tmp_path):
    """锁文件缺席时报告失败，不因文件不存在而跳过。"""
    _write_tree(tmp_path, lock=None)

    problems = _load_gate().violations(tmp_path)

    assert any("Cargo.lock" in problem for problem in problems)


def test_expected_version_mismatch_is_reported(tmp_path):
    """tag 与仓库版本不一致时，每处版本源都报出实际值与期望值。"""
    _write_tree(tmp_path)

    problems = _load_gate().violations(tmp_path, expect="v5.9.14")

    assert {problem.split(":")[0] for problem in problems} == {
        "pyproject.toml",
        "Cargo.toml",
        "Cargo.lock",
    }
    assert all("5.9.14" in problem and "5.9.13" in problem for problem in problems)


def test_manifest_drift_is_reported(tmp_path):
    """Cargo.toml 的 workspace 版本与 pyproject.toml 不一致时报告。"""
    _write_tree(tmp_path, cargo="5.9.12", lock="5.9.12")

    problems = _load_gate().violations(tmp_path)

    assert any("Cargo.toml" in problem for problem in problems)
