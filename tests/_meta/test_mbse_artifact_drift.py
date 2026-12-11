"""MBSE 受管生成文件的漂移门禁自测。

守护 ``scripts/check_mbse_drift.py`` 与 ``scripts/generate_mbse_diagrams.py``：
仓库当前提交的生成文件必须与模型源文件一致，模型改动或生成文件被手改都要报出，
生成器写出的清单要能被门禁判定为最新。``scripts/`` 不是包，按文件路径加载。
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import pathlib

import pytest

pytestmark = pytest.mark.aux

_REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
_GATE_SCRIPT = _REPO_ROOT / "scripts" / "check_mbse_drift.py"
_GENERATOR_SCRIPT = _REPO_ROOT / "scripts" / "generate_mbse_diagrams.py"


def _load(name: str, path: pathlib.Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_GATE = _load("check_mbse_drift", _GATE_SCRIPT)


def _sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _synthetic_tree(tmp_path: pathlib.Path) -> tuple[pathlib.Path, pathlib.Path]:
    root = tmp_path / "repo"
    (root / "e2m2e" / "mbse").mkdir(parents=True)
    (root / "e2m2e" / "mbse" / "model.py").write_text("MODEL = 1\n", encoding="utf-8")
    (root / "scripts").mkdir()
    (root / "scripts" / "generate_mbse_diagrams.py").write_text("GENERATOR = 1\n", encoding="utf-8")
    artifacts = root / "artifacts"
    artifacts.mkdir()
    (artifacts / "bdd-data.md").write_text("# data\n", encoding="utf-8")
    manifest = {
        "sources": {
            "e2m2e/mbse/model.py": _sha256(root / "e2m2e" / "mbse" / "model.py"),
            "scripts/generate_mbse_diagrams.py": _sha256(
                root / "scripts" / "generate_mbse_diagrams.py"
            ),
        },
        "artifacts": {"bdd-data.md": _sha256(artifacts / "bdd-data.md")},
    }
    (artifacts / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    return root, artifacts


def test_committed_artifacts_are_fresh():
    """仓库提交的生成文件与当前模型一致。"""
    assert _GATE.check() == []


def test_missing_manifest_is_reported(tmp_path):
    """清单缺席时要求重新生成，而不是静默通过。"""
    root, artifacts = _synthetic_tree(tmp_path)
    (artifacts / "manifest.json").unlink()

    problems = _GATE.check(root, artifacts)

    assert any("漂移清单" in problem for problem in problems)


def test_model_source_change_is_reported(tmp_path):
    """模型源文件改动而生成文件未重新生成时报出该文件。"""
    root, artifacts = _synthetic_tree(tmp_path)
    (root / "e2m2e" / "mbse" / "model.py").write_text("MODEL = 2\n", encoding="utf-8")

    problems = _GATE.check(root, artifacts)

    assert any("model.py" in problem for problem in problems)


def test_added_model_source_is_reported(tmp_path):
    """新增的模型源文件没有进入清单时报出。"""
    root, artifacts = _synthetic_tree(tmp_path)
    (root / "e2m2e" / "mbse" / "extra.py").write_text("EXTRA = 1\n", encoding="utf-8")

    problems = _GATE.check(root, artifacts)

    assert any("extra.py" in problem for problem in problems)


def test_edited_artifact_is_reported(tmp_path):
    """生成文件被手改时报出该文件。"""
    root, artifacts = _synthetic_tree(tmp_path)
    (artifacts / "bdd-data.md").write_text("# 手改\n", encoding="utf-8")

    problems = _GATE.check(root, artifacts)

    assert any("bdd-data.md" in problem for problem in problems)


def test_stale_artifact_is_reported(tmp_path):
    """不再由生成器产出的残留文件要报出。"""
    root, artifacts = _synthetic_tree(tmp_path)
    (artifacts / "stale.md").write_text("# stale\n", encoding="utf-8")

    problems = _GATE.check(root, artifacts)

    assert any("stale.md" in problem for problem in problems)


def test_generator_manifest_matches_fresh_artifacts(tmp_path):
    """生成器写出的清单让门禁判定为最新。"""
    generator = _load("generate_mbse_diagrams", _GENERATOR_SCRIPT)

    generator.generate(tmp_path)
    manifest_path = generator.write_manifest(tmp_path, _REPO_ROOT)

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["sources"]
    assert manifest["artifacts"]
    assert _GATE.check(_REPO_ROOT, tmp_path) == []


def test_regeneration_removes_untracked_artifacts(tmp_path):
    """输出目录只保留本次生成的文件，残留稿件被清掉。"""
    generator = _load("generate_mbse_diagrams", _GENERATOR_SCRIPT)
    (tmp_path / "stale.md").write_text("# stale\n", encoding="utf-8")

    generated = {pathlib.Path(path).name for path in generator.generate(tmp_path)}

    assert {path.name for path in tmp_path.iterdir()} == generated
