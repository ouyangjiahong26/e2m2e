"""只读轨道数据服务的发布构建（issue #949）。

从真实基线束的子集出发，断言发布目录、清单与归档的可观察结果。
"""

from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from pathlib import Path

import pytest

pytestmark = pytest.mark.interface

from e2m2e.api.catalog_release import (  # noqa: E402
    build_catalog_release,
    load_manifest,
)
from e2m2e.data.catalog import CatalogFilter, CatalogStore  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[2]
_BASELINE_DIR = _REPO_ROOT / "datasets" / "catalog_baseline"
_BUNDLES = ("baseline-axial-l1", "baseline-horseshoe-l4")


@pytest.fixture
def baseline_source(tmp_path: Path) -> Path:
    """两束真实基线：8 加 7 条成员记录，避免依赖全量数据集。"""
    source = tmp_path / "baseline"
    source.mkdir()
    for bundle in _BUNDLES:
        for suffix in (".json", ".npz"):
            shutil.copy2(_BASELINE_DIR / f"{bundle}{suffix}", source / f"{bundle}{suffix}")
    return source


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def test_build_release_writes_manifest_index_and_archives(
    baseline_source: Path, tmp_path: Path
) -> None:
    root = tmp_path / "releases-root"

    manifest = build_catalog_release(
        baseline_source,
        root,
        source_commit="0123456789abcdef0123456789abcdef01234567",
    )

    version = manifest["dataset_version"]
    assert version == "5.9.13+0123456789ab"
    assert manifest["baseline_version"] == "5.9.13"
    assert manifest["record_count"] == 15
    assert manifest["family_count"] == 2
    assert manifest["source"]["commit"] == "0123456789abcdef0123456789abcdef01234567"
    assert manifest["source"]["repository"] == "https://github.com/ouyangjiahong26/e2m2e"
    assert manifest["source"]["dirty"] is False
    assert len(manifest["source"]["content_sha256"]) == 64

    current = root / "current"
    assert current.is_symlink()
    assert current.resolve() == (root / "releases" / version).resolve()

    release = current
    loaded = json.loads((release / "manifest.json").read_text(encoding="utf-8"))
    assert loaded == manifest

    index = json.loads((release / "index.json").read_text(encoding="utf-8"))
    assert index["dataset_version"] == version
    assert len(index["records"]) == 15
    assert {record["family_id"] for record in index["records"]} == set(_BUNDLES)

    for name in ("catalog.zip", "baseline.zip"):
        archive = release / name
        assert archive.is_file()
        assert manifest["archives"][name]["bytes"] == archive.stat().st_size
        assert manifest["archives"][name]["sha256"] == _sha256(archive)

    with zipfile.ZipFile(release / "catalog.zip") as bundle:
        members = [n for n in bundle.namelist() if n.startswith("records/") and not n.endswith("/")]
        assert len(members) == 30

    store = CatalogStore(release / "catalog")
    assert len(store.query(CatalogFilter())) == 15


def test_repeat_build_reuses_release_and_prunes_old_versions(
    baseline_source: Path, tmp_path: Path
) -> None:
    root = tmp_path / "releases-root"
    commit = "0123456789abcdef0123456789abcdef01234567"

    first = build_catalog_release(baseline_source, root, source_commit=commit)
    second = build_catalog_release(baseline_source, root, source_commit=commit)

    assert second["dataset_version"] == first["dataset_version"]
    assert second["archives"] == first["archives"]
    releases = sorted(path.name for path in (root / "releases").iterdir() if path.is_dir())
    assert releases == [first["dataset_version"]]

    build_catalog_release(
        baseline_source, root, version="next-release", source_commit=commit, keep=2
    )
    build_catalog_release(
        baseline_source, root, version="third-release", source_commit=commit, keep=2
    )
    releases = sorted(path.name for path in (root / "releases").iterdir() if path.is_dir())
    assert releases == ["next-release", "third-release"]
    assert (root / "current").resolve().name == "third-release"


def test_repeat_build_repoints_current_after_rollback(
    baseline_source: Path, tmp_path: Path
) -> None:
    root = tmp_path / "releases-root"
    commit = "0123456789abcdef0123456789abcdef01234567"
    first = build_catalog_release(baseline_source, root, source_commit=commit)
    build_catalog_release(baseline_source, root, version="newer", source_commit=commit, keep=2)
    assert (root / "current").resolve().name == "newer"

    build_catalog_release(baseline_source, root, source_commit=commit, keep=2)

    assert (root / "current").resolve().name == first["dataset_version"]


def test_existing_version_rejects_changed_source(baseline_source: Path, tmp_path: Path) -> None:
    root = tmp_path / "releases-root"
    commit = "0123456789abcdef0123456789abcdef01234567"
    build_catalog_release(baseline_source, root, source_commit=commit)

    bundle = baseline_source / "baseline-axial-l1.json"
    meta = json.loads(bundle.read_text(encoding="utf-8"))
    meta["note"] = "changed"
    bundle.write_text(json.dumps(meta), encoding="utf-8")

    with pytest.raises(ValueError, match="源内容不同"):
        build_catalog_release(baseline_source, root, source_commit=commit)


def test_release_rejects_unsafe_version_and_missing_manifest(
    baseline_source: Path, tmp_path: Path
) -> None:
    root = tmp_path / "releases-root"

    with pytest.raises(ValueError, match="非法数据集版本"):
        build_catalog_release(baseline_source, root, version="../escape")

    with pytest.raises(FileNotFoundError, match="清单不存在"):
        load_manifest(tmp_path / "empty")
