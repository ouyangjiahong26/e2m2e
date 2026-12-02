"""只读轨道数据服务的发布构建（issue #949）。

把仓库基线数据集展开为可发布的版本目录：v2 目录记录、v1 基线束、
摘要索引与清单，加两个归档包。发布目录按版本保存，``current`` 软链
原子切换，旧版本按保留数清理。

清单是服务与客户端的共同入口：数据集版本取基线版本加来源提交前缀，
记录数、族数与归档校验和都在构建时写定。服务只读发布目录，不重建
``catalog.db``，也不改变 :class:`~e2m2e.data.catalog.CatalogStore` 的
本地文件语义。
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from collections.abc import Sequence
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from e2m2e import __version__
from e2m2e.data.catalog import CatalogFilter, CatalogStore, import_baseline

__all__ = ["SOURCE_REPOSITORY", "build_catalog_release", "load_manifest", "main"]

#: 清单里记录的来源仓库
SOURCE_REPOSITORY = "https://gitlab.cislunarspace.cn/cislunarspace/e2m2e"

#: 当前服务 API 版本
API_VERSION = "v1"

_VERSION_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._+-]*$")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _validate_version(version: str) -> str:
    if not _VERSION_RE.match(version) or ".." in version:
        raise ValueError(f"非法数据集版本：{version!r}")
    return version


def _baseline_version(source_dir: Path) -> str:
    versions = {
        str(meta["scalars"]["baseline_version"])
        for meta in _read_bundle_meta(source_dir)
        if "baseline_version" in meta.get("scalars", {})
    }
    if not versions:
        raise ValueError(f"基线源目录缺少 baseline_version：{source_dir}")
    if len(versions) > 1:
        raise ValueError(f"基线源目录混用多个版本：{sorted(versions)}")
    return versions.pop()


def _read_bundle_meta(source_dir: Path) -> list[dict[str, Any]]:
    bundles: list[dict[str, Any]] = []
    for item in sorted(source_dir.iterdir()):
        if item.suffix != ".json":
            continue
        bundles.append(json.loads(item.read_text(encoding="utf-8")))
    if not bundles:
        raise ValueError(f"基线源目录没有 JSON 束：{source_dir}")
    return bundles


def _git_commit(repo: Path) -> str | None:
    try:
        result = subprocess.run(
            ["git", "-C", str(repo), "rev-parse", "HEAD"],
            check=True,
            capture_output=True,
            text=True,
        )
    except (OSError, subprocess.CalledProcessError):
        return None
    commit = result.stdout.strip()
    return commit or None


def _git_dirty(source_dir: Path) -> bool:
    """源目录是否有未提交改动；不在 git 仓库里时按干净处理。"""
    try:
        result = subprocess.run(
            ["git", "-C", str(source_dir), "status", "--porcelain", "--", "."],
            check=True,
            capture_output=True,
            text=True,
        )
    except (OSError, subprocess.CalledProcessError):
        return False
    return bool(result.stdout.strip())


def _source_digest(source_dir: Path) -> str:
    """基线源目录的文件名与内容摘要，用于识别同版本下的源内容变化。"""
    digest = hashlib.sha256()
    for path in sorted(source_dir.iterdir()):
        if not path.is_file():
            continue
        digest.update(path.name.encode("utf-8"))
        digest.update(b"\0")
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
        digest.update(b"\0")
    return digest.hexdigest()


def _write_zip(source_dir: Path, dest: Path) -> None:
    with zipfile.ZipFile(dest, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(source_dir.rglob("*")):
            if path.is_file():
                archive.write(path, path.relative_to(source_dir))


def _default_version(baseline_version: str, source_commit: str | None) -> str:
    if source_commit:
        return f"{baseline_version}+{source_commit[:12]}"
    return baseline_version


def _atomic_symlink(link: Path, target: Path) -> None:
    tmp = link.with_name(f".{link.name}.tmp")
    tmp.unlink(missing_ok=True)
    tmp.symlink_to(target)
    os.replace(tmp, link)


def _prune_releases(releases_dir: Path, current_version: str, keep: int) -> None:
    if keep < 1:
        raise ValueError("keep 至少为 1")
    candidates = sorted(
        (
            path
            for path in releases_dir.iterdir()
            if path.is_dir() and not path.name.startswith(".")
        ),
        key=lambda path: path.stat().st_mtime,
        reverse=True,
    )
    retained: set[str] = {current_version}
    for path in candidates:
        if len(retained) >= keep:
            break
        retained.add(path.name)
    for path in candidates:
        if path.name not in retained:
            shutil.rmtree(path)


def build_catalog_release(
    source_dir: str | Path,
    release_root: str | Path,
    *,
    version: str | None = None,
    source_commit: str | None = None,
    keep: int = 5,
) -> dict[str, Any]:
    """构建一个可发布的版本目录并切换 ``current``，返回清单字典。

    ``source_dir`` 是 v1 基线束目录（JSON 加 NPZ）。``release_root`` 下
    生成 ``releases/<数据集版本>`` 与 ``current`` 软链。同版本已发布时
    复用现有目录，但仍重新指向 ``current`` 并清理旧版本，重复执行不会
    产生第二个目录。
    """
    source = Path(source_dir).resolve()
    root = Path(release_root).resolve()
    if not source.is_dir():
        raise FileNotFoundError(f"基线源目录不存在：{source}")
    if source_commit is None:
        source_commit = _git_commit(source)

    source_digest = _source_digest(source)
    dirty = _git_dirty(source)
    baseline_version = _baseline_version(source)
    if version is None:
        version = _default_version(baseline_version, source_commit)
        if dirty:
            version = f"{version}-src{source_digest[:8]}"
    dataset_version = _validate_version(version)
    releases_dir = root / "releases"
    releases_dir.mkdir(parents=True, exist_ok=True)
    final = releases_dir / dataset_version
    if final.is_dir():
        existing = load_manifest(final)
        existing_digest = existing.get("source", {}).get("content_sha256")
        if existing_digest != source_digest:
            raise ValueError(
                f"数据集版本 {dataset_version} 已存在但源内容不同："
                f"{existing_digest!r} 与 {source_digest!r}。"
                "请提交基线变更、换用新的 --version，或删除该版本目录后重建。"
            )
        _atomic_symlink(root / "current", Path("releases") / dataset_version)
        _prune_releases(releases_dir, dataset_version, keep)
        return existing

    staging_parent = root / ".staging"
    staging_parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f"{dataset_version}-", dir=staging_parent))
    try:
        catalog_dir = staging / "catalog"
        store = CatalogStore(catalog_dir)
        import_baseline(store, source)
        summaries = store.query(CatalogFilter())
        store.export(CatalogFilter(), staging / "catalog.zip")
        del store
        for suffix in ("-wal", "-shm"):
            (catalog_dir / f"catalog.db{suffix}").unlink(missing_ok=True)
        (catalog_dir / "catalog.db").unlink(missing_ok=True)

        baseline_dir = staging / "baseline"
        shutil.copytree(source, baseline_dir)
        _write_zip(baseline_dir, staging / "baseline.zip")

        index = {
            "dataset_version": dataset_version,
            "baseline_version": baseline_version,
            "records": summaries,
        }
        (staging / "index.json").write_text(
            json.dumps(index, ensure_ascii=False, indent=2), encoding="utf-8"
        )

        manifest: dict[str, Any] = {
            "dataset_version": dataset_version,
            "baseline_version": baseline_version,
            "package_version": __version__,
            "source": {
                "repository": SOURCE_REPOSITORY,
                "commit": source_commit,
                "dirty": dirty,
                "content_sha256": source_digest,
            },
            "built_at": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "api_version": API_VERSION,
            "record_count": len(summaries),
            "family_count": len({row["family_id"] for row in summaries if row["family_id"]}),
            "archives": {
                name: {
                    "bytes": (staging / name).stat().st_size,
                    "sha256": _sha256(staging / name),
                }
                for name in ("catalog.zip", "baseline.zip")
            },
        }
        (staging / "manifest.json").write_text(
            json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8"
        )

        os.replace(staging, final)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    finally:
        with contextlib.suppress(OSError):
            staging_parent.rmdir()

    _atomic_symlink(root / "current", Path("releases") / dataset_version)
    _prune_releases(releases_dir, dataset_version, keep)
    return load_manifest(final)


def load_manifest(dataset_root: str | Path) -> dict[str, Any]:
    """读取数据集根目录（通常是 ``current``）下的清单。"""
    path = Path(dataset_root) / "manifest.json"
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"数据集清单不存在：{path}") from exc
    required = {
        "dataset_version",
        "baseline_version",
        "record_count",
        "family_count",
        "source",
        "archives",
    }
    missing = required - set(manifest)
    if missing:
        raise ValueError(f"数据集清单缺字段：{sorted(missing)}")
    return manifest


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="e2m2e-catalog-release",
        description="构建只读轨道数据服务的版本化发布目录",
    )
    parser.add_argument("--source", required=True, help="基线束目录（JSON 与 NPZ）")
    parser.add_argument("--root", required=True, help="发布根目录，生成 releases/ 与 current")
    parser.add_argument("--version", default=None, help="数据集版本，缺省取基线版本加提交前缀")
    parser.add_argument("--source-commit", default=None, help="来源提交，缺省从 git 读取")
    parser.add_argument("--keep", type=int, default=5, help="保留的版本目录数，含 current")
    args = parser.parse_args(argv)
    manifest = build_catalog_release(
        args.source,
        args.root,
        version=args.version,
        source_commit=args.source_commit,
        keep=args.keep,
    )
    json.dump(manifest, sys.stdout, ensure_ascii=False, indent=2)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
