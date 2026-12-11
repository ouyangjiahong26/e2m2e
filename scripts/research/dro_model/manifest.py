"""研究结果文件的统一 manifest（#1003）。

所有研究脚本共用一个 manifest 外壳：顶层是 ``schema``、``tool`` 与 ``created_utc``，
随后是各脚本自己的节，最后是 ``files``。``files`` 的每一项记文件名、字节数与
SHA-256，读取时逐项核对。

``schema`` 统一取 :data:`SCHEMA`，``tool`` 记生成它的工具。旧结果文件按 :data:`LEGACY_SCHEMAS`
里各工具的编号读取，编号不在其中时抛 :class:`SchemaVersionError`，结果文件缺失或
校验和不符时抛 :class:`ChecksumMismatchError`。
"""

from __future__ import annotations

import hashlib
import json
import os
from collections.abc import Iterable, Mapping, Sequence
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from scripts.research.dro_model.errors import ChecksumMismatchError, SchemaVersionError

__all__ = [
    "LEGACY_SCHEMAS",
    "SCHEMA",
    "checksum_text",
    "file_entry",
    "input_entry",
    "read_manifest",
    "sha256_file",
    "write_manifest",
    "write_sums",
]

#: 新结果文件的 manifest schema。各工具的旧编号见 :data:`LEGACY_SCHEMAS`。
SCHEMA = "e2m2e.dro_model/1"

#: 各工具写过的旧 schema 编号，读取时按工具名取用。
LEGACY_SCHEMAS: dict[str, tuple[str, ...]] = {
    "b_gauge": ("e2m2e.shear_gauge/1",),
    "crtbp_family": ("e2m2e.crtbp_family/1", "e2m2e.crtbp_family_map/1"),
    "dro_family_scan": ("e2m2e.dro_family_scan/1",),
    "ephem_dro_reference": ("e2m2e.ephem_dro_reference/2", "e2m2e.ephem_dro_reference/3"),
    "ephem_dro_torus": ("e2m2e.ephem_dro_torus/1",),
    "floquet_start": ("e2m2e.floquet_start/3",),
    "long_term_b": ("e2m2e.long_term_b/1", "e2m2e.long_term_b/2"),
    # 两个工具改过名，改名前写出的编号排在前面，按新工具名读取旧结果文件。
    "modal_projection_newton": ("e2m2e.long_window_mpn/1", "e2m2e.modal_projection_newton/1"),
    "s46b_pipeline": ("e2m2e.s46b_chain/1", "e2m2e.s46b_pipeline/1"),
    "s46m_proximity_comparison": ("e2m2e.s46m_proximity_comparison/1",),
    "seed_pipeline": ("e2m2e.seed_pipeline/1", "e2m2e.seed_scan/1"),
    "six_parameter": ("e2m2e.six_parameter/1",),
}


def sha256_file(path: str | os.PathLike[str]) -> str:
    """文件的 SHA-256 校验和。"""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def file_entry(path: str | os.PathLike[str], *, name: str | None = None) -> dict[str, object]:
    """文件的名称、字节数与 SHA-256，写进 manifest 的 ``files``。

    ``name`` 缺省取文件名，结果文件在子目录时由调用方给出相对路径。
    """
    file = Path(path)
    return {
        "name": name if name is not None else file.name,
        "bytes": file.stat().st_size,
        "sha256": sha256_file(file),
    }


def input_entry(manifest_path: str | os.PathLike[str], product_name: str) -> dict[str, object]:
    """输入结果文件的记录：结果文件与它的 manifest。"""
    path = Path(manifest_path)
    return {
        **file_entry(path.parent / product_name),
        "manifest": path.name,
        "manifest_sha256": sha256_file(path),
    }


def checksum_text(
    paths: Iterable[str | os.PathLike[str]], *, root: str | os.PathLike[str] | None = None
) -> str:
    """``sha256sum`` 格式的校验和清单文本，每行一条。"""
    base = Path(root) if root is not None else None
    lines = []
    for path in paths:
        file = Path(path)
        name = file.relative_to(base) if base is not None else Path(file.name)
        lines.append(f"{sha256_file(file)}  {name.as_posix()}")
    return "\n".join(lines) + "\n"


def write_sums(
    path: str | os.PathLike[str],
    files: Iterable[str | os.PathLike[str]],
    *,
    root: str | os.PathLike[str] | None = None,
) -> Path:
    """把校验和清单写到 ``path``，返回该路径。"""
    target = Path(path)
    target.write_text(checksum_text(files, root=root), encoding="utf-8")
    return target


def write_manifest(
    path: str | os.PathLike[str],
    *,
    tool: str,
    sections: Mapping[str, Any],
    files: Sequence[str | os.PathLike[str]],
    root: str | os.PathLike[str] | None = None,
) -> Path:
    """写一份 manifest，返回路径。

    Args:
        path: manifest 文件路径。
        tool: 生成结果文件的工具名，写在 ``tool`` 字段，读取时按它核对。
        sections: 工具自己的节，不得含 ``schema``、``tool``、``created_utc`` 与 ``files``。
        files: 结果文件路径，逐项记名称、字节数与 SHA-256。
        root: 结果文件的根目录，给出时 ``name`` 记相对它的路径，用于子目录里的多份结果文件。

    Returns:
        manifest 路径。

    Raises:
        ValueError: sections 里出现外壳字段。
    """
    reserved = {"schema", "tool", "created_utc", "files"}
    clashes = sorted(reserved.intersection(sections))
    if clashes:
        raise ValueError(f"sections 里不能有外壳字段：{'、'.join(clashes)}。")
    payload: dict[str, Any] = {
        "schema": SCHEMA,
        "tool": tool,
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        **sections,
        "files": [_entry(item, root) for item in files],
    }
    target = Path(path)
    target.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return target


def _entry(path: str | os.PathLike[str], root: str | os.PathLike[str] | None) -> dict[str, object]:
    """结果文件记录，给出根目录时把名称换成相对路径。"""
    if root is None:
        return file_entry(path)
    return file_entry(path, name=Path(path).relative_to(root).as_posix())


def read_manifest(
    path: str | os.PathLike[str], *, tool: str, verify: bool = True
) -> dict[str, Any]:
    """读一份 manifest，核对 schema 与各结果文件的校验和。

    Args:
        path: manifest 路径。
        tool: 期望的生成工具名。schema 是 :data:`SCHEMA` 时核对 ``tool`` 字段，是旧编号时
            只按 :data:`LEGACY_SCHEMAS` 是否收录判定。
        verify: 是否逐项核对 ``files`` 的校验和。

    Returns:
        manifest 的内容。

    Raises:
        SchemaVersionError: schema 不在本工具接受的编号里。
        ChecksumMismatchError: 结果文件缺失或校验和与 manifest 不符。
    """
    manifest_path = Path(path)
    payload = json.loads(manifest_path.read_text(encoding="utf-8"))
    schema = payload.get("schema")
    if schema == SCHEMA:
        if payload.get("tool") != tool:
            raise SchemaVersionError(
                f"manifest 的 tool 是 {payload.get('tool')}，{manifest_path} 应为 {tool}。"
            )
    elif schema in LEGACY_SCHEMAS.get(tool, ()):
        pass
    else:
        accepted = "、".join((SCHEMA, *LEGACY_SCHEMAS.get(tool, ())))
        raise SchemaVersionError(f"manifest 的 schema 是 {schema}，{tool} 只读 {accepted}。")
    if verify:
        for entry in payload.get("files", ()):
            product = manifest_path.parent / entry["name"]
            if not product.is_file() or sha256_file(product) != entry["sha256"]:
                raise ChecksumMismatchError(f"{entry['name']} 缺失或校验和与 manifest 不符。")
    return payload
