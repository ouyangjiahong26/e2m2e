"""轨道库存储引擎：记录文件读写、删除、标注、导出与索引重建。

存储布局（ADR 0031 决策 5）::

    catalog/
    ├── records/<record_id>.json + <record_id>.npz   # 事实来源
    └── catalog.db                                    # SQLite 派生索引

写入策略（ADR 0045 决策 7）：每条记录原子写（临时文件 + 改名），无跨
记录事务。族生成中途失败时已收敛成员各自成记录，是诚实的部分结果。
库目录经 Config 注入。catalog.db 缺失时（新库、被删除、导出包首次打开）
扫描 records/ 全量重建。
"""

from __future__ import annotations

import json
import os
import shutil
import tempfile
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, cast

import numpy as np

from .index import CatalogIndex
from .record import (
    SCHEMA_VERSION,
    CatalogError,
    CatalogFilter,
    CatalogRecord,
    RecordNotFoundError,
    meta_from_json,
    meta_to_json,
    new_record_id,
    validate_meta,
    validate_record_id,
)

__all__ = ["CatalogStore"]


def _write_text_atomic(path: Path, text: str) -> None:
    """同目录临时文件加改名写入，盘上文件始终是完整版本。

    失败时清掉临时文件并原样抛出，旧文件不受影响。
    """
    tmp = path.with_name(f".{path.name}.tmp")
    try:
        tmp.write_text(text, encoding="utf-8")
        os.replace(tmp, path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


class CatalogStore:
    """一个库目录的读写入口。"""

    def __init__(self, root: str | Path) -> None:
        """打开（必要时创建）库目录。catalog.db 缺失或与记录文件不一致时全量重建。

        存量库索引表缺列（schema 演进，如 #574 transfer 维度）时索引
        表废弃并全量重建。记录文件是事实来源，重建后查询结果不变。
        记录文件数与索引行数不一致（写入或删除路径中途被终止）同样重建，
        索引是派生数据，核对成本只是一次目录计数。
        """
        self.root = Path(root)
        self.records_dir = self.root / "records"
        self.db_path = self.root / "catalog.db"
        self.records_dir.mkdir(parents=True, exist_ok=True)
        rebuild = not self.db_path.exists()
        self._index = CatalogIndex(self.db_path)
        if (
            rebuild
            or self._index.schema_reset
            or self._index.record_count() != self._record_file_count()
        ):
            self.rebuild_index()

    # ---- 写入 ----

    def put(self, meta: dict[str, Any], arrays: dict[str, np.ndarray]) -> str:
        """写入一条记录（JSON + NPZ + 索引行），返回 record_id。

        ``schema_version`` / ``record_id`` / ``created_at`` 由引擎填写。
        ``arrays`` 的数据指针（键、形状、dtype）写入元数据 ``arrays`` 键。
        """
        meta = dict(meta)
        meta.setdefault("schema_version", SCHEMA_VERSION)
        meta.setdefault("record_id", new_record_id())
        try:
            validate_record_id(meta["record_id"])
        except RecordNotFoundError as exc:
            raise CatalogError(f"非法 record_id：{meta['record_id']!r}") from exc
        meta.setdefault("created_at", datetime.now(timezone.utc).isoformat())
        meta["arrays"] = {
            key: {"shape": list(value.shape), "dtype": str(value.dtype)}
            for key, value in arrays.items()
        }
        validate_meta(meta)
        record_id = meta["record_id"]

        npz_tmp = self.records_dir / f".{record_id}.tmp.npz"
        # savez 桩签名混有 allow_pickle: bool 与 **kwds: ArrayLike，**dict 展开
        # 需经 cast 消除与 bool 形参的冲突。
        np.savez(npz_tmp, **cast(dict[str, Any], arrays))
        os.replace(npz_tmp, self.records_dir / f"{record_id}.npz")

        json_path = self.records_dir / f"{record_id}.json"
        _write_text_atomic(json_path, meta_to_json(meta))

        self._index.upsert(meta)
        return record_id

    # ---- 读取 ----

    def get(self, record_id: str) -> CatalogRecord:
        """按 record_id 取完整记录（含数组段）。

        元数据声称有数组段而 NPZ 缺失时抛 :class:`CatalogError`（记录
        损坏），不静默返回不完整的记录。
        """
        meta = self.get_meta(record_id)
        npz_path = self.records_dir / f"{record_id}.npz"
        arrays: dict[str, np.ndarray] = {}
        if npz_path.exists():
            try:
                with np.load(npz_path) as bundle:
                    arrays = {key: bundle[key] for key in bundle.files}
            except (OSError, zipfile.BadZipFile) as exc:
                raise CatalogError(
                    f"记录 {record_id} 的数组段文件无法读取：{npz_path.name}（{exc}）。"
                    "删除该记录后重算，或从备份恢复。"
                ) from exc
        elif meta["arrays"]:
            raise CatalogError(f"记录 {record_id} 的数组段文件缺失：{npz_path.name}")
        return CatalogRecord(meta=meta, arrays=arrays)

    def get_meta(self, record_id: str) -> dict[str, Any]:
        """按 record_id 取记录元数据（不读数组）。"""
        json_path = self.records_dir / f"{validate_record_id(record_id)}.json"
        if not json_path.exists():
            raise RecordNotFoundError(f"记录不存在：{record_id}")
        return self._read_meta(json_path)

    def query(self, catalog_filter: CatalogFilter) -> list[dict[str, Any]]:
        """多维过滤，返回摘要列表（不含数组段与请求快照）。"""
        return self._index.query(catalog_filter)

    # ---- 删除 ----

    def delete(self, record_id: str) -> None:
        """删除记录文件与索引条目。"""
        json_path = self.records_dir / f"{validate_record_id(record_id)}.json"
        if not json_path.exists():
            raise RecordNotFoundError(f"记录不存在：{record_id}")
        json_path.unlink()
        npz_path = self.records_dir / f"{record_id}.npz"
        if npz_path.exists():
            npz_path.unlink()
        self._index.delete(record_id)

    # ---- 标注 ----

    def tag(self, record_id: str, tags: list[str], note: str | None = None) -> dict[str, Any]:
        """写标注入 JSON 记录并更新索引。``note=None`` 保留原注释。"""
        meta = self.get_meta(record_id)
        meta["tags"] = list(tags)
        if note is not None:
            meta["note"] = note
        json_path = self.records_dir / f"{record_id}.json"
        _write_text_atomic(json_path, meta_to_json(meta))
        self._index.upsert(meta)
        return meta

    # ---- 导出 ----

    def export(self, catalog_filter: CatalogFilter, dest: str | Path) -> list[str]:
        """把查询子集打包导出（标注随文件一并导出），返回导出的 record_id 列表。

        ``dest`` 以 ``.zip`` 结尾时生成 zip 包，否则生成目录。包布局与库
        目录一致（records/ + manifest.json），可直接作为库打开（索引派生
        重建）。
        """
        summaries = self.query(catalog_filter)
        record_ids = [summary["record_id"] for summary in summaries]
        dest = Path(dest)
        if dest.suffix == ".zip":
            with tempfile.TemporaryDirectory() as staging:
                staged = self._write_package(Path(staging), record_ids)
                with zipfile.ZipFile(dest, "w", zipfile.ZIP_DEFLATED) as bundle:
                    for path in sorted(staged.rglob("*")):
                        bundle.write(path, path.relative_to(staged))
        else:
            self._write_package(dest, record_ids)
        return record_ids

    def _write_package(self, dest: Path, record_ids: list[str]) -> Path:
        records_dir = dest / "records"
        records_dir.mkdir(parents=True, exist_ok=True)
        for record_id in record_ids:
            shutil.copy2(self.records_dir / f"{record_id}.json", records_dir)
            npz_path = self.records_dir / f"{record_id}.npz"
            if npz_path.exists():
                shutil.copy2(npz_path, records_dir)
        manifest = {
            "schema_version": SCHEMA_VERSION,
            "record_ids": record_ids,
            "exported_count": len(record_ids),
        }
        (dest / "manifest.json").write_text(
            json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8"
        )
        return dest

    # ---- 维护 ----

    def _record_file_count(self) -> int:
        return sum(1 for _ in self.records_dir.glob("*.json"))

    @staticmethod
    def _read_meta(json_path: Path) -> dict[str, Any]:
        """读一条记录元数据。损坏或不可读时按文件包装成 CatalogError。"""
        try:
            meta = meta_from_json(json_path.read_text(encoding="utf-8"))
        except (OSError, UnicodeDecodeError, json.JSONDecodeError, CatalogError) as exc:
            raise CatalogError(
                f"记录 {json_path.name} 无法读取：{exc}。删除该文件后重算，或从备份恢复。"
            ) from exc
        return meta

    def rebuild_index(self) -> None:
        """扫描记录文件全量重建索引。重建后查询结果不变。

        不合规记录（如 ADR 0045 前的 v1 旧记录文件）或损坏记录打开即失败。
        报错按文件包装，带文件名与处置指引，用户可定位到具体文件删除重算。
        重建在单个事务内完成，中途失败时旧索引保持完整。
        """
        metas = [
            self._read_meta(json_path) for json_path in sorted(self.records_dir.glob("*.json"))
        ]
        self._index.rebuild(metas)

    def close(self) -> None:
        self._index.close()
