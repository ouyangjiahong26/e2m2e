"""只读轨道数据 HTTP 服务（issue #949）。

服务只读发布目录：清单、摘要索引、v2 记录文件与两个归档包。查询在
内存摘要上过滤，数组段按 NPZ 原样下载。匿名可读，只允许 GET 与 HEAD，
不提供任何写入端点，也不重建发布目录里的 ``catalog.db``。

API 版本前缀 ``/v1``，响应统一使用仓库的 ``{status, data, error, meta}``
信封。部署拓扑与运维步骤见仓库的运维文档，本模块只负责进程内可测试的
HTTP 请求处理。
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import threading
from collections.abc import Sequence
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any
from urllib.parse import parse_qs, quote, unquote, urlsplit

from e2m2e.data.catalog import RecordNotFoundError, validate_record_id

from .catalog_release import API_VERSION, load_manifest

__all__ = ["CatalogDataset", "create_server", "main"]

_LOGGER = logging.getLogger(__name__)

_DEFAULT_LIMIT = 50
_MAX_LIMIT = 500
#: 同时进行的文件下载上限，超过时返回 503，避免公开端点耗尽内存与线程。
_MAX_CONCURRENT_DOWNLOADS = 8
_DOWNLOAD_CHUNK_SIZE = 1024 * 1024

_SCALAR_FILTERS = {
    "orbit_family",
    "family_id",
    "libration_point",
    "orbit_class",
    "taxonomy_label",
    "status",
    "has_cr3bp",
    "has_ephemeris",
    "jacobi_min",
    "jacobi_max",
    "amplitude_min_km",
    "amplitude_max_km",
}
_PAGING = {"limit", "offset"}
_REPEATED = {"tag"}


class RequestError(Exception):
    """带 HTTP 状态与稳定错误码的请求错误。"""

    def __init__(
        self,
        status: HTTPStatus,
        code: str,
        message: str,
        headers: dict[str, str] | None = None,
    ) -> None:
        super().__init__(message)
        self.status = status
        self.code = code
        self.message = message
        self.headers = headers or {}


class CatalogDataset:
    """发布目录的只读视图：清单、摘要索引与记录文件。"""

    def __init__(self, root: str | Path) -> None:
        # 解析软链：切换 current 后不重启时，清单、索引与记录仍来自同一版本。
        self.root = Path(root).resolve()
        self.manifest = load_manifest(self.root)
        if self.manifest.get("api_version") != API_VERSION:
            raise ValueError(
                "数据集 API 版本与服务不一致："
                f"{self.manifest.get('api_version')!r} 与 {API_VERSION!r}"
            )
        index_path = self.root / "index.json"
        try:
            index = json.loads(index_path.read_text(encoding="utf-8"))
        except FileNotFoundError as exc:
            raise FileNotFoundError(f"数据集索引不存在：{index_path}") from exc
        if index.get("dataset_version") != self.manifest["dataset_version"]:
            raise ValueError(
                "索引与清单的数据集版本不一致："
                f"{index.get('dataset_version')!r} 与 {self.manifest['dataset_version']!r}"
            )
        self.summaries: list[dict[str, Any]] = index["records"]
        self.record_dir = self.root / "catalog" / "records"
        self.baseline_dir = self.root / "baseline"

    @property
    def dataset_version(self) -> str:
        return str(self.manifest["dataset_version"])

    def query(self, params: dict[str, list[str]]) -> tuple[list[dict[str, Any]], int]:
        """按查询参数过滤摘要，返回（当页摘要，命中总数）。"""
        unknown = set(params) - _SCALAR_FILTERS - _PAGING - _REPEATED
        if unknown:
            raise RequestError(
                HTTPStatus.BAD_REQUEST,
                "INVALID_PARAMS",
                f"未知查询参数：{', '.join(sorted(unknown))}",
            )
        orbit_family = _single(params, "orbit_family")
        family_id = _single(params, "family_id")
        orbit_class = _single(params, "orbit_class")
        taxonomy_label = _single(params, "taxonomy_label")
        status = _single(params, "status")
        libration_point = _int(params, "libration_point")
        has_cr3bp = _bool(params, "has_cr3bp")
        has_ephemeris = _bool(params, "has_ephemeris")
        jacobi_min = _float(params, "jacobi_min")
        jacobi_max = _float(params, "jacobi_max")
        amplitude_min = _float(params, "amplitude_min_km")
        amplitude_max = _float(params, "amplitude_max_km")
        tags = {tag for value in params.get("tag", []) for tag in value.split(",") if tag}

        selected: list[dict[str, Any]] = []
        for summary in self.summaries:
            classification = summary["classification"]
            if orbit_family is not None and classification["orbit_family"] != orbit_family:
                continue
            if family_id is not None and summary["family_id"] != family_id:
                continue
            if orbit_class is not None and classification["orbit_class"] != orbit_class:
                continue
            if taxonomy_label is not None and taxonomy_label not in (
                classification["taxonomy_labels"] or []
            ):
                continue
            if status is not None and summary["status"] != status:
                continue
            if libration_point is not None and classification["libration_point"] != libration_point:
                continue
            if has_cr3bp is not None and classification["has_cr3bp"] != has_cr3bp:
                continue
            if has_ephemeris is not None and classification["has_ephemeris"] != has_ephemeris:
                continue
            if not _range_matches(classification["jacobi"], jacobi_min, jacobi_max):
                continue
            if not _range_matches(classification["amplitude"], amplitude_min, amplitude_max):
                continue
            if tags and not tags.intersection(summary["tags"]):
                continue
            selected.append(summary)

        total = len(selected)
        offset = _int(params, "offset") or 0
        limit = _int(params, "limit")
        if limit is None:
            limit = _DEFAULT_LIMIT
        if limit < 1 or limit > _MAX_LIMIT:
            raise RequestError(
                HTTPStatus.BAD_REQUEST,
                "INVALID_PARAMS",
                f"limit 取值范围为 1 到 {_MAX_LIMIT}",
            )
        if offset < 0:
            raise RequestError(HTTPStatus.BAD_REQUEST, "INVALID_PARAMS", "offset 不能为负")
        return selected[offset : offset + limit], total

    def record_path(self, record_id: str) -> tuple[Path, Path]:
        try:
            safe_id = validate_record_id(record_id)
        except RecordNotFoundError as exc:
            raise RequestError(HTTPStatus.NOT_FOUND, "RECORD_NOT_FOUND", str(exc)) from exc
        meta_path = self.record_dir / f"{safe_id}.json"
        arrays_path = self.record_dir / f"{safe_id}.npz"
        if not meta_path.is_file():
            raise RequestError(HTTPStatus.NOT_FOUND, "RECORD_NOT_FOUND", f"记录不存在：{safe_id}")
        return meta_path, arrays_path

    def baseline_files(self) -> list[str]:
        return sorted(path.name for path in self.baseline_dir.iterdir() if path.is_file())


def _single(params: dict[str, list[str]], name: str) -> str | None:
    values = params.get(name)
    return values[0] if values else None


def _int(params: dict[str, list[str]], name: str) -> int | None:
    value = _single(params, name)
    if value is None:
        return None
    try:
        return int(value)
    except ValueError as exc:
        raise RequestError(
            HTTPStatus.BAD_REQUEST, "INVALID_PARAMS", f"参数 {name} 必须是整数"
        ) from exc


def _float(params: dict[str, list[str]], name: str) -> float | None:
    value = _single(params, name)
    if value is None:
        return None
    try:
        return float(value)
    except ValueError as exc:
        raise RequestError(
            HTTPStatus.BAD_REQUEST, "INVALID_PARAMS", f"参数 {name} 必须是数值"
        ) from exc


def _bool(params: dict[str, list[str]], name: str) -> bool | None:
    value = _single(params, name)
    if value is None:
        return None
    lowered = value.lower()
    if lowered in {"1", "true", "yes"}:
        return True
    if lowered in {"0", "false", "no"}:
        return False
    raise RequestError(HTTPStatus.BAD_REQUEST, "INVALID_PARAMS", f"参数 {name} 必须是布尔值")


def _range_matches(
    interval: list[float] | None, minimum: float | None, maximum: float | None
) -> bool:
    if minimum is None and maximum is None:
        return True
    if interval is None:
        return False
    low, high = interval
    if minimum is not None and high < minimum:
        return False
    return not (maximum is not None and low > maximum)


class CatalogHTTPServer(ThreadingHTTPServer):
    """带只读数据集引用的 HTTP 服务器。"""

    daemon_threads = True
    allow_reuse_address = True

    def __init__(self, address: tuple[str, int], dataset: CatalogDataset) -> None:
        super().__init__(address, CatalogRequestHandler)
        self.dataset = dataset
        self.download_semaphore = threading.BoundedSemaphore(_MAX_CONCURRENT_DOWNLOADS)


class CatalogRequestHandler(BaseHTTPRequestHandler):
    """只读路由。任何写方法在进入业务前返回 405。"""

    server: CatalogHTTPServer
    server_version = "e2m2e-catalog/1"
    sys_version = ""
    protocol_version = "HTTP/1.1"

    def do_GET(self) -> None:  # noqa: N802 - BaseHTTPRequestHandler 约定
        self._handle("GET")

    def do_HEAD(self) -> None:  # noqa: N802
        self._handle("HEAD")

    def do_POST(self) -> None:  # noqa: N802
        self._method_not_allowed()

    def do_PUT(self) -> None:  # noqa: N802
        self._method_not_allowed()

    def do_PATCH(self) -> None:  # noqa: N802
        self._method_not_allowed()

    def do_DELETE(self) -> None:  # noqa: N802
        self._method_not_allowed()

    def do_OPTIONS(self) -> None:  # noqa: N802
        self._method_not_allowed()

    def do_TRACE(self) -> None:  # noqa: N802
        self._method_not_allowed()

    def do_CONNECT(self) -> None:  # noqa: N802
        self._method_not_allowed()

    def log_message(self, format: str, *args: Any) -> None:  # noqa: A002 - 基类签名
        _LOGGER.info("%s - %s", self.address_string(), format % args)

    def send_error(self, code: int, message: str | None = None, explain: str | None = None) -> None:
        # 基类对没有 do_<METHOD> 的方法返回 501 HTML。这里统一成只读错误信封。
        command = getattr(self, "command", None)
        if int(code) == int(HTTPStatus.NOT_IMPLEMENTED) and command not in {"GET", "HEAD"}:
            self._method_not_allowed()
            return
        super().send_error(code, message, explain)

    def _method_not_allowed(self) -> None:
        self.close_connection = True
        self._send_error(
            HTTPStatus.METHOD_NOT_ALLOWED,
            "METHOD_NOT_ALLOWED",
            "服务只读，只允许 GET 与 HEAD",
            {"Allow": "GET, HEAD", "Connection": "close"},
        )

    def _handle(self, method: str) -> None:
        try:
            parsed = urlsplit(self.path)
        except ValueError:
            self._send_error(HTTPStatus.BAD_REQUEST, "INVALID_PARAMS", "请求路径无法解析")
            return
        path = parsed.path.rstrip("/") or "/"
        params = parse_qs(parsed.query, keep_blank_values=True)
        try:
            if path == "/":
                self._send_envelope(HTTPStatus.OK, self._service_info(), method)
            elif path == "/healthz":
                self._send_envelope(HTTPStatus.OK, self._health(), method)
            elif path == "/v1/manifest":
                self._send_envelope(HTTPStatus.OK, self.server.dataset.manifest, method)
            elif path == "/v1/records":
                self._query(params, method)
            elif path.startswith("/v1/records/"):
                self._record(path[len("/v1/records/") :], method)
            elif path == "/v1/baseline":
                self._baseline(method)
            elif path == "/v1/baseline/archive":
                self._send_file(
                    self.server.dataset.root / "baseline.zip", "application/zip", method
                )
            elif path == "/v1/catalog/archive":
                self._send_file(self.server.dataset.root / "catalog.zip", "application/zip", method)
            else:
                raise RequestError(HTTPStatus.NOT_FOUND, "NOT_FOUND", f"未知路径：{parsed.path}")
        except RequestError as exc:
            self._send_error(exc.status, exc.code, exc.message, exc.headers or None)
        except (BrokenPipeError, ConnectionResetError):
            self.close_connection = True
        except Exception:
            _LOGGER.exception("请求处理失败：%s %s", method, self.path)
            self._send_error(HTTPStatus.INTERNAL_SERVER_ERROR, "INTERNAL_ERROR", "服务内部错误")

    def _service_info(self) -> dict[str, Any]:
        dataset = self.server.dataset
        return {
            "service": "e2m2e catalog data",
            "api_version": dataset.manifest["api_version"],
            "dataset_version": dataset.dataset_version,
            "endpoints": {
                "manifest": "/v1/manifest",
                "records": "/v1/records",
                "record": "/v1/records/{record_id}",
                "arrays": "/v1/records/{record_id}/arrays",
                "baseline": "/v1/baseline",
                "baseline_archive": "/v1/baseline/archive",
                "catalog_archive": "/v1/catalog/archive",
            },
        }

    def _health(self) -> dict[str, Any]:
        dataset = self.server.dataset
        return {
            "dataset_version": dataset.dataset_version,
            "record_count": dataset.manifest["record_count"],
        }

    def _query(self, params: dict[str, list[str]], method: str) -> None:
        dataset = self.server.dataset
        records, total = dataset.query(params)
        meta = {
            "total": total,
            "limit": _int(params, "limit") or _DEFAULT_LIMIT,
            "offset": _int(params, "offset") or 0,
            "dataset_version": dataset.dataset_version,
        }
        self._send_envelope(HTTPStatus.OK, records, method, meta)

    def _record(self, suffix: str, method: str) -> None:
        parts = suffix.split("/")
        if len(parts) == 1:
            meta_path, _ = self.server.dataset.record_path(unquote(parts[0]))
            self._send_envelope(
                HTTPStatus.OK,
                json.loads(meta_path.read_text(encoding="utf-8")),
                method,
                {
                    "dataset_version": self.server.dataset.dataset_version,
                    "arrays_url": f"/v1/records/{quote(parts[0], safe='')}/arrays",
                },
            )
            return
        if len(parts) == 2 and parts[1] == "arrays":
            _, arrays_path = self.server.dataset.record_path(unquote(parts[0]))
            if not arrays_path.is_file():
                raise RequestError(
                    HTTPStatus.NOT_FOUND,
                    "ARRAYS_NOT_FOUND",
                    f"记录没有数组段文件：{unquote(parts[0])}",
                )
            self._send_file_body(
                arrays_path,
                "application/octet-stream",
                method,
                {
                    "Content-Disposition": f'attachment; filename="{arrays_path.name}"',
                },
            )
            return
        raise RequestError(HTTPStatus.NOT_FOUND, "NOT_FOUND", f"未知路径：{self.path}")

    def _baseline(self, method: str) -> None:
        dataset = self.server.dataset
        self._send_envelope(
            HTTPStatus.OK,
            {
                "version": dataset.manifest["baseline_version"],
                "files": dataset.baseline_files(),
                "archive": "/v1/baseline/archive",
            },
            method,
            {"dataset_version": dataset.dataset_version},
        )

    def _send_file(self, path: Path, content_type: str, method: str) -> None:
        if not path.is_file():
            raise RequestError(
                HTTPStatus.NOT_FOUND, "ARCHIVE_NOT_FOUND", f"归档不存在：{path.name}"
            )
        self._send_file_body(
            path,
            content_type,
            method,
            {
                "Content-Disposition": f'attachment; filename="{path.name}"',
            },
        )

    def _send_file_body(
        self,
        path: Path,
        content_type: str,
        method: str,
        extra: dict[str, str] | None = None,
    ) -> None:
        """分块发送文件，并限制同时进行的下载数。"""
        if not self.server.download_semaphore.acquire(blocking=False):
            raise RequestError(
                HTTPStatus.SERVICE_UNAVAILABLE,
                "SERVICE_BUSY",
                "下载并发已满，请稍后重试",
                {"Retry-After": "5"},
            )
        try:
            self._send_headers(
                HTTPStatus.OK,
                content_type,
                path.stat().st_size,
                extra,
            )
            if method != "HEAD":
                with path.open("rb") as handle:
                    while chunk := handle.read(_DOWNLOAD_CHUNK_SIZE):
                        self.wfile.write(chunk)
        finally:
            self.server.download_semaphore.release()

    def _send_envelope(
        self,
        status: HTTPStatus,
        data: Any,
        method: str,
        meta: dict[str, Any] | None = None,
    ) -> None:
        payload = {"status": "ok", "data": data, "error": None, "meta": meta or {}}
        self._send_bytes(
            status,
            json.dumps(payload, ensure_ascii=False, indent=2).encode("utf-8"),
            "application/json; charset=utf-8",
            method,
        )

    def _send_error(
        self,
        status: HTTPStatus,
        code: str,
        message: str,
        extra: dict[str, str] | None = None,
    ) -> None:
        payload = {
            "status": "error",
            "data": None,
            "error": {"code": code, "message": message, "details": {}},
            "meta": {},
        }
        self._send_bytes(
            status,
            json.dumps(payload, ensure_ascii=False, indent=2).encode("utf-8"),
            "application/json; charset=utf-8",
            self.command if self.command in {"GET", "HEAD"} else "GET",
            extra,
        )

    def _send_headers(
        self,
        status: HTTPStatus,
        content_type: str,
        length: int,
        extra: dict[str, str] | None = None,
    ) -> None:
        self.send_response(int(status))
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(length))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("X-Dataset-Version", self.server.dataset.dataset_version)
        for key, value in (extra or {}).items():
            self.send_header(key, value)
        self.end_headers()

    def _send_bytes(
        self,
        status: HTTPStatus,
        body: bytes,
        content_type: str,
        method: str,
        extra: dict[str, str] | None = None,
    ) -> None:
        self._send_headers(status, content_type, len(body), extra)
        if method != "HEAD":
            self.wfile.write(body)


def create_server(
    dataset_root: str | Path, host: str = "127.0.0.1", port: int = 0
) -> CatalogHTTPServer:
    """构造只读服务。``port=0`` 时由系统分配端口，测试与部署共用。"""
    return CatalogHTTPServer((host, int(port)), CatalogDataset(dataset_root))


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="e2m2e-catalog-service",
        description="只读轨道数据 HTTP 服务",
    )
    parser.add_argument("--dataset-root", required=True, help="发布目录，通常是 current")
    parser.add_argument("--host", default="127.0.0.1", help="绑定地址，默认只绑回环")
    parser.add_argument("--port", type=int, default=18090, help="监听端口")
    args = parser.parse_args(argv)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )
    httpd = create_server(args.dataset_root, args.host, args.port)
    port = int(httpd.server_address[1])
    sys.stdout.write(f"serving {httpd.dataset.dataset_version} on http://{args.host}:{port}\n")
    sys.stdout.flush()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        httpd.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
