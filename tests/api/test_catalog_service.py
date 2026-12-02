"""只读轨道数据 HTTP 服务（issue #949）。

从发布目录启动真实 HTTP 服务，经 socket 断言路由、信封、过滤与只读约束。
"""

from __future__ import annotations

import http.client
import io
import json
import shutil
import threading
import zipfile
from collections.abc import Iterator
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.interface

from e2m2e.api.catalog_release import build_catalog_release  # noqa: E402
from e2m2e.api.catalog_service import create_server  # noqa: E402
from e2m2e.data.catalog import (  # noqa: E402
    CatalogFilter,
    CatalogStore,
    import_baseline,
)

_REPO_ROOT = Path(__file__).resolve().parents[2]
_BASELINE_DIR = _REPO_ROOT / "datasets" / "catalog_baseline"
_BUNDLES = ("baseline-axial-l1", "baseline-horseshoe-l4")
_COMMIT = "0123456789abcdef0123456789abcdef01234567"


@pytest.fixture(scope="module")
def dataset_root(tmp_path_factory: pytest.TempPathFactory) -> Path:
    root = tmp_path_factory.mktemp("catalog-release")
    source = root / "baseline-src"
    source.mkdir()
    for bundle in _BUNDLES:
        for suffix in (".json", ".npz"):
            shutil.copy2(_BASELINE_DIR / f"{bundle}{suffix}", source / f"{bundle}{suffix}")
    build_catalog_release(source, root / "published", source_commit=_COMMIT)
    return root / "published" / "current"


@pytest.fixture(scope="module")
def server(dataset_root: Path) -> Iterator[object]:
    httpd = create_server(dataset_root, host="127.0.0.1", port=0)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    try:
        yield httpd
    finally:
        httpd.shutdown()
        httpd.server_close()
        thread.join(timeout=5)


def _request(server, path: str, method: str = "GET") -> tuple[int, dict[str, str], bytes]:
    host, port = server.server_address[:2]
    conn = http.client.HTTPConnection(str(host), int(port), timeout=5)
    conn.request(method, path)
    response = conn.getresponse()
    body = response.read()
    headers = {key.lower(): value for key, value in response.getheaders()}
    conn.close()
    return response.status, headers, body


def _envelope(body: bytes) -> dict:
    payload = json.loads(body)
    assert set(payload) == {"status", "data", "error", "meta"}
    return payload


def test_health_and_manifest_report_dataset_version(server) -> None:
    status, headers, body = _request(server, "/healthz")
    assert status == 200
    health = _envelope(body)
    assert health["status"] == "ok"
    assert health["data"]["dataset_version"] == f"5.9.13+{_COMMIT[:12]}"
    assert headers["x-dataset-version"] == f"5.9.13+{_COMMIT[:12]}"

    status, _, body = _request(server, "/v1/manifest")
    assert status == 200
    manifest = _envelope(body)["data"]
    assert manifest["dataset_version"] == f"5.9.13+{_COMMIT[:12]}"
    assert manifest["record_count"] == 15
    assert manifest["baseline_version"] == "5.9.13"


def test_query_filters_and_paginates(server) -> None:
    status, _, body = _request(server, "/v1/records?orbit_family=axial")
    assert status == 200
    payload = _envelope(body)
    assert payload["meta"]["total"] == 8
    assert len(payload["data"]) == 8
    assert {row["classification"]["orbit_family"] for row in payload["data"]} == {"axial"}

    status, _, body = _request(server, "/v1/records?orbit_family=axial&limit=3&offset=2")
    assert status == 200
    payload = _envelope(body)
    assert payload["meta"]["total"] == 8
    assert payload["meta"]["limit"] == 3
    assert payload["meta"]["offset"] == 2
    assert len(payload["data"]) == 3

    status, _, body = _request(server, "/v1/records?libration_point=4&tag=baseline")
    assert status == 200
    assert _envelope(body)["meta"]["total"] == 7

    status, _, body = _request(server, "/v1/records?taxonomy_label=axial_l1")
    assert status == 200
    assert _envelope(body)["meta"]["total"] == 8

    status, _, body = _request(server, "/v1/records?has_ephemeris=false")
    assert status == 200
    assert _envelope(body)["meta"]["total"] == 15

    status, _, body = _request(server, "/v1/records?orbit_class=near_earth")
    assert status == 200
    assert _envelope(body)["meta"]["total"] == 0

    status, _, body = _request(server, "/v1/records?bogus=1")
    assert status == 400
    error = _envelope(body)["error"]
    assert error["code"] == "INVALID_PARAMS"
    assert error["details"] == {}

    status, _, body = _request(server, "/v1/records?limit=0")
    assert status == 400
    assert _envelope(body)["error"]["code"] == "INVALID_PARAMS"


def test_get_record_metadata_and_arrays(server) -> None:
    status, _, body = _request(server, "/v1/records?limit=1")
    record_id = _envelope(body)["data"][0]["record_id"]

    status, _, body = _request(server, f"/v1/records/{record_id}")
    assert status == 200
    payload = _envelope(body)
    assert payload["data"]["record_id"] == record_id
    assert payload["data"]["classification"]["orbit_family"] in {"axial", "horseshoe"}
    assert payload["meta"]["arrays_url"] == f"/v1/records/{record_id}/arrays"

    status, headers, body = _request(server, f"/v1/records/{record_id}/arrays")
    assert status == 200
    assert headers["content-type"] == "application/octet-stream"
    assert record_id in headers["content-disposition"]
    with np.load(io.BytesIO(body)) as arrays:
        assert "cr3bp/states" in arrays.files
        assert arrays["cr3bp/states"].ndim == 2

    status, _, body = _request(server, "/v1/records/no-such-record")
    assert status == 404
    assert _envelope(body)["error"]["code"] == "RECORD_NOT_FOUND"

    status, _, body = _request(server, "/v1/records/..%2Fmanifest.json")
    assert status == 404
    assert _envelope(body)["error"]["code"] == "RECORD_NOT_FOUND"


def test_archives_are_downloadable(server, tmp_path: Path) -> None:
    status, _, body = _request(server, "/v1/baseline")
    assert status == 200
    baseline = _envelope(body)["data"]
    expected_files = sorted(
        f"{bundle}{suffix}" for bundle in _BUNDLES for suffix in (".json", ".npz")
    )
    assert baseline["version"] == "5.9.13"
    assert baseline["files"] == expected_files

    status, headers, body = _request(server, "/v1/baseline/archive")
    assert status == 200
    assert headers["content-type"] == "application/zip"
    with zipfile.ZipFile(io.BytesIO(body)) as archive:
        assert sorted(archive.namelist()) == expected_files
        archive.extractall(tmp_path / "baseline")
    store = CatalogStore(tmp_path / "imported")
    assert import_baseline(store, tmp_path / "baseline") == 15

    status, headers, body = _request(server, "/v1/catalog/archive")
    assert status == 200
    with zipfile.ZipFile(io.BytesIO(body)) as archive:
        assert "records/" in archive.namelist()
        archive.extractall(tmp_path / "catalog")
    store = CatalogStore(tmp_path / "catalog")
    assert len(store.query(CatalogFilter())) == 15


def test_only_get_and_head_are_allowed(server) -> None:
    for method in ("POST", "PUT", "PATCH", "DELETE", "OPTIONS", "PROPFIND"):
        status, headers, body = _request(server, "/v1/records", method=method)
        assert status == 405
        assert headers["allow"] == "GET, HEAD"
        assert _envelope(body)["error"]["code"] == "METHOD_NOT_ALLOWED"

    status, headers, get_body = _request(server, "/v1/manifest")
    assert status == 200
    status, head_headers, head_body = _request(server, "/v1/manifest", method="HEAD")
    assert status == 200
    assert head_body == b""
    assert int(head_headers["content-length"]) == len(get_body)

    status, head_headers, head_body = _request(server, "/v1/catalog/archive", method="HEAD")
    assert status == 200
    assert head_body == b""
    assert int(head_headers["content-length"]) > 0

    status, _, body = _request(server, "/v1/unknown")
    assert status == 404
    assert _envelope(body)["error"]["code"] == "NOT_FOUND"


def test_download_concurrency_cap_returns_503(server) -> None:
    held = 0
    while server.download_semaphore.acquire(blocking=False):
        held += 1
    try:
        status, headers, body = _request(server, "/v1/catalog/archive")
        assert status == 503
        assert headers["retry-after"] == "5"
        assert _envelope(body)["error"]["code"] == "SERVICE_BUSY"
    finally:
        for _ in range(held):
            server.download_semaphore.release()


def test_missing_arrays_and_archive_return_404(dataset_root: Path, tmp_path: Path) -> None:
    release = tmp_path / "release"
    shutil.copytree(dataset_root.resolve(), release)
    index = json.loads((release / "index.json").read_text(encoding="utf-8"))
    record_id = index["records"][0]["record_id"]
    (release / "catalog" / "records" / f"{record_id}.npz").unlink()
    (release / "catalog.zip").unlink()

    httpd = create_server(release, host="127.0.0.1", port=0)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    try:
        status, _, body = _request(httpd, f"/v1/records/{record_id}")
        assert status == 200

        status, _, body = _request(httpd, f"/v1/records/{record_id}/arrays")
        assert status == 404
        assert _envelope(body)["error"]["code"] == "ARRAYS_NOT_FOUND"

        status, _, body = _request(httpd, "/v1/catalog/archive")
        assert status == 404
        assert _envelope(body)["error"]["code"] == "ARCHIVE_NOT_FOUND"
    finally:
        httpd.shutdown()
        httpd.server_close()
        thread.join(timeout=5)
