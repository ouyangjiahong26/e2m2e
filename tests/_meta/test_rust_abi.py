"""Python↔Rust ABI 版本戳测试。"""

from __future__ import annotations

import pytest

from e2m2e import spice_ext as gw
from e2m2e.exceptions import RustExtensionUnavailableError

pytestmark = [pytest.mark.aux, pytest.mark.spice]

_py_abi_version = pytest.importorskip(
    "e2m2e._integrators", reason="compiled Rust extension not available"
)._py_abi_version


class TestRustAbiVersion:
    """真实 Rust 扩展的 ABI 版本契约。"""

    def test_rust_reports_abi_version(self):
        """Rust 扩展暴露 ``_py_abi_version()``，并返回正整数。"""
        v = _py_abi_version()
        assert isinstance(v, int)
        assert v >= 1

    def test_divergence_check(self):
        """Rust 报告的 ABI 必须与 Python 所需版本相等。"""
        actual = _py_abi_version()
        assert actual == gw._REQUIRED_RUST_ABI, (
            f"ABI 散度：Rust 报 v{actual}，Python 要求 v{gw._REQUIRED_RUST_ABI}。"
            "请运行 make dev 重建扩展。"
        )

    def test_stale_binary_raises_extension_unavailable(self, monkeypatch):
        """过期二进制在首次使用时以扩展不可用报错，提示 make dev 重建。"""
        monkeypatch.setattr(gw, "_REQUIRED_RUST_ABI", 9999)
        monkeypatch.setattr(gw, "_abi_ok", False)

        with pytest.raises(RustExtensionUnavailableError, match="make dev"):
            gw._check_rust_abi()

    def test_newer_binary_raises_extension_unavailable(self, monkeypatch):
        """二进制比源码新同样报错，两个方向都不放行。"""
        monkeypatch.setattr(gw, "_REQUIRED_RUST_ABI", _py_abi_version() - 1)
        monkeypatch.setattr(gw, "_abi_ok", False)

        with pytest.raises(RustExtensionUnavailableError, match="make dev"):
            gw._check_rust_abi()

    def test_import_time_check_catches_stale_binary(self, monkeypatch):
        """已加载的过期扩展在 ABI 检查时明确失败。"""
        import types

        monkeypatch.setitem(
            __import__("sys").modules,
            "e2m2e._integrators",
            types.SimpleNamespace(_py_abi_version=lambda: 0),
        )
        monkeypatch.setattr(gw, "_abi_ok", False)
        monkeypatch.setattr(gw, "_REQUIRED_RUST_ABI", 1)

        with pytest.raises(RustExtensionUnavailableError, match="make dev"):
            gw._check_rust_abi()
