"""Rust ``solve_ivp`` 适配器的扩展门测试（#895）。

适配器必须经 ``require_rust_extension`` 取值：扩展过期时报 ABI 不一致，
符号缺失时报缺符号，两者都带 ``make dev`` 指引，而不是裸 ``ImportError``
或调用时的签名错误。
"""

from __future__ import annotations

import pytest

from e2m2e import integrators, spice_ext
from e2m2e.algorithm.orbit_characterization._solve_ivp_rust import solve_ivp_rust
from e2m2e.exceptions import RustExtensionUnavailableError

pytestmark = pytest.mark.orchestration

_py_abi_version = pytest.importorskip(
    "e2m2e._integrators", reason="compiled Rust extension not available"
)._py_abi_version


def _rhs(t: float, y):
    return y


def test_missing_symbol_raises_with_make_dev_hint(monkeypatch):
    """扩展符号缺失时给出符号门错误，而不是 AttributeError。"""
    monkeypatch.setattr(spice_ext, "_abi_ok", False)
    monkeypatch.setattr(integrators, "solve_ivp_py", None)

    with pytest.raises(RustExtensionUnavailableError, match="make dev"):
        solve_ivp_rust(_rhs, (0.0, 1.0), [1.0])


def test_abi_mismatch_raises_with_make_dev_hint(monkeypatch):
    """ABI 版本不一致时在取值前拦下。"""
    monkeypatch.setattr(spice_ext, "_abi_ok", False)
    monkeypatch.setattr(spice_ext, "_REQUIRED_RUST_ABI", _py_abi_version() + 1)

    with pytest.raises(RuntimeError, match="make dev"):
        solve_ivp_rust(_rhs, (0.0, 1.0), [1.0])
