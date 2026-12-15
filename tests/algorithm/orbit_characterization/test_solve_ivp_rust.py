"""``orbit_characterization._solve_ivp_rust.solve_ivp_rust`` 的失败传播约定。

扩展缺失与编程错误原样上抛，预期积分失败仍返回 ``success=False``
（ADR 0020 决策 4）。
"""

from __future__ import annotations

import numpy as np
import pytest

import e2m2e.integrators as _integrators
from e2m2e.algorithm.orbit_characterization._solve_ivp_rust import solve_ivp_rust
from e2m2e.exceptions import PropagationFailure, RustExtensionUnavailableError

# 扩展未构建时（doc build）整模块跳过。
pytest.importorskip("e2m2e._integrators")

pytestmark = pytest.mark.integrator


def _broken(monkeypatch: pytest.MonkeyPatch, exc: BaseException) -> None:
    """把 Rust ``solve_ivp_py`` 替换成固定抛 ``exc`` 的桩。"""

    def _raise(*args, **kwargs):
        raise exc

    monkeypatch.setattr(_integrators, "solve_ivp_py", _raise)


def test_extension_unavailable_propagates(monkeypatch: pytest.MonkeyPatch) -> None:
    """扩展缺失原样上抛，不转成一次普通积分失败。"""
    _broken(monkeypatch, RustExtensionUnavailableError("请先构建：make dev"))

    with pytest.raises(RustExtensionUnavailableError, match="make dev"):
        solve_ivp_rust(lambda t, y: y, (0.0, 1.0), np.zeros(2))


def test_programming_error_propagates(monkeypatch: pytest.MonkeyPatch) -> None:
    """调用签名不匹配这类编程错误上抛，不被当成积分失败。"""
    _broken(monkeypatch, TypeError("solve_ivp_py() missing 1 required positional argument"))

    with pytest.raises(TypeError, match="missing 1 required positional argument"):
        solve_ivp_rust(lambda t, y: y, (0.0, 1.0), np.zeros(2))


def test_propagation_failure_returns_unsuccessful_result(monkeypatch: pytest.MonkeyPatch) -> None:
    """确定性传播失败仍是失败结果，不是异常。"""
    _broken(monkeypatch, PropagationFailure("步长塌缩"))

    result = solve_ivp_rust(lambda t, y: y, (0.0, 1.0), np.zeros(2))

    assert result.success is False
    assert "步长塌缩" in result.message


def test_runtime_error_returns_unsuccessful_result(monkeypatch: pytest.MonkeyPatch) -> None:
    """原生 RuntimeError 仍记为积分失败。"""
    _broken(monkeypatch, RuntimeError("step size collapsed"))

    result = solve_ivp_rust(lambda t, y: y, (0.0, 1.0), np.zeros(2))

    assert result.success is False
    assert "step size collapsed" in result.message
