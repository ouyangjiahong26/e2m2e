"""Rust 积分器扩展的模块表面与结果对象契约测试。

统一检查公开符号、枚举成员与跨边界结果对象的归一化，
取代过去散落在各方法文件里的 imports smoke 测试。
"""

from types import SimpleNamespace

import pytest

from e2m2e import integrators
from e2m2e.exceptions import RustExtensionUnavailableError
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.integrator


def test_module_surface_exports_steppers():
    """公开模块导出全部积分器符号：RK 族、多步族、Cowell、事件路径。"""
    from e2m2e.integrators import (
        MultistepMethod,
        RkMethod,
        cowell_step,
        initialize_abm_history,
        initialize_cowell_history,
        multistep_step,
        rk_step,
        solve_ivp_events,
    )

    assert RkMethod.PD45 is not None
    assert RkMethod.PD78 is not None
    assert RkMethod.RK89 is not None
    assert MultistepMethod.ABM is not None
    for symbol in (
        rk_step,
        multistep_step,
        cowell_step,
        initialize_abm_history,
        initialize_cowell_history,
        solve_ivp_events,
    ):
        assert callable(symbol)


def test_extension_smoke():
    """Rust 扩展模块可导入并响应。"""
    from e2m2e.integrators import hello_integrators

    assert hello_integrators() == "hello from e2m2e-integrators"


def test_shooting_result_normalizes_and_validates_contract():
    raw = SimpleNamespace(
        status="converged",
        cause="none",
        message="多重打靶收敛",
        iterations=3,
    )

    result = integrators._ShootingResult(raw)

    assert result.status is ConvergenceState.CONVERGED
    assert result.cause is FailureCause.NONE
    assert result.message == "多重打靶收敛"
    assert result.iterations == 3


def test_shooting_result_rejects_inconsistent_status_and_cause():
    raw = SimpleNamespace(
        status="converged",
        cause="max_iterations_reached",
        message="错误组合",
    )

    with pytest.raises(ValueError, match="状态与原因不一致"):
        integrators._ShootingResult(raw)


def test_normalized_binding_reports_missing_extension_symbol(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """扩展原函数缺失时打靶入口抛统一错误，而不是恒真判空后崩在调用上。

    工厂从 ``_RAW_BINDINGS`` 取原始函数，这条用例把某一项置 None 来走缺失
    分支；报错文案与 ``spice_ext`` 同一实现（#911）。
    """
    monkeypatch.setitem(integrators._RAW_BINDINGS, "multiple_shooting_correct_py", None)

    with pytest.raises(RustExtensionUnavailableError) as excinfo:
        integrators.multiple_shooting_correct_py()

    message = str(excinfo.value)
    assert "multiple_shooting_correct_py" in message
    assert "make dev" in message


def test_ffi_call_counter_symbols_are_gone():
    """扩展不再提供恒真的 cspice FFI 调用计数（#897）。

    纯 Rust 后端接管全部查询后计数没有递增点，``ephem_ffi_call_count``
    恒返回 0，零 cspice 断言失去鉴别力。两个名字连同 Rust 导出一起删除，
    零 cspice 由结构保证，不再有运行期计数。
    """
    for name in ("ephem_ffi_call_count", "reset_ephem_ffi_call_count"):
        with pytest.raises(AttributeError):
            getattr(integrators, name)
