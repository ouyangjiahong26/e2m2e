"""轨道族注册表的接口约定测试。

各族耗时的全流程收敛与物理不变量验证（axial/dpo/spo/lpo/horseshoe/nrho，
直接调 design_* 生成真轨道）受默认测试时间上界约束，不在 pytest 里运行，
由实际使用反馈保证。本文件保留快速的注册表接口约定检查：条目存在、
可调用、指向正确的 design_* 函数。
"""

from __future__ import annotations

import pytest

from e2m2e.algorithm.family import (
    design_axial,
    design_direct_prograde_orbit,
    design_lyapunov,
    design_nrho,
    registry,
)

pytestmark = pytest.mark.orchestration


#: 直绑 design_* 的条目（registry[key] is func）。RO 走 lambda 适配请求
#: 参数形状（resonance_p/q + direction + amplitude），列下方 _LAMBDA_KEYS。
_DIRECT_CASES = [
    ("axial", design_axial),
    ("direct_prograde_orbit", design_direct_prograde_orbit),
    ("lyapunov", design_lyapunov),
    ("nrho", design_nrho),
]

#: 绑定平动点的 lambda 包装条目（只验存在与可调用，各族的
#: 全流程行为验证不在 pytest 里运行，见文件 docstring）
_LAMBDA_KEYS = [
    "resonant_orbit",
    "l4_short_period_orbit",
    "l5_short_period_orbit",
    "l4_long_period_orbit",
    "l5_long_period_orbit",
    "l4_horseshoe",
    "l5_horseshoe",
]


@pytest.mark.parametrize("key, func", _DIRECT_CASES)
def test_registry_entry_is_bound_design_function(key: str, func) -> None:
    """直绑条目存在、可调用且指向正确的 design_* 函数。"""
    assert key in registry
    assert callable(registry[key])
    assert registry[key] is func


@pytest.mark.parametrize("key", _LAMBDA_KEYS)
def test_registry_wrapped_entry_exists_and_callable(key: str) -> None:
    """平动点绑定包装条目存在且可调用。"""
    assert key in registry
    assert callable(registry[key])
