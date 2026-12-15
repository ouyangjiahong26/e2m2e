"""地月空间轨道表征完整流程的冒烟测试。

覆盖完整四步约化、``rho ↔ param`` 往返、显式 CR3BP 降级、失败时保留
已完成子结果，以及非法输入拒绝。测试只穿过 :class:`OrbitCharacterizationPipeline`
接口，不重复检查构造参数、导出位置和 metadata 实现细节。

SPICE leapseconds 不可用时，fixture 显式声明 ``spice_optional=True`` 走纯
CR3BP 路径（显式选择，非隐式降级），冒烟测试在该路径下仍能通过（与
``test_dynamical_substitution.py`` 一致）。
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from spiceypy.utils.exceptions import SpiceyError

from e2m2e.algorithm.orbit_characterization import (
    OrbitCharacterizationPipeline,
    OrbitCharacterizationResult,
)
from e2m2e.algorithm.orbit_characterization.center_manifold import CenterManifoldResult
from e2m2e.algorithm.orbit_characterization.dynamical_substitution import (
    DynamicalSubstituteResult,
)
from e2m2e.algorithm.orbit_characterization.quasi_floquet import QuasiFloquetResult
from e2m2e.data.templates.enums import LibrationPoint
from e2m2e.exceptions import RustExtensionUnavailableError
from e2m2e.status import ConvergenceState

pytestmark = pytest.mark.theory


# ---------------------------------------------------------------------------
# 公共 fixture
# ---------------------------------------------------------------------------


@pytest.fixture
def l1_context(earth_moon_system):
    """L1 共线点上下文，显式纯 CR3BP（不探 SPICE）。

    本文件的测试以完整流程为对象，以纯 CR3BP 归一化模型为前提。显式 force_cr3bp
    使结果与同 worker 内其他模块留下的内核池状态无关（ADR 0020：
    显式选择，不靠环境巧合）。
    """
    from e2m2e.algorithm.orbit_characterization import OrbitCharacterizationContext
    from e2m2e.algorithm.orbit_characterization.constants import JD0_J2000

    return OrbitCharacterizationContext(
        system=earth_moon_system,
        libration_point=LibrationPoint.L1,
        epoch=JD0_J2000,
        order=4,
        force_cr3bp=True,
    )


@pytest.fixture
def fast_pipeline(l1_context) -> OrbitCharacterizationPipeline:
    """小窗口的 ``OrbitCharacterizationPipeline``，让完整流程的 ``reduce`` 在数秒内完成。

    动力学替代默认窗口 ``t_total=0.1·2^16`` 太慢。这里压到 ``4.0 TU``，
    与 ``test_dynamical_substitution.tiny_corrector`` 同量级。中心流形
    截断到 5 阶（足以完成两步 Lie 变换）。
    """
    return OrbitCharacterizationPipeline(
        context=l1_context,
        # CR3BP 归一化模型（无 SPICE 内核池）下 QF 须用 constant 方法
        # （M(t) 常数矩阵，ADR 0020 决策 4 显式选择，不静默降级）。
        quasi_floquet_method="constant",
        center_max_order=5,
        center_steps=("invariant", "center"),
        dynamical_kwargs={
            "t_total": 4.0,
            "node_step": 0.8,
            "dense_step": 0.2,
            "max_iter": 3,
            "tolerance": 1e-6,
            "prefer": "fft",
        },
    )


# ---------------------------------------------------------------------------
# 完整流程冒烟测试（验收标准 #1、#2）
# ---------------------------------------------------------------------------


def test_reduce_returns_orbit_characterization_result(fast_pipeline):
    """``reduce(orbit)`` 返回 :class:`OrbitCharacterizationResult` 且暴露四个子句柄。"""
    x0 = np.array([1e-3, -1e-3, 0.0, 0.0, 1e-4, -1e-4])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # 屏蔽 SPICE 降级警告
        result = fast_pipeline.reduce(x0)

    assert isinstance(result, OrbitCharacterizationResult)
    assert result.context is fast_pipeline.context
    assert result.order == int(fast_pipeline.context.order)
    # 四个子句柄全部填充
    assert isinstance(result.ds_result, DynamicalSubstituteResult)
    assert isinstance(result.qf_result, QuasiFloquetResult)
    assert isinstance(result.cm_result, CenterManifoldResult)
    assert result.catalog_transformer is not None
    # 通用诊断字段
    assert result.status is ConvergenceState.CONVERGED
    assert isinstance(result.message, str) and result.message
    assert np.isfinite(result.residual)


def test_catalog_transformer_roundtrip(fast_pipeline):
    """完整调用路径上 rho 转 param 再转回 rho 的往返在合成初值上数值自洽。"""
    x0 = np.array([1e-3, -1e-3, 0.0, 0.0, 1e-4, -1e-4])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = fast_pipeline.reduce(x0)

    tr = result.catalog_transformer
    t = 1.0
    param = tr.rho_to_param(x0, t)
    back = tr.param_to_rho(param, t)
    # 高阶 Lie 级数段主导，整体放宽（与 test_catalog 的完整往返一致）
    np.testing.assert_allclose(back, x0, atol=1e-6)


def _spice_optional_setup(earth_moon_system):
    """构造显式 spice_optional 的 ``OrbitCharacterizationPipeline`` 与未设 force_cr3bp 的上下文。"""
    from e2m2e.algorithm.orbit_characterization import OrbitCharacterizationContext
    from e2m2e.algorithm.orbit_characterization.constants import JD0_J2000

    context = OrbitCharacterizationContext(
        system=earth_moon_system,
        libration_point=LibrationPoint.L1,
        epoch=JD0_J2000,
        order=4,
    )
    pipeline = OrbitCharacterizationPipeline(
        context=context,
        quasi_floquet_method="constant",
        center_max_order=4,
        dynamical_kwargs={
            "t_total": 4.0,
            "node_step": 0.8,
            "dense_step": 0.2,
            "max_iter": 3,
            "tolerance": 1e-6,
            "prefer": "fft",
            "spice_optional": True,
        },
    )
    return pipeline, context


def _inject_spice_failure(monkeypatch, exc: BaseException) -> None:
    """让星历探测与动力学右端项构造都抛 ``exc``。"""
    import e2m2e.algorithm.orbit_characterization.dynamical_substitution as ds

    def _broken(*args, **kwargs):
        raise exc

    monkeypatch.setattr(
        "e2m2e.algorithm.orbit_characterization._ephemeris.eval_params",
        _broken,
        raising=False,
    )
    monkeypatch.setattr(ds, "_build_dynamics_rhs_spice", _broken)


@pytest.mark.parametrize(
    "exc",
    [RuntimeError("simulated SPICE missing"), SpiceyError("simulated SPICE error")],
    ids=["runtime_error", "spicey_error"],
)
def test_reduce_works_without_spice_kernels(earth_moon_system, monkeypatch, exc):
    """显式 spice_optional 路径：星历失败时降级为纯 CR3BP 仍能运行。

    与共享 fixture 的显式 CR3BP 上下文不同，本测试针对降级分支本身，
    故构造未设 force_cr3bp 的上下文并以 monkeypatch 模拟内核缺失。
    两条用例分别覆盖 ``_is_ephemeris_failure`` 的 RuntimeError 与
    SpiceyError 分支。
    """
    pipeline, context = _spice_optional_setup(earth_moon_system)
    _inject_spice_failure(monkeypatch, exc)

    x0 = np.array([1e-3, 0.0, 0.0, 0.0, 0.0, 0.0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = pipeline.reduce(x0)

    assert result.status is ConvergenceState.CONVERGED
    assert result.ds_result.spice_available is False
    assert result.catalog_transformer is not None
    # 降级只发生在 ``OrbitCharacterizationPipeline`` 内部的副本上，调用方持有的 context 不被改写。
    assert context.force_cr3bp is False
    assert pipeline.context.force_cr3bp is False
    assert result.context is not context
    assert result.context.force_cr3bp is True
    transformer = result.catalog_transformer
    x = np.array([1e-3, -1e-3, 0.0, 0.0, 1e-4, -1e-4])
    param = transformer.rho_to_param(x, 1.0)
    np.testing.assert_allclose(transformer.param_to_rho(param, 1.0), x, atol=1e-6)


def test_reduce_does_not_degrade_on_extension_unavailable(earth_moon_system, monkeypatch):
    """``spice_optional=True`` 也不把扩展缺失当成星历失败降级。"""
    pipeline, context = _spice_optional_setup(earth_moon_system)
    _inject_spice_failure(
        monkeypatch,
        RustExtensionUnavailableError("e2m2e._integrators 不可用，请先构建：make dev"),
    )

    result = pipeline.reduce(np.array([1e-3, 0.0, 0.0, 0.0, 0.0, 0.0]))

    assert result.status is not ConvergenceState.CONVERGED
    assert result.ds_result is None
    assert "make dev" in result.message
    assert context.force_cr3bp is False


# ---------------------------------------------------------------------------
# 输入校验与失败路径
# ---------------------------------------------------------------------------


def test_reduce_rejects_bad_orbit_shape(fast_pipeline):
    """orbit 非 (6,) 时直接抛 ValueError（调用方错误）。"""
    with pytest.raises(ValueError, match="orbit"):
        fast_pipeline.reduce(np.zeros(5))


def test_failure_records_completed_subresults(l1_context, monkeypatch):
    """某步异常时 success=False，保留已完成子结果，message 记录失败步骤。"""

    # 让 quasi-Floquet 步抛异常，DS 步应已完成
    def _boom(*args, **kwargs):
        raise RuntimeError("synthetic QF failure")

    monkeypatch.setattr(
        "e2m2e.algorithm.orbit_characterization.quasi_floquet.QuasiFloquetReducer.reduce",
        _boom,
    )

    pipeline = OrbitCharacterizationPipeline(
        context=l1_context,
        center_max_order=4,
        dynamical_kwargs={
            "t_total": 2.0,
            "node_step": 0.8,
            "dense_step": 0.4,
            "max_iter": 2,
            "tolerance": 1e-6,
            "prefer": "fft",
        },
    )
    x0 = np.array([1e-3, 0.0, 0.0, 0.0, 0.0, 0.0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = pipeline.reduce(x0)

    assert result.status is ConvergenceState.FAILED
    assert "quasi_floquet" in result.message
    # DS 步已完成，后续步骤为 None
    assert isinstance(result.ds_result, DynamicalSubstituteResult)
    assert result.qf_result is None
    assert result.cm_result is None
    assert result.catalog_transformer is None
    assert result.metadata["failed_step"] == "quasi_floquet"
