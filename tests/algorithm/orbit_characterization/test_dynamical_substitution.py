"""``orbit_characterization.dynamical_substitution`` 测试。

- :class:`DynamicalSubstituteCorrector` 可构造，``reduce`` 返回
  :class:`DynamicalSubstituteResult`。
- 结果具备 ``substitute_orbit`` / ``W_poly`` / ``Wdot_poly`` /
  ``tlist`` / ``shooting_result`` 等接口约定要求的字段。
- 在零初值 / 较小窗口下烟测通过。
- 选定 NAFF 后端而不可用时抛错（ADR 0020 决策 4，不静默降级）。
- :func:`multiple_shooting_newton` 在玩具动力学上能收敛。
- :func:`solve_block_tridiagonal` 数值正确性。
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from kernel_helpers import requires_spice

from e2m2e.algorithm.orbit_characterization.constants import JD0_J2000
from e2m2e.algorithm.orbit_characterization.dynamical_substitution import (
    DynamicalSubstituteCorrector,
    DynamicalSubstituteResult,
    _bdot2a,
    _second_derivative,
)
from e2m2e.algorithm.orbit_characterization.substitute_shooting import (
    MultipleShootingResult,
    ODESubstituteSolver,
    ShootingPatch,
    multiple_shooting_newton,
    solve_block_tridiagonal,
)
from e2m2e.data.templates.enums import LibrationPoint
from e2m2e.exceptions import RustExtensionUnavailableError
from e2m2e.status import ConvergenceState

pytestmark = pytest.mark.theory


# ---------------------------------------------------------------------------
# 公共 fixture
# ---------------------------------------------------------------------------


@pytest.fixture
def l1_context(earth_moon_system):
    """L1 共线点上下文（与现有测试一致）。"""
    from e2m2e.algorithm.orbit_characterization import OrbitCharacterizationContext

    return OrbitCharacterizationContext(
        system=earth_moon_system,
        libration_point=LibrationPoint.L1,
        epoch=JD0_J2000,
        order=4,
    )


@pytest.fixture
def l1_context_cr3bp(l1_context):
    """显式纯 CR3BP 上下文（force_cr3bp=True，不探 SPICE）。

    tiny/naff corrector 的烟测以纯 CR3BP 为前提。显式声明使结果与同
    worker 内其他模块留下的内核池状态无关（ADR 0020：显式选择）。
    """
    from e2m2e.algorithm.orbit_characterization import OrbitCharacterizationContext

    return OrbitCharacterizationContext(
        system=l1_context.system,
        libration_point=l1_context.libration_point,
        epoch=l1_context.epoch,
        order=l1_context.order,
        force_cr3bp=True,
    )


@pytest.fixture
def tiny_corrector(l1_context_cr3bp) -> DynamicalSubstituteCorrector:
    """极小窗口 corrector，让 ``reduce`` 在 < 5 s 完成（不依赖 SPICE）。"""
    return DynamicalSubstituteCorrector(
        context=l1_context_cr3bp,
        t_total=4.0,
        node_step=0.8,
        dense_step=0.2,
        max_iter=3,
        tolerance=1e-6,
        prefer="fft",
    )


@pytest.fixture
def naff_corrector(l1_context_cr3bp) -> DynamicalSubstituteCorrector:
    """显式选定 NAFF 后端的 corrector，用于验证资源缺失时的报错路径。"""
    return DynamicalSubstituteCorrector(
        context=l1_context_cr3bp,
        t_total=4.0,
        node_step=0.8,
        dense_step=0.2,
        max_iter=3,
        tolerance=1e-6,
        prefer="naff",
    )


# ---------------------------------------------------------------------------
# Corrector.reduce 烟测
# ---------------------------------------------------------------------------


def test_reduce_returns_dataclass_with_required_fields(tiny_corrector):
    """``reduce`` 返回 :class:`DynamicalSubstituteResult` 且字段齐备。"""
    result = tiny_corrector.reduce()
    assert isinstance(result, DynamicalSubstituteResult)
    assert result.context is tiny_corrector.context
    assert result.order == int(tiny_corrector.context.order)
    # 接口约定的必备字段：substitute_orbit / W_poly / Wdot_poly
    assert result.substitute_orbit is not None
    assert isinstance(result.W_poly, dict)
    assert isinstance(result.Wdot_poly, dict)
    # tlist 与 Xlist 形状
    assert result.tlist.ndim == 1
    assert result.Xlist.ndim == 2
    assert result.Xlist.shape[1] == 6
    assert result.Xlist.shape[0] == result.tlist.shape[0]
    # 至少含 6 个线性分量（q1/q2/q3/p1/p2/p3）
    expected_keys = {
        (1, 0, 0, 0, 0, 0),
        (0, 1, 0, 0, 0, 0),
        (0, 0, 1, 0, 0, 0),
        (0, 0, 0, 1, 0, 0),
        (0, 0, 0, 0, 1, 0),
        (0, 0, 0, 0, 0, 1),
    }
    assert expected_keys.issubset(set(result.W_poly.keys()))
    assert expected_keys.issubset(set(result.Wdot_poly.keys()))


def test_reduce_uses_seed_when_provided(tiny_corrector):
    """``seed`` 显式传入时初始 X_Q 各节点都应是该 seed。"""
    seed = np.array([1e-3, -1e-3, 0.0, 0.0, 1e-4, -1e-4])
    result = tiny_corrector.reduce(seed=seed)
    assert result.shooting_result is not None
    # shooting 节点不一定仍等于 seed（Newton 迭代会改），但稠密输出至少存在
    assert result.Xlist.shape[0] >= result.shooting_result.t_Q.shape[0]


def test_reduce_rejects_invalid_seed_shape(tiny_corrector):
    """``seed`` 不是 ``(6,)`` 时抛 :class:`ValueError`。"""
    with pytest.raises(ValueError, match="seed"):
        tiny_corrector.reduce(seed=np.zeros(5))


def test_reduce_prefer_naff_raises_when_naff_unavailable(
    naff_corrector, monkeypatch: pytest.MonkeyPatch
):
    """显式选定 NAFF 后端而二进制不可用时，``reduce`` 抛错而非静默降级。"""
    monkeypatch.setattr(
        "e2m2e.algorithm.orbit_characterization.fft._resolve_naff_binary",
        lambda: None,
    )
    with pytest.raises(RuntimeError, match="NAFF"):
        naff_corrector.reduce()


# ---------------------------------------------------------------------------
# 玩具动力学上的多重打靶
# ---------------------------------------------------------------------------


def _toy_rhs(t: float, X):
    """纯衰减动力学：``rho_dot = 0``，``rho_ddot = -rho``。解可解析。"""
    X = np.asarray(X, dtype=float).ravel()
    return np.concatenate([X[3:6], -X[:3]])


def test_multiple_shooting_newton_converges_on_toy_dynamics():
    """玩具动力学 ``rho_ddot = -rho`` 上 Newton 多重打靶应让残差低于初始值。"""
    n_nodes = 11
    t_Q = np.linspace(0.0, 2.0 * np.pi, n_nodes)
    X0 = np.array([1.0, 0.0, 0.0, 0.0, 1.0, 0.0])
    X_Q = np.tile(X0, (n_nodes, 1))

    solver = ODESubstituteSolver(rhs=_toy_rhs, rtol=1e-12, atol=1e-14)
    initial = ShootingPatch(t_Q=t_Q, X_Q=X_Q)
    result = multiple_shooting_newton(
        initial,
        solver,
        max_iter=10,
        tolerance=1e-9,
    )
    assert isinstance(result, MultipleShootingResult)
    assert result.status is ConvergenceState.CONVERGED
    # 即使不严格收敛，残差应显著下降
    assert result.max_residual < 1.0
    assert len(result.residual_history) == result.iterations


def _zero_rhs(t, X):
    """恒零右端项，用于边界条件测试。"""
    return np.zeros(6)


def test_multiple_shooting_newton_rejects_too_few_nodes():
    """少于 2 个节点时抛 :class:`ValueError`。"""
    solver = ODESubstituteSolver(rhs=_zero_rhs)
    patch = ShootingPatch(t_Q=np.array([0.0]), X_Q=np.zeros((1, 6)))
    with pytest.raises(ValueError, match="节点"):
        multiple_shooting_newton(patch, solver)


def test_multiple_shooting_newton_rejects_invalid_iter_args():
    """``max_iter < 1`` 或 ``tolerance <= 0`` 抛 :class:`ValueError`。"""
    solver = ODESubstituteSolver(rhs=_zero_rhs)
    patch = ShootingPatch(t_Q=np.array([0.0, 1.0]), X_Q=np.zeros((2, 6)))
    with pytest.raises(ValueError, match="max_iter"):
        multiple_shooting_newton(patch, solver, max_iter=0)
    with pytest.raises(ValueError, match="tolerance"):
        multiple_shooting_newton(patch, solver, tolerance=0.0)


# ---------------------------------------------------------------------------
# solve_block_tridiagonal 直接测试
# ---------------------------------------------------------------------------


def test_solve_block_tridiagonal_zero_residual_short_circuit():
    """当 ``Xf_i == X_Q_{i+1}`` 时，修正量应接近 0。"""
    rng = np.random.default_rng(0)
    n_seg = 4
    X_Q = rng.normal(scale=0.1, size=(n_seg + 1, 6))
    phi_stack = np.tile(np.eye(6), (n_seg, 1, 1))
    xf_stack = X_Q[1:].copy()

    delta_Q, errs = solve_block_tridiagonal(phi_stack, xf_stack, X_Q)
    assert all(e < 1e-12 for e in errs)
    assert np.linalg.norm(delta_Q) < 1e-9


def test_solve_block_tridiagonal_drive_residual_to_zero_in_toy_setting():
    """对玩具连续性残差，Newton 收敛应让残差降到极小。"""
    n_seg = 6
    rng = np.random.default_rng(1)
    X_Q = rng.normal(scale=0.5, size=(n_seg + 1, 6))
    # 故意构造 Xf 与 X_Q_{i+1} 有偏差
    xf_stack = X_Q[1:] + 0.1 * rng.normal(scale=1.0, size=(n_seg, 6))
    phi_stack = np.tile(np.eye(6), (n_seg, 1, 1))

    delta_Q, errs_before = solve_block_tridiagonal(phi_stack, xf_stack, X_Q)
    X_Q_new = X_Q + delta_Q
    _, errs_after = solve_block_tridiagonal(phi_stack, xf_stack, X_Q_new)

    assert max(errs_after) < max(errs_before)
    # 单次 Newton 步在玩具问题上不应让残差爆炸
    assert max(errs_after) < 2.0 * max(errs_before)


def test_solve_block_tridiagonal_rejects_shape_mismatch():
    """``xf_stack`` / ``X_Q`` 形状不匹配时抛 :class:`ValueError`。"""
    phi_stack = np.tile(np.eye(6), (3, 1, 1))
    xf_stack = np.zeros((2, 6))
    X_Q = np.zeros((4, 6))
    with pytest.raises(ValueError, match="xf_stack"):
        solve_block_tridiagonal(phi_stack, xf_stack, X_Q)


# ---------------------------------------------------------------------------
# ODESubstituteSolver 基础烟测
# ---------------------------------------------------------------------------


def test_ode_substitute_solver_matches_direct_integration_for_toy_rhs():
    """ODE solver 终端状态应与 ``solve_ivp`` 单次积分一致。"""
    from scipy.integrate import solve_ivp

    solver = ODESubstituteSolver(rhs=_toy_rhs, rtol=1e-12, atol=1e-14)
    x0 = np.array([1.0, 0.0, 0.0, 0.0, 1.0, 0.0])
    xf, phi = solver.propagate_segment(0.0, np.pi / 2, x0)

    sol = solve_ivp(_toy_rhs, (0.0, np.pi / 2), x0, method="DOP853", rtol=1e-12, atol=1e-14)
    np.testing.assert_allclose(xf, sol.y[:, -1], atol=1e-9)
    # STM 在 rho_ddot=-rho 问题上应当近似 [[cos, 0, sin], ...]
    expected_phi = np.array(
        [
            [0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            [-1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, -1.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
        ]
    )
    np.testing.assert_allclose(phi, expected_phi, atol=1e-6)


def test_ode_substitute_solver_rejects_bad_shape():
    """``x0`` 不是 ``(6,)`` 时抛 :class:`ValueError`。"""
    solver = ODESubstituteSolver(rhs=_toy_rhs)
    with pytest.raises(ValueError, match="x0"):
        solver.propagate_segment(0.0, 1.0, np.zeros(5))


# ---------------------------------------------------------------------------
# SPICE 不可用时的优雅降级（无 SPICE 内核的 CI 环境）
# ---------------------------------------------------------------------------


def test_reduce_works_without_spice_kernels(l1_context, monkeypatch):
    """``spice_optional=True`` 时即使 SPICE 不可用也应给出合理结果。

    与 tiny_corrector 的显式 CR3BP 上下文不同，本测试针对探测降级分支
    本身，故用未设 force_cr3bp 的上下文。
    """
    tiny_corrector = DynamicalSubstituteCorrector(
        context=l1_context,
        t_total=4.0,
        node_step=0.8,
        dense_step=0.2,
        max_iter=3,
        tolerance=1e-6,
        prefer="fft",
        spice_optional=True,
    )
    # 强行让 _ephemeris.eval_params 抛 RuntimeError 模拟 SPICE 缺失
    import e2m2e.algorithm.orbit_characterization.dynamical_substitution as ds

    def _broken(*args, **kwargs):
        raise RuntimeError("simulated SPICE missing")

    monkeypatch.setattr(
        "e2m2e.algorithm.orbit_characterization._ephemeris.eval_params",
        _broken,
        raising=False,
    )
    # 同时让 _build_dynamics_rhs_spice 走异常路径
    monkeypatch.setattr(ds, "_build_dynamics_rhs_spice", _broken)

    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        result = tiny_corrector.reduce()
    assert result.spice_available is False
    assert result.tlist.size > 0
    assert result.Xlist.size > 0


# ---------------------------------------------------------------------------
# 短窗口星历冒烟（验收标准 #3 的长弧判定已移入手工诊断）
# ---------------------------------------------------------------------------


@pytest.mark.spice
@requires_spice
def test_substitute_orbit_runs_with_ephemeris(l1_context, spice_manager):
    """星历模型下短窗口 ``reduce`` 经 SPICE 路径运行并返回有限结果。

    完整 ``T_total = 0.1·2^16`` 窗口的中心流形频率压制判定需要
    ``2 pi/T_total approx 9.6e-5`` rad/TU 的频率分辨率才能分辨受迫频率与
    nu_1/nu_2，属长弧负载。该判定归
    ``scripts/diagnose_dynamical_substitution.py`` 手工诊断。默认套件只
    验证星历路径可用、结果有限。FFT 检测逻辑本身由
    ``test_fft.test_fft_extract_detects_suppressed_center_manifold_frequency``
    在合成数据上覆盖。
    """
    corrector = DynamicalSubstituteCorrector(
        context=l1_context,
        t_total=2.0,
        node_step=0.5,
        dense_step=0.1,
        max_iter=2,
        tolerance=1e-8,
        prefer="fft",
        spice_optional=False,
    )
    result = corrector.reduce()

    assert result.spice_available is True
    assert result.tlist.size > 1
    assert result.tlist[-1] == pytest.approx(2.0)
    assert result.Xlist.shape == (result.tlist.size, 6)
    assert np.all(np.isfinite(result.Xlist))


# ---------------------------------------------------------------------------
# 二阶导：高阶 Vandermonde 微分系数（#544）
# ---------------------------------------------------------------------------


def test_second_derivative_matches_analytic_including_endpoints():
    """二阶导在全样本（含首末点）逼近解析值。

    旧中心差分实现端点返回一阶导数值（O(1) 错误 ~2.7e1，不随 dt 收敛）。
    高阶 Vandermonde 系数下端点误差应降到数值噪声量级。
    """
    for dt in (0.05, 0.02):
        t = np.arange(0.0, 10.0, dt)
        y = np.sin(3.0 * t) + 0.5 * np.cos(7.0 * t)
        d2_exact = -9.0 * np.sin(3.0 * t) - 24.5 * np.cos(7.0 * t)
        err = np.abs(_second_derivative(y, dt) - d2_exact)
        np.testing.assert_allclose(err, 0.0, atol=1e-2, err_msg=f"dt={dt}")


def test_second_derivative_error_converges_as_dt_shrinks():
    """误差随 dt 减小收敛（旧中心差分端点误差不收敛，判据失效）。"""
    errors = []
    for dt in (0.05, 0.02):
        t = np.arange(0.0, 10.0, dt)
        y = np.sin(3.0 * t) + 0.5 * np.cos(7.0 * t)
        d2_exact = -9.0 * np.sin(3.0 * t) - 24.5 * np.cos(7.0 * t)
        errors.append(float(np.max(np.abs(_second_derivative(y, dt) - d2_exact))))
    assert errors[1] < errors[0], f"dt 减小后误差未收敛：{errors}"


def test_second_derivative_preserves_shape_contract():
    """接口约定：1-D 输入对应 1-D 输出。2-D 逐列处理。样本数不足 2 返回全零。"""
    rng = np.random.default_rng(42)
    y1 = rng.standard_normal(50)
    out1 = _second_derivative(y1, 0.1)
    assert out1.shape == y1.shape

    y2 = rng.standard_normal((50, 3))
    out2 = _second_derivative(y2, 0.1)
    assert out2.shape == y2.shape
    np.testing.assert_allclose(out2[:, 0], _second_derivative(y2[:, 0], 0.1))

    np.testing.assert_array_equal(_second_derivative(np.zeros(1), 0.1), 0.0)
    np.testing.assert_array_equal(_second_derivative(np.zeros((1, 3)), 0.1), 0.0)


# ---------------------------------------------------------------------------
# 星历失败的传播约定（ADR 0020 决策 4）
# ---------------------------------------------------------------------------


def _bdot2a_inputs(n: int = 3):
    """构造 ``_bdot2a`` 的形状合法输入。"""
    B = np.tile(np.eye(3), (n, 1, 1))
    Bdot = np.zeros_like(B)
    Bddot = np.zeros_like(B)
    tlist = np.linspace(0.0, 1.0, n)
    return B, Bdot, Bddot, tlist


def test_bdot2a_propagates_extension_unavailable(l1_context, monkeypatch):
    """扩展缺失原样上抛，不被包装成星历失败的 RuntimeError。"""
    import e2m2e.algorithm.orbit_characterization._ephemeris as eph

    def _broken(*args, **kwargs):
        raise RustExtensionUnavailableError("请先构建：make dev")

    monkeypatch.setattr(eph, "eval_params", _broken)
    B, Bdot, Bddot, tlist = _bdot2a_inputs()

    with pytest.raises(RustExtensionUnavailableError, match="make dev"):
        _bdot2a(l1_context, B, Bdot, Bddot, tlist, use_cr3bp=False)


def test_bdot2a_propagates_programming_errors(l1_context, monkeypatch):
    """编程错误原样上抛，不被当成星历失败。"""
    import e2m2e.algorithm.orbit_characterization._ephemeris as eph

    def _broken(*args, **kwargs):
        raise TypeError("simulated programming error")

    monkeypatch.setattr(eph, "eval_params", _broken)
    B, Bdot, Bddot, tlist = _bdot2a_inputs()

    with pytest.raises(TypeError, match="simulated programming error"):
        _bdot2a(l1_context, B, Bdot, Bddot, tlist, use_cr3bp=False)


def test_bdot2a_reports_ephemeris_failure_without_degrading(l1_context, monkeypatch):
    """预期星历失败转成带指引的 RuntimeError，不退化为纯 CR3BP。"""
    import e2m2e.algorithm.orbit_characterization._ephemeris as eph

    def _broken(*args, **kwargs):
        raise RuntimeError("simulated ephemeris failure")

    monkeypatch.setattr(eph, "eval_params", _broken)
    B, Bdot, Bddot, tlist = _bdot2a_inputs()

    with pytest.raises(RuntimeError, match="force_cr3bp=True"):
        _bdot2a(l1_context, B, Bdot, Bddot, tlist, use_cr3bp=False)
