"""Sims-Flanagan 单 leg rendezvous 预设计求解器验证（issue #740）。

对照 issue #740 验收清单：后验检查与入参校验（接口）、合成控制转录复现（④
机制）、匹配点连续性与段可行域（② 不变量）、零推力退化（③）、日心算例的
分段细化比较、解析雅可比对中心差分（④ 机制，守 #739 STM 推导链）。

oracle 约定（ADR 0055）：② 为不变量复算。③ 为退化对照。④ 为机制/守恒与 FD
交叉验证。分段细化是同一模型两次离散之间的比较。Hohmann 冲量下界与 Edelbaum
连续上界是另外两个模型，不再给离散解设带（#932）。⑦ 类结果性数值（文献算例
收敛 Delta V）禁入断言。

纯 conic 档二体，无需 SPICE 内核。
"""

from __future__ import annotations

import numpy as np
import pytest
from kernel_helpers import requires_native_symbols

from e2m2e.algorithm.transfer import (
    G0_MPS2,
    SimsFlanaganProblem,
    SimsFlanaganPropulsion,
    hohmann_tof,
)
from e2m2e.integrators import propagate_kepler_py

pytestmark = [
    pytest.mark.orchestration,
    pytest.mark.low_thrust,
    requires_native_symbols("propagate_kepler_py"),
]

MU = 398600.435507  # 地球 GM（km^3/s^2），固定值便于复算
MU_SUN = 1.32712440018e11  # 太阳 GM（km^3/s^2），取 DE421 的值
AU_KM = 1.495978707e8  # IAU 2012 天文单位（km）


def _helio_150_problem(prop: SimsFlanaganPropulsion) -> SimsFlanaganProblem:
    """1 AU 到 1.5 AU 的共面圆-圆、180° Hohmann 定相、tof = Hohmann 半周期的日心问题。"""
    r1, r2 = AU_KM, 1.5 * AU_KM
    v1, v2 = float(np.sqrt(MU_SUN / r1)), float(np.sqrt(MU_SUN / r2))
    departure = np.array([r1, 0.0, 0.0, 0.0, v1, 0.0])
    arrival = np.array([-r2, 0.0, 0.0, 0.0, -v2, 0.0])  # 顺行：theta=pi 处速度为 -v_2·y_hat
    tof = hohmann_tof(r1, r2, MU_SUN)
    return SimsFlanaganProblem(departure, arrival, tof, prop, 1000.0, MU_SUN, backend="conic")


def _segmented_propagate(
    departure: np.ndarray, impulses: np.ndarray, dt: float, mu: float
) -> np.ndarray:
    """与 Sims-Flanagan 转录同构的段中冲量前向传播（合成控制的生成器）。"""
    x = np.asarray(departure, dtype=float).copy()
    half = 0.5 * dt
    for dv_k in np.asarray(impulses, dtype=float):
        mid = np.asarray(propagate_kepler_py(x.tolist(), [half], mu)["states"][0], dtype=float)
        mid[3:] += dv_k
        x = np.asarray(propagate_kepler_py(mid.tolist(), [half], mu)["states"][0], dtype=float)
    return x


def _segment_caps_km_s(sol, prop: SimsFlanaganPropulsion, m0_kg: float, mu: float) -> np.ndarray:
    """从解的暴露字段精确复算各段 cap_k = T(r_bar_k)/m_bar_k·Delta t（N/kg·s 换算为 km/s）。

    r_bar_k 取求解器同一来源：前向段自 forward_states[k] 顺推半段、后向段自
    backward_states[k-m+1] 逆推半段。m_bar_k = m_0·exp(-Sigma_{j<k}||Delta V_j||/c)。
    """
    impulses = np.asarray(sol.impulses_km_s, dtype=float)
    n = impulses.shape[0]
    m = n // 2
    dt = float(sol.node_times_s[1] - sol.node_times_s[0])
    c_kms = prop.isp_s * G0_MPS2 / 1000.0
    norms = np.linalg.norm(impulses, axis=1)
    prefix = np.concatenate([[0.0], np.cumsum(norms)[:-1]])
    m_bar = m0_kg * np.exp(-prefix / c_kms)
    caps = np.zeros(n)
    for k in range(n):
        if k < m:
            anchor = np.asarray(sol.forward_states[k], dtype=float)
            half = 0.5 * dt
        else:
            anchor = np.asarray(sol.backward_states[k - m + 1], dtype=float)
            half = -0.5 * dt
        mid = np.asarray(propagate_kepler_py(anchor.tolist(), [half], mu)["states"][0], dtype=float)
        caps[k] = prop.max_thrust_n(float(np.linalg.norm(mid[:3]))) / m_bar[k] * dt / 1000.0
    return caps


def test_backend_and_input_validation():
    """backend 必填与入参/配置校验（接口行为，无 oracle 数值）。"""
    departure = np.array([7000.0, 0.0, 0.0, 0.0, 7.5, 0.0])
    arrival = departure.copy()
    prop = SimsFlanaganPropulsion.constant(5.0, 3000.0)

    # backend 为必填关键字：缺失即 Python 原生 TypeError（缺失显式报错）。
    with pytest.raises(TypeError):
        SimsFlanaganProblem(departure, arrival, 6000.0, prop, 1000.0, MU)
    # 星历档上下文校验（#727）：缺 epoch_et_s / 缺 ephemeris_system /
    # conic 档拒收星历上下文。
    with pytest.raises(ValueError, match="必须提供 epoch_et_s"):
        SimsFlanaganProblem(departure, arrival, 6000.0, prop, 1000.0, MU, backend="ephemeris")
    with pytest.raises(ValueError, match="必须提供 ephemeris_system"):
        SimsFlanaganProblem(
            departure, arrival, 6000.0, prop, 1000.0, MU, backend="ephemeris", epoch_et_s=0.0
        )
    with pytest.raises(ValueError, match="不接受"):
        SimsFlanaganProblem(
            departure, arrival, 6000.0, prop, 1000.0, MU, backend="conic", epoch_et_s=0.0
        )
    # 非法的 backend 取值。
    with pytest.raises(ValueError, match="必须为"):
        SimsFlanaganProblem(departure, arrival, 6000.0, prop, 1000.0, MU, backend="bogus")
    # 状态维度、tof、质量、mu。
    with pytest.raises(ValueError, match="departure_state"):
        SimsFlanaganProblem(departure[:5], arrival, 6000.0, prop, 1000.0, MU, backend="conic")
    with pytest.raises(ValueError, match="arrival_state"):
        SimsFlanaganProblem(
            departure, np.asarray(arrival)[:3], 6000.0, prop, 1000.0, MU, backend="conic"
        )
    with pytest.raises(ValueError, match="tof_s"):
        SimsFlanaganProblem(departure, arrival, 0.0, prop, 1000.0, MU, backend="conic")
    with pytest.raises(ValueError, match="initial_mass_kg"):
        SimsFlanaganProblem(departure, arrival, 6000.0, prop, 0.0, MU, backend="conic")
    with pytest.raises(ValueError, match="mu_km3_s2"):
        SimsFlanaganProblem(departure, arrival, 6000.0, prop, 1000.0, 0.0, backend="conic")
    # 段数下界。
    problem = SimsFlanaganProblem(departure, arrival, 6000.0, prop, 1000.0, MU, backend="conic")
    with pytest.raises(ValueError, match="n_segments"):
        problem.solve(1)
    # 推进配置：双模式同填 / 全空 / 非法效率。
    with pytest.raises(ValueError, match="恰好指定一个"):
        SimsFlanaganPropulsion(isp_s=3000.0, t_max_n=5.0, p0_w=1e4).validate()
    with pytest.raises(ValueError, match="恰好指定一个"):
        SimsFlanaganPropulsion(isp_s=3000.0).validate()
    with pytest.raises(ValueError, match="efficiency"):
        SimsFlanaganPropulsion(isp_s=3000.0, p0_w=1e4, efficiency=0.0).validate()
    with pytest.raises(ValueError, match="x0"):
        problem.solve(4, x0=np.zeros((3, 3)))
    with pytest.raises(ValueError, match="guess"):
        problem.solve(4, guess="bogus")


def test_mechanism_known_control_reproduction():
    """合成冲量控制的转录复现（④ 机制：同一转录既是生成器又是模型）。

    n=2：6 维等式约束对 6 维决策变量在合成点附近非奇异，可行集退化为孤立
    点，求解器必须逐位收回合成控制（nit <= 3、末质量火箭方程闭式）。
    n=6：合成控制只是可行点而非最优，SLSQP 应收敛到更低燃料的可行解。
    断言收敛、末质量恒等式与不劣于合成控制。
    """
    r0 = 7000.0
    v0 = float(np.sqrt(MU / r0))
    departure = np.array([r0, 0.0, 0.0, 0.0, v0, 0.0])
    prop = SimsFlanaganPropulsion.constant(5.0, 3000.0)
    c_kms = 3000.0 * G0_MPS2 / 1000.0
    m0 = 1000.0

    # -- n=2：孤立可行点的精确复现 --
    n, dt = 2, 2000.0
    x0 = np.tile(np.array([0.0, 2e-3, 0.0]), (n, 1))  # cap = 5e-3 km/s，可行
    arrival = _segmented_propagate(departure, x0, dt, MU)
    problem = SimsFlanaganProblem(departure, arrival, n * dt, prop, m0, MU, backend="conic")
    sol = problem.solve(n, x0=x0)
    assert sol.status.name == "CONVERGED", sol.message
    assert sol.n_iter <= 3
    np.testing.assert_allclose(sol.impulses_km_s, x0, atol=1e-5)
    expected_mf = m0 * float(np.exp(-2.0 * 2e-3 / c_kms))
    assert sol.final_mass_kg == pytest.approx(expected_mf, abs=1e-9)
    assert float(np.max(np.abs(sol.matchpoint_residual))) < 1e-9

    # -- n=6：合成控制为可行初值，解应收敛且燃料不劣于合成控制 --
    n, dt = 6, 1000.0
    x0 = np.tile(np.array([0.0, 2e-3, 0.0]), (n, 1))
    arrival = _segmented_propagate(departure, x0, dt, MU)
    problem = SimsFlanaganProblem(departure, arrival, n * dt, prop, m0, MU, backend="conic")
    sol = problem.solve(n, x0=x0)
    assert sol.status.name == "CONVERGED", sol.message
    # 匹配点残差（转录对目标态闭合）。
    residual = np.asarray(sol.matchpoint_residual)
    assert float(np.max(np.abs(residual[:3]))) < 1e-6  # 位置 km
    assert float(np.max(np.abs(residual[3:]))) < 1e-9  # 速度 km/s
    # 火箭方程恒等：末质量由解自身的冲量范数决定。
    total_dv = float(np.sum(np.linalg.norm(sol.impulses_km_s, axis=1)))
    assert sol.delta_v_total_km_s == pytest.approx(total_dv, rel=1e-12)
    assert sol.final_mass_kg == pytest.approx(m0 * float(np.exp(-total_dv / c_kms)), abs=1e-9)
    assert sol.fuel_kg == pytest.approx(m0 - sol.final_mass_kg, abs=1e-9)
    # min-fuel 不劣于均匀合成控制（0.012 km/s）。
    assert sol.delta_v_total_km_s <= 0.012 + 1e-9
    # 段可行域。
    caps = _segment_caps_km_s(sol, prop, m0, MU)
    assert float(np.max(np.linalg.norm(sol.impulses_km_s, axis=1) / caps)) <= 1.0 + 1e-9


def test_matchpoint_continuity_invariant():
    """匹配点连续性：两 pass 状态一致、匹配点质量为恒等式（② 不变量）。

    n=6 交会解的前向/后向 pass 在匹配节点的位置/速度差为 SLSQP 收敛残差。
    质量维由 m_bar_k = m_0·exp(-Sigma_{j<k}||Delta V_j||/c) 的同一公式保证连续（恒等式）。
    """
    r0 = 7000.0
    v0 = float(np.sqrt(MU / r0))
    departure = np.array([r0, 0.0, 0.0, 0.0, v0, 0.0])
    n, dt = 6, 1000.0
    x0 = np.tile(np.array([0.0, 2e-3, 0.0]), (n, 1))
    arrival = _segmented_propagate(departure, x0, dt, MU)
    prop = SimsFlanaganPropulsion.constant(5.0, 3000.0)
    problem = SimsFlanaganProblem(departure, arrival, n * dt, prop, 1000.0, MU, backend="conic")
    sol = problem.solve(n, x0=x0)
    assert sol.status.name == "CONVERGED", sol.message

    fwd_match = np.asarray(sol.forward_states[-1], dtype=float)
    bwd_match = np.asarray(sol.backward_states[0], dtype=float)
    assert float(np.max(np.abs(fwd_match[:3] - bwd_match[:3]))) < 1e-6  # km
    assert float(np.max(np.abs(fwd_match[3:] - bwd_match[3:]))) < 1e-9  # km/s

    # 匹配点质量恒等式：前向 m_0·exp(-Sigma_{j<m}/c) equiv 末质量·exp(Sigma_{j >= m}/c)。
    c_kms = 3000.0 * G0_MPS2 / 1000.0
    norms = np.linalg.norm(sol.impulses_km_s, axis=1)
    m_match_fwd = 1000.0 * float(np.exp(-float(np.sum(norms[:3])) / c_kms))
    m_match_bwd = sol.final_mass_kg * float(np.exp(float(np.sum(norms[3:])) / c_kms))
    assert abs(m_match_fwd - m_match_bwd) < 1e-12


def test_segment_feasibility_bound():
    """段可行域 |Delta V_k| <= cap_k 双模式验证（② 不变量）。

    常推力 0.5 N：段界全激活的推力饥饿解，用来检验 SLSQP 在激活约束上的
    贴合精度。SEP 7.4e4 W（T(1AU) approx 5 N）：段界不激活的普通解，另断言
    推力随日心距平方反比衰减（功率衰减分支得到覆盖）。
    """
    for prop in (
        SimsFlanaganPropulsion.constant(0.5, 3000.0),
        SimsFlanaganPropulsion.sep(7.4e4, 3000.0),
    ):
        problem = _helio_150_problem(prop)
        sol = problem.solve(16, guess="edelbaum")
        assert sol.status.name == "CONVERGED", sol.message
        caps = _segment_caps_km_s(sol, prop, 1000.0, MU_SUN)
        norms = np.linalg.norm(sol.impulses_km_s, axis=1)
        assert float(np.max(norms / caps)) <= 1.0 + 1e-9

    # SEP 功率衰减分支：T(2 AU) < T(1 AU)。
    sep_prop = SimsFlanaganPropulsion.sep(7.4e4, 3000.0)
    assert sep_prop.max_thrust_n(2.0 * AU_KM) < sep_prop.max_thrust_n(AU_KM)


def test_zero_thrust_degeneration():
    """零推力退化：arrival=departure、tof=整周期、x0=0 时得到零解（③ 退化）。"""
    r0 = 7000.0
    tof = 2.0 * float(np.pi) * float(np.sqrt(r0**3 / MU))
    departure = np.array([r0, 0.0, 0.0, 0.0, float(np.sqrt(MU / r0)), 0.0])
    prop = SimsFlanaganPropulsion.constant(0.5, 3000.0)
    problem = SimsFlanaganProblem(
        departure, departure.copy(), tof, prop, 1000.0, MU, backend="conic"
    )
    sol = problem.solve(4, x0=np.zeros((4, 3)))
    assert sol.status.name == "CONVERGED", sol.message
    assert sol.delta_v_total_km_s < 1e-8
    assert abs(sol.final_mass_kg - 1000.0) <= 1e-12
    # 前向剖面与直接 Kepler 传播对照。闭式内核单 hop 数值噪声 ~1e-11 km
    # （实测 1.4e-11），两个半段逐段传播的组合噪声同量级，1e-9 给两个量级裕度。
    half_tof = 0.5 * tof
    direct = np.asarray(
        propagate_kepler_py(departure.tolist(), [half_tof], MU)["states"][0], dtype=float
    )
    np.testing.assert_allclose(sol.forward_states[-1], direct, atol=1e-9)


def test_delta_v_does_not_worsen_with_refinement():
    """日心 1 AU 到 1.5 AU 算例加密分段后总 Delta V 不变差。

    16 段与 32 段是同一模型的两次离散，细化后的解不应比粗离散更费。推力取 5 N
    的近脉冲量级，段界远不激活。Hohmann 冲量下界与 Edelbaum 连续上界是另外两个
    模型，不再用它们给离散解设带（#932）。

    实测 16 段解 5.538573 km/s，32 段解 5.442363 km/s，细化差值 -0.096210 km/s。
    maxiter 从 200 到 2000、ftol 从 1e-7 到 1e-12 与颠倒两次求解次序，差值落在
    -0.096076 到 -0.096210 km/s（maxiter=200 时 32 段用完迭代次数，差值仍为负），
    始终远离零，收敛噪声不需要余量（#939）。
    """
    problem = _helio_150_problem(SimsFlanaganPropulsion.constant(5.0, 3000.0))
    sol16 = problem.solve(16, guess="edelbaum")
    assert sol16.status.name == "CONVERGED", sol16.message

    # n=32 有 96 个变量，maxiter=200 会用完迭代次数，给到 800 才收敛。
    sol32 = problem.solve(32, guess="edelbaum", maxiter=800)
    assert sol32.status.name == "CONVERGED", sol32.message
    assert sol32.delta_v_total_km_s <= sol16.delta_v_total_km_s


def test_analytic_jacobian_matches_finite_difference():
    """解析雅可比对中心差分（④ 机制：由 f & g STM 得到约束雅可比的推导链）。

    等式约束（6 维，位置/速度混合量纲已按问题尺度归一）逐元素对照
    atol 1e-5。段界不等式约束（n 维，原始量纲）atol 1e-4。三种参数化：
    常推力（质量链 + delta 项）。SEP 固定 ``r_helio_km``（非日心问题显式传
    常数，``dT/dr`` 恒为零，用来验证零链不引入伪导数）。SEP 日心语义
    （瞬时 |r|，实际覆盖 ``dT/dr`` 功率衰减梯度链）。
    """
    departure = np.array([8000.0, 0.0, 0.0, 0.0, 6.0, 1.0])
    tof = 4000.0
    n = 4
    arrival = np.asarray(
        propagate_kepler_py(departure.tolist(), [tof], MU)["states"][0], dtype=float
    )
    x_test = np.tile(np.array([1.5e-3, -1.0e-3, 0.5e-3]), n)
    h = 1e-6

    # 日心 SEP 场景（1AU 到 1.5AU Hohmann 定相）：dT/dr 链的宿主工况。
    r1, r2 = AU_KM, 1.5 * AU_KM
    v1, v2 = float(np.sqrt(MU_SUN / r1)), float(np.sqrt(MU_SUN / r2))
    helio_problem = SimsFlanaganProblem(
        np.array([r1, 0.0, 0.0, 0.0, v1, 0.0]),
        np.array([-r2, 0.0, 0.0, 0.0, -v2, 0.0]),
        hohmann_tof(r1, r2, MU_SUN),
        SimsFlanaganPropulsion.sep(7.4e4, 3000.0),
        1000.0,
        MU_SUN,
        backend="conic",
    )

    cases = [
        (
            SimsFlanaganProblem(
                departure,
                arrival,
                tof,
                SimsFlanaganPropulsion.constant(5.0, 3000.0),
                1000.0,
                MU,
                backend="conic",
            ),
            x_test,
        ),
        (
            SimsFlanaganProblem(
                departure,
                arrival,
                tof,
                SimsFlanaganPropulsion.sep(1.0e5, 3000.0, r_helio_km=AU_KM),
                1000.0,
                MU,
                backend="conic",
            ),
            x_test,
        ),
        (helio_problem, x_test),
    ]
    for problem, x_case in cases:
        ev = problem._evaluate(x_case, n_segments=n, with_sens=True)
        assert ev.eq_jac is not None and ev.ineq_jac is not None
        for i in range(3 * n):
            x_plus = x_case.copy()
            x_plus[i] += h
            x_minus = x_case.copy()
            x_minus[i] -= h
            ev_plus = problem._evaluate(x_plus, n_segments=n, with_sens=False)
            ev_minus = problem._evaluate(x_minus, n_segments=n, with_sens=False)
            fd_eq = (ev_plus.eq - ev_minus.eq) / (2.0 * h)
            fd_ineq = (ev_plus.ineq - ev_minus.ineq) / (2.0 * h)
            np.testing.assert_allclose(fd_eq, ev.eq_jac[:, i], atol=1e-5)
            np.testing.assert_allclose(fd_ineq, ev.ineq_jac[:, i], atol=1e-4)
