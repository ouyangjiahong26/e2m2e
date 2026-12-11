"""长期准 Floquet 变换 B(t) 与常数标准形的回归（#992）。

±140 年长弧不在默认 pytest 里。这里在解析的线性哈密顿流上核对选取、节点链、采样与
诊断量，这段网格不需要内核。另在 ±0.1 年的短弧参考轨道上核对真实 STM 上的结构与
任意时刻求值。完整流程由 ``scripts/research/long_term_b.py`` 的 ``--run`` 入口单独运行。
"""

from __future__ import annotations

import hashlib
import json
import sys
from dataclasses import fields, replace
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.ephem_dro_kernel import (  # noqa: E402
    DAY_S,
    EXTERNAL_MU,
    MU_EARTH,
    S46M_X0,
    TU,
    BatchIntegrator,
    De430Ephemeris,
    PointMassForceModel,
)
from scripts.research.ephem_dro_reference import (  # noqa: E402
    OMEGA_E,
    S46M_PRESET,
    SYMPLECTIC_J,
    YEAR_DAYS,
    build_reference_orbit,
    rotating_axes,
    to_rotating,
)
from scripts.research.floquet_start import (  # noqa: E402
    LAMBDA0_REF,
    RATIO_REF,
    S46M_NU_GUESS,
    FloquetStart,
    WindowSummary,
)
from scripts.research.floquet_start import write_products as write_floquet_start  # noqa: E402
from scripts.research.long_term_b import (  # noqa: E402
    LongTermB,
    ReferenceGrid,
    _selection_residual,
    build_long_term_b,
    column_rms,
    evaluate_acceptance,
    evaluate_b,
    format_report,
    load_products,
    load_reference_grid,
    main,
    write_products,
)

_J2 = np.array([[0.0, 1.0], [-1.0, 0.0]])
#: 长期准 Floquet 变换 B(t) 的目标辛形式 blkdiag(J2, J2, J2)，列序 (q1, p1, q2, p2, q3, p3)。
_J_S = np.block(
    [[_J2, np.zeros((2, 4))], [np.zeros((2, 2)), _J2, np.zeros((2, 2))], [np.zeros((2, 4)), _J2]]
)

#: 模态顺序 (p0, f0, Qp, Pp, Qv, Pv) 到状态分量 (q1, q2, q3, p1, p2, p3) 的置换，
#: 满足 ``_PERM^T J _PERM = J_s``。
_PERM = np.zeros((6, 6))
_PERM[[0, 3, 1, 4, 2, 5], range(6)] = 1.0

#: 合成模型的三对尺度 a、a2、a3：p0 = a dq1，f0 = dp1 / a，依此类推。
#: a 取 1 时切向两列处处正交且等长，切向对的最小点可以解析写出，椭圆对的最小值由
#: 选取节点上 cos(2 nu t) 与 sin(2 nu t) 的均值给出。
_TOY_SCALES = (1.0, 1.3, 0.8)
#: 合成模型的剪切系数。
_TOY_KAPPA = -0.3
#: 合成网格每个方向的节点数，节点历元 ET = (2m - 0.5) 天，m 从 -N 到 N。
_TOY_HALF_NODES = 80
#: 合成网格上选取用的节点步长。
_TOY_STRIDE = 4
#: 基频谱线相位：omega_D 加一个 omega_E 调制。
_TOY_OMEGA_D = 3.5880179676
_TOY_PHASE_DEPTH = 0.3


def _toy_basis() -> np.ndarray:
    """合成模型的辛基，按模态顺序 (p0, f0, Qp, Pp, Qv, Pv) 存放。"""
    a, a2, a3 = _TOY_SCALES
    return _PERM @ np.diag([a, 1.0 / a, a2, 1.0 / a2, a3, 1.0 / a3])


def _toy_normal_form() -> np.ndarray:
    """合成模型的常数标准形：剪切对加两个椭圆对。"""
    d = np.zeros((6, 6))
    d[0, 1] = _TOY_KAPPA
    d[2:4, 2:4] = -S46M_NU_GUESS[0] * _J2
    d[4:6, 4:6] = -S46M_NU_GUESS[1] * _J2
    return d


def _toy_phase(t: np.ndarray) -> np.ndarray:
    """基频谱线相位。"""
    return _TOY_OMEGA_D * t + _TOY_PHASE_DEPTH * np.sin(OMEGA_E[0] * t)


def _toy_rotation(t: float) -> np.ndarray:
    """``exp(Theta(t))``：切向对随基频谱线相位转动，两对椭圆向量不调制。"""
    out = np.eye(6)
    angle = float(_toy_phase(np.array([t]))[0])
    out[:2, :2] = [[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]]
    return out


def _toy_b(t: float) -> np.ndarray:
    """解析的长期准 Floquet 变换 B(t) = B0 exp(Theta(t))，有界且拟周期。"""
    return _toy_basis() @ _toy_rotation(t)


def _toy_segment(start: float, end: float) -> np.ndarray:
    """解析的段内 STM ``Phi(end) Phi(start)^-1``。

    写成 ``B0 exp(Theta(end)) exp(D (end - start)) exp(-Theta(start)) B0^-1``，两端的
    ``exp(D t)`` 解析相消，只剩段长的指数，条件数不随窗口增长。
    """
    b0 = _toy_basis()
    return (
        b0
        @ _toy_rotation(end)
        @ expm(_toy_normal_form() * (end - start))
        @ _toy_rotation(-start)
        @ np.linalg.inv(b0)
    )


def _toy_member(t: float, b_start: np.ndarray, d: np.ndarray) -> np.ndarray:
    """解析的族成员 ``Phi(t, 0) b_start exp(-d t)``，零时刻为起点。"""
    b0 = _toy_basis()
    return (
        b0
        @ _toy_rotation(t)
        @ expm(_toy_normal_form() * t)
        @ np.linalg.inv(b0)
        @ b_start
        @ expm(-d * t)
    )


def _toy_grid():
    """合成网格：2 天节点、0.5 天采样、段内四个旋转系 STM。"""
    index = np.arange(-_TOY_HALF_NODES, _TOY_HALF_NODES + 1)
    node_et = (2 * index - 0.5) * DAY_S
    node_t = node_et / TU
    segments = node_et.size - 1
    step = node_t[1] - node_t[0]
    stm = np.empty((segments, 4, 6, 6))
    for j in range(segments):
        for k in range(4):
            stm[j, k] = _toy_segment(node_t[j], node_t[j] + (k + 1) * step / 4)
    sample_et = node_et[0] + np.arange(4 * segments + 1) * 0.5 * DAY_S
    sample_states = np.array([_toy_b(t)[:, 1] for t in sample_et / TU])
    return ReferenceGrid(
        node_et=node_et, sample_et=sample_et, sample_states=sample_states, stm_rotating=stm
    )


def _toy_start() -> FloquetStart:
    """合成网格的起始变换，初值取网格在 ET 0 的采样状态。"""
    grid = _toy_grid()
    return _floquet_start(
        _toy_basis(), _toy_normal_form(), grid.sample_states[4 * _TOY_HALF_NODES + 1]
    )


def _floquet_start(b0: np.ndarray, d: np.ndarray, x0: np.ndarray = S46M_X0) -> FloquetStart:
    """给定 B0、D 与初值的起始变换，其余字段是占位值。

    初值要与参考轨道 ET 0 的采样状态一致，``build_long_term_b`` 会核对两者属于同一个状态。
    """
    return FloquetStart(
        b0=b0,
        d=d,
        kappa=float(d[0, 1]),
        nu_p=float(d[3, 2]),
        nu_v=float(d[5, 4]),
        omega_d=_TOY_OMEGA_D,
        mu_p=-float(d[3, 2]),
        mu_v=-float(d[5, 4]),
        krein_p=1.0,
        krein_v=1.0,
        hamiltonian_sign_p=-1.0,
        hamiltonian_sign_v=-1.0,
        line_p=float(d[3, 2]),
        line_v=float(d[5, 4]),
        p0_fourier_angle=0.0,
        tangent_scale_imag_ratio=0.0,
        gram_eigenvalues=np.ones(6),
        p0_alignment=1.0,
        tangent_check=0.0,
        symplectic_defect_b0=0.0,
        symplectic_defect_raw=0.0,
        col_max=np.ones(6),
        norm_max=1.0,
        col_rms_by_decile=np.ones((6, 10)),
        nu_guess=S46M_NU_GUESS,
        propagation=WindowSummary(
            x0=np.asarray(x0, dtype=float).copy(),
            c0=np.eye(3),
            half_years=60.0,
            dt_tu=0.2,
            samples=50399,
            escaped=False,
            stm_symplectic_defect=1e-16,
            mean_km=46087.0,
            kernel_path="/kernels/de430.bsp",
            macro_days=0.125,
            gbs_sequence=(2, 4, 6, 8, 10),
            processes=1,
            blocks=1,
            passes=0,
            continuity_defect=0.0,
        ),
    )


def _toy_expectation() -> dict[str, object]:
    """按解析模型独立算出的选取结果。

    起始变换经平衡规范缩放后 B_base(t) = B0 exp(Theta(t)) diag(lambda0, 1/lambda0)。
    族成员 B'(t) = B_base(t) exp(D0 t) X exp(-D' t) 的平方范数按三对分块。

    切向对：a = 1 时两列处处正交且等长，平方范数是 lambda0^2 P + Q / lambda0^2，
    P 与 Q 是 2x2 辛块的两行范数平方。由 P Q >= det(M)^2 = 1，逐点不小于 2，等号
    当且仅当 M 与 t 无关且等于 diag(1/lambda0, lambda0)：X 抵消平衡规范的缩放，
    kappa 回到起始变换的值，中心化为零。

    椭圆对：G = diag(a^2, 1/a^2) 是两列的 Gram 矩阵，X 的椭圆块是
    exp(rho (n_x sigma_x + n_z sigma_z))，共轭后挤压方向随 2 nu t 转动。平方范数是
    A cosh(2 rho) - B sinh(2 rho) (n_z m_c + n_x m_s)，A = a^2 + 1/a^2，
    B = a^2 - 1/a^2，m_c 与 m_s 是选取节点上 cos(2 nu t)、sin(2 nu t) 的均值。
    对单位向量 n 取最小值 m = sqrt(m_c^2 + m_s^2)，再对 rho 取最小值
    sqrt(A^2 - B^2 m^2)，在 tanh(2 rho) = |B| m / A 处取到。

    准则在两个椭圆频率上是平坦的：M = exp(nu J2 t) X exp(-nu' J2 t) 的右乘旋转
    不改行范数，迹与 nu' 无关。所以 w 与 nu_v 不由准则确定。
    """
    _, a2, a3 = _TOY_SCALES
    lambda0 = LAMBDA0_REF / np.sqrt(RATIO_REF)
    node_t = _toy_grid().node_et[::_TOY_STRIDE] / TU
    pairs = []
    for scale, nu in ((a2, S46M_NU_GUESS[0]), (a3, S46M_NU_GUESS[1])):
        mean_cos = float(np.mean(np.cos(2.0 * nu * node_t)))
        mean_sin = float(np.mean(np.sin(2.0 * nu * node_t)))
        mean = float(np.hypot(mean_cos, mean_sin))
        total = scale**2 + 1.0 / scale**2
        difference = scale**2 - 1.0 / scale**2
        rho = 0.5 * float(np.arctanh(abs(difference) * mean / total))
        direction = np.sign(difference) * np.array([mean_sin, mean_cos]) / mean
        cosh, sinh = np.cosh(rho), np.sinh(rho)
        odd = np.array([cosh - sinh * direction[1], sinh * direction[0]])
        even = np.array([sinh * direction[0], cosh + sinh * direction[1]])
        pairs.append(
            {
                "cost": float(np.sqrt(total**2 - (difference * mean) ** 2)),
                "odd": np.array([odd[0] * scale, odd[1] / scale]),
                "even": np.array([even[0] * scale, even[1] / scale]),
            }
        )
    elliptic = a2**2 + 1.0 / a2**2 + a3**2 + 1.0 / a3**2
    return {
        "lambda0": lambda0,
        "cost0": lambda0**2 + 1.0 / lambda0**2 + elliptic,
        "cost1": 2.0 + sum(pair["cost"] for pair in pairs),
        "kappa": _TOY_KAPPA,
        "pairs": pairs,
    }


# ---------------------------------------------------------------------------
# 解析线性哈密顿流上的选取
# ---------------------------------------------------------------------------


@pytest.mark.theory
def test_selection_finds_the_minimum_norm_member_of_the_analytic_family() -> None:
    """解析模型上，选取回到最小范数成员：切向两列、kappa 与 cost 都取解析值。"""
    grid = _toy_grid()
    start = _toy_start()
    expected = _toy_expectation()

    result = build_long_term_b(grid, start, stride=_TOY_STRIDE)

    assert result.lambda0 == pytest.approx(expected["lambda0"], rel=1e-12)
    assert result.cost0 == pytest.approx(expected["cost0"], rel=1e-10)
    assert result.cost1 == pytest.approx(expected["cost1"], rel=1e-9)
    assert result.kappa == pytest.approx(expected["kappa"], rel=1e-6)
    p0, f0 = _toy_basis()[:, 0], _toy_basis()[:, 1]
    assert np.allclose(result.b0[:, 0], p0, rtol=0.0, atol=1e-6)
    assert np.allclose(result.b0[:, 1], f0, rtol=0.0, atol=1e-6)
    # 椭圆两对各留在自己的平面内，两列的系数取解析值。
    for pair, rows, start_pair in zip(expected["pairs"], ([1, 4], [2, 5]), (2, 4), strict=True):
        coefficients = result.b0[rows, start_pair : start_pair + 2]
        assert np.allclose(coefficients[:, 0], pair["odd"], rtol=0.0, atol=1e-6)
        assert np.allclose(coefficients[:, 1], pair["even"], rtol=0.0, atol=1e-6)


@pytest.mark.theory
def test_chain_reproduces_the_analytic_member_at_nodes_and_samples() -> None:
    """节点链与采样给出解析族成员 ``Phi(t) B(0) exp(-D t)``。

    切向两列与参数无关，直接取解析值：kappa 回到起始变换的值后
    ``exp(D t) [e1, e2] exp(-D t)`` 在切向对上抵消。
    """
    grid = _toy_grid()
    start = _toy_start()

    result = build_long_term_b(grid, start, stride=_TOY_STRIDE)

    def analytic(times: np.ndarray) -> np.ndarray:
        return np.array([_toy_member(t, result.b0, result.d) for t in times / TU])

    p0, f0 = _toy_basis()[:, 0], _toy_basis()[:, 1]
    node_angle = _toy_phase(result.node_et / TU)
    assert np.max(np.abs(result.node_b - analytic(result.node_et))) < 1e-9
    assert np.max(np.abs(result.sample_b - analytic(result.sample_et))) < 1e-9
    for node in (0, result.anchor_index, result.node_et.size - 1):
        angle = node_angle[node]
        tangent = np.column_stack(
            [np.cos(angle) * p0 - np.sin(angle) * f0, np.sin(angle) * p0 + np.cos(angle) * f0]
        )
        assert np.max(np.abs(result.node_b[node][:, :2] - tangent)) < 1e-6
    # 零时刻是锚定节点之后 0.5 天的采样，B(0) 就是该采样的值。
    assert np.max(np.abs(result.sample_b[4 * result.anchor_index + 1] - result.b0)) < 1e-12
    # 时间网格与输入一致，采样在节点上与节点值一致。
    assert np.array_equal(result.node_et, grid.node_et)
    assert np.array_equal(result.sample_et, grid.sample_et)
    assert np.max(np.abs(result.sample_b[::4] - result.node_b)) < 1e-12


@pytest.mark.theory
def test_chain_is_symplectic_and_continuous_on_the_analytic_grid() -> None:
    """节点与采样上的 B 满足辛性，节点递推的相对缺陷在 1e-14 以下。"""
    result = build_long_term_b(_toy_grid(), _toy_start(), stride=_TOY_STRIDE)

    assert result.node_defect <= 1e-12
    assert result.sample_defect <= 1e-12
    assert np.max(result.continuity) <= 1e-14
    assert np.max(result.normalized_defect) <= 1e-14
    assert np.max(result.symplectic) <= 1e-13
    # 椭圆两列的 Gram 行列式是 1，与平坦的 w、nu_v 无关。
    for pair in (2, 4):
        columns = result.sample_b[:, :, pair : pair + 2]
        gram = columns.transpose(0, 2, 1) @ columns
        assert np.max(np.abs(np.linalg.det(gram) - 1.0)) < 1e-12


@pytest.mark.theory
def test_selection_window_restricts_the_criterion_but_not_the_chain() -> None:
    """选取窗口只限制参与准则的节点，B 与 D 仍在整条节点链上重建，乘积按窗口统计。"""
    grid = _toy_grid()
    start = _toy_start()
    full = build_long_term_b(grid, start, stride=_TOY_STRIDE)
    window = (-0.1, 0.1)
    windowed = build_long_term_b(grid, start, stride=_TOY_STRIDE, select_window=window)

    years = grid.node_et / DAY_S / YEAR_DAYS
    assert full.select_window == pytest.approx((years[0], years[-1]))
    assert windowed.select_window == window
    # 准则看到的节点集合不同，起始 cost 与选出的参数都随之改变。
    assert windowed.cost0 != pytest.approx(full.cost0, rel=1e-12)
    assert not np.allclose(windowed.theta, full.theta, rtol=0.0, atol=1e-12)
    # 节点链与采样仍覆盖整条链。
    assert np.array_equal(windowed.node_et, grid.node_et)
    assert np.array_equal(windowed.sample_et, grid.sample_et)
    assert windowed.node_b.shape == full.node_b.shape
    assert windowed.sample_b.shape == full.sample_b.shape
    assert np.max(windowed.continuity) <= 1e-14
    assert np.max(windowed.normalized_defect) <= 1e-14
    # 乘积只在窗口内的节点上统计：窗口外的节点不影响结果。
    inside = (years >= window[0]) & (years <= window[1])
    assert 0 < int(inside.sum()) < years.size
    node_b = windowed.node_b[inside]
    b1 = np.sqrt(np.mean(np.sum(node_b[:, :, 0] ** 2, axis=1)))
    b2 = np.sqrt(np.mean(np.sum(node_b[:, :, 1] ** 2, axis=1)))
    assert float(b1 * b2) == pytest.approx(column_rms(windowed)[2], rel=1e-15)
    outside = windowed.node_b.copy()
    outside[~inside] *= 3.0
    assert column_rms(replace(windowed, node_b=outside))[2] == pytest.approx(
        column_rms(windowed)[2], rel=1e-15
    )


@pytest.mark.orchestration
def test_build_rejects_an_unusable_selection_window() -> None:
    """选取窗口起止颠倒或窗口内没有节点时明确报错。"""
    grid = _toy_grid()
    start = _toy_start()

    with pytest.raises(ValueError, match="晚于终点"):
        build_long_term_b(grid, start, stride=_TOY_STRIDE, select_window=(0.1, -0.1))
    with pytest.raises(ValueError, match="没有节点"):
        build_long_term_b(grid, start, stride=_TOY_STRIDE, select_window=(10.0, 20.0))


@pytest.mark.orchestration
def test_build_rejects_unusable_grids_and_stride() -> None:
    """网格形状不对、缺 ET -0.5 天的节点或步长不为正时明确报错。"""
    grid = _toy_grid()
    start = _toy_start()

    with pytest.raises(ValueError, match="步长"):
        build_long_term_b(grid, start, stride=0)
    with pytest.raises(ValueError, match="STM"):
        build_long_term_b(replace(grid, stm_rotating=grid.stm_rotating[:, :3]), start)
    with pytest.raises(ValueError, match="采样"):
        build_long_term_b(replace(grid, sample_et=grid.sample_et[:-1]), start)
    without_anchor = replace(grid, node_et=grid.node_et + DAY_S, sample_et=grid.sample_et + DAY_S)
    with pytest.raises(ValueError, match="ET -0.5"):
        build_long_term_b(without_anchor, start)
    uneven = grid.node_et.copy()
    uneven[1] += 1.0
    with pytest.raises(ValueError, match="等间距"):
        build_long_term_b(replace(grid, node_et=uneven), start)
    with pytest.raises(ValueError, match="0.5 天"):
        build_long_term_b(replace(grid, sample_et=grid.sample_et + 1.0), start)
    broken = grid.sample_states.copy()
    broken[0, 0] = np.nan
    with pytest.raises(ValueError, match="有限"):
        build_long_term_b(replace(grid, sample_states=broken), start)
    other_state = replace(
        start, propagation=replace(start.propagation, x0=start.propagation.x0 + 1e-6)
    )
    with pytest.raises(ValueError, match="同一个状态"):
        build_long_term_b(grid, other_state)


# ---------------------------------------------------------------------------
# 短弧参考轨道上的结构与任意时刻求值
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def short_orbit(kernel_path: str):
    """±0.1 年（约 36 天）的短弧参考轨道。"""
    ephemeris = De430Ephemeris.from_file(kernel_path)
    orbit = build_reference_orbit(S46M_PRESET, ephemeris=ephemeris, years_back=0.1, years_fwd=0.1)
    return orbit, str(ephemeris.path)


@pytest.fixture(scope="module")
def short_b(short_orbit):
    """短弧上的长期准 Floquet 变换 B(t)，起始变换取单位模态基与 S46m 的频率猜测。"""
    orbit, _ = short_orbit
    d = np.zeros((6, 6))
    d[0, 1] = -0.1
    d[2:4, 2:4] = -S46M_NU_GUESS[0] * _J2
    d[4:6, 4:6] = -S46M_NU_GUESS[1] * _J2
    return build_long_term_b(orbit, _floquet_start(_PERM, d), stride=2)


@pytest.mark.orchestration
def test_short_arc_b_is_symplectic_and_continuous(short_b: LongTermB, short_orbit) -> None:
    """真实 STM 上，节点与采样的辛性、节点连续性与归一化辛缺陷都在研究包量级。"""
    orbit, _ = short_orbit
    assert short_b.node_defect <= 1e-12
    assert short_b.sample_defect <= 1e-12
    assert np.max(short_b.continuity) <= 1e-14
    assert np.max(short_b.normalized_defect) <= 1e-14
    assert short_b.stm_defect_after <= 1e-14
    assert short_b.stm_defect_after <= short_b.stm_defect_before
    assert np.array_equal(short_b.node_et, orbit.node_et)
    assert np.array_equal(short_b.sample_et, orbit.sample_et)
    assert np.array_equal(short_b.sample_states, orbit.sample_states)


@pytest.mark.theory
def test_stm_projection_removes_an_injected_defect() -> None:
    """给一个段内 STM 注入已知的非辛扰动，两步极分解把它压回舍入量级。"""
    grid = _toy_grid()
    perturbed = grid.stm_rotating.copy()
    perturbed[3, 2] = perturbed[3, 2] @ np.diag([1.0 + 1e-6, 1.0, 1.0, 1.0, 1.0, 1.0])

    result = build_long_term_b(
        replace(grid, stm_rotating=perturbed), _toy_start(), stride=_TOY_STRIDE
    )

    assert result.stm_defect_before > 1e-7
    assert result.stm_defect_after <= 1e-14


@pytest.mark.orchestration
def test_evaluate_b_returns_stored_values_at_sample_times(short_b: LongTermB, short_orbit) -> None:
    """采样点上直接取存储值，参考状态与月心旋转坐标同参考轨道一致。"""
    orbit, kernel_path = short_orbit
    samples = [0, 1, 4 * short_b.anchor_index + 1, short_b.sample_et.size // 2, -1]

    evaluation = evaluate_b(short_b, short_b.sample_et[samples] / TU, kernel_path=kernel_path)

    assert np.array_equal(evaluation.b, short_b.sample_b[samples])
    assert np.array_equal(evaluation.inertial, short_b.sample_states[samples])
    assert np.allclose(
        evaluation.rotating[:, :3], orbit.moon_relative_position[samples], rtol=0, atol=1e-13
    )
    assert np.allclose(
        evaluation.rotating[:, 3:], orbit.moon_relative_velocity[samples], rtol=0, atol=1e-13
    )


@pytest.mark.orchestration
def test_evaluate_b_propagates_between_samples_with_the_stm(
    short_b: LongTermB, short_orbit
) -> None:
    """采样点之间用 STM 精确传递：从节点出发的独立传递与从采样出发的结果一致。"""
    orbit, kernel_path = short_orbit
    ephemeris = De430Ephemeris.from_file(kernel_path)
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    node = short_b.anchor_index + 5
    start_et = short_b.node_et[node]
    # 节点之后 0.3 天，在第一个采样（0.5 天）之前。
    offset_s = 0.3 * DAY_S
    t = (start_et + offset_s) / TU

    evaluation = evaluate_b(short_b, t, kernel_path=kernel_path)

    state, stm = integrator.integrate(
        orbit.node_states[node], short_b.node_et[node] / TU, t, with_stm=True
    )
    moon = ephemeris.evaluate_split(start_et, offset_s)
    axes_end = rotating_axes(moon.positions[:, 0], moon.velocities[:, 0])
    moon_start = ephemeris.evaluate_split(short_b.node_et[node], 0.0)
    axes_start = rotating_axes(moon_start.positions[:, 0], moon_start.velocities[:, 0])
    phi_rot = to_rotating(stm, axes_end, axes_start)[0]
    expected = phi_rot @ short_b.node_b[node] @ expm(-short_b.d * offset_s / TU)

    assert evaluation.b.shape == (1, 6, 6)
    assert np.max(np.abs(evaluation.b[0] - expected)) < 1e-11
    assert np.max(np.abs(evaluation.b[0].T @ SYMPLECTIC_J @ evaluation.b[0] - _J_S)) < 1e-12
    assert np.max(np.abs(evaluation.inertial[0] - state[0])) < 1e-13
    # 月心旋转坐标按定义独立换算。
    relative = np.concatenate(
        [state[0, :3] - moon.positions[0, 0], state[0, 3:] - moon.velocities[0, 0]]
    )
    expected_rotating = np.concatenate([axes_end[0].T @ relative[:3], axes_end[0].T @ relative[3:]])
    assert np.max(np.abs(evaluation.rotating[0] - expected_rotating)) < 1e-13


@pytest.mark.orchestration
def test_evaluate_b_covers_the_window_edges_and_rejects_times_outside(
    short_b: LongTermB, kernel_path: str
) -> None:
    """窗口两端取存储值，窗口外明确报错。"""
    first = short_b.sample_et[0] / TU
    last = short_b.sample_et[-1] / TU

    evaluation = evaluate_b(short_b, [first, last], kernel_path=kernel_path)

    assert np.array_equal(evaluation.b[0], short_b.sample_b[0])
    assert np.array_equal(evaluation.b[1], short_b.sample_b[-1])
    with pytest.raises(ValueError, match="覆盖"):
        evaluate_b(short_b, first - 1e-6, kernel_path=kernel_path)
    with pytest.raises(ValueError, match="覆盖"):
        evaluate_b(short_b, last + 1e-6, kernel_path=kernel_path)


# ---------------------------------------------------------------------------
# 结果文件、验收判定与命令行
# ---------------------------------------------------------------------------


def _write_reference_orbit_product(
    directory: Path, grid, schema: str = "e2m2e.ephem_dro_reference/3"
) -> Path:
    """按 #996 的结果文件格式写一份参考轨道结果文件：npz 加带校验和的 manifest。"""
    directory.mkdir(parents=True, exist_ok=True)
    orbit_file = directory / "reference_orbit.npz"
    np.savez_compressed(
        orbit_file,
        node_et=grid.node_et,
        node_states=np.zeros((grid.node_et.size, 6)),
        defects=np.zeros((grid.node_et.size - 1, 6)),
        sample_et=grid.sample_et,
        sample_states=grid.sample_states,
        sample_axes=np.zeros((grid.sample_et.size, 3, 3)),
        moon_relative_position=np.zeros((grid.sample_et.size, 3)),
        moon_relative_velocity=np.zeros((grid.sample_et.size, 3)),
        stm_rotating=grid.stm_rotating,
        segment_symplectic_defect=np.zeros(grid.node_et.size - 1),
    )
    spectrum_file = directory / "spectrum.json"
    spectrum_file.write_text("{}\n", encoding="utf-8")
    manifest = {
        "schema": schema,
        "reference_orbit": "S46m",
        "files": [
            {
                "name": path.name,
                "bytes": path.stat().st_size,
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            }
            for path in (orbit_file, spectrum_file)
        ],
    }
    manifest_path = directory / "manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    return manifest_path


def _write_floquet_start_product(directory: Path, start: FloquetStart) -> Path:
    """按 #995 的结果文件格式写一份起始变换结果文件。"""
    directory.mkdir(parents=True, exist_ok=True)
    kernel = directory / "de430.bsp"
    kernel.write_bytes(b"DAF/SPK ")
    return write_floquet_start(
        replace(start, propagation=replace(start.propagation, kernel_path=str(kernel))), directory
    )


@pytest.fixture(scope="module")
def toy_result() -> LongTermB:
    """解析合成网格上的长期准 Floquet 变换 B(t)。"""
    return build_long_term_b(_toy_grid(), _toy_start(), stride=_TOY_STRIDE)


@pytest.mark.aux
def test_products_round_trip_with_manifest(tmp_path: Path, toy_result: LongTermB) -> None:
    """结果文件写成 npz 加 manifest，读回后与原结果一致，manifest 记录窗口、规范、选取与诊断量。"""
    checks = evaluate_acceptance(toy_result)

    manifest_path = write_products(toy_result, tmp_path, checks=checks)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    loaded = load_products(manifest_path)

    assert manifest_path == tmp_path / "manifest.json"
    assert manifest["schema"] == "e2m2e.dro_model/1"
    assert manifest["window"]["node_count"] == toy_result.node_et.size
    assert manifest["window"]["sample_count"] == toy_result.sample_et.size
    assert manifest["window"]["node_et_start_s"] == float(toy_result.node_et[0])
    assert manifest["window"]["node_et_end_s"] == float(toy_result.node_et[-1])
    assert manifest["gauge"]["lambda0"] == pytest.approx(toy_result.lambda0, rel=1e-15)
    assert manifest["gauge"]["r"] == pytest.approx(toy_result.ratio, rel=1e-15)
    assert manifest["selection"]["stride"] == _TOY_STRIDE
    assert manifest["selection"]["window_years"] == list(toy_result.select_window)
    assert manifest["selection"]["theta"] == pytest.approx(toy_result.theta.tolist(), rel=1e-15)
    assert manifest["selection"]["cost0"] == pytest.approx(toy_result.cost0, rel=1e-15)
    assert manifest["selection"]["cost1"] == pytest.approx(toy_result.cost1, rel=1e-15)
    assert manifest["diagnostics"]["continuity_max"] == pytest.approx(
        float(np.max(toy_result.continuity)), rel=1e-15
    )
    assert manifest["comparison"]["nu_p"]["expected"] == pytest.approx(
        manifest["expected"]["nu_p"], rel=1e-15
    )
    assert "research_p300" in manifest["comparison"]["kappa"]
    assert "research_full" in manifest["comparison"]["kappa"]
    assert manifest["selection"]["function_evaluations"] == list(toy_result.lm_evaluations)
    assert manifest["selection"]["status"] == list(toy_result.lm_status)
    assert [check["name"] for check in manifest["acceptance"]] == [check.name for check in checks]
    product = tmp_path / "long_term_b.npz"
    assert [entry["name"] for entry in manifest["files"]] == ["long_term_b.npz"]
    assert manifest["files"][0]["bytes"] == product.stat().st_size
    assert manifest["files"][0]["sha256"] == hashlib.sha256(product.read_bytes()).hexdigest()

    for field in fields(toy_result):
        original, value = getattr(toy_result, field.name), getattr(loaded, field.name)
        if isinstance(original, np.ndarray):
            assert np.array_equal(value, original), field.name
        else:
            assert value == original, field.name


@pytest.mark.aux
def test_load_products_detects_a_modified_file_and_another_schema(
    tmp_path: Path, toy_result: LongTermB
) -> None:
    """结果文件被改动或 manifest 的 schema 不是本版本时明确报错。"""
    manifest_path = write_products(toy_result, tmp_path)
    product = tmp_path / "long_term_b.npz"
    product.write_bytes(product.read_bytes() + b"\x00")

    with pytest.raises(ValueError, match="校验和"):
        load_products(manifest_path)

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["schema"] = "e2m2e.long_term_b/0"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(ValueError, match="schema"):
        load_products(manifest_path)


@pytest.mark.aux
def test_load_products_reads_a_first_version_product(tmp_path: Path, toy_result: LongTermB) -> None:
    """第一版结果文件没有 select_window 字段，读回时用节点跨度补齐，其余字段原样返回。"""
    manifest_path = write_products(toy_result, tmp_path)
    product = tmp_path / "long_term_b.npz"
    with np.load(product) as data:
        arrays = {name: data[name] for name in data.files if name != "select_window"}
    np.savez_compressed(product, **arrays)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["schema"] = "e2m2e.long_term_b/1"
    manifest["files"] = [
        {
            "name": product.name,
            "bytes": product.stat().st_size,
            "sha256": hashlib.sha256(product.read_bytes()).hexdigest(),
        }
    ]
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False), encoding="utf-8")

    loaded = load_products(manifest_path)

    years = toy_result.node_et / DAY_S / YEAR_DAYS
    assert loaded.select_window == pytest.approx((years[0], years[-1]))
    assert np.array_equal(loaded.node_b, toy_result.node_b)
    assert loaded.kappa == toy_result.kappa
    assert loaded.stride == toy_result.stride


@pytest.mark.aux
def test_load_reference_grid_reads_a_reference_orbit_product(tmp_path: Path) -> None:
    """按 #996 的 manifest 读回网格，先核对 schema 与文件校验和。"""
    grid = _toy_grid()
    manifest_path = _write_reference_orbit_product(tmp_path, grid)

    loaded = load_reference_grid(manifest_path)

    assert np.array_equal(loaded.node_et, grid.node_et)
    assert np.array_equal(loaded.sample_et, grid.sample_et)
    assert np.array_equal(loaded.sample_states, grid.sample_states)
    assert np.array_equal(loaded.stm_rotating, grid.stm_rotating)

    other = _write_reference_orbit_product(
        tmp_path / "other", grid, schema="e2m2e.ephem_dro_reference/1"
    )
    with pytest.raises(ValueError, match="schema"):
        load_reference_grid(other)
    second = _write_reference_orbit_product(
        tmp_path / "second", grid, schema="e2m2e.ephem_dro_reference/2"
    )
    assert np.array_equal(load_reference_grid(second).node_et, grid.node_et)
    (tmp_path / "reference_orbit.npz").write_bytes(b"broken")
    with pytest.raises(ValueError, match="校验和"):
        load_reference_grid(manifest_path)


def _covering_result(result: LongTermB) -> LongTermB:
    """把合成网格的节点历元换成覆盖 -60 到 +140 年的历元，其余字段不变。"""
    node_et = np.linspace(-140.0, 140.0, result.node_et.size) * YEAR_DAYS * DAY_S
    sample_et = np.linspace(-140.0, 140.0, result.sample_et.size) * YEAR_DAYS * DAY_S
    return replace(result, node_et=node_et, sample_et=sample_et)


@pytest.mark.orchestration
def test_acceptance_passes_for_a_consistent_result(toy_result: LongTermB) -> None:
    """结构、连续性、归一化辛缺陷、时间覆盖与选取收敛都满足时全部通过。"""
    checks = evaluate_acceptance(_covering_result(toy_result))

    assert [check.name for check in checks] == [
        "b_symplectic",
        "continuity",
        "normalized_defect",
        "coverage_start",
        "coverage_end",
        "selection_converged",
    ]
    assert all(check.passed for check in checks)


@pytest.mark.orchestration
@pytest.mark.parametrize(
    ("change", "failed"),
    [
        (lambda r: replace(r, node_defect=2e-12), {"b_symplectic"}),
        (lambda r: replace(r, lm_status=(3, 0, 3, 3)), {"selection_converged"}),
        (lambda r: replace(r, lm_status=(0, 3, 3, 3)), set()),
        (lambda r: replace(r, continuity=np.full_like(r.continuity, 2e-14)), {"continuity"}),
        (
            lambda r: replace(r, normalized_defect=np.full_like(r.normalized_defect, 2e-14)),
            {"normalized_defect"},
        ),
        (
            lambda r: replace(
                r, node_et=np.linspace(-59.0, 140.0, r.node_et.size) * YEAR_DAYS * DAY_S
            ),
            {"coverage_start"},
        ),
        (
            lambda r: replace(
                r, node_et=np.linspace(-140.0, 139.0, r.node_et.size) * YEAR_DAYS * DAY_S
            ),
            {"coverage_end"},
        ),
    ],
)
def test_acceptance_judges_each_deviation(toy_result: LongTermB, change, failed: set[str]) -> None:
    """每一项判据只在该项超限时失败。"""
    result = change(_covering_result(toy_result))

    checks = evaluate_acceptance(result)

    assert {check.name for check in checks if not check.passed} == failed


@pytest.mark.aux
def test_report_lists_every_check_key_value_and_comparison(toy_result: LongTermB) -> None:
    """报告逐项列出验收判定的实测值与结论，并给出频率、kappa 与乘积的对照。"""
    result = _covering_result(toy_result)
    checks = evaluate_acceptance(result)

    report = format_report(result, checks)

    for check in checks:
        assert check.description in report
    assert f"{result.kappa:.7f}" in report
    assert f"{result.nu_p:.9f}" in report
    assert f"{result.nu_v:.9f}" in report
    assert "研究 ±300 年" in report
    assert "全时段" in report
    assert "零空间方向" in report
    assert "lambda0" in report
    assert "通过" in report


@pytest.mark.interface
def test_cli_requires_run_and_valid_arguments() -> None:
    """命令行缺少 --run、输入路径或步长不为正时按参数错误退出。"""
    with pytest.raises(SystemExit) as missing_run:
        main([])
    assert missing_run.value.code == 2
    with pytest.raises(SystemExit) as missing_inputs:
        main(["--run"])
    assert missing_inputs.value.code == 2
    with pytest.raises(SystemExit) as bad_stride:
        main(["--run", "--floquet", "a", "--orbit", "b", "--stride", "0"])
    assert bad_stride.value.code == 2


@pytest.mark.interface
def test_cli_writes_products_for_a_synthetic_window(tmp_path: Path, capsys) -> None:
    """命令行从两份结果文件构造长期准 Floquet 变换 B(t) 并写出结果文件。
    合成窗口不覆盖 -60 到 +140 年，覆盖项失败。"""
    floquet = _write_floquet_start_product(tmp_path / "floquet", _toy_start())
    orbit = _write_reference_orbit_product(tmp_path / "orbit", _toy_grid())
    output = tmp_path / "out"

    code = main(
        ["--run", "--floquet", str(floquet), "--orbit", str(orbit), "--output", str(output)]
    )

    assert code == 1
    manifest = json.loads((output / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["input"]["floquet"]["name"] == "floquet_start.npz"
    assert manifest["input"]["orbit"]["name"] == "reference_orbit.npz"
    assert [check["name"] for check in manifest["acceptance"] if not check["passed"]] == [
        "coverage_start",
        "coverage_end",
    ]
    assert "结果文件" in capsys.readouterr().out
    load_products(output / "manifest.json")


@pytest.mark.interface
def test_cli_takes_a_selection_window(tmp_path: Path) -> None:
    """命令行接受 --select-window，manifest 记下窗口，缺省取整条节点链的跨度。"""
    floquet = _write_floquet_start_product(tmp_path / "floquet", _toy_start())
    orbit = _write_reference_orbit_product(tmp_path / "orbit", _toy_grid())
    grid = _toy_grid()
    years = grid.node_et / DAY_S / YEAR_DAYS

    windowed = main(
        [
            "--run",
            "--floquet",
            str(floquet),
            "--orbit",
            str(orbit),
            "--select-window",
            "-0.1",
            "0.1",
            "--output",
            str(tmp_path / "windowed"),
        ]
    )
    whole = main(
        [
            "--run",
            "--floquet",
            str(floquet),
            "--orbit",
            str(orbit),
            "--output",
            str(tmp_path / "whole"),
        ]
    )

    assert windowed == 1 and whole == 1
    manifest = json.loads((tmp_path / "windowed" / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["selection"]["window_years"] == [-0.1, 0.1]
    whole_manifest = json.loads((tmp_path / "whole" / "manifest.json").read_text(encoding="utf-8"))
    assert whole_manifest["selection"]["window_years"] == pytest.approx([years[0], years[-1]])


@pytest.mark.theory
def test_criterion_is_flat_in_the_elliptic_frequencies() -> None:
    """准则与两个椭圆频率无关：exp(-D' t) 在椭圆块上正交，右乘它不改 Frobenius 范数。

    这个结论对任意 X 成立，泄漏项不打破平坦性。w 与 nu_v 因此是准则的零空间方向，
    选取结果只反映起始变换的频率与优化路径。
    """
    ts = np.linspace(-40.0, 40.0, 81)
    base = np.array([_toy_b(t) @ np.diag([7.9, 1 / 7.9, 1.0, 1.0, 1.0, 1.0]) for t in ts])
    theta = np.zeros(24)
    theta[:19] = np.linspace(-0.3, 0.3, 19)
    theta[19] = -0.02
    theta[20], theta[23] = S46M_NU_GUESS

    def cost(change: np.ndarray) -> float:
        residual = _selection_residual(base, _toy_normal_form(), ts, theta + change)
        return float(residual @ residual)

    baseline = cost(np.zeros(24))
    for index in (20, 23):
        for shift in (1e-6, 1e-3, 0.3):
            change = np.zeros(24)
            change[index] = shift
            assert cost(change) == pytest.approx(baseline, rel=1e-12)
    # 切向对上的 kappa 不是平坦方向。
    change = np.zeros(24)
    change[19] = 1e-3
    assert cost(change) > baseline * (1.0 + 1e-3)
