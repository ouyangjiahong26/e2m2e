"""起始变换 B0 的回归（#995）。

±60 年长弧不在默认 pytest 里。这里覆盖短窗口上的对称窗口传播、旋转系变换、
结果文件 manifest 与验收判定。起始变换的分解与组装在一段解析的线性哈密顿流上核对，
这段窗口不需要内核。完整流程由 ``scripts/research/floquet_start.py``
的 ``--run`` 入口单独运行。
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
from collections.abc import Sequence
from dataclasses import fields, replace
from inspect import signature
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.dro_model.lattice import LatticeResult  # noqa: E402
from scripts.research.dro_model.naff import NaffResult, naff  # noqa: E402
from scripts.research.ephem_dro_kernel import (  # noqa: E402
    DAY_S,
    EXTERNAL_MU,
    LU,
    MU_EARTH,
    S46M_X0,
    TU,
    BatchIntegrator,
    De430Ephemeris,
    PointMassForceModel,
)
from scripts.research.ephem_dro_reference import (  # noqa: E402
    OMEGA_E,
    YEAR_DAYS,
)
from scripts.research.ephem_parallel import parallel_map  # noqa: E402
from scripts.research.floquet_start import (  # noqa: E402
    LAMBDA0_REF,
    NAFF_MIN_SEPARATION,
    NAFF_TOLERANCE,
    NAFF_WINDOW_POWER,
    RATIO_REF,
    S46M_EXPECT,
    S46M_NU_GUESS,
    FloquetStart,
    FloquetStartError,
    SymmetricWindow,
    WindowSummary,
    _exp_minus_d,
    _mode_line,
    _naff,
    _naff_task,
    _tangent,
    build_floquet_start,
    evaluate_acceptance,
    floquet_start_from_window,
    format_report,
    load_products,
    main,
    propagate_symmetric_window,
    symplectic_gram_schmidt,
    write_products,
)

#: 短窗口：±0.05 年、步长 0.2 TU，共 2n+1 = 41 个点，传播约 2 秒。
HALF_YEARS = 0.05
DT_TU = 0.2
#: 研究包 dm_propagate 的网格点数：n = floor(T/2 / dt)。
N_STEPS = int(np.floor(HALF_YEARS * YEAR_DAYS * DAY_S / TU / DT_TU + 1e-9))

_J = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])
_J2 = np.array([[0.0, 1.0], [-1.0, 0.0]])
#: dm_floquet 的目标辛形式 blkdiag(J2, J2, J2)。
_J_S = np.block(
    [[_J2, np.zeros((2, 4))], [np.zeros((2, 2)), _J2, np.zeros((2, 2))], [np.zeros((2, 4)), _J2]]
)
#: 模态顺序 (p0, f0, Qp, Pp, Qv, Pv) 到状态分量配对 (q1, p1, q2, p2, q3, p3) 的置换。
_PERM = np.zeros((6, 6))
_PERM[[0, 3, 1, 4, 2, 5], range(6)] = 1.0


@pytest.fixture(scope="module")
def window(kernel_path: str) -> SymmetricWindow:
    """短窗口上的对称传播结果。"""
    return propagate_symmetric_window(
        S46M_X0, half_years=HALF_YEARS, dt_tu=DT_TU, kernel_path=kernel_path
    )


def _rotating_axes(
    ephemeris: De430Ephemeris, t: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """按定义独立算出的旋转轴与月球状态：ex 与 rM 同向，ez 与 rM×vM 同向，ey = ez×ex。"""
    moon = ephemeris.evaluate_double(t * TU)
    r_m, v_m = moon.positions[0, 0], moon.velocities[0, 0]
    ex = r_m / np.linalg.norm(r_m)
    h = np.cross(r_m, v_m)
    ez = h / np.linalg.norm(h)
    return np.column_stack([ex, np.cross(ez, ex), ez]), r_m, v_m


# ---------------------------------------------------------------------------
# 对称窗口传播
# ---------------------------------------------------------------------------


@pytest.mark.integrator
def test_window_grid_is_symmetric_about_zero(window: SymmetricWindow) -> None:
    """网格对称于零、步长均匀，零时刻的状态与旋转系 STM 是初值与单位阵。"""
    t = window.t

    assert t.size == 2 * N_STEPS + 1
    assert np.array_equal(t, -t[::-1])
    assert t[N_STEPS] == 0.0
    assert np.allclose(np.diff(t), DT_TU, rtol=0.0, atol=1e-12)
    assert np.array_equal(window.x[N_STEPS], S46M_X0)
    assert np.allclose(window.phi_rot[N_STEPS], np.eye(6), rtol=0.0, atol=1e-14)
    assert window.q.shape == (t.size, 3)
    assert window.p.shape == (t.size, 3)
    assert window.phi_rot.shape == (t.size, 6, 6)
    assert window.half_years == HALF_YEARS
    assert window.dt_tu == DT_TU
    # 短窗口每侧不足 200 步，不分块，顺序单次打靶。
    assert window.blocks == 1
    assert window.processes == 1
    assert window.passes == 0
    assert window.continuity_defect == 0.0


@pytest.mark.integrator
def test_window_states_match_the_kernel_integrator(
    window: SymmetricWindow, kernel_path: str
) -> None:
    """网格上的状态与内核积分器直接积分到同一时刻的结果一致，前向与后向都核对。"""
    gbs = BatchIntegrator(
        PointMassForceModel(MU_EARTH, EXTERNAL_MU), De430Ephemeris.from_file(kernel_path)
    )

    for k in (N_STEPS + 7, N_STEPS - 11):
        x, _ = gbs.integrate(S46M_X0, 0.0, window.t[k])

        assert np.allclose(window.x[k], x[0], rtol=1e-12, atol=1e-12)


@pytest.mark.theory
def test_rotating_coordinates_are_moon_relative_in_the_moon_frame(
    window: SymmetricWindow, kernel_path: str
) -> None:
    """q、p 是相对月球的位置与速度在月球轨道坐标系下的分量。"""
    ephemeris = De430Ephemeris.from_file(kernel_path)

    for k in range(window.t.size):
        axes, r_m, v_m = _rotating_axes(ephemeris, window.t[k])
        dr = window.x[k, :3] - r_m
        dv = window.x[k, 3:] - v_m
        ex, ez = axes[:, 0], axes[:, 2]
        ey = np.cross(ez, ex)

        # 正交变换保持范数。
        assert np.linalg.norm(window.q[k]) == pytest.approx(np.linalg.norm(dr), rel=1e-14)
        assert np.linalg.norm(window.p[k]) == pytest.approx(np.linalg.norm(dv), rel=1e-14)
        # 第一轴沿月球方向，第三轴沿月球轨道角动量方向，第二轴是两者叉乘。
        assert window.q[k] == pytest.approx([dr @ ex, dr @ ey, dr @ ez], rel=1e-13, abs=1e-15)
        assert window.p[k] == pytest.approx([dv @ ex, dv @ ey, dv @ ez], rel=1e-13, abs=1e-15)

    axes0, _, _ = _rotating_axes(ephemeris, 0.0)
    assert np.allclose(window.c0, axes0, rtol=0.0, atol=1e-15)
    assert np.allclose(window.c0.T @ window.c0, np.eye(3), rtol=0.0, atol=1e-15)
    assert np.linalg.det(window.c0) == pytest.approx(1.0, abs=1e-15)


@pytest.mark.integrator
def test_rotating_stm_maps_rotating_frame_perturbations(
    window: SymmetricWindow, kernel_path: str
) -> None:
    """旋转系 STM 把零时刻旋转系的扰动映到网格时刻旋转系的扰动（中心差分核对）。"""
    ephemeris = De430Ephemeris.from_file(kernel_path)
    gbs = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    k = N_STEPS + 5
    axes, r_m, v_m = _rotating_axes(ephemeris, window.t[k])

    def rotating_state(x0: np.ndarray) -> np.ndarray:
        x, _ = gbs.integrate(x0, 0.0, window.t[k])
        return np.concatenate([axes.T @ (x[0, :3] - r_m), axes.T @ (x[0, 3:] - v_m)])

    step = 1e-7
    for j in range(6):
        direction = np.zeros(6)
        direction[j] = 1.0
        shift = step * np.concatenate([window.c0 @ direction[:3], window.c0 @ direction[3:]])
        difference = (rotating_state(S46M_X0 + shift) - rotating_state(S46M_X0 - shift)) / (
            2.0 * step
        )

        assert np.allclose(difference, window.phi_rot[k] @ direction, rtol=1e-6, atol=1e-8)


@pytest.mark.integrator
def test_window_reports_symplectic_defect_and_stays_bound(window: SymmetricWindow) -> None:
    """短窗口不逃逸，航天器月心距高于 2000 km，旋转系 STM 的相对辛缺陷在舍入量级。"""
    assert not window.escaped
    assert np.linalg.norm(window.q, axis=1).min() * LU > 2000.0
    assert 0.0 <= window.relative_symplectic_defect <= 1e-13
    # 字段按每 500 点取样，这里对全部时刻复算一遍。
    for phi in window.phi_rot:
        defect = float(np.linalg.norm(phi.T @ _J @ phi - _J, "fro")) / max(
            1.0, float(np.linalg.norm(phi, 2)) ** 2
        )
        assert defect <= 1e-13


@pytest.mark.integrator
def test_window_rejects_invalid_arguments() -> None:
    """半窗、步长或初值形状不合法时报错，不读内核。"""
    with pytest.raises(ValueError, match="半窗"):
        propagate_symmetric_window(S46M_X0, half_years=0.0)
    with pytest.raises(ValueError, match="步长"):
        propagate_symmetric_window(S46M_X0, half_years=HALF_YEARS, dt_tu=0.0)
    with pytest.raises(ValueError, match="形状"):
        propagate_symmetric_window(np.zeros(5), half_years=HALF_YEARS)
    with pytest.raises(ValueError, match="有限"):
        propagate_symmetric_window(np.full(6, np.nan), half_years=HALF_YEARS)
    with pytest.raises(ValueError, match="进程数"):
        propagate_symmetric_window(S46M_X0, half_years=HALF_YEARS, processes=0)
    with pytest.raises(ValueError, match="时间块"):
        propagate_symmetric_window(S46M_X0, half_years=HALF_YEARS, blocks=0)


# ---------------------------------------------------------------------------
# 起始变换构造
# ---------------------------------------------------------------------------


@pytest.mark.orchestration
def test_floquet_start_reports_too_few_samples_on_a_short_window(window: SymmetricWindow) -> None:
    """窗口采样点数少于 NAFF 项数时明确报错，不给出无意义的基。"""
    with pytest.raises(ValueError, match="项数"):
        floquet_start_from_window(window, nu_guess=S46M_NU_GUESS)


@pytest.mark.orchestration
def test_build_floquet_start_propagates_before_the_analysis(kernel_path: str) -> None:
    """从初值出发的入口先传播再构造，短窗口上同样报出采样点数不足。"""
    with pytest.raises(ValueError, match="项数"):
        build_floquet_start(S46M_X0, half_years=HALF_YEARS, dt_tu=DT_TU, kernel_path=kernel_path)


# ---------------------------------------------------------------------------
# 解析线性哈密顿流上的分解与组装
# ---------------------------------------------------------------------------

#: 合成窗口：每侧 1000 步、步长 0.2 TU，共 2001 点。
SYNTHETIC_N = 1000
SYNTHETIC_DT = 0.2
#: 合成模型的参数。模态频率取 S46m 的初值，都不在格点上。
SYNTHETIC_OMEGA_D = S46M_EXPECT.omega_d
SYNTHETIC_MU_P = -S46M_NU_GUESS[0]
SYNTHETIC_MU_V = S46M_NU_GUESS[1]
SYNTHETIC_KREIN_P = 1.0
SYNTHETIC_KREIN_V = 1.0
SYNTHETIC_KAPPA = 3.0
#: 基频谱线相位的调制深度，给出 omega_D 两侧的 omega_E 边带。
SYNTHETIC_PHASE_DEPTH = 0.05


def _plane_rotation(angle: float) -> np.ndarray:
    """二维辛平面上的旋转。"""
    return np.array([[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]])


def _synthetic_basis() -> np.ndarray:
    """合成模型的辛基，列序 p0、f0、面内 Q/P、面外 Q/P。

    两个辛剪切 ``[[I, 0], [S, I]]`` 与 ``[[I, T], [0, I]]``（S 与 T 对称）的乘积，
    再把按 (q1, q2, q3, p1, p2, p3) 存放的状态列 (0, 3, 1, 4, 2, 5) 排成模态顺序。
    """
    shear = np.array([[0.3, -0.2, 0.05], [-0.2, 0.1, 0.15], [0.05, 0.15, -0.1]])
    shift = np.array([[0.0, 0.4, 0.1], [0.4, 0.0, 0.2], [0.1, 0.2, 0.0]])
    state = np.block([[np.eye(3), shift], [np.zeros((3, 3)), np.eye(3)]]) @ np.block(
        [[np.eye(3), np.zeros((3, 3))], [shear, np.eye(3)]]
    )
    return state[:, [0, 3, 1, 4, 2, 5]]


def _synthetic_normal_form() -> np.ndarray:
    """合成模型的常数标准形，分块方式与 ``_assemble`` 相同。"""
    d = np.zeros((6, 6))
    d[0, 1] = SYNTHETIC_KAPPA
    d[2:4, 2:4] = SYNTHETIC_KREIN_P * SYNTHETIC_MU_P * _J2
    d[4:6, 4:6] = SYNTHETIC_KREIN_V * SYNTHETIC_MU_V * _J2
    return d


def _synthetic_phase(t: float) -> float:
    """基频谱线相位：omega_D 加一个 omega_E 调制。"""
    return SYNTHETIC_OMEGA_D * t + SYNTHETIC_PHASE_DEPTH * np.sin(OMEGA_E[0] * t)


def _synthetic_rotation(t: float) -> np.ndarray:
    """``exp(Theta(t))``：切向对随基频谱线相位转动，两对椭圆向量不调制。"""
    out = np.zeros((6, 6))
    for start, angle in zip((0, 2, 4), (_synthetic_phase(t), 0.0, 0.0), strict=True):
        out[start : start + 2, start : start + 2] = _plane_rotation(angle)
    return out


@pytest.fixture(scope="module")
def synthetic_window() -> SymmetricWindow:
    """解析线性哈密顿流的窗口，不需要内核。

    ``Phi(t) = B0 exp(Theta(t)) exp(D t) B0^-1`` 是辛矩阵，轨道
    ``x(t) = B0 exp(Theta(t)) e_2`` 的切向解是 ``Phi(t) p0 = B0 exp(Theta(t)) e_1``，
    也就是 ``x`` 对基频谱线相位 theta_D 的导数。轨道另加两对椭圆频率的分量。
    """
    b0 = _synthetic_basis()
    d = _synthetic_normal_form()
    inverse = np.linalg.inv(b0)
    t = np.arange(-SYNTHETIC_N, SYNTHETIC_N + 1) * SYNTHETIC_DT
    phi = np.empty((t.size, 6, 6))
    x = np.empty((t.size, 6))
    for k, tk in enumerate(t):
        rotation = _synthetic_rotation(tk)
        phi[k] = b0 @ rotation @ expm(d * tk) @ inverse
        x[k] = b0 @ rotation[:, 1]
        x[k] += 0.15 * (
            np.cos(SYNTHETIC_MU_P * tk) * b0[:, 2] + np.sin(SYNTHETIC_MU_P * tk) * b0[:, 3]
        )
        x[k] += 0.10 * (
            np.cos(SYNTHETIC_MU_V * tk) * b0[:, 4] + np.sin(SYNTHETIC_MU_V * tk) * b0[:, 5]
        )
    return SymmetricWindow(
        t=t,
        x=x,
        q=x[:, :3],
        p=x[:, 3:],
        phi_rot=phi,
        c0=np.eye(3),
        moon_distance=np.ones(t.size),
        escaped=False,
        relative_symplectic_defect=0.0,
        half_years=1.0,
        dt_tu=SYNTHETIC_DT,
        kernel_path="/kernels/de430.bsp",
        macro_days=0.125,
        gbs_sequence=(2, 4, 6, 8, 10),
        processes=1,
        blocks=1,
        passes=0,
        continuity_defect=0.0,
    )


@pytest.mark.orchestration
def test_floquet_start_recovers_a_known_basis_on_a_synthetic_window(
    synthetic_window: SymmetricWindow,
) -> None:
    """解析线性哈密顿流上，B0、D、kappa 与三个频率都回到设计值。

    Gram 矩阵最大特征向量给出的切向方向有 1/(kappa T) 量级的偏差，这个偏差沿 f0
    的分量在 B(t) 的第二列里被放大，所以对 B(t) 只核对第一列与剪切项的符号。
    """
    basis = _synthetic_basis()
    d_true = _synthetic_normal_form()
    p0, f0 = basis[:, 0], basis[:, 1]

    result = floquet_start_from_window(synthetic_window, S46M_NU_GUESS, processes=1)

    assert result.omega_d == pytest.approx(SYNTHETIC_OMEGA_D, rel=1e-7)
    assert result.nu_p == pytest.approx(abs(SYNTHETIC_MU_P), rel=1e-6)
    assert result.nu_v == pytest.approx(abs(SYNTHETIC_MU_V), rel=1e-6)
    assert result.kappa == pytest.approx(SYNTHETIC_KAPPA, rel=1e-4)
    assert np.allclose(result.d, d_true, rtol=0.0, atol=1e-4)
    # 切向 p0 的方向来自 Gram 矩阵，尺度来自基频谱线系数。
    assert np.allclose(result.b0[:, 0], p0, rtol=1e-4, atol=1e-6)
    # f0 与 p0、四个椭圆向量辛正交，解不唯一，pinv 给出与 p0 欧氏正交的那一个。
    gauge = -(f0 @ p0) / (p0 @ p0)
    assert np.allclose(result.b0[:, 1], f0 + gauge * p0, rtol=1e-4, atol=1e-6)
    # 两对椭圆向量落在各自的设计平面内，并按 Q^T J P = 1 归一。
    for start in (2, 4):
        plane = np.linalg.qr(basis[:, start : start + 2])[0]
        pair = result.b0[:, start : start + 2]
        assert np.max(np.abs(pair - plane @ (plane.T @ pair))) < 1e-5
        assert float(pair[:, 0] @ _J @ pair[:, 1]) == pytest.approx(1.0, abs=1e-12)
    assert result.symplectic_defect_b0 <= 1e-14
    # B(t) = Phi B0 exp(-D t) 的第一列是切向解，剪切项的符号与 kappa 一致。
    k0 = synthetic_window.k0
    for k in (0, k0 // 2, k0, k0 + k0 // 2, synthetic_window.t.size - 1):
        tk = synthetic_window.t[k]
        tangent = basis @ _synthetic_rotation(tk)[:, 0]
        assert np.max(np.abs(synthetic_window.phi_rot[k] @ result.b0[:, 0] - tangent)) < 0.02
        bounded = synthetic_window.phi_rot[k] @ result.b0 @ expm(-d_true * tk)
        assembled = synthetic_window.phi_rot[k] @ result.b0 @ expm(-result.d * tk)
        assert np.max(np.abs(assembled - bounded)) < 1e-2
    # 诊断量：两对椭圆列的均方根不随时间增长。
    assert np.max(np.abs(np.diff(result.col_rms_by_decile[2:], axis=1))) < 1e-3


@pytest.mark.orchestration
def test_floquet_start_retries_offsets_before_failing(synthetic_window: SymmetricWindow) -> None:
    """初值偏出 0.003 时依次尝试偏移后给出起始变换，偏得太远时明确报错。

    偏移只保证找到一条离偏移后初值不到 0.003 的低阶格点谱线，不保证回到设计的那条
    格点谱线：格点在零附近有阶数不超过 3 的组合，偏移后的初值可能先落到这样的组合上。
    """
    shifted = (S46M_NU_GUESS[0] + 0.004, S46M_NU_GUESS[1] - 0.004)

    result = floquet_start_from_window(synthetic_window, shifted, processes=1)

    assert result.nu_guess == shifted
    assert abs(result.nu_p - shifted[0]) < 0.009
    assert abs(result.nu_v - shifted[1]) < 0.009
    assert result.nu_p > 0.0 and result.nu_v > 0.0
    assert np.max(np.abs(result.b0.T @ _J @ result.b0 - _J_S)) <= 1e-12
    # 初值超出所有格点谱线与低阶格点组合能给出的范围时，全部偏移都失败。
    with pytest.raises(FloquetStartError, match="低阶模态谱线"):
        floquet_start_from_window(synthetic_window, (50.0, 50.0), processes=1)


@pytest.mark.orchestration
def test_floquet_start_rejects_an_escaped_window_and_invalid_processes(
    synthetic_window: SymmetricWindow,
) -> None:
    """逃逸的窗口不进入分解，进程数不为正时在分解前报错。"""
    escaped = replace(synthetic_window, escaped=True)

    with pytest.raises(FloquetStartError, match="逃逸"):
        floquet_start_from_window(escaped, S46M_NU_GUESS)
    with pytest.raises(ValueError, match="进程数"):
        floquet_start_from_window(synthetic_window, S46M_NU_GUESS, processes=0)


def _naff_line(omega: Sequence[float], coefficient: Sequence[complex]) -> NaffResult:
    """只给出频率与系数的 NAFF 结果，振幅按系数取。"""
    omega_array = np.asarray(omega, dtype=float)
    coefficient_array = np.asarray(coefficient, dtype=complex)
    return NaffResult(
        omega=omega_array,
        coefficient=coefficient_array,
        amplitude=np.abs(coefficient_array),
        constant=0j,
        t_center=0.0,
        span=1.0,
        rayleigh=1.0,
        residual_rms=0.0,
        signal_rms=1.0,
        condition_gram=1.0,
    )


def _lattice_class(m: Sequence[int], is_lattice: Sequence[bool]) -> LatticeResult:
    """按给定 m 与格点标记构造的分类结果。"""
    m_array = np.asarray(m, dtype=int)
    return LatticeResult(
        omega_d=SYNTHETIC_OMEGA_D,
        is_lattice=np.asarray(is_lattice, dtype=bool),
        error=np.zeros(m_array.size),
        m=m_array,
        k=np.zeros((m_array.size, 4), dtype=int),
        order=np.abs(m_array),
        tol=2e-5,
    )


@pytest.mark.theory
def test_mode_line_picks_the_first_line_with_a_low_order_member() -> None:
    """按振幅顺序取第一条有低阶成员的谱线，返回该谱线的频率与带符号指数。"""
    guess = 0.9
    omega_d = SYNTHETIC_OMEGA_D
    too_high = guess + 2.0 * omega_d + 3.0 * OMEGA_E[1]
    side = guess + omega_d
    negative = -(guess + omega_d)
    line = _naff_line([too_high, side, negative], [3.0, 2.0, 1.0])
    free = _lattice_class([0, 0, 0], [False, False, False])

    assert _mode_line(line, free, omega_d, guess) == pytest.approx((side, guess))
    single = _lattice_class([0], [False])
    assert _mode_line(_naff_line([negative], [1.0]), single, omega_d, guess) == pytest.approx(
        (negative, -guess)
    )
    with pytest.raises(FloquetStartError, match="低阶模态谱线"):
        _mode_line(line, free, omega_d, guess + 0.02)


@pytest.mark.theory
def test_tangent_orders_components_by_signal() -> None:
    """Fourier 切向按信号顺序排成 (q1, q2, q3, p1, p2, p3)，导数只取格点谱线。"""
    t = np.array([0.0, 1.0, 2.0])
    coefficients = [0.5 - 0.25j, -0.4 + 0.1j, 0.3 + 0.2j, -0.2 - 0.6j]
    orders = [2, -1, 1, -3]
    lines = []
    classes = []
    for coefficient, order in zip(coefficients, orders, strict=True):
        lines.append(_naff_line([1.5, 2.5], [coefficient, 5.0 + 1.0j]))
        classes.append(_lattice_class([order, 0], [True, False]))
    derivative = [
        1j * order * coefficient for coefficient, order in zip(coefficients, orders, strict=True)
    ]
    solution = [value * np.exp(1j * 1.5 * t) for value in derivative]

    p0_fourier, p_t = _tangent(lines, classes, t)

    assert p0_fourier == pytest.approx(
        [
            derivative[0].real,
            derivative[0].imag,
            derivative[2].real,
            derivative[1].real,
            derivative[1].imag,
            derivative[3].real,
        ]
    )
    assert p_t.shape == (6, t.size)
    rows = [solution[0], solution[0], solution[2], solution[1], solution[1], solution[3]]
    for row, values in enumerate(rows):
        expected = values.imag if row in (1, 4) else values.real
        assert p_t[row] == pytest.approx(expected)


@pytest.mark.theory
def test_exp_minus_d_matches_the_matrix_exponential() -> None:
    """exp(-D t) 的解析式与矩阵指数逐元素一致，剪切项与两个椭圆块的符号都对。"""
    d = np.zeros((6, 6))
    d[0, 1] = -1.7
    d[2:4, 2:4] = 0.9 * _J2
    d[4:6, 4:6] = -0.4 * _J2
    t = np.array([-2.0, 0.0, 0.7, 3.5])

    analytic = _exp_minus_d(d, t)

    for k, tk in enumerate(t):
        assert np.allclose(analytic[k], expm(-d * tk), rtol=0.0, atol=1e-14)


# ---------------------------------------------------------------------------
# 验收判定与结果文件
# ---------------------------------------------------------------------------


def _synthetic_result(kernel_path: str = "/kernels/de430.bsp") -> FloquetStart:
    """辛基与常数标准形已知的人工结果，用于验收判定与结果文件的回归。

    ``_PERM`` 把模态顺序 (p0, f0, Qp, Pp, Qv, Pv) 映到状态分量配对 (q1, p1, q2, p2, q3, p3)，
    满足 ``_PERM^T J _PERM = J_s``。第一列乘 1/sqrt(r)、第二列乘 sqrt(r) 仍是辛阵，
    r = |B0(:,2)| / |B0(:,1)|，取 r 使 lambda0 = 37.95 * sqrt(r / 22.71742562177176)
    等于预设的 44.122。nu_p 取收敛值，与 nuGuess 一致，与 preset 的 expect.nuP 相差
    1.37e-6。
    """
    ratio = RATIO_REF * (S46M_EXPECT.lambda0 / LAMBDA0_REF) ** 2
    b0 = _PERM @ np.diag([1.0 / np.sqrt(ratio), np.sqrt(ratio), 1.0, 1.0, 1.0, 1.0])
    d = np.zeros((6, 6))
    d[0, 1] = -0.7
    d[2:4, 2:4] = -S46M_NU_GUESS[0] * _J2
    d[4:6, 4:6] = -S46M_EXPECT.nu_v * _J2
    return FloquetStart(
        b0=b0,
        d=d,
        kappa=-0.7,
        nu_p=S46M_NU_GUESS[0],
        nu_v=S46M_EXPECT.nu_v,
        omega_d=S46M_EXPECT.omega_d,
        mu_p=-S46M_NU_GUESS[0],
        mu_v=-S46M_EXPECT.nu_v,
        krein_p=1.0,
        krein_v=1.0,
        hamiltonian_sign_p=-1.0,
        hamiltonian_sign_v=-1.0,
        line_p=S46M_EXPECT.nu_p,
        line_v=S46M_EXPECT.nu_v,
        p0_fourier_angle=1e-6,
        tangent_scale_imag_ratio=1e-9,
        gram_eigenvalues=np.array([9.0, 4.0, 1.0, 1.0, 0.5, 0.25]),
        p0_alignment=1.0,
        tangent_check=1e-7,
        symplectic_defect_b0=float(np.linalg.norm(b0.T @ _J @ b0 - _J_S)),
        symplectic_defect_raw=1e-4,
        col_max=np.ones(6),
        norm_max=2.0,
        col_rms_by_decile=np.ones((6, 10)),
        nu_guess=S46M_NU_GUESS,
        propagation=WindowSummary(
            x0=S46M_X0.copy(),
            c0=np.eye(3),
            half_years=60.0,
            dt_tu=0.2,
            samples=50399,
            escaped=False,
            stm_symplectic_defect=1e-16,
            mean_km=46087.0,
            kernel_path=kernel_path,
            macro_days=0.125,
            gbs_sequence=(2, 4, 6, 8, 10),
            processes=8,
            blocks=12600,
            passes=3,
            continuity_defect=2e-13,
        ),
    )


@pytest.mark.orchestration
def test_acceptance_passes_for_a_consistent_result() -> None:
    """辛基、标准形、频率、lambda0 与窗口都符合验收标准时全部通过。"""
    checks = evaluate_acceptance(_synthetic_result())

    assert [check.name for check in checks] == [
        "b0_symplectic",
        "d_normal_form",
        "nu_positive",
        "omega_d",
        "nu_p",
        "nu_p_vs_guess",
        "nu_v",
        "lambda0",
        "window_not_escaped",
        "stm_symplectic_defect",
    ]
    assert all(check.passed for check in checks)
    assert all(np.isfinite(check.value) for check in checks)


@pytest.mark.orchestration
@pytest.mark.parametrize(
    ("change", "failed"),
    [
        (lambda r: _with_b0(r, lambda b: b.__setitem__((0, 2), b[0, 2] + 1e-9)), {"b0_symplectic"}),
        # D 的面内块翻号，Hamiltonian 符号随之翻号，保持夹具自洽。
        (lambda r: replace(r, hamiltonian_sign_p=1.0, d=_flip_in_plane(r.d)), {"d_normal_form"}),
        (lambda r: _with_nu_p(r, -1.0), {"nu_positive", "nu_p", "nu_p_vs_guess"}),
        (lambda r: replace(r, omega_d=r.omega_d * (1.0 + 2e-6)), {"omega_d"}),
        (lambda r: _with_nu_v(r, 1.0 - 2e-6), {"nu_v"}),
        (lambda r: _with_nu_v(r, 1.0 + 1.5e-6), {"nu_v"}),
        # nu_p 相对 preset 的 2e-6 阈值：1.37e-6 的基础偏差上加 5e-7 仍通过，加 1e-6 不通过。
        (lambda r: _with_nu_p(r, 1.0 + 5e-7), {"nu_p_vs_guess"}),
        (lambda r: _with_nu_p(r, 1.0 + 1e-6), {"nu_p", "nu_p_vs_guess"}),
        (lambda r: _with_nu_p(r, 1.0 - 5e-7), {"nu_p_vs_guess"}),
        # nu_p 相对 nuGuess 的 1e-8 阈值。
        (lambda r: _with_nu_p(r, 1.0 + 5e-9), set()),
        (lambda r: _with_nu_p(r, 1.0 + 2e-8), {"nu_p_vs_guess"}),
        # lambda0 的 1e-3 阈值：第一列乘 s、第二列乘 1/s 仍是辛阵，lambda0 乘 1/s。
        (lambda r: replace(r, b0=_PERM.copy()), {"lambda0"}),
        (lambda r: _with_scale(r, 0.9995), set()),
        (lambda r: _with_scale(r, 0.998), {"lambda0"}),
        (
            lambda r: replace(r, propagation=replace(r.propagation, escaped=True)),
            {"window_not_escaped"},
        ),
        (
            lambda r: replace(r, propagation=replace(r.propagation, stm_symplectic_defect=1e-8)),
            {"stm_symplectic_defect"},
        ),
    ],
)
def test_acceptance_judges_each_deviation(change, failed: set[str]) -> None:
    """每条验收标准各自能拦住对应的偏差，各条阈值分别固定。"""
    checks = evaluate_acceptance(change(_synthetic_result()))

    assert {check.name for check in checks if not check.passed} == failed


def _with_b0(result: FloquetStart, edit) -> FloquetStart:
    """复制一份 B0 并按 ``edit`` 改动。"""
    b0 = result.b0.copy()
    edit(b0)
    return replace(result, b0=b0)


def _flip_in_plane(d: np.ndarray) -> np.ndarray:
    """把面内椭圆对的符号反过来。"""
    flipped = d.copy()
    flipped[2:4, 2:4] = -flipped[2:4, 2:4]
    return flipped


def _with_nu_p(result: FloquetStart, factor: float) -> FloquetStart:
    """把 nu_p 连同 mu_p 与 D 的面内块一起乘一个因子。"""
    nu_p = result.nu_p * factor
    d = result.d.copy()
    d[2:4, 2:4] = -nu_p * _J2
    return replace(result, nu_p=nu_p, mu_p=-nu_p, d=d)


def _with_scale(result: FloquetStart, factor: float) -> FloquetStart:
    """把 B0 的第一列乘 ``factor``、第二列除以 ``factor``，lambda0 随之乘 1/factor。"""
    b0 = result.b0.copy()
    b0[:, 0] *= factor
    b0[:, 1] /= factor
    return replace(result, b0=b0)


def _with_nu_v(result: FloquetStart, factor: float) -> FloquetStart:
    """把 nu_v 连同 mu_v 与 D 的面外块一起乘一个因子。"""
    nu_v = result.nu_v * factor
    d = result.d.copy()
    d[4:6, 4:6] = -nu_v * _J2
    return replace(result, nu_v=nu_v, mu_v=-nu_v, d=d)


@pytest.mark.theory
def test_symplectic_gram_schmidt_removes_the_cross_pairing() -> None:
    """两对椭圆向量之间有辛交叉项的基，正交化后严格辛，前两列不变。"""
    b0 = _synthetic_result().b0.copy()
    b0[:, 4] += 1e-4 * b0[:, 2] - 2e-4 * b0[:, 3]
    b0[:, 5] += 3e-4 * b0[:, 2] + 1e-4 * b0[:, 3]
    assert np.max(np.abs(b0.T @ _J @ b0 - _J_S)) > 1e-6

    polished = symplectic_gram_schmidt(b0)

    assert np.max(np.abs(polished.T @ _J @ polished - _J_S)) <= 1e-14
    assert np.array_equal(polished[:, :2], b0[:, :2])
    assert np.max(np.abs(polished[:, 4:] - b0[:, 4:])) < 1e-3


@pytest.mark.theory
def test_symplectic_gram_schmidt_normalizes_the_first_pair() -> None:
    """第一对按 ``p0^T J f0 = 1`` 归一，f0 的方向不变。"""
    b0 = _synthetic_result().b0.copy()
    b0[:, 1] *= 2.0

    polished = symplectic_gram_schmidt(b0)

    assert float(polished[:, 0] @ _J @ polished[:, 1]) == pytest.approx(1.0, abs=1e-15)
    assert np.allclose(polished[:, 1], 0.5 * b0[:, 1], rtol=0.0, atol=1e-14)


@pytest.mark.theory
def test_symplectic_gram_schmidt_keeps_a_symplectic_basis() -> None:
    """已经辛的基原样返回。"""
    b0 = _synthetic_result().b0

    assert np.allclose(symplectic_gram_schmidt(b0), b0, rtol=0.0, atol=1e-14)


@pytest.mark.aux
def test_products_round_trip_with_manifest(tmp_path: Path) -> None:
    """结果文件写成 npz 加 manifest，读回后与原结果一致，manifest 记录设置与校验和。"""
    kernel = tmp_path / "de430.bsp"
    kernel.write_bytes(b"DAF/SPK ")
    result = _synthetic_result(str(kernel))
    checks = evaluate_acceptance(result)

    manifest_path = write_products(result, tmp_path, checks=checks)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    loaded = load_products(manifest_path)

    assert manifest_path == tmp_path / "manifest.json"
    assert manifest["state"]["x0"] == pytest.approx(S46M_X0.tolist())
    assert manifest["state"]["nu_guess"] == pytest.approx(list(S46M_NU_GUESS))
    assert manifest["window"]["half_years"] == 60.0
    assert manifest["window"]["dt_tu"] == 0.2
    assert manifest["window"]["samples"] == 50399
    assert manifest["kernel"]["path"] == str(kernel)
    assert manifest["kernel"]["sha256"] == hashlib.sha256(b"DAF/SPK ").hexdigest()
    assert manifest["naff"]["terms"] == {
        "main_line": 60,
        "substitute": 150,
        "vertical": 40,
        "in_plane": 60,
    }
    assert manifest["naff"]["window_power"] == 2
    assert manifest["lattice"]["tol"] == 2e-5
    assert manifest["integrator"]["processes"] == 8
    assert manifest["integrator"]["blocks_per_side"] == 12600
    assert manifest["integrator"]["newton_passes_max"] == 3
    assert manifest["integrator"]["continuity_defect"] == 2e-13
    assert manifest["integrator"]["continuity_tolerance"] == 1e-12
    assert manifest["integrator"]["seed_macro_days"] == 1.0
    assert manifest["integrator"]["seed_sequence"] == [2, 4, 6, 8, 10, 12]
    assert manifest["expected"]["omega_d"] == S46M_EXPECT.omega_d
    assert manifest["expected"]["lambda0"] == S46M_EXPECT.lambda0
    assert manifest["computed"]["lambda0"] == pytest.approx(S46M_EXPECT.lambda0, rel=1e-12)
    assert manifest["expected"]["nu_guess"] == pytest.approx(list(S46M_NU_GUESS))
    assert manifest["expected"]["nu_p_expect_vs_guess"] == pytest.approx(1.37e-6, rel=1e-2)
    assert manifest["computed"]["nu_p_vs_guess"] == pytest.approx(0.0, abs=1e-16)
    assert manifest["computed"]["nu_p_vs_expect"] == pytest.approx(1.37e-6, rel=1e-2)
    assert [check["name"] for check in manifest["acceptance"]] == [check.name for check in checks]
    product = tmp_path / "floquet_start.npz"
    assert [entry["name"] for entry in manifest["files"]] == ["floquet_start.npz"]
    assert manifest["files"][0]["bytes"] == product.stat().st_size
    assert manifest["files"][0]["sha256"] == hashlib.sha256(product.read_bytes()).hexdigest()

    _assert_same_result(loaded, result)


def _assert_same_result(loaded: FloquetStart, result: FloquetStart) -> None:
    """读回的结果与原结果逐字段相等，数组按元素比较。"""
    for field in fields(result):
        original, value = getattr(result, field.name), getattr(loaded, field.name)
        if isinstance(original, np.ndarray):
            assert np.array_equal(value, original), field.name
        elif isinstance(original, WindowSummary):
            for inner in fields(original):
                expected, actual = getattr(original, inner.name), getattr(value, inner.name)
                if isinstance(expected, np.ndarray):
                    assert np.array_equal(actual, expected), inner.name
                else:
                    assert actual == expected, inner.name
        else:
            assert value == original, field.name


@pytest.mark.aux
def test_load_products_detects_a_modified_file(tmp_path: Path) -> None:
    """结果文件被改动后校验和不符，读取时报错。"""
    kernel = tmp_path / "de430.bsp"
    kernel.write_bytes(b"DAF/SPK ")
    manifest_path = write_products(_synthetic_result(str(kernel)), tmp_path)

    product = tmp_path / "floquet_start.npz"
    product.write_bytes(product.read_bytes() + b"\x00")

    with pytest.raises(ValueError, match="校验和"):
        load_products(manifest_path)


@pytest.mark.aux
def test_load_products_rejects_another_schema(tmp_path: Path) -> None:
    """manifest 的 schema 不是本版本时明确报错。"""
    kernel = tmp_path / "de430.bsp"
    kernel.write_bytes(b"DAF/SPK ")
    manifest_path = write_products(_synthetic_result(str(kernel)), tmp_path)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["schema"] = "e2m2e.floquet_start/1"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(ValueError, match="schema"):
        load_products(manifest_path)


@pytest.mark.aux
def test_parallel_naff_matches_sequential() -> None:
    """并行执行的 NAFF 与顺序执行逐位一致，顺序保持。"""
    t = np.arange(-100, 101) * 0.2
    first = np.exp(1j * 3.588 * t) + 0.3 * np.exp(-1j * 1.234 * t)
    second = np.cos(0.7 * t) + 0.5j * np.sin(2.0 * t)
    tasks = [(t, first, 3), (t, second, 4)]

    parallel_results = parallel_map(_naff_task, tasks, 2)
    serial_results = [_naff(*task) for task in tasks]

    for parallel_result, serial_result in zip(parallel_results, serial_results, strict=True):
        assert np.array_equal(parallel_result.omega, serial_result.omega)
        assert np.array_equal(parallel_result.coefficient, serial_result.coefficient)
        assert parallel_result.constant == serial_result.constant


@pytest.mark.orchestration
def test_report_lists_every_check_and_key_value() -> None:
    """报告逐项列出验收判定的实测值与结论，并给出关键结果。"""
    result = _synthetic_result()
    checks = evaluate_acceptance(result)

    report = format_report(result, checks)

    for check in checks:
        assert check.description in report
    reported = re.search(r"omega_D ([0-9.]+)", report)
    assert reported is not None
    assert float(reported.group(1)) == pytest.approx(result.omega_d, rel=1e-9)
    assert "通过" in report


@pytest.mark.interface
def test_cli_requires_run() -> None:
    """命令行缺少 --run 时按参数错误退出。"""
    with pytest.raises(SystemExit) as missing_run:
        main([])
    assert missing_run.value.code == 2
    with pytest.raises(SystemExit) as bad_workers:
        main(["--run", "--workers", "0"])
    assert bad_workers.value.code == 2


@pytest.mark.aux
def test_naff_settings_match_the_shared_implementation() -> None:
    """显式传给共用 NAFF 的设置与它的缺省值一致，两处不各自演化。"""
    defaults = signature(naff).parameters

    assert defaults["window_power"].default == NAFF_WINDOW_POWER
    assert defaults["min_separation"].default == NAFF_MIN_SEPARATION
    assert defaults["tolerance"].default == NAFF_TOLERANCE
