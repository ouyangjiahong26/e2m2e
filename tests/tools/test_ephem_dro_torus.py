"""星历 DRO 准周期环面拟合的回归（#997）。

研究包 ``param/dm_pc_qpfit``、``dm_pc_qpeval``、``dm_pc_torus`` 与
``dm_pc_torus_eval`` 按 Python 重写。测试用解析构造的格点信号核对线识别、系数恢复、
相位偏移求值、窗口选择与产物往返，不依赖 DE430 内核，也不跑 ±140 年长弧。
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.ephem_dro_kernel import DAY_S, LU, TU  # noqa: E402
from scripts.research.ephem_dro_reference import YEAR_DAYS  # noqa: E402
from scripts.research.ephem_dro_torus import (  # noqa: E402
    BETA_E,
    WE_IERS,
    QpfitOptions,
    QpfitResult,
    ReferenceSamples,
    SpectrumSummary,
    TorusOptions,
    TorusRepresentation,
    evaluate_fit,
    evaluate_torus,
    fit_torus,
    lattice_candidates,
    load_products,
    main,
    quasi_periodic_fit,
    write_products,
)

#: 合成信号的主线频率，rad/TU。
_W_D = 3.588
#: 合成信号的四个外频，取拟合的初值。
_WE = WE_IERS
#: 合成信号的采样间隔，0.5 天，与参考轨道一致。
_DT = 0.5 * DAY_S / TU
#: 合成信号的内相位漂移系数，对应 ``s**2`` 与 ``s**3``。
_A_PHASE = np.array([2.0e-3, -5.0e-4])


def _tau(half_tu: float) -> np.ndarray:
    """以 0 为中心、步长 0.5 天的 tau 网格。"""
    count = int(round(2.0 * half_tu / _DT)) + 1
    return (np.arange(count) - (count - 1) / 2.0) * _DT


def _lattice_signal(
    tau: np.ndarray,
    lines: list[tuple[int, tuple[int, int, int, int]]],
    *,
    tc: float,
    w_d: float = _W_D,
    we: np.ndarray = _WE,
    a_phase: np.ndarray = _A_PHASE,
) -> np.ndarray:
    """按格点线构造两列信号，返回 ``(相位, s)``。

    相位 ``ph`` 的列是各线的 ``m*theta + k.phiE``，``s`` 是归一化时间。调用方按
    自己的系数合成 ``c0 + cos(ph) @ C + sin(ph) @ S``。
    """
    tm = float(np.max(np.abs(tau)))
    s = tau / tm
    theta = w_d * tau + (s[:, None] ** np.arange(2, a_phase.size + 2)) @ a_phase
    phi_e = np.outer(tau, we) + np.outer((tc + tau) ** 2 - tc**2, BETA_E)
    rows = np.array([m for m, _ in lines], dtype=float)
    keys = np.array([k for _, k in lines], dtype=float)
    return theta[:, None] * rows[None, :] + phi_e @ keys.T, s


# ---------------------------------------------------------------------------
# 格点候选线
# ---------------------------------------------------------------------------


@pytest.mark.theory
def test_candidates_keep_in_plane_lines_with_even_kf() -> None:
    """面内候选只保留 k_F 为偶数的格点线，且不超出阶数上限。"""
    candidates = lattice_candidates(_W_D, _WE, 1e-3, m_max=2, k_max=2, klp_max=1, parity_f=0)

    assert candidates.shape[1] == 5
    assert np.all(candidates[:, 4] % 2 == 0)
    assert np.all(candidates[:, 0] >= 0) and np.all(candidates[:, 0] <= 2)
    assert np.all(np.abs(candidates[:, 1:5]).sum(axis=1) <= 2)
    assert np.all(np.abs(candidates[:, 2]) <= 1)
    assert np.any(np.all(candidates == np.array([1, 0, 0, 0, 0]), axis=1))


@pytest.mark.theory
def test_candidates_keep_vertical_lines_with_odd_kf() -> None:
    """面外候选只保留 k_F 为奇数的格点线，主线不在其中。"""
    candidates = lattice_candidates(_W_D, _WE, 1e-3, m_max=2, k_max=2, klp_max=1, parity_f=1)

    assert np.all(candidates[:, 4] % 2 == 1)
    assert not np.any(np.all(candidates == np.array([1, 0, 0, 0, 0]), axis=1))


@pytest.mark.theory
def test_candidates_keep_one_sign_for_zero_order_lines() -> None:
    """m = 0 的线与它的共轭同频，只保留首个非零 k 为正的那一条。"""
    candidates = lattice_candidates(_W_D, _WE, 1e-3, m_max=1, k_max=2, klp_max=1)

    zero_order = candidates[candidates[:, 0] == 0]
    first_nonzero = np.argmax(zero_order[:, 1:5] != 0, axis=1)
    assert not np.any(np.all(zero_order[:, 1:5] == 0, axis=1))
    assert np.all(zero_order[np.arange(zero_order.shape[0]), 1 + first_nonzero] > 0)


@pytest.mark.theory
def test_candidates_drop_lines_below_a_quarter_rayleigh() -> None:
    """格点频率的绝对值不超过四分之一瑞利分辨率的候选被剔除。"""
    ray = 1e-2
    candidates = lattice_candidates(0.2 * ray, _WE, ray, m_max=1, k_max=1, klp_max=1)

    frequency = candidates[:, 0] * 0.2 * ray + candidates[:, 1:5] @ _WE
    assert np.all(np.abs(frequency) > 0.25 * ray)
    assert not np.any(np.all(candidates == np.array([1, 0, 0, 0, 0]), axis=1))


# ---------------------------------------------------------------------------
# 准周期拟合
# ---------------------------------------------------------------------------

#: 合成信号的四条格点线：主线、面内两条线与一条 m = 0 的线。
_LINES = [(1, (0, 0, 0, 0)), (1, (1, 0, 0, 0)), (2, (0, 0, -1, 0)), (0, (1, 0, 0, 0))]
#: 系数取参考轨道的量级：主线约 4.6 万 km，其余线在 10 km 以内，约为它的万分之一。
_COS = np.array([[0.12, 0.0], [1.0e-4, 4.0e-5], [3.0e-5, -2.0e-5], [2.0e-5, 1.0e-5]])
_SIN = np.array([[0.0, -0.12], [-4.0e-5, 1.0e-4], [1.0e-5, 3.0e-5], [1.0e-5, -2.0e-5]])
#: 主线 Poisson 项，按 ``p = 1, 2`` 排成 ``s^p cos``、``s^p sin``。
_POISSON = np.array([[1.0e-4, -6.0e-5], [4.0e-5, 8.0e-5], [-3.0e-5, 2.0e-5], [2.0e-5, 1.0e-5]])
_C0 = np.array([0.3, -0.2])
#: 拟合测试用的内相位系数，对应 ``s**2``，无漂移。
_NO_WANDER = np.zeros(1)
#: 拟合测试用的 Poisson 项，只取 ``p = 1``。
_POISSON_FIT = _POISSON[:2]
#: 无 Poisson 项。
_NO_POISSON = np.zeros((0, 2))


def _synthetic_columns(
    tau: np.ndarray,
    *,
    tc: float = 0.0,
    we: np.ndarray = _WE,
    a_phase: np.ndarray = _A_PHASE,
    poisson: np.ndarray = _POISSON,
) -> np.ndarray:
    """四条格点线、主线 Poisson 项与内相位漂移的两列合成信号。

    研究包的高斯牛顿用冻结系数的雅可比，收敛是线性的。内相位系数 ``a_p`` 的幂次
    ``s^(p+1)`` 不超过 Poisson 次数时与 Poisson 列共线，两者同时自由时收敛极慢。拟合
    测试因此取 ``a_1`` 与 ``p = 1`` 的组合，或只取内相位漂移，求值测试两项都取。
    """
    phases, s = _lattice_signal(tau, _LINES, tc=tc, we=we, a_phase=a_phase)
    theta = phases[:, 0]
    y = _C0 + np.cos(phases) @ _COS + np.sin(phases) @ _SIN
    for p in range(1, poisson.shape[0] // 2 + 1):
        y = y + (s**p)[:, None] * (
            np.cos(theta)[:, None] * poisson[2 * p - 2]
            + np.sin(theta)[:, None] * poisson[2 * p - 1]
        )
    return y


def _options(**changes: object) -> QpfitOptions:
    """短窗口合成信号用的拟合选项。

    研究包的高斯牛顿用冻结系数的雅可比，收敛是线性的，每遍把参数误差压到约 0.56 倍。
    合成信号只有四条线，末遍迭代取 40 次才收敛到舍入水平。
    """
    base = QpfitOptions(
        m_max=3,
        k_max=2,
        klp_max=1,
        n_max=4,
        n_stage1=2,
        batch=4,
        batch1=4,
        phase_deg=2,
        pois_deg=1,
        final_iterations=40,
        verbose=False,
    )
    return replace(base, **changes)


def _identified(fit: QpfitResult) -> set[tuple[int, tuple[int, ...]]]:
    """拟合入选的线，``(m, k)`` 集合。"""
    return {(int(m), tuple(int(value) for value in k)) for m, k in zip(fit.m, fit.k, strict=True)}


def _reordered(fit: QpfitResult, lines: list[tuple[int, tuple[int, ...]]]) -> list[int]:
    """把拟合系数按给定的线序重排。"""
    rows = zip(fit.m, fit.k.tolist(), strict=True)
    index = {(int(m), tuple(k)): i for i, (m, k) in enumerate(rows)}
    return [index[(m, tuple(k))] for m, k in lines]


@pytest.mark.theory
def test_fit_recovers_lattice_lines_and_poisson_terms() -> None:
    """合成信号的四条格点线、系数与主线 Poisson 项被原样恢复。"""
    tau = _tau(42.0)
    y = _synthetic_columns(tau, a_phase=_NO_WANDER, poisson=_POISSON_FIT)

    fit = quasi_periodic_fit(tau, y, _W_D, _WE, tc=0.0, options=_options())

    assert _identified(fit) == set(_LINES)
    assert float(np.max(fit.rms)) < 1e-11
    # 主线频率与 p = 1 的 Poisson 列共线，只由其余三条线定出，精度约 1e-9。
    assert fit.w_d == pytest.approx(_W_D, abs=1e-8)
    assert fit.a_phase == pytest.approx(_NO_WANDER, abs=1e-9)
    assert fit.we == pytest.approx(_WE, abs=1e-8)
    assert fit.c0 == pytest.approx(_C0, abs=1e-10)
    order = _reordered(fit, _LINES)
    assert fit.cos_coef[order] == pytest.approx(_COS, abs=1e-10)
    assert fit.sin_coef[order] == pytest.approx(_SIN, abs=1e-10)
    # Poisson 系数吸收主线频率的误差，精度约 1e-8。
    assert fit.poisson == pytest.approx(_POISSON_FIT, abs=1e-7)


@pytest.mark.theory
def test_fit_recovers_the_internal_phase_wander() -> None:
    """不带 Poisson 项时，内相位多项式系数由数据精修到真值。"""
    tau = _tau(42.0)
    y = _synthetic_columns(tau, poisson=_NO_POISSON)

    fit = quasi_periodic_fit(tau, y, _W_D, _WE, tc=0.0, options=_options(phase_deg=3, pois_deg=0))

    assert _identified(fit) == set(_LINES)
    assert float(np.max(fit.rms)) < 1e-11
    assert fit.w_d == pytest.approx(_W_D, abs=1e-11)
    assert fit.a_phase == pytest.approx(_A_PHASE, abs=1e-10)
    assert fit.poisson.shape[0] == 0


@pytest.mark.theory
def test_fit_refines_the_masked_outer_frequencies() -> None:
    """外频偏离初值时，被掩码选中的变率由数据精修，其余保持初值。"""
    tau = _tau(42.0)
    we_true = _WE + np.array([1.0e-5, 0.0, -2.0e-5, 0.0])
    y = _synthetic_columns(tau, we=we_true, a_phase=_NO_WANDER, poisson=_POISSON_FIT)
    options = _options(we_mask=(True, False, True, False))

    fit = quasi_periodic_fit(tau, y, _W_D, _WE, tc=0.0, options=options)

    assert abs(fit.we[0] - we_true[0]) < 0.01 * abs(_WE[0] - we_true[0])
    assert abs(fit.we[2] - we_true[2]) < 0.01 * abs(_WE[2] - we_true[2])
    assert fit.we[1] == _WE[1]
    assert fit.we[3] == _WE[3]
    assert float(np.max(fit.rms)) < 1e-11


@pytest.mark.theory
def test_fit_without_main_line_keeps_the_internal_phase() -> None:
    """面外拟合不带主线与 Poisson 项，内相位沿用传入值，只取 k_F 为奇数的线。"""
    tau = _tau(42.0)
    lines = [(1, (0, 0, 0, 1)), (0, (1, 0, 0, 1)), (2, (0, 1, 0, -1))]
    phases, _ = _lattice_signal(tau, lines, tc=0.0)
    y = np.array([0.02, -0.01]) + np.cos(phases) @ np.array(
        [[0.01, 0.004], [0.003, -0.002], [0.002, 0.001]]
    )
    options = _options(
        parity_f=1,
        main_line=False,
        fit_internal=False,
        n_max=3,
        phase_deg=3,
        we_mask=(False, False, False, True),
        a_p0=tuple(_A_PHASE),
    )

    fit = quasi_periodic_fit(tau, y, _W_D, _WE, tc=0.0, options=options)

    assert _identified(fit) == set(lines)
    assert fit.pois_deg == 0
    assert fit.poisson.shape[0] == 0
    assert fit.w_d == _W_D
    assert fit.a_phase == pytest.approx(_A_PHASE)
    assert float(np.max(fit.rms)) < 1e-11


@pytest.mark.theory
def test_fit_stops_at_the_line_cap() -> None:
    """线数上限在批内也生效，入选线数不超过上限。"""
    tau = _tau(42.0)
    y = _synthetic_columns(tau, a_phase=_NO_WANDER, poisson=_POISSON_FIT)

    fit = quasi_periodic_fit(tau, y, _W_D, _WE, tc=0.0, options=_options(n_max=3))

    assert fit.m.size == 3
    assert (1, (0, 0, 0, 0)) in _identified(fit)


@pytest.mark.theory
def test_fit_adds_at_most_the_batch_size_per_batch() -> None:
    """第一阶段每批新增的线数不超过批大小，与线数上限无关。"""
    tau = _tau(42.0)
    y = _synthetic_columns(tau, a_phase=_NO_WANDER, poisson=_POISSON_FIT)

    fit = quasi_periodic_fit(
        tau, y, _W_D, _WE, tc=0.0, options=_options(batch1=2, n_stage1=8, n_max=8)
    )

    assert fit.history[0, 0] == 3.0
    assert fit.m.size <= 8


@pytest.mark.theory
def test_fit_of_a_zero_signal_selects_no_lines() -> None:
    """面外信号为零时选不到线，末遍高斯牛顿的步长为零，拟合照常返回。"""
    tau = _tau(42.0)
    options = _options(
        parity_f=1,
        main_line=False,
        fit_internal=False,
        n_max=3,
        phase_deg=3,
        we_mask=(False, False, False, True),
        a_p0=tuple(_A_PHASE),
    )

    fit = quasi_periodic_fit(tau, np.zeros((tau.size, 2)), _W_D, _WE, tc=0.0, options=options)

    assert fit.m.size == 0
    assert float(np.max(np.abs(fit.resid))) == 0.0


@pytest.mark.theory
def test_fit_rejects_irregular_samples() -> None:
    """采样不等间距时拒绝拟合。"""
    tau = _tau(42.0)
    tau[10] += 0.3 * _DT

    with pytest.raises(ValueError, match="等间距"):
        quasi_periodic_fit(tau, _synthetic_columns(_tau(42.0)), _W_D, _WE, options=_options())


@pytest.mark.theory
def test_fit_rejects_mismatched_columns() -> None:
    """信号行数与采样数不一致时拒绝拟合。"""
    tau = _tau(42.0)

    with pytest.raises(ValueError, match="行数"):
        quasi_periodic_fit(tau, _synthetic_columns(tau)[:-1], _W_D, _WE, options=_options())


# ---------------------------------------------------------------------------
# 相位偏移求值
# ---------------------------------------------------------------------------


def _result(
    tau: np.ndarray,
    *,
    tc: float = 0.0,
    a_phase: np.ndarray = _A_PHASE,
    poisson: np.ndarray = _POISSON,
) -> QpfitResult:
    """按合成信号的参数直接构造拟合结果，求值不依赖拟合的收敛。"""
    m = np.array([row[0] for row in _LINES])
    k = np.array([row[1] for row in _LINES])
    return QpfitResult(
        m=m,
        k=k,
        omega=m * _W_D + k @ _WE,
        order=m + np.abs(k).sum(axis=1),
        w_d=_W_D,
        a_phase=np.asarray(a_phase, dtype=float),
        tm=float(np.max(np.abs(tau))),
        pois_deg=poisson.shape[0] // 2,
        we=_WE,
        beta_e=BETA_E,
        tc=tc,
        c0=_C0,
        cos_coef=_COS,
        sin_coef=_SIN,
        poisson=np.asarray(poisson, dtype=float),
        history=np.zeros((0, 3)),
        rms=np.zeros(2),
        sig=np.ones(2),
        ray=0.0,
        n_skip=0,
        resid=np.zeros((tau.size, 2)),
    )


@pytest.mark.theory
def test_evaluate_fit_reproduces_the_signal() -> None:
    """零相位偏移的求值回到原信号，含内相位漂移、Poisson 项与窗口中心偏移。"""
    tau = _tau(42.0)

    for tc in (0.0, 120.0):
        values, _ = evaluate_fit(_result(tau, tc=tc), tau, 0.0)

        assert values == pytest.approx(_synthetic_columns(tau, tc=tc), abs=1e-12)


@pytest.mark.theory
def test_evaluate_fit_derivative_matches_phase_difference() -> None:
    """对内相位的导数与相位差分一致。"""
    tau = _tau(42.0)
    fit = _result(tau)
    step = 1.0e-6

    _, derivative = evaluate_fit(fit, tau, 0.0)
    plus, _ = evaluate_fit(fit, tau, step)
    minus, _ = evaluate_fit(fit, tau, -step)

    assert derivative == pytest.approx((plus - minus) / (2.0 * step), abs=1e-7)


@pytest.mark.theory
def test_evaluate_fit_takes_one_phase_shift_per_time() -> None:
    """相位偏移可以每个时刻取一个值。"""
    tau = _tau(42.0)
    fit = _result(tau)
    shifts = np.linspace(-1.0, 1.0, tau.size)

    per_time, _ = evaluate_fit(fit, tau, shifts)
    single, _ = evaluate_fit(fit, tau[7:8], shifts[7])

    assert per_time[7] == pytest.approx(single[0])


@pytest.mark.theory
def test_evaluate_fit_is_periodic_in_the_phase_shift() -> None:
    """相位偏移 2 pi 回到同一点，偏移 pi 改变含奇数 m 的线。"""
    tau = _tau(42.0)
    fit = _result(tau)

    values, _ = evaluate_fit(fit, tau, 0.0)
    shifted, _ = evaluate_fit(fit, tau, 2.0 * np.pi)
    half, _ = evaluate_fit(fit, tau, np.pi)

    assert shifted == pytest.approx(values, abs=1e-10)
    assert float(np.max(np.abs(half - values))) > 0.2


# ---------------------------------------------------------------------------
# 环面
# ---------------------------------------------------------------------------

#: 合成参考轨道的窗口：中心 0 与 6 年，半宽 4 年，覆盖 -4 到 10 年。
_CENTERS = (0.0, 6.0)
_HALF_YEARS = 4.0
#: 合成参考轨道的采样，-4 到 10 年，0.5 天一步。窗口边界都落在采样上。
_T_YEARS = np.arange(-2922, 7306) / 730.5
_TU_PER_YEAR = YEAR_DAYS * DAY_S / TU

_IN_PLANE_LINES = [(1, (0, 0, 0, 0)), (1, (1, 0, 0, 0)), (2, (0, 0, -1, 0)), (0, (1, 0, 0, 0))]
#: 面内系数，列为 x、y、vx、vy。主线 x + i y 的载频是 -wD。
_IP_COS = np.array(
    [
        [0.12, 0.0, 0.40, 0.0],
        [1.0e-4, 4.0e-5, 3.0e-4, -1.0e-4],
        [3.0e-5, -2.0e-5, 1.0e-4, 6.0e-5],
        [2.0e-5, 1.0e-5, 7.0e-5, -3.0e-5],
    ]
)
_IP_SIN = np.array(
    [
        [0.0, -0.12, 0.0, -0.40],
        [-4.0e-5, 1.0e-4, 1.0e-4, 3.0e-4],
        [1.0e-5, 3.0e-5, -6.0e-5, 1.0e-4],
        [1.0e-5, -2.0e-5, 3.0e-5, 7.0e-5],
    ]
)
#: 面内主线 Poisson 项，``p = 1`` 的 ``s cos`` 与 ``s sin``。
_IP_POISSON = np.array([[1.0e-4, -6.0e-5, 3.0e-4, -2.0e-4], [4.0e-5, 8.0e-5, -1.0e-4, 3.0e-4]])
_IP_C0 = np.array([1.0e-3, -2.0e-3, 3.0e-3, 4.0e-3])
_VERTICAL_LINES = [(1, (0, 0, 0, 1)), (0, (1, 0, 0, 1)), (2, (0, 1, 0, -1))]
#: 面外系数，列为 z、vz。
_VT_COS = np.array([[2.0e-3, 6.0e-3], [-1.0e-3, 3.0e-3], [5.0e-4, -2.0e-3]])
_VT_SIN = np.array([[1.0e-3, -4.0e-3], [2.0e-3, 1.0e-3], [-7.0e-4, 5.0e-3]])
_VT_C0 = np.array([1.0e-4, -2.0e-4])


def _reference(years: np.ndarray) -> np.ndarray:
    """合成参考轨道在给定年数的月心旋转坐标，列为 x、y、z、vx、vy、vz。

    信号按绝对时刻定义，窗口只改变拟合的参数化，各窗口的系数吸收常数相位差。
    """
    t = years * _TU_PER_YEAR
    s = t / (_HALF_YEARS * _TU_PER_YEAR)
    theta = _W_D * t
    phi = np.outer(t, _WE) + np.outer(t**2, BETA_E)

    def phases(lines: list[tuple[int, tuple[int, int, int, int]]]) -> np.ndarray:
        m = np.array([row[0] for row in lines], dtype=float)
        k = np.array([row[1] for row in lines], dtype=float)
        return np.outer(theta, m) + phi @ k.T

    in_plane = _IP_C0 + np.cos(phases(_IN_PLANE_LINES)) @ _IP_COS
    in_plane = in_plane + np.sin(phases(_IN_PLANE_LINES)) @ _IP_SIN
    in_plane = in_plane + s[:, None] * (
        np.cos(theta)[:, None] * _IP_POISSON[0] + np.sin(theta)[:, None] * _IP_POISSON[1]
    )
    vertical = (
        _VT_C0
        + np.cos(phases(_VERTICAL_LINES)) @ _VT_COS
        + np.sin(phases(_VERTICAL_LINES)) @ _VT_SIN
    )
    out = np.empty((years.size, 6))
    out[:, [0, 1, 3, 4]] = in_plane
    out[:, [2, 5]] = vertical
    return out


def _torus_options(**changes: object) -> TorusOptions:
    """合成参考轨道用的环面拟合选项。"""
    qpfit = QpfitOptions(
        m_max=3,
        k_max=2,
        klp_max=1,
        n_max=8,
        n_stage1=4,
        batch=4,
        batch1=4,
        phase_deg=2,
        pois_deg=1,
        verbose=False,
    )
    base = TorusOptions(centers=_CENTERS, half_years=_HALF_YEARS, n_max_v=6, qpfit=qpfit)
    return replace(base, **changes)


def _synthetic_inputs() -> tuple[ReferenceSamples, SpectrumSummary]:
    """合成参考轨道的采样与频谱摘要。"""
    samples = _reference(_T_YEARS)
    return (
        ReferenceSamples(
            sample_et=_T_YEARS * YEAR_DAYS * DAY_S,
            moon_relative_position=samples[:, :3],
            moon_relative_velocity=samples[:, 3:],
        ),
        SpectrumSummary(omega_d=_W_D),
    )


@pytest.fixture(scope="module")
def torus() -> TorusRepresentation:
    """两个窗口的合成环面。"""
    reference, spectrum = _synthetic_inputs()
    return fit_torus(reference, spectrum, options=_torus_options())


@pytest.mark.orchestration
def test_torus_windows_cover_the_requested_span(torus: TorusRepresentation) -> None:
    """两个窗口覆盖 -4 到 10 年，每个窗口的起止年份与采样数如实记录。"""
    assert [window.center_years for window in torus.windows] == list(_CENTERS)
    assert torus.half_years == _HALF_YEARS
    assert torus.windows[0].year_start == pytest.approx(-_HALF_YEARS)
    assert torus.windows[0].year_end == pytest.approx(_HALF_YEARS)
    assert torus.windows[1].year_start == pytest.approx(_CENTERS[1] - _HALF_YEARS)
    assert torus.windows[1].year_end == pytest.approx(_CENTERS[1] + _HALF_YEARS)
    assert all(window.sample_count == 5845 for window in torus.windows)


@pytest.mark.orchestration
def test_torus_identifies_in_plane_and_vertical_lines(torus: TorusRepresentation) -> None:
    """面内取 k_F 为偶数的线，面外取 k_F 为奇数的线，真线都在其中。"""
    for window in torus.windows:
        in_plane = _identified(window.in_plane)
        vertical = _identified(window.vertical)
        assert set(_IN_PLANE_LINES) <= in_plane
        assert set(_VERTICAL_LINES) <= vertical
        assert all(k[3] % 2 == 0 for _, k in in_plane)
        assert all(k[3] % 2 == 1 for _, k in vertical)
        assert window.in_plane_lines == window.in_plane.m.size
        assert window.vertical_lines == window.vertical.m.size
        assert 0 < window.in_plane_lines <= 8
        assert 0 < window.vertical_lines <= 6


@pytest.mark.orchestration
def test_torus_reports_residuals_per_window(torus: TorusRepresentation) -> None:
    """每个窗口的三维 rms、z 向 rms 与最大值等于该窗口采样上的求值误差。"""
    for window in torus.windows:
        mask = np.abs(_T_YEARS - window.center_years) <= _HALF_YEARS
        tau = _T_YEARS[mask] * _TU_PER_YEAR - window.tc
        in_plane, _ = evaluate_fit(window.in_plane, tau, 0.0)
        vertical, _ = evaluate_fit(window.vertical, tau, 0.0)
        reference = _reference(_T_YEARS[mask])
        fitted = np.column_stack([in_plane[:, 0], in_plane[:, 1], vertical[:, 0]])
        error = (fitted - reference[:, :3]) * LU
        distance = np.linalg.norm(error, axis=1)

        assert window.rms_km == pytest.approx(float(np.sqrt(np.mean(distance**2))), rel=1e-6)
        assert window.rms_km_z == pytest.approx(float(np.sqrt(np.mean(error[:, 2] ** 2))), rel=1e-6)
        assert window.max_km == pytest.approx(float(np.max(distance)), rel=1e-6)
        assert 0.0 < window.rms_km < 0.1
        assert 0.0 < window.rms_km_z <= window.rms_km
        assert window.max_km_inner <= window.max_km


@pytest.mark.orchestration
def test_evaluate_torus_matches_the_reference_on_the_sample_grid(
    torus: TorusRepresentation,
) -> None:
    """采样时刻的环面位置与参考轨道之差不超过所用窗口的最大残差。"""
    t = _T_YEARS * _TU_PER_YEAR
    values, _ = evaluate_torus(torus, t, 0.0)

    distance = np.linalg.norm(values[:, :3] - _reference(_T_YEARS)[:, :3], axis=1) * LU
    limit = np.array([torus.windows[index].max_km for index in torus.window_index(t)])

    assert np.all(distance <= limit * (1.0 + 1e-6))


@pytest.mark.orchestration
def test_evaluate_torus_matches_the_reference_off_the_grid_and_at_window_edges(
    torus: TorusRepresentation,
) -> None:
    """任意时刻的环面位置与参考轨道之差不超过所用窗口的最大残差，含边界与交接点。"""
    years = np.array(
        [-4.0, -3.9993, 0.0, 1.9997, 2.0, 2.5, 2.9998, 3.0, 3.0002, 4.0, 6.0, 9.9993, 10.0]
    )
    t = years * _TU_PER_YEAR
    values, _ = evaluate_torus(torus, t, 0.0)

    distance = np.linalg.norm(values[:, :3] - _reference(years)[:, :3], axis=1) * LU
    limit = np.array([torus.windows[index].max_km for index in torus.window_index(t)])

    assert np.all(distance <= limit * (1.0 + 1e-6))


@pytest.mark.orchestration
def test_torus_window_index_picks_the_nearest_center(torus: TorusRepresentation) -> None:
    """窗口选择取中心最近的一个，两个中心等距时取靠前的窗口。"""
    years = np.array([-4.0, 0.0, 2.9, 3.0, 3.1, 6.0, 10.0])

    index = torus.window_index(years * _TU_PER_YEAR)

    assert index.tolist() == [0, 0, 0, 0, 1, 1, 1]


@pytest.mark.orchestration
def test_evaluate_torus_derivative_matches_phase_difference(torus: TorusRepresentation) -> None:
    """环面对内相位的导数与相位差分一致。"""
    t = np.array([-3.0, 0.5, 2.5, 7.0]) * _TU_PER_YEAR
    step = 1.0e-6

    _, derivative = evaluate_torus(torus, t, 0.0)
    plus, _ = evaluate_torus(torus, t, step)
    minus, _ = evaluate_torus(torus, t, -step)

    assert derivative == pytest.approx((plus - minus) / (2.0 * step), abs=1e-7)


@pytest.mark.orchestration
def test_evaluate_torus_takes_one_phase_shift_per_time(torus: TorusRepresentation) -> None:
    """相位偏移可以每个时刻取一个值。"""
    t = np.array([-3.0, 0.5, 7.0]) * _TU_PER_YEAR
    shifts = np.array([0.1, -0.2, 0.3])

    per_time, _ = evaluate_torus(torus, t, shifts)
    single, _ = evaluate_torus(torus, t[1:2], shifts[1])

    assert per_time[1] == pytest.approx(single[0])


@pytest.mark.orchestration
def test_fit_torus_rejects_invalid_windows() -> None:
    """窗口半宽、中心与采样数不合法时拒绝拟合。"""
    reference, spectrum = _synthetic_inputs()

    with pytest.raises(ValueError, match="半宽"):
        fit_torus(reference, spectrum, options=_torus_options(half_years=0.0))
    with pytest.raises(ValueError, match="中心"):
        fit_torus(reference, spectrum, options=_torus_options(centers=()))
    with pytest.raises(ValueError, match="采样"):
        fit_torus(reference, spectrum, options=_torus_options(centers=(40.0,)))


@pytest.mark.orchestration
def test_fit_torus_in_parallel_matches_the_serial_fit() -> None:
    """两个窗口并行拟合与逐个拟合给出相同的结果。"""
    reference, spectrum = _synthetic_inputs()

    serial = fit_torus(reference, spectrum, options=_torus_options())
    parallel = fit_torus(reference, spectrum, options=_torus_options(), workers=2)

    for left, right in zip(serial.windows, parallel.windows, strict=True):
        assert right.in_plane_lines == left.in_plane_lines
        assert right.vertical_lines == left.vertical_lines
        assert right.in_plane.w_d == left.in_plane.w_d
        assert right.in_plane.cos_coef == pytest.approx(left.in_plane.cos_coef)
        assert right.vertical.cos_coef == pytest.approx(left.vertical.cos_coef)
        assert right.rms_km == pytest.approx(left.rms_km)


# ---------------------------------------------------------------------------
# 产物与命令行
# ---------------------------------------------------------------------------


@pytest.mark.aux
def test_products_round_trip_with_manifest(torus: TorusRepresentation, tmp_path: Path) -> None:
    """产物写盘后按 manifest 读回，求值结果一致，manifest 记录窗口、选项与校验和。"""
    manifest_path = write_products(tmp_path, torus, options=_torus_options())
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    loaded = load_products(manifest_path)

    t = np.array([-3.0, 0.5, 3.5, 8.0]) * _TU_PER_YEAR
    values, derivative = evaluate_torus(torus, t, 0.2)
    loaded_values, loaded_derivative = evaluate_torus(loaded, t, 0.2)

    assert manifest["schema"] == "e2m2e.ephem_dro_torus/1"
    assert [entry["name"] for entry in manifest["files"]] == ["torus.npz"]
    assert manifest["options"]["centers"] == list(_CENTERS)
    assert manifest["options"]["half_years"] == _HALF_YEARS
    assert manifest["options"]["qpfit"]["m_max"] == 3
    assert manifest["windows"][0]["in_plane_options"]["parity_f"] == 0
    assert manifest["windows"][0]["in_plane_options"]["we_mask"] == [True, False, True, False]
    assert manifest["windows"][0]["in_plane_options"]["wcol"] == [1.0, 1.0, 1.0 / _W_D, 1.0 / _W_D]
    assert manifest["windows"][0]["vertical_options"]["parity_f"] == 1
    assert manifest["windows"][0]["vertical_options"]["main_line"] is False
    assert manifest["windows"][0]["vertical_options"]["fit_internal"] is False
    assert manifest["windows"][0]["vertical_options"]["n_max"] == 6
    assert manifest["coverage"]["year_start"] == pytest.approx(-_HALF_YEARS)
    assert manifest["coverage"]["year_end"] == pytest.approx(_CENTERS[1] + _HALF_YEARS)
    assert [entry["in_plane_lines"] for entry in manifest["windows"]] == [
        window.in_plane_lines for window in torus.windows
    ]
    assert [entry["rms_km"] for entry in manifest["windows"]] == [
        window.rms_km for window in torus.windows
    ]
    assert manifest["residual_notes"]
    assert loaded.centers == torus.centers
    assert loaded.windows[1].in_plane.we == pytest.approx(torus.windows[1].in_plane.we)
    assert loaded.windows[0].in_plane.resid is None
    assert loaded_values == pytest.approx(values, abs=1e-15)
    assert loaded_derivative == pytest.approx(derivative, abs=1e-15)


@pytest.mark.aux
def test_load_products_detects_a_modified_file(torus: TorusRepresentation, tmp_path: Path) -> None:
    """产物文件被改动后校验和与 manifest 不符，拒绝读回。"""
    manifest_path = write_products(tmp_path, torus, options=_torus_options())
    product = tmp_path / "torus.npz"
    product.write_bytes(product.read_bytes() + b"\0")

    with pytest.raises(ValueError, match="校验和"):
        load_products(manifest_path)


@pytest.mark.aux
def test_load_products_rejects_another_schema(torus: TorusRepresentation, tmp_path: Path) -> None:
    """manifest 的 schema 不是本版本时拒绝读回。"""
    manifest_path = write_products(tmp_path, torus, options=_torus_options())
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["schema"] = "e2m2e.ephem_dro_torus/0"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(ValueError, match="schema"):
        load_products(manifest_path)


@pytest.mark.interface
def test_cli_fits_from_an_artifact_directory(tmp_path: Path) -> None:
    """命令行从含参考轨道与频谱的目录拟合，写出可读回的产物。"""
    reference, spectrum = _synthetic_inputs()
    source = tmp_path / "input"
    source.mkdir()
    np.savez(
        source / "reference_orbit.npz",
        sample_et=reference.sample_et,
        moon_relative_position=reference.moon_relative_position,
        moon_relative_velocity=reference.moon_relative_velocity,
    )
    (source / "spectrum.json").write_text(json.dumps({"omega_d": spectrum.omega_d}), "utf-8")
    output = tmp_path / "output"

    code = main(
        [
            "--input",
            str(source),
            "--output",
            str(output),
            "--centers",
            "0",
            "6",
            "--half-years",
            "4",
            "--m-max",
            "3",
            "--k-max",
            "2",
            "--klp-max",
            "1",
            "--n-max",
            "8",
            "--n-max-v",
            "6",
            "--phase-deg",
            "2",
            "--pois-deg",
            "1",
            "--quiet",
        ]
    )

    assert code == 0
    loaded = load_products(output / "manifest.json")
    manifest = json.loads((output / "manifest.json").read_text(encoding="utf-8"))
    assert loaded.centers == _CENTERS
    assert loaded.half_years == _HALF_YEARS
    assert [entry["name"] for entry in manifest["inputs"]] == [
        "reference_orbit.npz",
        "spectrum.json",
    ]
    assert manifest["options"]["qpfit"]["m_max"] == 3
    assert manifest["command"]
