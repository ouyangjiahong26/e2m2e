"""受迫格点分类的回归（#995，#1003）。

格点分类现在在共享模型包 ``scripts.research.dro_model.lattice``，与 #991 的 NAFF 同属
这个包。测试用解析构造的拟周期信号核对格点归属与 omegaD 修正，不依赖 DE430 内核。
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.dro_model.lattice import lattice  # noqa: E402
from scripts.research.dro_model.naff import naff  # noqa: E402
from scripts.research.ephem_dro_reference import OMEGA_E  # noqa: E402

#: 对称网格：±400 TU、步长 0.2 TU，与 ±60 年窗口的输出步长相同。
_T = np.arange(-2000, 2001) * 0.2


def _signal(t: np.ndarray, terms: list[tuple[float, complex]]) -> np.ndarray:
    """若干复指数之和的信号。"""
    y = np.zeros(t.shape, dtype=complex)
    for omega, coefficient in terms:
        y = y + coefficient * np.exp(1j * omega * t)
    return y


# ---------------------------------------------------------------------------
# 格点识别
# ---------------------------------------------------------------------------


@pytest.mark.theory
def test_lattice_identifies_known_lines() -> None:
    """已知格点谱线全部识别，m 与 k 的归属和阶数正确。"""
    omega_d = 3.588
    combos = [
        (0, (0, 0, 0, 0)),
        (-1, (0, 0, 0, 0)),
        (1, (1, 0, 0, 0)),
        (-2, (0, 1, -1, 0)),
        (3, (0, 0, 0, 1)),
    ]
    omega = np.array([m * omega_d + np.array(k) @ OMEGA_E for m, k in combos])
    amplitude = np.array([1.0, 0.8, 0.5, 0.2, 0.1])

    result = lattice(omega, amplitude, omega_d, OMEGA_E)

    assert result.omega_d == pytest.approx(omega_d, abs=1e-12)
    assert result.is_lattice.all()
    assert result.error.max() < 1e-12
    assert list(result.m) == [m for m, _ in combos]
    assert [tuple(int(x) for x in row) for row in result.k] == [k for _, k in combos]
    assert list(result.order) == [abs(m) + sum(abs(x) for x in k) for m, k in combos]
    assert result.tol == 2e-5


@pytest.mark.theory
def test_lattice_refines_omega_d_from_strong_low_order_lines() -> None:
    """给定的 omega_D 略偏离时，按 |m| <= 4 的强线加权最小二乘修正。"""
    omega_d = 3.588
    guess = omega_d + 3e-5
    m = np.array([-4, -3, -2, -1, 1, 2, 3, 4])
    omega = m * omega_d
    amplitude = np.array([0.2, 0.4, 0.8, 1.0, 1.0, 0.8, 0.4, 0.2])

    refined = lattice(omega, amplitude, guess, OMEGA_E)
    assert refined.omega_d == pytest.approx(omega_d, abs=1e-12)
    assert refined.is_lattice.all()

    kept = lattice(omega, amplitude, guess, OMEGA_E, refine_omega_d=False)
    assert kept.omega_d == guess
    assert not kept.is_lattice[np.abs(m) == 1].any()


@pytest.mark.theory
def test_lattice_tolerance_decides_the_classification() -> None:
    """误差小于 tol 的线算格点谱线，大于 tol 的不算。"""
    omega_d = 3.588
    omega = np.array(
        [omega_d - 1.1 * 2e-5, omega_d - 0.9 * 2e-5, omega_d + 0.9 * 2e-5, omega_d + 1.1 * 2e-5]
    )
    amplitude = np.ones(4)

    result = lattice(omega, amplitude, omega_d, OMEGA_E, refine_omega_d=False)

    assert list(result.is_lattice) == [False, True, True, False]
    assert list(result.m) == [1, 1, 1, 1]


@pytest.mark.theory
def test_lattice_respects_the_order_bounds() -> None:
    """|m| <= maxM、|k|_1 <= maxK 之外的线不识别为格点谱线。"""
    omega_d = 3.588
    omega = np.array([8.0 * omega_d, 9.0 * omega_d, 5.0 * OMEGA_E[1], 6.0 * OMEGA_E[1]])
    amplitude = np.ones(4)

    result = lattice(omega, amplitude, omega_d, OMEGA_E, refine_omega_d=False)

    assert list(result.is_lattice) == [True, False, True, False]


@pytest.mark.theory
def test_lattice_handles_an_empty_line_set() -> None:
    """没有线时返回空结果，不报错。"""
    result = lattice(np.zeros(0), np.zeros(0), 3.588, OMEGA_E)

    assert result.omega_d == 3.588
    assert result.is_lattice.size == 0
    assert result.m.size == 0
    assert result.k.shape == (0, 4)


@pytest.mark.theory
def test_lattice_rejects_mismatched_amplitude() -> None:
    """频率与振幅长度不一致时报错。"""
    with pytest.raises(ValueError, match="长度"):
        lattice(np.array([3.588, 1.0]), np.array([1.0]), 3.588, OMEGA_E)


@pytest.mark.theory
def test_lattice_identifies_the_lines_of_a_naff_decomposition() -> None:
    """NAFF 分解出的格点谱线全部识别，omega_D 由基频谱线的相反频率修正得到。"""
    omega_d = 3.588
    combos = [
        (-1, (0, 0, 0, 0)),
        (-2, (1, 0, 0, 0)),
        (1, (0, 0, 1, -1)),
        (0, (0, 1, 0, 0)),
        (3, (0, 0, 0, 1)),
    ]
    terms = [
        (m * omega_d + np.array(k) @ OMEGA_E, 1.0 / (index + 1) + 0.07j * (index + 1))
        for index, (m, k) in enumerate(combos)
    ]
    lines = naff(_T, _signal(_T, terms), len(terms))

    result = lattice(lines.omega, lines.amplitude, -lines.omega[0], OMEGA_E, tol=2e-5)

    assert result.omega_d == pytest.approx(omega_d, abs=1e-7)
    assert result.is_lattice.all()
    lattice_omega = np.array([m * omega_d + np.array(k) @ OMEGA_E for m, k in combos])
    pick = np.argmin(np.abs(lines.omega[:, None] - lattice_omega[None, :]), axis=1)
    assert list(result.m) == [combos[index][0] for index in pick]
    assert [tuple(int(x) for x in row) for row in result.k] == [combos[index][1] for index in pick]
