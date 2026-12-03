"""频闪单值矩阵与 Floquet 模态漂移脚本的低阶回归（#955）。

用 CR3BP 与合成矩阵验证组合公式、特征值重构、子空间 principal angle、
模态系数分解和单位换算。SPICE 全模型算例只在研究脚本里运行，不进入
默认测试成本。
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.stroboscopic_floquet import (  # noqa: E402
    align_eigenvectors,
    candidate_group_positions,
    canonicalize_eigenvectors,
    conjugate_groups,
    eigen_order,
    group_subspace,
    match_eigenvalue_groups,
    modal_coefficients,
    principal_angles,
    radial_probe_synodic,
    stroboscopic_matrices,
    synodic_drift,
)


def _dro() -> tuple[CR3BPDynamics, np.ndarray, float]:
    """返回地月 CR3BP 2:1 DRO 的动力学、初态与周期。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, None)
    assert orbit.period is not None
    return dynamics, np.asarray(orbit.states[0], dtype=float), float(orbit.period)


@pytest.mark.orchestration
def test_stroboscopic_composition_matches_direct_segment_stm() -> None:
    """边界 STM 组合的频闪矩阵与逐段直接传播的 STM 一致。"""
    dynamics, state0, period = _dro()
    times = np.array([0.0, period / 3.0, 2.0 * period / 3.0, period])
    result = dynamics.propagate(state0, (0.0, period), t_eval=times, with_stm=True)
    states = np.asarray(result["states"], dtype=float)
    phi = np.asarray(result["stm"], dtype=float)
    matrices = stroboscopic_matrices(phi)

    for index in range(len(times) - 1):
        direct = dynamics.propagate(
            states[index],
            (float(times[index]), float(times[index + 1])),
            t_eval=[float(times[index + 1])],
            with_stm=True,
        )
        expected = np.asarray(direct["stm"], dtype=float)[-1]
        np.testing.assert_allclose(matrices[index], expected, rtol=1e-8, atol=1e-10)


@pytest.mark.orchestration
def test_cr3bp_stm_matches_centered_difference() -> None:
    """CR3BP 变分方程 STM 与整周期中心差分雅可比一致。"""
    dynamics, state0, period = _dro()
    result = dynamics.propagate(state0, (0.0, period), t_eval=[period], with_stm=True)
    stm = np.asarray(result["stm"], dtype=float)[-1]

    def flow(state: np.ndarray) -> np.ndarray:
        propagated = dynamics.propagate(state, (0.0, period), t_eval=[period])
        return np.asarray(propagated["states"], dtype=float)[-1]

    step = 1e-6
    numerical = np.empty((6, 6))
    for column in range(6):
        delta = np.zeros(6)
        delta[column] = step
        numerical[:, column] = (flow(state0 + delta) - flow(state0 - delta)) / (2.0 * step)

    relative = np.linalg.norm(numerical - stm) / np.linalg.norm(stm)
    assert relative < 1e-5


@pytest.mark.orchestration
def test_eigenvalue_matching_keeps_candidate_conjugates_together() -> None:
    """谱拓扑变化时，候选共轭对不被拆到不同组，实根可组成二维实对。"""
    reference = np.array([1j, -1j, 2.0 + 3.0j, 2.0 - 3.0j, 0.5, 0.2])
    groups = conjugate_groups(reference)
    candidate = np.array([2.1 + 3.1j, 2.1 - 3.1j, -5.0, -0.2, 0.45, 0.25])
    order, distances, candidate_groups = match_eigenvalue_groups(reference, groups, candidate)

    assert sorted(len(group) for group in candidate_groups) == [1, 1, 2, 2]
    assert any(set(group) == {0, 1} for group in candidate_groups)
    for group in candidate_groups:
        if len(group) == 2:
            pair = candidate[list(group)]
            if abs(pair[0].imag) > 1e-12 or abs(pair[1].imag) > 1e-12:
                assert abs(pair[0] - np.conj(pair[1])) < 1e-12
    assert np.all(distances >= 0.0)
    assert sorted(order) == list(range(reference.size))


@pytest.mark.orchestration
def test_eigenvalue_reconstruction_and_modal_propagation() -> None:
    """特征分解重构单值矩阵，模态系数按乘子幂次预测线性传播。"""
    rotation = 0.7
    eigenvalues = np.array([np.exp(1j * rotation), np.exp(-1j * rotation), 1.2, 0.8, -0.4, 0.6])
    vectors = np.linalg.qr(
        np.array(
            [
                [1.0, 0.2, 0.1, 0.0, 0.3, -0.2],
                [0.1, 1.0, 0.2, 0.1, 0.0, 0.4],
                [0.2, 0.1, 1.0, 0.3, 0.1, 0.0],
                [0.0, 0.3, 0.1, 1.0, 0.2, 0.1],
                [0.3, 0.0, 0.2, 0.1, 1.0, 0.2],
                [-0.2, 0.4, 0.0, 0.1, 0.2, 1.0],
            ],
            dtype=complex,
        )
    )[0]
    monodromy = vectors @ np.diag(eigenvalues) @ np.linalg.inv(vectors)

    state = np.array([1.0, -0.5, 0.2, 0.1, -0.3, 0.4])
    coefficients = modal_coefficients(vectors, state)
    np.testing.assert_allclose(vectors @ coefficients, state, rtol=1e-12, atol=1e-12)

    direct = np.linalg.matrix_power(monodromy, 3) @ state
    predicted = vectors @ (eigenvalues**3 * coefficients)
    np.testing.assert_allclose(predicted, direct, rtol=1e-10, atol=1e-10)


@pytest.mark.orchestration
def test_principal_angles_for_known_subspaces() -> None:
    """已知二维子空间的 principal angle 与构造角一致。"""
    first = np.eye(6)[:, :2]
    angle = 0.4
    second = np.column_stack(
        [
            math.cos(angle) * np.eye(6)[:, 0] + math.sin(angle) * np.eye(6)[:, 2],
            np.eye(6)[:, 1],
        ]
    )
    np.testing.assert_allclose(principal_angles(first, second), [0.0, angle], atol=1e-12)

    orthogonal = np.eye(6)[:, 2:4]
    np.testing.assert_allclose(
        principal_angles(first, orthogonal), [np.pi / 2.0, np.pi / 2.0], atol=1e-12
    )


@pytest.mark.orchestration
def test_group_subspace_recovers_complex_and_real_invariant_subspaces() -> None:
    """共轭复对的实不变子空间与实根对子空间由特征向量正确张成。"""
    angle = 0.6
    monodromy = np.eye(6)
    monodromy[:2, :2] = np.array(
        [[math.cos(angle), -math.sin(angle)], [math.sin(angle), math.cos(angle)]]
    )
    monodromy[2, 2] = 1.5
    monodromy[3, 3] = 0.4
    monodromy[4, 4] = 2.0
    monodromy[5, 5] = 0.25
    values, vectors = np.linalg.eig(monodromy)
    ordered = eigen_order(values)
    values = values[ordered]
    vectors = vectors[:, ordered]
    groups = conjugate_groups(values)

    complex_group = next(
        group for group in groups if len(group) == 2 and abs(values[group[0]].imag) > 0.0
    )
    subspace = group_subspace(values, vectors, complex_group)
    np.testing.assert_allclose(principal_angles(subspace, np.eye(6)[:, :2]), [0.0, 0.0], atol=1e-10)

    real_pair = tuple(int(np.argmin(np.abs(values - target))) for target in (1.5, 0.4))
    real_subspace = group_subspace(values, vectors, real_pair)
    expected = np.column_stack([np.eye(6)[:, 2], np.eye(6)[:, 3]])
    np.testing.assert_allclose(principal_angles(real_subspace, expected), [0.0, 0.0], atol=1e-10)


@pytest.mark.orchestration
def test_phase_alignment_and_canonicalization() -> None:
    """相位对齐消去复向量整体相位，实向量只做符号对齐。"""
    reference = np.array([1.0 + 1.0j, 0.5 - 0.2j, 0.0, 0.0, 0.0, 0.0]).reshape(6, 1)
    candidate = reference * np.exp(0.7j)
    aligned = align_eigenvectors(reference, candidate)
    np.testing.assert_allclose(aligned, reference, rtol=1e-12, atol=1e-12)

    canonical = canonicalize_eigenvectors(candidate)
    pivot = int(np.argmax(np.abs(canonical[:, 0])))
    assert abs(canonical[pivot, 0].imag) < 1e-12
    assert canonical[pivot, 0].real > 0.0

    real_reference = np.eye(6)[:, :1]
    flipped = -real_reference
    np.testing.assert_allclose(align_eigenvectors(real_reference, flipped), real_reference)


@pytest.mark.orchestration
def test_radial_probe_and_synodic_drift_units() -> None:
    """径向探针为单位长度方向，会合系状态差按 km 与 m/s 换算。"""
    target = np.array([1.0, 2.0, 3.0, 0.0, 0.0, 0.0])
    moon = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    probe = radial_probe_synodic(np.eye(6), target, moon, 1.0)
    np.testing.assert_allclose(probe[:3], target[:3] / np.linalg.norm(target[:3]))
    np.testing.assert_allclose(probe[3:], np.zeros(3))

    position, velocity, position_km, velocity_m_s = synodic_drift(
        np.zeros(6), np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0]), 1000.0, 1000.0
    )
    np.testing.assert_allclose(position, [1000.0, 0.0, 0.0])
    assert position_km == pytest.approx(1000.0)
    np.testing.assert_allclose(velocity, np.zeros(3))
    assert velocity_m_s == pytest.approx(0.0)

    _, velocity, _, velocity_m_s = synodic_drift(
        np.zeros(6), np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0]), 1000.0, 1000.0
    )
    np.testing.assert_allclose(velocity, [1000.0, 0.0, 0.0])
    assert velocity_m_s == pytest.approx(1000.0)


@pytest.mark.orchestration
def test_candidate_group_positions_map_raw_indices_to_reordered_columns() -> None:
    """候选分组按原始下标给出时，先映射到重排后的列位置。"""
    raw_values = np.array([4.0, 1.0, 6.0, 2.0, 5.0, 3.0])
    raw_vectors = np.eye(6)
    candidate_order = np.array([1, 3, 5, 0, 4, 2])

    positions = candidate_group_positions(candidate_order, (3, 1))
    assert positions == (1, 0)

    candidate_values = raw_values[candidate_order]
    candidate_vectors = raw_vectors[:, candidate_order]
    subspace = group_subspace(candidate_values, candidate_vectors, positions)
    expected = raw_vectors[:, [3, 1]]
    np.testing.assert_allclose(principal_angles(subspace, expected), [0.0, 0.0], atol=1e-12)

    with pytest.raises(ValueError, match="排列"):
        candidate_group_positions(np.array([0, 0, 2, 3, 4, 5]), (0,))
