"""乘子合并定位：分类器单元测试与 L2 南 Halo 族扫描路径。"""

from __future__ import annotations

import math
from dataclasses import replace

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.walk import CR3BPOrbitError, earth_moon_system
from e2m2e.algorithm.family.resonant_branch import (
    BRANCH_NULL_GAP_TOLERANCE,
    CRITICAL_MULTIPLIER_TOLERANCE,
    TRIVIAL_PROJECTION_TOLERANCE,
    MultiplierMerge,
    MultiplierPair,
    _is_startable,
    _prepare_halo_seed,
    _resonance_from_merge,
    _tight_halo,
    _tracked_pair,
    _transverse_direction,
    classify_multiplier_pairs,
    locate_halo_multiplier_merges,
    monodromy,
)
from e2m2e.data.types.orbit import Orbit, OrbitFamily
from e2m2e.status import ConvergenceState, FailureCause


def _synthetic_monodromy() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """构造谱已知的实 6×6 矩阵：一平凡对、一实倒数非平凡对、一单位圆复数对。"""
    flow = np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    tangent = np.array([0.0, 1.0, 0.0, 0.0, 0.0, 0.0])
    transverse = 0.5 * flow + np.sqrt(0.75) * np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
    reciprocal = 0.5 * flow + np.sqrt(0.75) * np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
    rotation = np.array([0.0, 0.0, 0.0, 0.0, 1.0, 0.0]) + 1j * np.array(
        [0.0, 0.0, 0.0, 0.0, 0.0, 1.0]
    )
    eigenvalues = np.array([1.0 + 1e-6, 1.0 - 1e-6, 2.0, 0.5, 1j, -1j])
    eigenvectors = np.column_stack(
        [flow, tangent, transverse, reciprocal, rotation, np.conj(rotation)]
    )
    matrix = eigenvectors @ np.diag(eigenvalues) @ np.linalg.inv(eigenvectors)
    return np.real(matrix), flow, tangent


def _synthetic_merge(
    *,
    refined: bool,
    gap: float = 1e-4,
    projection: float = 0.1,
    null_gap: float = 1e-9,
    resolved: bool = True,
) -> MultiplierMerge:
    """构造一个 +1 合并事件，只暴露起链判定关心的几个量。"""
    return MultiplierMerge(
        kind="+1",
        parameter=1.082868,
        member_index=138,
        state=np.zeros(6),
        period=2.382171,
        multiplier=1.0 + gap,
        multiplier_gap=gap,
        nu=2.0,
        eigenvector=np.array([0.0, 1.0, 0.0, 0.0, 0.0, 0.0]),
        transverse_resolved=resolved,
        null_gap=null_gap,
        flow_projection=projection,
        tangent_projection=projection,
        bracket=(1.082349, 1.082935),
        refined=refined,
    )


@pytest.mark.theory
def test_startable_requires_refined_gap_and_projection() -> None:
    """起链判定同时要求方向可分、精化达标与乘子偏差在拒绝阈值内。"""
    assert _is_startable(_synthetic_merge(refined=True))
    assert not _is_startable(_synthetic_merge(refined=False))
    assert not _is_startable(
        _synthetic_merge(refined=True, gap=2.0 * CRITICAL_MULTIPLIER_TOLERANCE)
    )
    assert not _is_startable(
        _synthetic_merge(refined=True, projection=TRIVIAL_PROJECTION_TOLERANCE)
    )


@pytest.mark.theory
def test_startable_requires_two_dimensional_null_space() -> None:
    """lambda=1 只有一维零空间时不可起链：特征向量与流方向合并的合并不构成分岔。"""
    assert not _is_startable(
        _synthetic_merge(refined=True, null_gap=2.0 * BRANCH_NULL_GAP_TOLERANCE)
    )
    assert not _is_startable(_synthetic_merge(refined=True, null_gap=1e-9, resolved=False))


def _synthetic_pair(nu: float, *, is_trivial: bool) -> MultiplierPair:
    """构造一个只带 nu 与平凡性标记的乘子对，用于精化选对规则。"""
    vector = np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0], dtype=complex)
    return MultiplierPair(
        eigenvalues=(1.0 + 0.0j, 1.0 + 0.0j),
        nu=nu,
        eigenvectors=(vector, vector),
        is_trivial=is_trivial,
        flow_projection=0.0,
        tangent_projection=0.0,
    )


@pytest.mark.theory
def test_tracked_pair_never_returns_the_trivial_pair() -> None:
    """精化选对限定非平凡候选，预测值偏向平凡对时也不跳过去。

    平凡对的 nu 恒在 2 附近，临界成员处非平凡对也从 2 的一侧逼近。若候选
    集含平凡对，预测值恰好落在两者之间时会选中它，指示量随之贴近零，精化
    就被误判为达标。这里让预测值明显偏向平凡对，选对仍必须停在该非平凡对。
    """
    trivial = _synthetic_pair(2.0, is_trivial=True)
    critical = _synthetic_pair(2.00002, is_trivial=False)

    assert _tracked_pair((trivial, critical), 2.00002) is critical
    assert _tracked_pair((trivial, critical), 1.99998) is critical


def _spectral_matrix(eigenvalues: tuple[float, ...], eigenvectors: list[np.ndarray]) -> np.ndarray:
    """按给定的特征值与特征向量组装实矩阵。"""
    basis = np.column_stack(eigenvectors)
    return np.real(basis @ np.diag(np.asarray(eigenvalues)) @ np.linalg.inv(basis))


@pytest.mark.theory
def test_transverse_direction_resolves_pitchfork_null_space() -> None:
    """lambda=1 零空间二维时解出横截特征向量并报出零空间比值。

    流方向本身是 lambda = 1 的特征向量，横截方向也取 lambda = 1，``M - I`` 的两个
    零奇异值同时为零，SVD 给出的零空间基完全任意，可能落在流方向上或两者
    的混合上。解析结果必须与基无关，投影掉流方向后只剩 vz。
    """
    flow = np.array([0.0, 1.0, 0.0, 0.0, 0.0, 0.0])
    transverse_direction = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    mixed_a = 0.6 * flow + 0.8 * transverse_direction
    mixed_b = 0.8 * flow - 0.6 * transverse_direction
    matrix = _spectral_matrix(
        (1.0, 1.0, 1.0 - 1e-4, 1.0 + 1e-4, 2.0, 0.5),
        [
            mixed_a,
            mixed_b,
            np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0]),
            np.array([0.0, 0.0, 0.0, 0.0, 1.0, 0.0]),
            np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0]),
        ],
    )

    transverse = _transverse_direction(matrix, flow)

    assert transverse.vector is not None
    assert transverse.null_gap < BRANCH_NULL_GAP_TOLERANCE
    assert abs(float(np.dot(transverse.vector, flow))) < 1e-9
    np.testing.assert_allclose(transverse.vector, transverse_direction, atol=1e-7)


@pytest.mark.theory
def test_transverse_direction_rejects_flow_coalescence() -> None:
    """lambda=1 只有一个特征向量（流方向）时零空间不足二维，判为无分岔方向。

    生成矩阵在 lambda=1 处是一条长度 4 的约当链，几何重数为 1：非平凡乘子对的
    两个特征向量都与流方向合并，碰撞不产生新方向，对应实族上面内 1:1
    退化的情形。
    """
    matrix = np.array(
        [
            [1.0, 1.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 2.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, 0.5],
        ]
    )
    flow = np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0])

    transverse = _transverse_direction(matrix, flow)

    assert transverse.vector is None
    assert transverse.null_gap > BRANCH_NULL_GAP_TOLERANCE


@pytest.mark.orchestration
def test_null_gap_reaches_zero_at_planar_limit(dynamics: CR3BPDynamics) -> None:
    """平面极限处 lambda = 1 的零空间真到二维，判据在真实族上可达。

    小振幅 Halo 成员由平面 Lyapunov 族在面外乘子过 +1 处分岔而来，第二维
    是面外方向，落在对称子空间里，不是 XZ 对称破缺方向，因此
    ``transverse_resolved`` 仍为假。这条用于标定阈值：真实的二维零空间读到
    1e-7 以下，而 +1 合并没有独立方向时停在 5e-2 量级。
    """
    seed = _prepare_halo_seed(dynamics, None)
    assert seed.period is not None
    state = np.asarray(seed.states[0], dtype=float)
    matrix = monodromy(dynamics, state, float(seed.period))
    flow = np.asarray(dynamics.equations_of_motion(0.0, state), dtype=float)

    transverse = _transverse_direction(matrix, flow)

    assert transverse.null_gap < BRANCH_NULL_GAP_TOLERANCE
    # 实测 6.6e-8，留一个数量级余量，避免换 BLAS 或平台时误报失败。
    assert transverse.null_gap < 1e-6
    assert transverse.vector is None


@pytest.mark.theory
def test_resonance_from_merge_maps_starting_point() -> None:
    """起链事件转共振点：单圈、零相位，状态与周期原样带入，复向量取实部。"""
    event = _synthetic_merge(refined=True)
    resonance = _resonance_from_merge(event)

    assert resonance.revolutions == 1
    assert resonance.phase_deg == pytest.approx(0.0)
    assert resonance.x0 == pytest.approx(event.parameter)
    assert resonance.period == pytest.approx(event.period)
    assert resonance.multiplier_gap == pytest.approx(event.multiplier_gap)
    np.testing.assert_allclose(resonance.state, event.state)

    complex_event = replace(event, eigenvector=np.array([1.0, 1.0j, 0.0, 0.0, 0.0, 0.0]))
    assert np.isrealobj(_resonance_from_merge(complex_event).eigenvector)


@pytest.mark.theory
def test_tight_halo_reports_failure(
    monkeypatch: pytest.MonkeyPatch, dynamics: CR3BPDynamics
) -> None:
    """收紧失败时返回原成员并标记 False，端点不会被记成已达到精化容差。"""
    orbit = Orbit(states=np.zeros((1, 6)), times=np.zeros(1), system=dynamics.system)
    orbit.period = 2.4

    def fail(*args: object, **kwargs: object) -> None:
        raise CR3BPOrbitError("固定 x0 修正未收敛")

    monkeypatch.setattr("e2m2e.algorithm.family.resonant_branch._correct_halo_x0", fail)
    tightened_orbit, tightened = _tight_halo(dynamics, orbit, None)

    assert tightened is False
    assert tightened_orbit is orbit


@pytest.mark.theory
def test_seed_with_non_l2_libration_point_is_rejected(dynamics: CR3BPDynamics) -> None:
    """调用方给 L1 族成员时显式拒绝，不静默按 L2 南族标注。"""
    seed = Orbit(states=np.zeros((1, 6)), times=np.zeros(1), system=dynamics.system)
    seed.period = 2.4
    seed.parameters = {"libration_point": 1}

    with pytest.raises(ValueError, match="平动点必须为 L2"):
        _prepare_halo_seed(dynamics, seed)


@pytest.mark.theory
def test_classifier_separates_trivial_pair_by_projection() -> None:
    matrix, flow, tangent = _synthetic_monodromy()
    pairs = classify_multiplier_pairs(matrix, flow, tangent)

    assert len(pairs) == 3
    trivial = [pair for pair in pairs if pair.is_trivial]
    assert len(trivial) == 1
    assert trivial[0].nu == pytest.approx(2.0, abs=1e-9)
    assert trivial[0].flow_projection > TRIVIAL_PROJECTION_TOLERANCE
    assert trivial[0].tangent_projection > TRIVIAL_PROJECTION_TOLERANCE

    nontrivial = [pair for pair in pairs if not pair.is_trivial]
    real_pair = next(pair for pair in nontrivial if abs(pair.nu - 2.5) < 1e-9)
    assert real_pair.flow_projection == pytest.approx(0.5, abs=1e-9)
    assert real_pair.tangent_projection < 1e-9
    assert any(abs(pair.nu) < 1e-9 for pair in nontrivial)


@pytest.fixture(scope="module")
def dynamics() -> CR3BPDynamics:
    return CR3BPDynamics(earth_moon_system())


@pytest.fixture(scope="module")
def scan(dynamics: CR3BPDynamics):
    return locate_halo_multiplier_merges(dynamics, max_members=142)


@pytest.mark.orchestration
def test_scan_records_minus_one_merge(scan) -> None:
    """行走到周期倍增点，记录乘子过 -1 的合并并精化到 nu 贴近 -2。

    -1 合并不判零空间：横截特征向量字段恒为未解析，零空间比值记无穷。
    """
    minus = [event for event in scan.events if event.kind == "-1"]
    assert minus
    for event in minus:
        assert event.nu == pytest.approx(-2.0, abs=1e-3)
        assert event.multiplier_gap < 1e-2
        assert event.bracket[0] <= event.bracket[1]
        assert event.transverse_resolved is False
        assert event.null_gap == math.inf
    assert any(event.refined for event in minus)


@pytest.mark.orchestration
def test_scan_reports_plus_one_merge_without_transverse_direction(scan) -> None:
    """+1 合并被如实记录，但 lambda=1 只有一维零空间，横截特征向量不存在，不起链。"""
    plus = [event for event in scan.events if event.kind == "+1"]
    assert plus
    for event in plus:
        assert event.nu == pytest.approx(2.0, abs=1e-2)
        assert event.multiplier_gap < 5e-2
        assert event.null_gap > BRANCH_NULL_GAP_TOLERANCE
        assert event.transverse_resolved is False
        assert max(event.flow_projection, event.tangent_projection) >= TRIVIAL_PROJECTION_TOLERANCE
    assert scan.resonance is None
    assert scan.status is ConvergenceState.INFEASIBLE
    assert scan.cause is FailureCause.NO_INTERSECTION
    assert "只有一维零空间" in scan.message
    assert "精化容差未达到" in scan.message
    assert "最小偏差" in scan.message


@pytest.mark.orchestration
def test_scan_without_crossing_reports_interval_and_gap(dynamics: CR3BPDynamics) -> None:
    """成员数不足时如实报告扫描区间与最小乘子偏差，不抛异常。"""
    scan = locate_halo_multiplier_merges(dynamics, max_members=2)
    assert scan.status is ConvergenceState.INFEASIBLE
    assert scan.cause is FailureCause.NO_INTERSECTION
    assert scan.events == ()
    assert scan.resonance is None
    assert scan.members_scanned >= 2
    assert "x0 区间" in scan.message
    assert "最小偏差" in scan.message


@pytest.mark.orchestration
def test_scan_reports_walk_without_pairs(
    monkeypatch: pytest.MonkeyPatch, dynamics: CR3BPDynamics
) -> None:
    """PAL 只返回种子成员时如实报告行走中断，不因零族切向抛异常。"""

    def seed_only(continuation, seed_orbit, **kwargs):
        return OrbitFamily([seed_orbit])

    monkeypatch.setattr(
        "e2m2e.algorithm.family.resonant_branch.halo_pseudo_arclength_continuation", seed_only
    )
    scan = locate_halo_multiplier_merges(dynamics, max_members=2)
    assert scan.status is ConvergenceState.INFEASIBLE
    assert scan.cause is FailureCause.NO_INTERSECTION
    assert scan.events == ()
    assert scan.resonance is None
    assert scan.members_scanned == 1
    assert scan.trace == ()
    assert "提前中断" in scan.message
