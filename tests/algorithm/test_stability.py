"""稳定性与分岔的内部谱运算测试（#846）。

合成单值矩阵由解析辛分块构造：面内 4×4 块是 (x, vx) 的 2×2 辛子块与
(y, vy) 单位块的直和，法向块是 (z, vz) 的 2×2 辛块。断言按定义给出
（nu = lambda + 1/lambda、辛块迹等式、穿越判据与精化容差），不引用论文数值。
离圆复四元组用稠密 6×6 合成矩阵（正交特征基）覆盖，走通用配对路径。
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from e2m2e.algorithm.stability import (
    CriticalEvent,
    FamilyMember,
    PairKind,
    SpectrumError,
    StabilityType,
    locate_family_critical_points,
    summarize_spectrum,
)
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.theory

_PLANAR_COMPONENTS = (0, 1, 3, 4)
_NORMAL_COMPONENTS = (2, 5)


def _embed(planar: np.ndarray, normal: np.ndarray) -> np.ndarray:
    """把面内 4×4 与法向 2×2 辛块按 CR3BP 分量布局嵌入 6×6。"""
    matrix = np.eye(6)
    matrix[np.ix_(_PLANAR_COMPONENTS, _PLANAR_COMPONENTS)] = planar
    matrix[np.ix_(_NORMAL_COMPONENTS, _NORMAL_COMPONENTS)] = normal
    return matrix


def _planar_block(actuator: np.ndarray) -> np.ndarray:
    """(x, vx) 的 2×2 辛子块加热 (y, vy) 单位块，构成面内 4×4 辛块。"""
    block = np.eye(4)
    block[np.ix_((0, 2), (0, 2))] = actuator
    return block


def _rotation(angle: float) -> np.ndarray:
    return np.array(
        [[math.cos(angle), -math.sin(angle)], [math.sin(angle), math.cos(angle)]],
        dtype=float,
    )


def _symplectic_pair(nu: float) -> np.ndarray:
    """2×2 辛矩阵，乘子对的稳定性指数为实数 ``nu``。"""
    if abs(nu) <= 2.0:
        return _rotation(math.acos(nu / 2.0))
    scale = math.acosh(abs(nu) / 2.0)
    matrix = np.diag([math.exp(scale), math.exp(-scale)])
    return matrix if nu > 0.0 else -matrix


def _block_monodromy(nu_in: float, nu_out: float) -> np.ndarray:
    return _embed(_planar_block(_symplectic_pair(nu_in)), _symplectic_pair(nu_out))


_RAW_BASIS = np.arange(36, dtype=float).reshape(6, 6) + np.eye(6)
_ORTHOGONAL_BASIS, _ = np.linalg.qr(_RAW_BASIS)


def _generic_monodromy(blocks: list[np.ndarray]) -> np.ndarray:
    """以正交特征基构造实 6×6：分块为 1×1 实根或 2×2 共轭对。"""
    diagonal = np.zeros((6, 6))
    offset = 0
    for block in blocks:
        size = block.shape[0]
        diagonal[offset : offset + size, offset : offset + size] = block
        offset += size
    assert offset == 6
    return _ORTHOGONAL_BASIS @ diagonal @ _ORTHOGONAL_BASIS.T


def _real_block(value: float) -> np.ndarray:
    return np.array([[value]], dtype=float)


def _complex_block(scale: float, angle: float) -> np.ndarray:
    """特征值为 scale·e^{±i·angle} 的实 2×2 块。"""
    return scale * _rotation(angle)


def _pair(summary, kind: PairKind):
    return next(item for item in summary.pairs if item.kind is kind)


class TestSpectrumSummary:
    """单轨谱摘要：分块、稳定性与到临界距离。"""

    def test_block_spectrum_matches_symplectic_trace(self) -> None:
        """面内 nu 与辛块迹等式一致，法向 nu 等于 z-vz 块迹。"""
        angle_in = 2.0
        angle_out = 1.2
        monodromy = _block_monodromy(2.0 * math.cos(angle_in), 2.0 * math.cos(angle_out))
        summary = summarize_spectrum(monodromy)

        block = monodromy[np.ix_(_PLANAR_COMPONENTS, _PLANAR_COMPONENTS)]
        trace = float(np.trace(block))
        middle = 0.5 * (trace * trace - float(np.trace(block @ block)))
        roots = np.roots([1.0, -trace, middle - 2.0])
        in_plane_nu = min(roots, key=lambda value: abs(value - 2.0 * math.cos(angle_in)))

        assert summary.blocks_decoupled
        assert _pair(summary, PairKind.IN_PLANE).nu == pytest.approx(in_plane_nu, abs=1e-12)
        assert _pair(summary, PairKind.OUT_OF_PLANE).nu == pytest.approx(
            2.0 * math.cos(angle_out), abs=1e-12
        )
        assert _pair(summary, PairKind.TRIVIAL).nu == pytest.approx(2.0, abs=1e-9)

    def test_block_spectrum_marks_three_pairs_and_moduli(self) -> None:
        """三对齐全，单位模对的模为 1，特征值按对组织。"""
        monodromy = _block_monodromy(2.0 * math.cos(2.0), 2.0 * math.cos(1.2))
        summary = summarize_spectrum(monodromy)

        assert len(summary.pairs) == 3
        assert summary.eigenvalues.shape == (6,)
        for item in summary.pairs:
            first, second = item.eigenvalues
            expected = 0.5 * ((first + 1.0 / first) + (second + 1.0 / second))
            assert item.nu == pytest.approx(expected, abs=1e-9)
            assert item.modulus == pytest.approx(1.0, abs=1e-9)
        assert summary.stability is StabilityType.STABLE

    def test_stable_member_distance_is_nearest_merger(self) -> None:
        """稳定成员的距离取非平凡对到最近合并点的 nu 距离。"""
        monodromy = _block_monodromy(2.0 * math.cos(2.0), 2.0 * math.cos(1.2))
        summary = summarize_spectrum(monodromy)

        in_plane = _pair(summary, PairKind.IN_PLANE).nu
        out_of_plane = _pair(summary, PairKind.OUT_OF_PLANE).nu
        expected = min(abs(in_plane - 2.0), abs(in_plane + 2.0))
        expected = min(expected, abs(out_of_plane - 2.0), abs(out_of_plane + 2.0))
        assert summary.distance_to_critical == pytest.approx(expected, abs=1e-12)
        assert summary.critical_event is CriticalEvent.PERIOD_DOUBLING
        assert _pair(summary, PairKind.TRIVIAL).distance_to_critical == math.inf

    def test_hyperbolic_pair_is_unstable(self) -> None:
        """实互倒数对离圆超过容差即判不稳定，距离取到 +1 合并的 nu 距离。"""
        monodromy = _block_monodromy(2.0 * math.cos(2.0), 2.5)
        summary = summarize_spectrum(monodromy)

        assert summary.stability is StabilityType.UNSTABLE
        normal = _pair(summary, PairKind.OUT_OF_PLANE)
        assert normal.nu == pytest.approx(2.5, abs=1e-12)
        assert normal.critical_event is CriticalEvent.SADDLE_NODE
        assert normal.distance_to_critical == pytest.approx(0.5, abs=1e-12)
        assert summary.distance_to_critical == pytest.approx(0.5, abs=1e-12)

    def test_marginal_member_at_merger(self) -> None:
        """非平凡对落在 ±1 合并容差内判临界，距离为零。"""
        monodromy = _block_monodromy(2.0, 2.0 * math.cos(1.2))
        summary = summarize_spectrum(monodromy)

        assert summary.stability is StabilityType.MARGINAL
        assert summary.distance_to_critical == pytest.approx(0.0, abs=1e-12)
        assert summary.critical_event is CriticalEvent.SADDLE_NODE

    def test_generic_spectrum_uses_flow_projection_for_trivial_pair(self) -> None:
        """分块不成立时按特征向量投影判别平凡对，并保留离圆复对的虚部。"""
        blocks = [
            _real_block(1.0 + 1e-6),
            _real_block(1.0 - 1e-6),
            _real_block(2.0),
            _real_block(0.5),
            _complex_block(1.0, math.pi / 2.0),
        ]
        monodromy = _generic_monodromy(blocks)
        summary = summarize_spectrum(
            monodromy,
            flow_direction=_ORTHOGONAL_BASIS[:, 0],
            family_tangent=_ORTHOGONAL_BASIS[:, 1],
        )

        assert not summary.blocks_decoupled
        assert len(summary.pairs) == 3
        trivial = [item for item in summary.pairs if item.is_trivial]
        assert len(trivial) == 1
        assert trivial[0].nu == pytest.approx(2.0, abs=1e-9)
        assert all(item.kind is None for item in summary.pairs)
        assert summary.stability is StabilityType.UNSTABLE
        assert summary.critical_event is CriticalEvent.SADDLE_NODE
        assert summary.distance_to_critical == pytest.approx(0.5, abs=1e-9)

    def test_generic_spectrum_falls_back_to_near_one_pair(self) -> None:
        """未给投影方向时，两个成员都贴近 +1 的对按结构判为平凡对。"""
        blocks = [
            _real_block(1.0 + 1e-6),
            _real_block(1.0 - 1e-6),
            _real_block(2.0),
            _real_block(0.5),
            _complex_block(1.0, math.pi / 2.0),
        ]
        summary = summarize_spectrum(_generic_monodromy(blocks))

        trivial = [item for item in summary.pairs if item.is_trivial]
        assert len(trivial) == 1
        assert all(abs(value - 1.0) <= 1e-4 for value in trivial[0].eigenvalues)

    def test_non_reciprocal_spectrum_is_rejected(self) -> None:
        """特征值不组成倒数对时确定性报错，不返回部分结果。"""
        monodromy = _generic_monodromy(
            [_real_block(value) for value in (1.0, 1.0, 2.0, 3.0, 4.0, 5.0)]
        )
        with pytest.raises(SpectrumError, match="倒数对"):
            summarize_spectrum(monodromy)

    def test_wrong_shape_is_rejected(self) -> None:
        with pytest.raises(SpectrumError, match="6×6"):
            summarize_spectrum(np.eye(4))


def _family(parameters, nu_of):
    return [
        FamilyMember(
            parameter=parameter,
            monodromy=_block_monodromy(nu_of(parameter), 0.5),
            payload=parameter,
        )
        for parameter in parameters
    ]


def _sampler(nu_of):
    def sample(parameter: float) -> FamilyMember:
        return FamilyMember(
            parameter=parameter,
            monodromy=_block_monodromy(nu_of(parameter), 0.5),
            payload=parameter,
        )

    return sample


_TORUS_ANGLE = 1.0


def _torus_member(parameter: float) -> FamilyMember:
    """环面穿越合成族：parameter 大于零时复对离开单位圆。"""
    rho = math.exp(max(parameter, 0.0))
    blocks = [
        _real_block(1.0 + 1e-6),
        _real_block(1.0 - 1e-6),
        _complex_block(rho, _TORUS_ANGLE),
        _complex_block(1.0 / rho, _TORUS_ANGLE),
    ]
    return FamilyMember(
        parameter=parameter,
        monodromy=_generic_monodromy(blocks),
        flow_direction=_ORTHOGONAL_BASIS[:, 0],
        family_tangent=_ORTHOGONAL_BASIS[:, 1],
        payload=parameter,
    )


class TestFamilyCriticalScan:
    """沿族临界点定位：三类穿越、跳支、失败与端点认领。"""

    def test_detects_saddle_node_crossing(self) -> None:
        """nu 由小于 +2 变到大于 +2 时报 +1 合并并精化到零判据。"""
        parameters = [-0.2, -0.1, 0.05, 0.1, 0.2]

        def nu_of(value: float) -> float:
            return 2.0 + value

        scan = locate_family_critical_points(_family(parameters, nu_of), sample_at=_sampler(nu_of))

        assert scan.status is ConvergenceState.CONVERGED
        assert len(scan.points) == 1
        point = scan.points[0]
        assert point.kind is CriticalEvent.SADDLE_NODE
        assert (point.low_index, point.high_index) == (1, 2)
        assert abs(point.parameter) <= 1e-5
        assert point.refined
        assert point.residual <= 1e-6
        assert point.member.payload == pytest.approx(point.parameter)

    def test_detects_period_doubling_crossing(self) -> None:
        """nu 由小于 -2 变到大于 -2 时报 -1 合并。"""
        parameters = [-0.2, -0.1, 0.05, 0.1, 0.2]

        def nu_of(value: float) -> float:
            return -2.0 + value

        scan = locate_family_critical_points(_family(parameters, nu_of), sample_at=_sampler(nu_of))

        assert [point.kind for point in scan.points] == [CriticalEvent.PERIOD_DOUBLING]
        assert abs(scan.points[0].parameter) <= 1e-5

    def test_detects_torus_crossing(self) -> None:
        """复对离开单位圆时报环面穿越，精化到虚部归零的族参数。"""
        parameters = [-0.2, -0.1, 0.05, 0.1]
        members = [_torus_member(value) for value in parameters]
        scan = locate_family_critical_points(members, sample_at=_torus_member)

        torus = [point for point in scan.points if point.kind is CriticalEvent.TORUS]
        assert len(torus) == 1
        assert abs(torus[0].parameter) <= 1e-5
        assert torus[0].refined

    def test_torus_narrow_bracket_still_samples_off_circle(self) -> None:
        """环面窄区间首个分点在圆内时继续采样，不把穿越记成精化失败。"""
        parameters = [-1e-4, 1e-4]
        members = [_torus_member(value) for value in parameters]
        scan = locate_family_critical_points(members, sample_at=_torus_member, parameter_tol=1e-3)

        torus = [point for point in scan.points if point.kind is CriticalEvent.TORUS]
        assert scan.failures == ()
        assert len(torus) == 1
        assert torus[0].parameter > 0.0
        assert torus[0].refined

    def test_branch_jump_is_reported_without_event(self) -> None:
        """乘子位移超过量级缩放阈值的区间记跳支，不报穿越。"""
        parameters = [0.0, 1.0, 2.0]
        values = {0.0: 1.0, 1.0: 1.05, 2.0: 3.0}

        def nu_of(value: float) -> float:
            return values[value]

        scan = locate_family_critical_points(_family(parameters, nu_of), sample_at=_sampler(nu_of))

        assert scan.points == ()
        assert len(scan.branch_jumps) == 1
        jump = scan.branch_jumps[0]
        assert (jump.parameter_lo, jump.parameter_hi) == (1.0, 2.0)
        assert jump.max_displacement == pytest.approx(1.95, abs=1e-9)

    def test_member_failure_is_reported(self) -> None:
        """成员谱分析失败记入 failures，扫描继续并跳过相邻区间。"""

        def nu_of(value: float) -> float:
            return 1.0 + 0.5 * value

        valid = _family([-0.2, 0.2], nu_of)
        broken = FamilyMember(
            parameter=0.0,
            monodromy=_generic_monodromy(
                [_real_block(value) for value in (1.0, 1.0, 2.0, 3.0, 4.0, 5.0)]
            ),
        )
        scan = locate_family_critical_points(
            [valid[0], broken, valid[1]], sample_at=_sampler(nu_of)
        )

        assert scan.points == ()
        assert len(scan.failures) == 1
        assert scan.failures[0].parameter == 0.0
        assert scan.status is ConvergenceState.INFEASIBLE
        assert scan.cause is FailureCause.NO_INTERSECTION

    def test_domain_endpoint_member_is_claimed_once(self) -> None:
        """域端点成员恰好落在合并点时被认领一次，不被区间重复报出。"""
        parameters = [0.0, 1.0, 2.0]
        values = {0.0: 2.0, 1.0: 1.9, 2.0: 1.8}

        def nu_of(value: float) -> float:
            return values[value]

        scan = locate_family_critical_points(_family(parameters, nu_of), sample_at=_sampler(nu_of))

        assert len(scan.points) == 1
        point = scan.points[0]
        assert point.parameter == 0.0
        assert point.kind is CriticalEvent.SADDLE_NODE
        assert point.residual == 0.0

    def test_narrow_bracket_still_refines(self) -> None:
        """区间宽已小于 parameter_tol 时仍取一次采样，不误记为精化失败。"""
        parameters = [-1e-8, 1e-8]

        def nu_of(value: float) -> float:
            return 2.0 + 1e6 * value

        scan = locate_family_critical_points(_family(parameters, nu_of), sample_at=_sampler(nu_of))

        assert scan.failures == ()
        assert len(scan.points) == 1
        assert abs(scan.points[0].parameter) <= 1e-8
        assert scan.points[0].refined

    def test_zero_iteration_budget_still_samples(self) -> None:
        """迭代预算为零时至少尝试一次中点采样，穿越不因未尝试而丢弃。"""
        parameters = [-0.1, 0.1]

        def nu_of(value: float) -> float:
            return 2.0 + value

        scan = locate_family_critical_points(
            _family(parameters, nu_of), sample_at=_sampler(nu_of), max_refine_iter=0
        )

        assert scan.failures == ()
        assert len(scan.points) == 1
        assert scan.points[0].parameter == pytest.approx(0.0, abs=1e-12)

    def test_scan_without_events_reports_interval_and_reason(self) -> None:
        """无穿越时返回 INFEASIBLE/NO_INTERSECTION 与可读消息。"""
        parameters = [0.0, 1.0, 2.0]

        def nu_of(value: float) -> float:
            return 0.5 + 0.1 * value

        scan = locate_family_critical_points(_family(parameters, nu_of), sample_at=_sampler(nu_of))

        assert scan.points == ()
        assert scan.branch_jumps == ()
        assert scan.failures == ()
        assert scan.status is ConvergenceState.INFEASIBLE
        assert scan.cause is FailureCause.NO_INTERSECTION
        assert "0 个候选穿越" in scan.message

    def test_invalid_member_order_is_rejected(self) -> None:
        """族参数须严格递增，乱序输入确定性报错。"""

        def nu_of(value: float) -> float:
            return 1.0

        members = _family([0.0, 1.0, 0.5], nu_of)
        with pytest.raises(ValueError, match="严格递增"):
            locate_family_critical_points(members, sample_at=_sampler(nu_of))
