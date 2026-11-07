"""拟 DRO 远距离有界编队设计测试（#869）。

验收按定义级量走：每星到承载环面的长时距离、星对距离包络对解析界的
比值、线性解经 Encke 重传播前后的末端残差。环面族取标准 DRO 种子邻域
的小振幅成员（ADR 0063 的收敛包络内），转移与修正都在同一 CR3BP 上，
不引入外部软件输出作 oracle。
"""

from __future__ import annotations

import math
from dataclasses import replace

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BP_Dynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.proximity import (
    FormationError,
    TorusReference,
    design_bounded_formation,
    relative_distance_tier,
)
from e2m2e.algorithm.torus import (
    construct_invariant_torus,
    continue_invariant_torus,
    evaluate_torus_curve,
)
from e2m2e.exceptions import PropagationFailure
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.orchestration


class _FailingPropagation:
    """传播必抛 PropagationFailure 的动力学替身，只用于异常翻译用例。"""

    class system:
        mu = 0.012150585

    def propagate(self, *args, **kwargs):
        raise PropagationFailure("测试用的传播失败")


#: 环面构造的起始振幅（DU），ADR 0063 实测收敛包络内。
_SEED_AMPLITUDE = 1e-4

#: 标准 DRO 种子（与 tests/algorithm/conftest.py 的 DRO_X0 同值）。
_DRO_X0 = 0.79188556619742


@pytest.fixture(scope="module")
def torus_family_raw() -> tuple:
    """标准 DRO 种子与四成员环面族，模块级只读缓存。"""
    dynamics = CR3BP_Dynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, _DRO_X0, None)
    seed = construct_invariant_torus(orbit, _SEED_AMPLITUDE, n_points=17, dynamics=dynamics)
    family = continue_invariant_torus(seed, orbit, max_members=4, dynamics=dynamics)
    return orbit, dynamics, family


@pytest.fixture
def torus_family(torus_family_raw) -> tuple:
    """函数级返回轨道副本，族与动力学只读共享。"""
    orbit, dynamics, family = torus_family_raw
    return orbit.copy(), dynamics, family


class TestDistanceTier:
    """d/L 分档的边界。"""

    @pytest.mark.parametrize(
        ("ratio", "tier"),
        [
            (0.0, "near"),
            (9.9e-4, "near"),
            (1.0e-3, "mid"),
            (9.9e-3, "mid"),
            (1.0e-2, "far"),
            (0.5, "far"),
        ],
    )
    def test_boundaries(self, ratio: float, tier: str) -> None:
        assert relative_distance_tier(ratio) == tier


class TestTorusReference:
    """环面成员的时间查询适配。"""

    def test_section_state_at_epoch(self, torus_family) -> None:
        """历元状态就是给定相位处的截面采样。"""
        orbit, dynamics, family = torus_family
        member = family.members[1]
        reference = TorusReference(member, orbit, dynamics=dynamics, phase=0.3)
        expected = evaluate_torus_curve(member.curve_states, np.array([0.3]))[0]
        np.testing.assert_allclose(reference.state_at(float(orbit.times[0])), expected, atol=1e-12)

    def test_state_at_matches_sampled_trajectory(self, torus_family) -> None:
        """逐点查询与一次采样同值。"""
        orbit, dynamics, family = torus_family
        reference = TorusReference(family.members[1], orbit, dynamics=dynamics, phase=0.3)
        t0 = float(orbit.times[0])
        period = float(orbit.period)
        times = t0 + np.array([0.21, 0.53, 1.37]) * period
        sampled = reference.trajectory(times)
        for t, state in zip(times, sampled, strict=True):
            np.testing.assert_allclose(reference.state_at(float(t)), state, atol=1e-10)

    def test_strobe_returns_to_curve(self, torus_family) -> None:
        """一个频闪周期后的状态落在旋转后的截面采样上。"""
        orbit, dynamics, family = torus_family
        member = family.members[1]
        phase = 0.3
        reference = TorusReference(member, orbit, dynamics=dynamics, phase=phase)
        t0 = float(orbit.times[0])
        for k in (1, 2):
            state = reference.state_at(t0 + k * float(member.strobe_period))
            expected = evaluate_torus_curve(
                member.curve_states, np.array([phase + k * float(member.rotation_number)])
            )[0]
            assert np.linalg.norm(state - expected) <= 1e-7


class TestFormationDesign:
    """多星有界编队设计的端到端行为。"""

    @pytest.fixture(scope="class")
    def design(self, torus_family_raw):
        orbit, dynamics, family = torus_family_raw
        span = float(family.members[-1].amplitude) - float(family.members[0].amplitude)
        return design_bounded_formation(
            family,
            orbit,
            n_satellites=3,
            target_distance=0.8 * span,
            dynamics=dynamics,
            horizon=4.0,
            samples=100,
        )

    def test_converged(self, design) -> None:
        assert design.status.value == "converged"
        assert design.cause.value == "none"
        assert len(design.satellites) == 3
        assert len(design.pairs) == 3

    def test_default_transfer_time(self, design, torus_family) -> None:
        orbit, _, _ = torus_family
        assert design.transfer_time == pytest.approx(0.1 * float(orbit.period))

    def test_satellites_stay_on_their_tori(self, design) -> None:
        # 长时窗口跨过一个频闪周期，频闪落点必须回到承载环面。
        assert design.horizon > design.satellites[0].torus.strobe_period
        for satellite in design.satellites:
            assert 0.0 < satellite.torus_distance <= 1e-6
            assert satellite.tube_radius > 0.0

    def test_insertion_impulses(self, design) -> None:
        for satellite in design.satellites:
            assert len(satellite.maneuvers) == 2
            assert satellite.insertion_dv > 0.0
            assert np.isfinite(satellite.insertion_dv)

    def test_correction_reaches_target(self, design) -> None:
        for satellite in design.satellites:
            assert satellite.correction_residual <= 1e-9
            assert satellite.correction_residual <= satellite.linear_residual + 1e-12
        # 线性残差高于容差的星必须被压到修正前的 1% 以下。
        corrected = [
            satellite for satellite in design.satellites if satellite.linear_residual > 1e-9
        ]
        assert corrected
        for satellite in corrected:
            assert satellite.correction_residual <= 0.01 * satellite.linear_residual

    def test_pairwise_envelope_matches_target_tier(self, design) -> None:
        """实测星对距离落在目标距离对应的档位，解析界只作报告口径。"""
        expected = relative_distance_tier(design.target_distance / design.scale_length)
        for pair in design.pairs:
            assert pair.min_distance < pair.max_distance
            assert pair.tier == expected
            assert 0.0 < pair.ratio_to_bound <= 1.0 + 1e-9

    def test_correction_budget_magnitude(self, design) -> None:
        """预算固定在实测量级内，窗口、STM 分块或末脉冲口径写错会打破它。"""
        assert 1e-6 <= design.correction_budget <= 1e-2

    def test_short_horizon_reports_unmeasured_torus_distance(self, torus_family) -> None:
        """窗口短于一个频闪周期时，到环面距离为 NaN 而不是零。"""
        orbit, dynamics, family = torus_family
        span = float(family.members[-1].amplitude) - float(family.members[0].amplitude)
        short = 0.5 * float(family.members[0].strobe_period)
        result = design_bounded_formation(
            family,
            orbit,
            n_satellites=2,
            target_distance=0.5 * span,
            dynamics=dynamics,
            horizon=short,
            samples=10,
        )
        assert result.status.value == "converged"
        assert all(math.isnan(satellite.torus_distance) for satellite in result.satellites)


class TestFormationVariants:
    """多脉冲口径与失败语义。"""

    @pytest.fixture(scope="class")
    def multi_design(self, torus_family_raw):
        orbit, dynamics, family = torus_family_raw
        span = float(family.members[-1].amplitude) - float(family.members[0].amplitude)
        t0 = float(orbit.times[0])
        period = float(orbit.period)
        node_times = t0 + np.array([0.0, 0.05, 0.1]) * period
        return design_bounded_formation(
            family,
            orbit,
            n_satellites=2,
            target_distance=0.5 * span,
            dynamics=dynamics,
            node_times=node_times,
            horizon=4.0,
            samples=40,
        )

    def test_multi_segment_transfer(self, multi_design) -> None:
        design = multi_design
        assert design.status.value == "converged"
        assert np.isfinite(design.correction_budget)
        assert design.correction_budget >= 0.0
        for satellite in design.satellites:
            assert len(satellite.maneuvers) == 3
            assert satellite.correction_residual <= 1e-9

    def test_multi_segment_maneuvers_reproduce_nodes(self, multi_design, torus_family) -> None:
        """按返回的脉冲逐节点复飞，末节点状态命中目标环面点。"""
        orbit, dynamics, _ = torus_family
        t0 = float(orbit.times[0])
        for satellite in multi_design.satellites:
            reference = TorusReference(
                satellite.torus, orbit, dynamics=dynamics, phase=satellite.phase
            )
            target = reference.state_at(t0 + multi_design.transfer_time)
            state = np.asarray(orbit.states[0], dtype=float).copy()
            state[3:] = state[3:] + satellite.maneuvers[0].dv
            previous = t0
            for maneuver in satellite.maneuvers[1:]:
                state = np.asarray(
                    dynamics.propagate(state, (previous, maneuver.t), t_eval=[maneuver.t])[
                        "states"
                    ][-1],
                    dtype=float,
                )
                state[3:] = state[3:] + maneuver.dv
                previous = maneuver.t
            np.testing.assert_allclose(state[:3], target[:3], atol=1e-6)
            np.testing.assert_allclose(state[3:], target[3:], atol=1e-6)

    def test_unreachable_target_is_infeasible(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        span = float(family.members[-1].amplitude) - float(family.members[0].amplitude)
        result = design_bounded_formation(
            family,
            orbit,
            n_satellites=2,
            target_distance=10.0 * span,
            dynamics=dynamics,
            horizon=1.0,
            samples=20,
        )
        assert result.status.value == "infeasible"
        assert result.achieved_span == pytest.approx(span)
        assert len(result.satellites) == 0

    def test_invalid_horizon_is_invalid_input(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        span = float(family.members[-1].amplitude) - float(family.members[0].amplitude)
        result = design_bounded_formation(
            family,
            orbit,
            n_satellites=2,
            target_distance=0.5 * span,
            dynamics=dynamics,
            horizon=-1.0,
            samples=20,
        )
        assert result.cause.value == "invalid_input"

    def test_horizon_shorter_than_transfer_is_invalid(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        span = float(family.members[-1].amplitude) - float(family.members[0].amplitude)
        result = design_bounded_formation(
            family,
            orbit,
            n_satellites=2,
            target_distance=0.5 * span,
            dynamics=dynamics,
            horizon=0.1,
            samples=20,
        )
        assert result.cause.value == "invalid_input"

    def test_invalid_samples_is_invalid_input(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        span = float(family.members[-1].amplitude) - float(family.members[0].amplitude)
        result = design_bounded_formation(
            family,
            orbit,
            n_satellites=2,
            target_distance=0.5 * span,
            dynamics=dynamics,
            horizon=1.0,
            samples=1,
        )
        assert result.cause.value == "invalid_input"

    def test_phase_count_mismatch_is_invalid(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        span = float(family.members[-1].amplitude) - float(family.members[0].amplitude)
        result = design_bounded_formation(
            family,
            orbit,
            n_satellites=3,
            target_distance=0.5 * span,
            dynamics=dynamics,
            phases=[0.0, 1.0],
            horizon=1.0,
            samples=20,
        )
        assert result.cause.value == "invalid_input"
        assert len(result.satellites) == 0

    def test_iteration_budget_exhausted_is_max_iterations(self, torus_family) -> None:
        """迭代上限为零时，线性残差高于容差的星报迭代耗尽而不是静默通过。"""
        orbit, dynamics, family = torus_family
        span = float(family.members[-1].amplitude) - float(family.members[0].amplitude)
        result = design_bounded_formation(
            family,
            orbit,
            n_satellites=3,
            target_distance=0.8 * span,
            dynamics=dynamics,
            horizon=1.0,
            samples=20,
            max_iterations=0,
        )
        assert result.status.value == "max_iterations"
        assert result.cause.value == "max_iterations_reached"
        # 失败语义已由前两行守住，这里验证已算结果按前缀保留且不足全部。
        indices = [satellite.index for satellite in result.satellites]
        assert indices == list(range(len(indices)))
        assert len(indices) < 3

    def test_too_few_satellites_is_invalid(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        result = design_bounded_formation(
            family,
            orbit,
            n_satellites=1,
            target_distance=1e-4,
            dynamics=dynamics,
            horizon=1.0,
            samples=20,
        )
        assert result.cause.value == "invalid_input"

    def test_nonpositive_target_distance_is_invalid(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        for distance in (0.0, -1e-4, float("nan")):
            result = design_bounded_formation(
                family,
                orbit,
                n_satellites=2,
                target_distance=distance,
                dynamics=dynamics,
                horizon=1.0,
                samples=20,
            )
            assert result.cause.value == "invalid_input"

    def test_node_times_must_start_at_epoch(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        t0 = float(orbit.times[0])
        period = float(orbit.period)
        result = design_bounded_formation(
            family,
            orbit,
            n_satellites=2,
            target_distance=1e-4,
            dynamics=dynamics,
            node_times=t0 + np.array([0.1, 0.2]) * period,
            horizon=1.0,
            samples=20,
        )
        assert result.cause.value == "invalid_input"

    def test_transfer_time_must_match_node_times(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        t0 = float(orbit.times[0])
        period = float(orbit.period)
        result = design_bounded_formation(
            family,
            orbit,
            n_satellites=2,
            target_distance=1e-4,
            dynamics=dynamics,
            transfer_time=0.2 * period,
            node_times=t0 + np.array([0.0, 0.1]) * period,
            horizon=1.0,
            samples=20,
        )
        assert result.cause.value == "invalid_input"

    def test_mismatched_torus_period_is_invalid(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        member = replace(family.members[0], strobe_period=float(orbit.period) * 1.1)
        result = design_bounded_formation(
            [member],
            orbit,
            n_satellites=2,
            target_distance=1e-4,
            dynamics=dynamics,
            horizon=1.0,
            samples=20,
        )
        assert result.cause.value == "invalid_input"

    def test_empty_family_is_infeasible(self, torus_family) -> None:
        orbit, dynamics, _ = torus_family
        result = design_bounded_formation(
            [],
            orbit,
            n_satellites=2,
            target_distance=1e-4,
            dynamics=dynamics,
        )
        assert result.status.value == "infeasible"

    def test_propagation_failure_is_structured(self, torus_family) -> None:
        orbit, _, family = torus_family
        result = design_bounded_formation(
            family,
            orbit,
            n_satellites=2,
            target_distance=1e-4,
            dynamics=_FailingPropagation(),
            horizon=1.0,
            samples=20,
        )
        assert result.status.value == "failed"
        assert result.cause.value == "integration_failed"
        assert "传播失败" in result.message

    def test_invalid_family_type_raises(self, torus_family) -> None:
        orbit, dynamics, _ = torus_family
        with pytest.raises(FormationError):
            design_bounded_formation(
                42,
                orbit,
                n_satellites=2,
                target_distance=1e-4,
                dynamics=dynamics,
            )

    def test_tier_rejects_negative_ratio(self) -> None:
        with pytest.raises(FormationError):
            relative_distance_tier(-1e-3)

    def test_reference_rejects_unconverged_torus(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        broken = replace(
            family.members[0],
            status=ConvergenceState.FAILED,
            cause=FailureCause.INTEGRATION_FAILED,
        )
        with pytest.raises(FormationError):
            TorusReference(broken, orbit, dynamics=dynamics)

    def test_reference_rejects_period_mismatch(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        broken = replace(family.members[0], strobe_period=float(orbit.period) * 1.1)
        with pytest.raises(FormationError):
            TorusReference(broken, orbit, dynamics=dynamics)

    def test_trajectory_rejects_empty_grid(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        reference = TorusReference(family.members[0], orbit, dynamics=dynamics)
        with pytest.raises(FormationError):
            reference.trajectory([])

    def test_trajectory_rejects_nonfinite_grid(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        reference = TorusReference(family.members[0], orbit, dynamics=dynamics)
        with pytest.raises(FormationError):
            reference.trajectory([reference.epoch, np.nan])

    def test_trajectory_rejects_early_start(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        reference = TorusReference(family.members[0], orbit, dynamics=dynamics)
        with pytest.raises(FormationError):
            reference.trajectory([reference.epoch - 1.0, reference.epoch + 0.1])

    def test_trajectory_rejects_non_increasing_grid(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        reference = TorusReference(family.members[0], orbit, dynamics=dynamics)
        with pytest.raises(FormationError):
            reference.trajectory([reference.epoch + 0.1, reference.epoch + 0.1])

    def test_reference_rejects_early_query(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        reference = TorusReference(family.members[0], orbit, dynamics=dynamics)
        with pytest.raises(FormationError):
            reference.state_at(reference.epoch - 1.0)

    def test_too_few_members_is_infeasible(self, torus_family) -> None:
        orbit, dynamics, family = torus_family
        span = float(family.members[-1].amplitude) - float(family.members[0].amplitude)
        result = design_bounded_formation(
            family,
            orbit,
            n_satellites=len(family.members) + 1,
            target_distance=0.5 * span,
            dynamics=dynamics,
            horizon=1.0,
            samples=20,
        )
        assert result.status.value == "infeasible"
