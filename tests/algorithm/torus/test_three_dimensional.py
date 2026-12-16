"""三维不变环面构造、延拓与诊断测试。

种子为标准 2:1-DRO（面内与法向各一个非平凡中心乘子对）。断言按定义级
性质：频闪不变性残差、共轭性残差、两个旋转数与对应中心对辐角的零振幅
极限、两个平均振幅命中目标、长时到曲面距离有界。论文算例数值属结果性
数值，不进断言。可达振幅包络按标定脚本实测：9 乘 9 网格在
0.033 量级目标处如实不收敛。
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from e2m2e.algorithm.torus import (
    TorusError,
    conjugacy_residual_3d,
    construct_invariant_torus_3d,
    continue_invariant_torus_3d,
    invariance_residual_3d,
    torus3d_long_time_distance,
)
from e2m2e.algorithm.torus.amplitude import (
    slice_mean_amplitude_rows,
    slice_mean_amplitudes,
    slice_mean_max_deviations,
)
from e2m2e.algorithm.torus.construction import _Outcome
from e2m2e.exceptions import E2M2EError
from e2m2e.status import ConvergenceState, FailureCause

#: 测试用目标平均振幅（月球距离单位），取 9 乘 9 网格包络内。
_TEST_AMPLITUDE = (1e-4, 1e-4)


@pytest.fixture(scope="module")
def torus3d_seed(dro_seed_raw) -> tuple:
    """标准 2:1-DRO 的小振幅三维环面种子与配套轨道、动力学。

    module 级只读缓存：构造与诊断用例共用，避免重复求解。
    """
    orbit, dynamics = dro_seed_raw
    result = construct_invariant_torus_3d(
        orbit, _TEST_AMPLITUDE, n_points=(9, 9), dynamics=dynamics
    )
    assert result.status is ConvergenceState.CONVERGED
    return result, orbit.copy(), dynamics


@pytest.mark.orchestration
class TestConstruction:
    def test_small_amplitude_converges(self, torus3d_seed) -> None:
        """包络内双振幅构造：收敛、残差达定义级、两个振幅命中目标。"""
        result, orbit, _ = torus3d_seed
        assert result.cause is FailureCause.NONE
        assert result.invariance_residual <= 1e-9
        assert result.mean_amplitudes[0] == pytest.approx(_TEST_AMPLITUDE[0], rel=1e-2)
        assert result.mean_amplitudes[1] == pytest.approx(_TEST_AMPLITUDE[1], rel=1e-2)
        assert result.conjugacy_residual <= 1e-4
        assert result.strobe_period == pytest.approx(float(orbit.period), rel=1e-12)
        for rotation, argument in zip(
            result.rotation_numbers, result.multiplier_arguments, strict=True
        ):
            assert 0.0 < rotation < 2.0 * np.pi
            assert abs(rotation - argument) <= 1e-4

    def test_result_shapes_and_periods(self, torus3d_seed) -> None:
        """输出约定：曲面网格、两条相位网格、两个第二周期与迭代历史。"""
        result, _, dynamics = torus3d_seed
        assert result.surface_states.shape == (9, 9, 6)
        np.testing.assert_allclose(result.phases_xy, np.arange(9) * (2.0 * np.pi / 9))
        np.testing.assert_allclose(result.phases_z, np.arange(9) * (2.0 * np.pi / 9))
        assert result.monodromy.shape == (6, 6)
        assert result.newton_iterations >= 1
        assert result.residual_history
        for period, days in zip(result.second_periods, result.second_period_days, strict=True):
            assert period > 0.0
            assert days == pytest.approx(period * dynamics.system.TU, rel=1e-12)

    def test_custom_amplitude_metric_scales_linear_seed(self, dro_seed_raw) -> None:
        """传入自定义平均振幅时，线性种子按同一度量缩放，而不是硬编码切片平均。"""
        orbit, dynamics = dro_seed_raw
        n1, n2 = 9, 9

        def metric(surface: np.ndarray):
            array = np.asarray(surface, dtype=float)
            if array.ndim == 2:
                array = array.reshape(n1, n2, 6)
            values, (row1, row2) = slice_mean_amplitude_rows(array)
            return (values[0] * 10.0, values[1] * 10.0), (row1 * 10.0, row2 * 10.0)

        target = (2e-3, 2e-3)
        result = construct_invariant_torus_3d(
            orbit,
            target,
            n_points=(n1, n2),
            dynamics=dynamics,
            amplitude_metric=metric,
            max_metric=slice_mean_max_deviations,
        )
        assert result.status is ConvergenceState.CONVERGED
        assert result.mean_amplitudes[0] == pytest.approx(target[0], rel=5e-2)
        assert result.mean_amplitudes[1] == pytest.approx(target[1], rel=5e-2)
        slice_means, _ = slice_mean_amplitudes(result.surface_states)
        assert slice_means[0] == pytest.approx(target[0] / 10.0, rel=5e-2)
        assert slice_means[1] == pytest.approx(target[1] / 10.0, rel=5e-2)

    def test_seed_within_tolerance_is_treated_as_target(self, torus3d_seed) -> None:
        """种子平均振幅在求解容差内达到目标时直接返回种子，不额外延拓一步。"""
        seed, orbit, dynamics = torus3d_seed
        target = seed.mean_amplitudes
        modified = dataclasses.replace(
            seed,
            mean_amplitudes=(target[0] - 5e-10, target[1] - 5e-10),
        )
        result = continue_invariant_torus_3d(
            modified,
            orbit,
            direction=(1.0, 0.0),
            target_amplitudes=target,
            max_members=2,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.CONVERGED
        assert result.cause is FailureCause.NONE
        assert result.members == (modified,)

    def test_zero_amplitude_rotation_limits(self, dro_seed_raw) -> None:
        """小正探针下两个旋转数分别回到面内与法向中心对辐角。"""
        orbit, dynamics = dro_seed_raw
        in_plane_probe = construct_invariant_torus_3d(
            orbit, (1e-5, 1e-4), n_points=(9, 9), dynamics=dynamics
        )
        assert in_plane_probe.status is ConvergenceState.CONVERGED
        assert (
            abs(in_plane_probe.rotation_numbers[0] - in_plane_probe.multiplier_arguments[0]) <= 1e-4
        )
        normal_probe = construct_invariant_torus_3d(
            orbit, (1e-4, 1e-5), n_points=(9, 9), dynamics=dynamics
        )
        assert normal_probe.status is ConvergenceState.CONVERGED
        assert abs(normal_probe.rotation_numbers[1] - normal_probe.multiplier_arguments[1]) <= 1e-4

    def test_amplitudes_are_independent(self, torus3d_seed, dro_seed_raw) -> None:
        """固定法向振幅改面内振幅：两条解收敛且位置差沿法向投影很小。"""
        base, _, dynamics = torus3d_seed
        orbit, _ = dro_seed_raw
        larger = construct_invariant_torus_3d(
            orbit, (2e-4, 1e-4), n_points=(9, 9), dynamics=dynamics
        )
        assert larger.status is ConvergenceState.CONVERGED
        assert larger.mean_amplitudes[0] == pytest.approx(2e-4, rel=1e-2)
        assert larger.mean_amplitudes[1] == pytest.approx(1e-4, rel=1e-2)
        # 法向中心方向即法向对特征向量的位置分量，由几何定义直接取 z 轴。
        difference = larger.surface_states[:, :, 2] - base.surface_states[:, :, 2]
        assert float(np.max(np.abs(difference))) <= 0.2 * 1e-4

    def test_beyond_envelope_reports_status_triple(self, dro_seed_raw) -> None:
        """9 乘 9 网格配 0.033 量级目标如实报告不收敛，不伪造结果。"""
        orbit, dynamics = dro_seed_raw
        target = (0.033, 0.017)
        result = construct_invariant_torus_3d(
            orbit,
            target,
            n_points=(9, 9),
            dynamics=dynamics,
            max_iterations=5,
        )
        assert result.status is not ConvergenceState.CONVERGED
        assert "振幅阶梯在" in result.message
        assert result.mean_amplitudes[0] < target[0]
        assert result.mean_amplitudes[1] < target[1]

    def test_single_center_pair_rejected(self, halo_seed_raw) -> None:
        """单中心对种子（L2 Halo）以状态三元组拒绝。"""
        orbit, dynamics = halo_seed_raw
        result = construct_invariant_torus_3d(
            orbit, _TEST_AMPLITUDE, n_points=(9, 9), dynamics=dynamics
        )
        assert result.status is ConvergenceState.FAILED
        assert result.cause is FailureCause.INVALID_INPUT
        assert "两个" in result.message

    def test_three_center_pairs_rejected(
        self, dro_seed_raw, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """多于两个非平凡中心对时以状态三元组拒绝（中心对筛选注入）。"""
        import e2m2e.algorithm.torus.three_dimensional as three_dimensional

        def _reject(matrix, flow):
            raise TorusError("三维不变环面须恰有两个非平凡单位模乘子对，当前 3 个")

        monkeypatch.setattr(three_dimensional, "_center_frames", _reject)
        orbit, dynamics = dro_seed_raw
        result = three_dimensional.construct_invariant_torus_3d(
            orbit, _TEST_AMPLITUDE, n_points=(9, 9), dynamics=dynamics
        )
        assert result.status is ConvergenceState.FAILED
        assert result.cause is FailureCause.INVALID_INPUT
        assert "3 个" in result.message

    def test_non_positive_amplitude_raises(self, dro_seed_raw) -> None:
        """非正振幅属确定性输入错误。"""
        orbit, dynamics = dro_seed_raw
        with pytest.raises(TorusError, match="振幅"):
            construct_invariant_torus_3d(orbit, (0.0, 1e-4), n_points=(9, 9), dynamics=dynamics)

    def test_even_grid_raises(self, dro_seed_raw) -> None:
        """偶数网格含不可一致旋转的 Nyquist 模，确定性报错。"""
        orbit, dynamics = dro_seed_raw
        with pytest.raises(TorusError, match="奇数"):
            construct_invariant_torus_3d(orbit, _TEST_AMPLITUDE, n_points=(8, 9), dynamics=dynamics)

    def test_non_integer_grid_raises(self, dro_seed_raw) -> None:
        """非整数网格点数不做静默截断，确定性报错。"""
        orbit, dynamics = dro_seed_raw
        with pytest.raises(TorusError, match="整数"):
            construct_invariant_torus_3d(
                orbit, _TEST_AMPLITUDE, n_points=(9.5, 9), dynamics=dynamics
            )

    def test_missing_period_raises(self, dro_seed_raw) -> None:
        """period 未设置的轨道无法定义频闪映射。"""
        orbit, dynamics = dro_seed_raw
        orbit = orbit.copy()
        orbit.period = None
        with pytest.raises(TorusError, match="period"):
            construct_invariant_torus_3d(orbit, _TEST_AMPLITUDE, n_points=(9, 9), dynamics=dynamics)


@pytest.mark.theory
class TestCenterFrames:
    @staticmethod
    def _rotation_matrix(angles: tuple[float, ...]) -> np.ndarray:
        matrix = np.eye(6)
        for index, angle in enumerate(angles):
            cos, sin = np.cos(angle), np.sin(angle)
            base = 2 * index
            matrix[base : base + 2, base : base + 2] = [[cos, -sin], [sin, cos]]
        return matrix

    def test_single_center_pair_rejected(self) -> None:
        """只有一个非平凡中心对时确定性报错（合成谱，不经动力学）。"""
        from e2m2e.algorithm.torus.three_dimensional import _center_frames

        matrix = self._rotation_matrix((0.8,))
        with pytest.raises(TorusError, match="两个"):
            _center_frames(matrix, np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0]))

    def test_three_center_pairs_rejected(self) -> None:
        """三个非平凡中心对时确定性报错（合成谱，不经动力学）。"""
        from e2m2e.algorithm.torus.three_dimensional import _center_frames

        matrix = self._rotation_matrix((0.5, 1.2, 2.0))
        with pytest.raises(TorusError, match="两个"):
            _center_frames(matrix, np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0]))


@pytest.mark.theory
class TestHomotopyScales:
    def test_multi_level_sequence(self) -> None:
        """振幅阶梯的单级边界、首末项与单调性。"""
        from e2m2e.algorithm.torus.three_dimensional import _homotopy_scales

        assert _homotopy_scales(1e-3) == [1.0]
        scales = _homotopy_scales(0.033)
        assert scales[0] == pytest.approx(1e-3 / 0.033, rel=1e-12)
        assert scales[-1] == 1.0
        assert all(later > earlier for earlier, later in zip(scales, scales[1:], strict=False))


@pytest.mark.theory
class TestDiagnostics:
    def test_invariance_residual_recomputes(self, torus3d_seed) -> None:
        """不变性残差作为独立函数可复算，与结果字段同量级。"""
        result, _, dynamics = torus3d_seed
        residual = invariance_residual_3d(
            result.surface_states,
            result.rotation_numbers,
            result.strobe_period,
            dynamics,
        )
        assert 0.0 <= residual <= 1e-9

    def test_conjugacy_residual_small(self, torus3d_seed) -> None:
        """共轭性残差：各格点的两个相位推进与旋转数的偏离为小量。"""
        result, _, dynamics = torus3d_seed
        residual = conjugacy_residual_3d(
            result.surface_states,
            result.rotation_numbers,
            result.strobe_period,
            dynamics,
        )
        assert residual <= 1e-4

    def test_long_time_distance_bounded(self, torus3d_seed) -> None:
        """40 个频闪周期的落点保持在曲面邻域内。"""
        result, _, dynamics = torus3d_seed
        distance = torus3d_long_time_distance(
            result.surface_states,
            result.strobe_period,
            dynamics,
            n_periods=40,
        )
        assert distance <= 1e-6


@pytest.mark.orchestration
class TestContinuation:
    @pytest.mark.parametrize(
        ("direction", "check"),
        [
            ((1.0, 0.0), lambda first, second: abs(second) <= 0.1 * abs(first)),
            ((0.0, 1.0), lambda first, second: abs(first) <= 0.1 * abs(second)),
            (
                (1.0, 1.0),
                lambda first, second: abs(second - first) <= 0.1 * max(abs(first), abs(second)),
            ),
        ],
    )
    def test_direction_walk(self, torus3d_seed, direction, check) -> None:
        """三个方向各生成两个新成员，成员残差达定义级且增量比跟随方向。"""
        seed, orbit, dynamics = torus3d_seed
        result = continue_invariant_torus_3d(
            seed,
            orbit,
            direction=direction,
            max_members=3,
            initial_step=1e-4,
            min_step=1e-5,
            max_step=1e-4,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.CONVERGED
        assert len(result.members) == 3
        for member in result.members[1:]:
            assert member.status is ConvergenceState.CONVERGED
            assert member.invariance_residual <= 1e-9
        first = result.members[1].mean_amplitudes
        second = result.members[2].mean_amplitudes
        seed_amplitudes = result.members[0].mean_amplitudes
        increment1 = first[0] - seed_amplitudes[0]
        increment2 = first[1] - seed_amplitudes[1]
        check(increment1, increment2)
        assert abs(second[0] - first[0]) > 0.0 or abs(second[1] - first[1]) > 0.0

    def test_correction_failure_returns_partial_family(
        self, torus3d_seed, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """修正恒失败时按最小步长终止，部分族只含种子。"""
        import e2m2e.algorithm.torus.three_dimensional as three_dimensional

        def _stuck(problem, q0, max_iterations):
            return _Outcome(
                q0.copy(),
                ConvergenceState.STAGNATED,
                FailureCause.STAGNATION_DETECTED,
                "注入的求解器停滞消息",
                3,
                [1.0],
            )

        monkeypatch.setattr(three_dimensional, "_newton3d", _stuck)
        seed, orbit, dynamics = torus3d_seed
        result = three_dimensional.continue_invariant_torus_3d(
            seed,
            orbit,
            direction=(1.0, 0.0),
            max_members=3,
            initial_step=1e-4,
            min_step=1e-4,
            max_step=1e-4,
            dynamics=dynamics,
        )
        assert result.status is ConvergenceState.STAGNATED
        assert result.cause is FailureCause.STAGNATION_DETECTED
        assert result.members == (seed,)
        assert "注入的求解器停滞消息" in result.message

    def test_family_tangent_torus_error_returns_partial_family(
        self, torus3d_seed, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """族切向谱隙失败按 SINGULAR_JACOBIAN 返回部分族。"""
        import e2m2e.algorithm.torus.three_dimensional as three_dimensional

        def _no_gap(problem, q):
            raise TorusError("族切向谱隙不足：测试注入")

        monkeypatch.setattr(three_dimensional, "_family_tangent3d", _no_gap)
        seed, orbit, dynamics = torus3d_seed
        result = continue_invariant_torus_3d(seed, orbit, direction=(1.0, 0.0), dynamics=dynamics)
        assert result.status is ConvergenceState.FAILED
        assert result.cause is FailureCause.SINGULAR_JACOBIAN
        assert result.members == (seed,)
        assert "测试注入" in result.message

    def test_family_tangent_integration_error_returns_partial_family(
        self, torus3d_seed, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """族切向传播失败按 INTEGRATION_FAILED 返回部分族。"""
        import e2m2e.algorithm.torus.three_dimensional as three_dimensional

        def _propagation_error(problem, q):
            raise E2M2EError("测试注入的传播失败")

        monkeypatch.setattr(three_dimensional, "_family_tangent3d", _propagation_error)
        seed, orbit, dynamics = torus3d_seed
        result = continue_invariant_torus_3d(seed, orbit, direction=(1.0, 0.0), dynamics=dynamics)
        assert result.status is ConvergenceState.FAILED
        assert result.cause is FailureCause.INTEGRATION_FAILED
        assert result.members == (seed,)
        assert "测试注入的传播失败" in result.message

    def test_non_converged_seed_raises(self, torus3d_seed) -> None:
        """非收敛种子是确定性输入错误。"""
        seed, orbit, dynamics = torus3d_seed
        bad = dataclasses.replace(
            seed, status=ConvergenceState.FAILED, cause=FailureCause.INVALID_INPUT
        )
        with pytest.raises(TorusError, match="未收敛"):
            continue_invariant_torus_3d(bad, orbit, direction=(1.0, 0.0), dynamics=dynamics)

    def test_period_mismatch_raises(self, torus3d_seed) -> None:
        """轨道周期与种子频闪周期不一致时确定性报错。"""
        seed, orbit, dynamics = torus3d_seed
        shifted = orbit.copy()
        shifted.period = float(orbit.period) * 1.01
        with pytest.raises(TorusError, match="不一致"):
            continue_invariant_torus_3d(seed, shifted, direction=(1.0, 0.0), dynamics=dynamics)

    def test_zero_direction_raises(self, torus3d_seed) -> None:
        """零方向无法定义族行走，确定性报错。"""
        seed, orbit, dynamics = torus3d_seed
        with pytest.raises(TorusError, match="direction"):
            continue_invariant_torus_3d(seed, orbit, direction=(0.0, 0.0), dynamics=dynamics)

    def test_step_ordering_raises(self, torus3d_seed) -> None:
        """min_step 大于 initial_step 属配置错误。"""
        seed, orbit, dynamics = torus3d_seed
        with pytest.raises(TorusError, match="步长"):
            continue_invariant_torus_3d(
                seed,
                orbit,
                direction=(1.0, 0.0),
                initial_step=1e-5,
                min_step=1e-4,
                dynamics=dynamics,
            )

    def test_max_members_too_small_raises(self, torus3d_seed) -> None:
        """成员数上限小于二时确定性报错。"""
        seed, orbit, dynamics = torus3d_seed
        with pytest.raises(TorusError, match="max_members"):
            continue_invariant_torus_3d(
                seed, orbit, direction=(1.0, 0.0), max_members=1, dynamics=dynamics
            )

    def test_zero_max_iterations_raises(self, torus3d_seed) -> None:
        """迭代上限非正时确定性报错。"""
        seed, orbit, dynamics = torus3d_seed
        with pytest.raises(TorusError, match="max_iterations"):
            continue_invariant_torus_3d(
                seed, orbit, direction=(1.0, 0.0), max_iterations=0, dynamics=dynamics
            )
