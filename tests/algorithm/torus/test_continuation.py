"""环面族伪弧长延拓测试。

真实两步行走用公开入口与仓库内 Halo 种子验证 PAL 实际接受新成员（不
用 mock 替代数值路径）。编排失败路径与输入边界用注入与确定性错误输
入覆盖。断言按定义级性质：新成员不变性残差、共轭性残差、振幅沿初
始方向增长。
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from e2m2e.algorithm.torus import (
    TorusError,
    construct_invariant_torus,
    continue_invariant_torus,
)
from e2m2e.algorithm.torus.construction import _Outcome
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.orchestration

#: 测试用目标振幅（月球距离单位），与构造测试定义一致。
_TEST_AMPLITUDE = 1.5e-4


@pytest.fixture(scope="module")
def halo_torus_seed(halo_seed_raw) -> tuple:
    """L2 Halo 的 1.5e-4、17 点收敛环面种子与配套轨道、动力学。

    module 级只读缓存：种子构造约数秒，行走与失败路径共用。
    """
    orbit, dynamics = halo_seed_raw
    seed = construct_invariant_torus(orbit, _TEST_AMPLITUDE, n_points=17, dynamics=dynamics)
    assert seed.status.value == "converged"
    return seed, orbit.copy(), dynamics


class TestContinuation:
    def test_two_step_walk_accepts_new_member(self, halo_torus_seed) -> None:
        """真实两步行走：接受一个新成员，振幅沿初始方向增长，残差达定义级。"""
        seed, orbit, dynamics = halo_torus_seed
        result = continue_invariant_torus(
            seed,
            orbit,
            max_members=2,
            initial_step=1e-4,
            min_step=1e-5,
            max_step=1e-4,
            dynamics=dynamics,
        )
        assert result.status.value == "converged"
        assert result.cause.value == "none"
        assert len(result.members) == 2
        second = result.members[1]
        assert second.status.value == "converged"
        assert second.amplitude > seed.amplitude
        assert not np.allclose(second.curve_states, seed.curve_states)
        assert second.invariance_residual <= 1e-9
        assert second.conjugacy_residual <= 1e-5

    def test_correction_failure_returns_seed_only_partial_family(
        self, halo_torus_seed, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """修正恒失败时按最小步长终止，部分族只含种子，消息保留求解器消息。"""
        import e2m2e.algorithm.torus.continuation as continuation

        def _stuck(problem, q0, max_iterations):
            return _Outcome(
                q0.copy(),
                ConvergenceState.STAGNATED,
                FailureCause.STAGNATION_DETECTED,
                "注入的求解器停滞消息",
                3,
                [1.0],
            )

        monkeypatch.setattr(continuation, "_newton", _stuck)
        seed, orbit, dynamics = halo_torus_seed
        result = continue_invariant_torus(
            seed,
            orbit,
            max_members=3,
            initial_step=1e-4,
            min_step=1e-4,
            max_step=1e-4,
            dynamics=dynamics,
        )
        assert result.status.value == "stagnated"
        assert result.cause.value == "stagnation_detected"
        assert result.members == (seed,)
        assert "注入的求解器停滞消息" in result.message

    def test_resonance_mode_detection(self) -> None:
        """共振模式检测谓词的合成输入直测（与中心对合成谱测试处理方式相同）：
        贴近 m/k·2 pi 的模式与其倍频触发，非共振 rho（DRO 法向对辐角
        1.4159）不触发。"""
        from e2m2e.algorithm.torus.continuation import _resonance_modes

        resonance = 3.0 * np.pi / 4.0
        assert _resonance_modes(resonance + 4e-4, 65) == (8, 16, 24, 32)
        assert _resonance_modes(resonance, 65) == (8, 16, 24, 32)
        assert _resonance_modes(1.4159, 17) == ()

    def test_resonance_leap_accepts_member_on_success(
        self, halo_torus_seed, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """共振跃步成功分支：谱隙失败后按递减大步修正，收敛即接受成员。

        只覆盖编排路径，数值内核注入收敛结局。跃步的数值可达性由
        `scripts/calibrate_torus_continuation.py` 的标定实测记录。
        """
        import e2m2e.algorithm.torus.continuation as continuation

        seed, orbit, dynamics = halo_torus_seed
        tangent = np.zeros(seed.curve_states.size + 1)
        tangent[0] = 1.0
        tangent[-1] = 1e-3
        calls = {"tangent": 0}
        seen_steps: list[float] = []

        def _tangent(problem, q):
            calls["tangent"] += 1
            if calls["tangent"] == 1:
                return tangent
            raise TorusError("族切向谱隙不足：测试注入")

        def _converged(problem, q0, max_iterations):
            arc_step = problem.arc_length.step
            seen_steps.append(arc_step)
            from e2m2e.algorithm.torus.continuation import _RESONANCE_LEAP_STEPS

            if arc_step == _RESONANCE_LEAP_STEPS[0]:
                return _Outcome(
                    q0.copy(),
                    ConvergenceState.STAGNATED,
                    FailureCause.STAGNATION_DETECTED,
                    "跃步首步注入失败",
                    1,
                    [1.0],
                )
            return _Outcome(
                q0.copy(), ConvergenceState.CONVERGED, FailureCause.NONE, "注入收敛", 1, [1.0]
            )

        monkeypatch.setattr(continuation, "_family_tangent", _tangent)
        monkeypatch.setattr(continuation, "_newton", _converged)
        monkeypatch.setattr(continuation, "_resonance_modes", lambda rho, n: (8,))
        monkeypatch.setattr(continuation, "_finalize_result", lambda *args, **kwargs: seed)
        result = continue_invariant_torus(
            seed,
            orbit,
            max_members=3,
            initial_step=1e-4,
            min_step=1e-5,
            max_step=1e-4,
            dynamics=dynamics,
        )
        assert result.status.value == "converged"
        assert len(result.members) == 3
        from e2m2e.algorithm.torus.continuation import _RESONANCE_LEAP_STEPS

        # 常规步用 initial_step，跃步先按最大试探步失败、再按第二大的试探步收敛。
        assert seen_steps == [1e-4, _RESONANCE_LEAP_STEPS[0], _RESONANCE_LEAP_STEPS[1]]


class TestInputBoundaries:
    def test_non_converged_seed_raises(self, halo_torus_seed) -> None:
        """非收敛种子是确定性输入错误，抛错而非软失败。"""
        seed, orbit, dynamics = halo_torus_seed
        bad = dataclasses.replace(
            seed, status=ConvergenceState.FAILED, cause=FailureCause.INVALID_INPUT
        )
        with pytest.raises(TorusError, match="未收敛"):
            continue_invariant_torus(bad, orbit, dynamics=dynamics)

    def test_step_ordering_raises(self, halo_torus_seed) -> None:
        """min_step 大于 initial_step 属配置错误。"""
        seed, orbit, dynamics = halo_torus_seed
        with pytest.raises(TorusError, match="步长"):
            continue_invariant_torus(
                seed, orbit, initial_step=1e-5, min_step=1e-4, dynamics=dynamics
            )

    def test_period_mismatch_raises(self, halo_torus_seed) -> None:
        """轨道周期与种子频闪周期不一致时确定性报错。"""
        seed, orbit, dynamics = halo_torus_seed
        shifted = orbit.copy()
        shifted.period = float(orbit.period) * 1.01
        with pytest.raises(TorusError, match="不一致"):
            continue_invariant_torus(seed, shifted, dynamics=dynamics)

    def test_target_equals_seed_rotation_raises(self, halo_torus_seed) -> None:
        """目标旋转数与种子相同时无须延拓，确定性报错。"""
        seed, orbit, dynamics = halo_torus_seed
        with pytest.raises(TorusError, match="相同"):
            continue_invariant_torus(
                seed, orbit, target_rotation_number=seed.rotation_number, dynamics=dynamics
            )
