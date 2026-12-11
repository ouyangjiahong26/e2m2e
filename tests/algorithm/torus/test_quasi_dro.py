"""二维法向拟 DRO 的构造、延拓与采样测试（#947）。

种子为月心近侧穿越 0.192 LU 的 2:1 DRO（周期约 3.397136 TU）。默认
用例只覆盖同一代码路径的小网格与小振幅，161 点目标 0.029 的验收由
``scripts/calibrate_quasi_dro.py`` 记录，不进入默认套件。断言按定义级
性质：状态三元组、不变性残差、共轭残差、振幅命中、相位映射与采样
字段。调用方的 11184 km 与 73200 至 109000 km 属结果性数值，按
ADR 0055 只记录，不进断言。
"""

from __future__ import annotations

import dataclasses
import math

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.torus import (
    InvariantTorus,
    QuasiDroContinuationResult,
    QuasiDroTrajectory,
    TorusError,
    construct_normal_quasi_dro,
    continue_normal_quasi_dro,
    evaluate_quasi_dro,
    evaluate_torus_curve,
    sample_normal_quasi_dro,
)
from e2m2e.status import ConvergenceState, FailureCause
from tests.algorithm.dro_seed import DRO_X0

pytestmark = pytest.mark.orchestration

#: 小网格测试振幅（月球距离单位），在 17 点网格的收敛包络内。
_SMALL_W_Z = 1e-3


@pytest.fixture(scope="module")
def quasi_dro_seed_raw() -> tuple:
    """2:1 DRO 种子与地月动力学，module 级只读缓存。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    standard = _correct_dro(dynamics, DRO_X0, None)
    orbit = _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, standard)
    return orbit, dynamics


@pytest.fixture
def quasi_dro_seed(quasi_dro_seed_raw) -> tuple:
    """2:1 DRO 种子与地月动力学，函数级返回轨道副本。"""
    orbit, dynamics = quasi_dro_seed_raw
    return orbit.copy(), dynamics


@pytest.fixture(scope="module")
def small_torus(quasi_dro_seed_raw) -> tuple:
    """17 点、1e-3 的收敛环面与配套轨道、动力学。"""
    orbit, dynamics = quasi_dro_seed_raw
    torus = construct_normal_quasi_dro(orbit, _SMALL_W_Z, n_points=17, dynamics=dynamics)
    assert torus.status is ConvergenceState.CONVERGED
    return torus, orbit.copy(), dynamics


class TestConstruction:
    def test_small_target_converges(self, small_torus) -> None:
        """小目标走通用二维构造路径，收敛且振幅命中。"""
        _, orbit, dynamics = small_torus
        result = construct_normal_quasi_dro(orbit, _SMALL_W_Z, n_points=17, dynamics=dynamics)
        assert isinstance(result, InvariantTorus)
        assert result.status is ConvergenceState.CONVERGED
        assert result.cause is FailureCause.NONE
        assert result.amplitude == pytest.approx(_SMALL_W_Z, rel=1e-2)
        assert result.invariance_residual <= 1e-9
        assert result.strobe_period == pytest.approx(float(orbit.period), rel=1e-12)
        assert result.curve_states.shape == (17, 6)

    def test_adaptive_reaches_larger_amplitude(self, quasi_dro_seed) -> None:
        """自适应同伦从 0.024 增至 0.0255，小网格覆盖同一代码路径。"""
        orbit, dynamics = quasi_dro_seed
        target = 0.0255
        result = construct_normal_quasi_dro(orbit, target, n_points=33, dynamics=dynamics)
        assert result.status is ConvergenceState.CONVERGED
        assert result.amplitude == pytest.approx(target, rel=1e-3)
        assert result.invariance_residual <= 1e-9
        assert result.conjugacy_residual <= 1e-6

    def test_unreachable_target_reports_status_triple(self, quasi_dro_seed) -> None:
        """17 点目标 0.05 超出自适应与延拓的包络，如实报告状态三元组。

        小网格从 1e-3 热启动后进入自适应折半与改用伪弧长延拓，覆盖构造
        入口处理真实停滞的路径。断言的是诚实失败与达成振幅，不限定具体
        原因码。
        """
        orbit, dynamics = quasi_dro_seed
        result = construct_normal_quasi_dro(
            orbit,
            0.05,
            n_points=17,
            dynamics=dynamics,
            seed_amplitude=1e-3,
            max_iterations=10,
        )
        assert result.status is not ConvergenceState.CONVERGED
        assert result.cause is not FailureCause.NONE
        assert result.message
        assert 1e-3 < result.amplitude < 0.05

    def test_caller_phase_lands_on_positive_peak(self, small_torus) -> None:
        """phase_z=1.5 pi 落在物理 +z 峰值，对应曲线相位 pi。"""
        torus, _, _ = small_torus
        state = evaluate_quasi_dro(torus, 1.5 * math.pi)
        assert state[2] > 0.0
        assert abs(state[2]) == pytest.approx(torus.amplitude, rel=0.05)
        expected = evaluate_torus_curve(torus.curve_states, [math.pi])[0]
        np.testing.assert_allclose(state, expected, atol=1e-12)

    def test_default_phase_is_one_and_half_pi(self, small_torus) -> None:
        """采样默认初相为 1.5 pi。"""
        torus, orbit, dynamics = small_torus
        trajectory = sample_normal_quasi_dro(
            torus, orbit, n_periods=1, samples_per_period=10, dynamics=dynamics
        )
        assert trajectory.phase_z == pytest.approx(1.5 * math.pi)


class TestContinuation:
    def test_target_amplitude_reached(self, small_torus) -> None:
        """延拓在第一个达到目标振幅的收敛成员处停止。"""
        torus, orbit, dynamics = small_torus
        target = 1.5 * _SMALL_W_Z
        result = continue_normal_quasi_dro(
            torus,
            orbit,
            target,
            dynamics=dynamics,
            max_members=50,
            initial_step=2e-4,
            min_step=1e-6,
            max_step=5e-4,
        )
        assert isinstance(result, QuasiDroContinuationResult)
        assert result.status is ConvergenceState.CONVERGED
        assert result.achieved_w_z >= target
        assert result.target_w_z == pytest.approx(target)
        assert result.members[0] is torus
        last = result.members[-1]
        assert last.status is ConvergenceState.CONVERGED
        assert last.amplitude >= target
        assert last.invariance_residual <= 1e-9

    def test_seed_already_meets_target(self, small_torus) -> None:
        """种子振幅已不低于目标时直接返回种子，无须延拓。"""
        torus, orbit, dynamics = small_torus
        result = continue_normal_quasi_dro(torus, orbit, 0.5 * _SMALL_W_Z, dynamics=dynamics)
        assert result.status is ConvergenceState.CONVERGED
        assert result.members == (torus,)
        assert result.achieved_w_z == pytest.approx(torus.amplitude)

    def test_invalid_target_raises(self, small_torus) -> None:
        """非正目标振幅属确定性输入错误。"""
        torus, orbit, dynamics = small_torus
        with pytest.raises(TorusError, match="target_w_z"):
            continue_normal_quasi_dro(torus, orbit, 0.0, dynamics=dynamics)


class TestSampling:
    def test_sample_records_metrics(self, small_torus) -> None:
        """采样返回状态、时间、相位与法向、月心距几何。"""
        torus, orbit, dynamics = small_torus
        trajectory = sample_normal_quasi_dro(
            torus,
            orbit,
            phase_z=1.5 * math.pi,
            n_periods=2,
            samples_per_period=50,
            dynamics=dynamics,
        )
        assert isinstance(trajectory, QuasiDroTrajectory)
        assert trajectory.status is ConvergenceState.CONVERGED
        assert trajectory.states.shape == (101, 6)
        assert trajectory.times.shape == (101,)
        assert trajectory.phases.shape == (101,)
        assert trajectory.times[0] == pytest.approx(0.0)
        assert trajectory.times[-1] == pytest.approx(2.0 * trajectory.strobe_period)
        assert np.all(np.diff(trajectory.times) > 0.0)
        assert trajectory.normal_amplitude > 0.0
        assert trajectory.lunar_distance_min <= trajectory.lunar_distance_max
        assert trajectory.normal_amplitude_km > 0.0
        start = evaluate_quasi_dro(torus, 1.5 * math.pi)
        np.testing.assert_allclose(trajectory.states[0], start)

    def test_sample_requires_converged_torus(self, small_torus) -> None:
        """非收敛环面的采样是确定性输入错误。"""
        torus, orbit, dynamics = small_torus
        bad = dataclasses.replace(
            torus, status=ConvergenceState.FAILED, cause=FailureCause.INVALID_INPUT
        )
        with pytest.raises(TorusError, match="未收敛"):
            sample_normal_quasi_dro(bad, orbit, dynamics=dynamics)

    def test_sample_period_mismatch_raises(self, small_torus) -> None:
        """轨道周期与环面频闪周期不一致时确定性报错。"""
        torus, orbit, dynamics = small_torus
        shifted = orbit.copy()
        shifted.period = float(orbit.period) * 1.01
        with pytest.raises(TorusError, match="不一致"):
            sample_normal_quasi_dro(torus, shifted, dynamics=dynamics)


class TestInputBoundaries:
    def test_non_positive_target_raises(self, quasi_dro_seed) -> None:
        """非正 w_z 属确定性输入错误。"""
        orbit, dynamics = quasi_dro_seed
        with pytest.raises(TorusError, match="w_z"):
            construct_normal_quasi_dro(orbit, 0.0, n_points=17, dynamics=dynamics)

    def test_even_grid_raises(self, quasi_dro_seed) -> None:
        """偶数网格的 Nyquist 模不可一致旋转，确定性报错。"""
        orbit, dynamics = quasi_dro_seed
        with pytest.raises(TorusError, match="奇数"):
            construct_normal_quasi_dro(orbit, _SMALL_W_Z, n_points=16, dynamics=dynamics)

    def test_missing_period_raises(self, quasi_dro_seed) -> None:
        """周期未设置的轨道无法定义频闪映射，确定性报错。"""
        orbit, dynamics = quasi_dro_seed
        broken = orbit.copy()
        broken.period = None
        with pytest.raises(TorusError, match="period"):
            construct_normal_quasi_dro(broken, _SMALL_W_Z, n_points=17, dynamics=dynamics)
