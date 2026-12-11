"""编队距离观测设计期 CRLB 测试（主题 3）。"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pytest

from e2m2e.algorithm.proximity import CrlbError, FormationCrlbResult, formation_crlb

pytestmark = pytest.mark.orchestration


@dataclass
class _Trajectory:
    """测试用最小轨迹容器。"""

    times: np.ndarray
    states: np.ndarray


class _ConstantVelocityDynamics:
    """匀速直线动力学，状态转移矩阵有闭式解，便于独立对照。"""

    def propagate(
        self,
        initial_state: Any,
        t_span: tuple[float, float],
        t_eval: Any = None,
        with_stm: bool = False,
    ) -> dict[str, Any]:
        times = np.asarray(t_eval if t_eval is not None else t_span, dtype=float)
        state0 = np.asarray(initial_state, dtype=float)
        dt = times - t_span[0]
        states = np.empty((times.size, 6))
        stms = np.empty((times.size, 6, 6))
        for i, step in enumerate(dt):
            stm = np.eye(6)
            stm[:3, 3:] = step * np.eye(3)
            states[i, :3] = state0[:3] + step * state0[3:]
            states[i, 3:] = state0[3:]
            stms[i] = stm
        out: dict[str, Any] = {"time": times, "states": states}
        if with_stm:
            out["stm"] = stms
        return out


class _NoStmDynamics(_ConstantVelocityDynamics):
    """返回状态但丢弃状态转移矩阵，用于不满足接口约定的错误路径。"""

    def propagate(
        self,
        initial_state: Any,
        t_span: tuple[float, float],
        t_eval: Any = None,
        with_stm: bool = False,
    ) -> dict[str, Any]:
        result = super().propagate(initial_state, t_span, t_eval, with_stm)
        result.pop("stm", None)
        return result


def _stm6(dt: float) -> np.ndarray:
    stm = np.eye(6)
    stm[:3, 3:] = dt * np.eye(3)
    return stm


def _joint_stm(dt: float) -> np.ndarray:
    stm = np.zeros((12, 12))
    stm[:6, :6] = _stm6(dt)
    stm[6:, 6:] = _stm6(dt)
    return stm


def _linear_case() -> tuple[_Trajectory, _Trajectory, np.ndarray, float]:
    """匀速直线编队算例：视线方向随时间变化，协方差各方向可观测。"""
    times = np.array([0.0, 0.5, 1.0, 2.0])
    velocity_a = np.array([0.1, 0.0, 0.1])
    velocity_b = np.array([0.0, 0.2, 0.05])
    position_a0 = np.array([0.0, 0.0, 0.0])
    position_b0 = np.array([0.0, 1.0, 0.0])

    states_a = np.empty((times.size, 6))
    states_b = np.empty((times.size, 6))
    for i, t in enumerate(times):
        states_a[i] = np.concatenate([position_a0 + t * velocity_a, velocity_a])
        states_b[i] = np.concatenate([position_b0 + t * velocity_b, velocity_b])

    covariance = np.diag([1e-2] * 3 + [1e-4] * 3 + [1e-2] * 3 + [1e-4] * 3)
    return (
        _Trajectory(times=times, states=states_a),
        _Trajectory(times=times, states=states_b),
        covariance,
        1e-2,
    )


def _information_form_reference(
    trajectory_a: _Trajectory,
    trajectory_b: _Trajectory,
    covariance: np.ndarray,
    sigma: float,
) -> np.ndarray:
    """独立实现：信息形式逐历元递推，每步显式求逆，不做 Joseph 更新。"""
    times = trajectory_a.times
    variance = sigma * sigma
    information = np.linalg.inv(covariance)
    out = np.empty((times.size, 12, 12))
    for k, _ in enumerate(times):
        if k > 0:
            transition = _joint_stm(float(times[k] - times[k - 1]))
            covariance_k = transition @ np.linalg.inv(information) @ transition.T
            information = np.linalg.inv(covariance_k)
        observation = np.zeros((1, 12))
        delta = trajectory_b.states[k, :3] - trajectory_a.states[k, :3]
        unit = delta / np.linalg.norm(delta)
        observation[0, :3] = -unit
        observation[0, 6:9] = unit
        information = information + observation.T @ observation / variance
        out[k] = np.linalg.inv(information)
    return out


class TestFormationCrlb:
    """递推结果与独立实现对照。"""

    def test_matches_information_form_reference(self):
        """协方差递推与整弧信息形式独立实现一致。"""
        trajectory_a, trajectory_b, covariance, sigma = _linear_case()
        result = formation_crlb(
            trajectory_a,
            trajectory_b,
            _ConstantVelocityDynamics(),
            sigma_range=sigma,
            initial_covariance=covariance,
        )
        expected = _information_form_reference(trajectory_a, trajectory_b, covariance, sigma)
        np.testing.assert_allclose(result.joint_covariance, expected, rtol=1e-10, atol=1e-12)

    def test_result_reports_design_time_marker_and_shapes(self):
        """结果明确标注为设计期 CRLB，且各输出形状与轨迹对齐。"""
        trajectory_a, trajectory_b, covariance, sigma = _linear_case()
        result = formation_crlb(
            trajectory_a,
            trajectory_b,
            _ConstantVelocityDynamics(),
            sigma_range=sigma,
            initial_covariance=covariance,
        )
        assert isinstance(result, FormationCrlbResult)
        assert result.kind == "design-time-crlb"
        assert result.times.shape == (4,)
        assert result.position_crlb.shape == (4, 3)
        assert result.velocity_crlb.shape == (4, 3)
        assert result.relative_covariance.shape == (4, 6, 6)
        diagonal = np.diagonal(result.relative_covariance, axis1=1, axis2=2)
        np.testing.assert_allclose(diagonal[:, :3], result.position_crlb**2, rtol=1e-12)
        np.testing.assert_allclose(diagonal[:, 3:], result.velocity_crlb**2, rtol=1e-12)
        assert result.joint_covariance.shape == (4, 12, 12)
        assert result.condition_number.shape == (4,)

    def test_joseph_update_preserves_symmetry_and_positive_semidefiniteness(self):
        """逐步更新后协方差保持对称与半正定。"""
        trajectory_a, trajectory_b, covariance, sigma = _linear_case()
        result = formation_crlb(
            trajectory_a,
            trajectory_b,
            _ConstantVelocityDynamics(),
            sigma_range=sigma,
            initial_covariance=covariance,
        )
        for matrix in result.joint_covariance:
            np.testing.assert_allclose(matrix, matrix.T, rtol=1e-12, atol=0.0)
            scale = max(float(np.max(np.abs(matrix))), 1.0)
            assert float(np.min(np.linalg.eigvalsh(matrix))) >= -1e-12 * scale

    def test_relative_crlb_is_positive_and_baseline_matches_geometry(self):
        """相对位置与速度下界为正，距离与轨迹几何一致。"""
        trajectory_a, trajectory_b, covariance, sigma = _linear_case()
        result = formation_crlb(
            trajectory_a,
            trajectory_b,
            _ConstantVelocityDynamics(),
            sigma_range=sigma,
            initial_covariance=covariance,
        )
        assert np.all(result.position_crlb >= 0.0)
        assert np.all(result.velocity_crlb >= 0.0)
        assert np.all(np.isfinite(result.position_crlb))
        assert np.all(np.isfinite(result.velocity_crlb))
        expected_baseline = np.linalg.norm(
            trajectory_b.states[:, :3] - trajectory_a.states[:, :3], axis=1
        )
        np.testing.assert_allclose(result.baseline, expected_baseline)

    def test_more_measurements_reduce_final_crlb(self):
        """同一首末历元，中间多两个测距点应降低相对位置不确定度。"""
        trajectory_a, trajectory_b, covariance, sigma = _linear_case()
        dynamics = _ConstantVelocityDynamics()

        short_a = _Trajectory(times=trajectory_a.times[[0, 3]], states=trajectory_a.states[[0, 3]])
        short_b = _Trajectory(times=trajectory_b.times[[0, 3]], states=trajectory_b.states[[0, 3]])
        short = formation_crlb(
            short_a,
            short_b,
            dynamics,
            sigma_range=sigma,
            initial_covariance=covariance,
        )
        full = formation_crlb(
            trajectory_a,
            trajectory_b,
            dynamics,
            sigma_range=sigma,
            initial_covariance=covariance,
        )
        assert float(full.position_rms_crlb[-1]) < float(short.position_rms_crlb[-1])

    def test_condition_number_is_finite(self):
        """条件数作为数值诊断逐历元输出。"""
        trajectory_a, trajectory_b, covariance, sigma = _linear_case()
        result = formation_crlb(
            trajectory_a,
            trajectory_b,
            _ConstantVelocityDynamics(),
            sigma_range=sigma,
            initial_covariance=covariance,
        )
        assert np.all(np.isfinite(result.condition_number))
        assert np.all(result.condition_number >= 1.0)


class TestValidation:
    """输入校验的确定性失败。"""

    def test_mismatched_times_raise(self):
        trajectory_a, trajectory_b, covariance, sigma = _linear_case()
        shifted = _Trajectory(times=trajectory_b.times + 0.1, states=trajectory_b.states)
        with pytest.raises(CrlbError, match="采样历元"):
            formation_crlb(
                trajectory_a,
                shifted,
                _ConstantVelocityDynamics(),
                sigma_range=sigma,
                initial_covariance=covariance,
            )

    def test_zero_range_raises(self):
        trajectory_a, trajectory_b, covariance, sigma = _linear_case()
        coincident = _Trajectory(times=trajectory_b.times, states=trajectory_a.states.copy())
        with pytest.raises(CrlbError, match="重合"):
            formation_crlb(
                trajectory_a,
                coincident,
                _ConstantVelocityDynamics(),
                sigma_range=sigma,
                initial_covariance=covariance,
            )

    def test_non_positive_sigma_raises(self):
        trajectory_a, trajectory_b, covariance, _ = _linear_case()
        with pytest.raises(CrlbError, match="sigma_range"):
            formation_crlb(
                trajectory_a,
                trajectory_b,
                _ConstantVelocityDynamics(),
                sigma_range=0.0,
                initial_covariance=covariance,
            )

    def test_non_positive_definite_covariance_raises(self):
        trajectory_a, trajectory_b, covariance, sigma = _linear_case()
        bad = covariance.copy()
        bad[0, 0] = -1.0
        with pytest.raises(CrlbError, match="半正定"):
            formation_crlb(
                trajectory_a,
                trajectory_b,
                _ConstantVelocityDynamics(),
                sigma_range=sigma,
                initial_covariance=bad,
            )

    def test_asymmetric_covariance_raises(self):
        trajectory_a, trajectory_b, covariance, sigma = _linear_case()
        bad = covariance.copy()
        bad[0, 1] = 1e-3
        with pytest.raises(CrlbError, match="对称"):
            formation_crlb(
                trajectory_a,
                trajectory_b,
                _ConstantVelocityDynamics(),
                sigma_range=sigma,
                initial_covariance=bad,
            )

    def test_wrong_covariance_shape_raises(self):
        trajectory_a, trajectory_b, _, sigma = _linear_case()
        with pytest.raises(CrlbError, match="形状"):
            formation_crlb(
                trajectory_a,
                trajectory_b,
                _ConstantVelocityDynamics(),
                sigma_range=sigma,
                initial_covariance=np.eye(6),
            )

    def test_missing_stm_raises(self):
        trajectory_a, trajectory_b, covariance, sigma = _linear_case()
        with pytest.raises(CrlbError, match="状态转移矩阵"):
            formation_crlb(
                trajectory_a,
                trajectory_b,
                _NoStmDynamics(),
                sigma_range=sigma,
                initial_covariance=covariance,
            )

    def test_non_finite_state_raises(self):
        trajectory_a, trajectory_b, covariance, sigma = _linear_case()
        bad_states = trajectory_b.states.copy()
        bad_states[1, 0] = np.nan
        with pytest.raises(CrlbError, match="非有限"):
            formation_crlb(
                trajectory_a,
                _Trajectory(times=trajectory_b.times, states=bad_states),
                _ConstantVelocityDynamics(),
                sigma_range=sigma,
                initial_covariance=covariance,
            )


class TestCr3bpFormation:
    """CR3BP 周期轨道邻域的烟雾验证。"""

    def test_dro_formation_crlb_is_finite(self, dro21):
        """2:1 DRO 邻域编队在短弧上给出有限的正下界。"""
        orbit, dynamics = dro21
        state_a = np.asarray(orbit.states[0], dtype=float)
        state_b = state_a + np.array([1e-4, 0.0, 0.0, 0.0, 1e-6, 0.0])
        times = np.linspace(0.0, 0.15, 4)

        propagated_a = dynamics.propagate(
            state_a, (float(times[0]), float(times[-1])), t_eval=times
        )
        propagated_b = dynamics.propagate(
            state_b, (float(times[0]), float(times[-1])), t_eval=times
        )
        trajectory_a = _Trajectory(
            times=np.asarray(propagated_a["time"], dtype=float),
            states=np.asarray(propagated_a["states"], dtype=float),
        )
        trajectory_b = _Trajectory(
            times=np.asarray(propagated_b["time"], dtype=float),
            states=np.asarray(propagated_b["states"], dtype=float),
        )

        covariance = np.diag([1e-8] * 3 + [1e-10] * 3 + [1e-8] * 3 + [1e-10] * 3)
        result = formation_crlb(
            trajectory_a,
            trajectory_b,
            dynamics,
            sigma_range=1e-6,
            initial_covariance=covariance,
        )

        assert result.kind == "design-time-crlb"
        assert result.baseline.shape == times.shape
        assert np.all(result.baseline > 0.0)
        assert np.all(result.position_crlb >= 0.0)
        assert np.all(result.velocity_crlb >= 0.0)
        assert np.all(np.isfinite(result.position_crlb))
        assert np.all(np.isfinite(result.velocity_crlb))
        assert np.all(np.isfinite(result.condition_number))
