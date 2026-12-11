"""闭环 UKF 抵近观测脚本的低阶回归（#964）。

用合成几何、线性传播与解析协方差验证测量模型、角度卷绕、协方差传递、
后验重算与脉冲接口，不加载 SPICE 内核。全模型十周期算例留在研究脚本。
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.qiao_ukf import ukf_predict, ukf_update  # noqa: E402
from scripts.research.closed_loop_ukf_proximity import (  # noqa: E402
    CaseResult,
    ControlResidualError,
    MissionModel,
    OdErrorBoundary,
    SensorNoise,
    StudyResult,
    _control_impulse,
    _json_payload,
    _measurement,
    _visibility,
    arc_offsets,
    desired_relative_state_j2000,
    initial_covariance,
    line_of_sight,
    process_noise_covariance,
    targeting_impulse,
    wrap_angle,
)
from scripts.research.high_fidelity_reference import QuasiDroSeed  # noqa: E402


class _IdentityFrame:
    """单位会合系到 J2000 线性映射，供控制接口测试使用。"""

    def to_j2000_matrix(self, et: float) -> np.ndarray:
        """返回单位矩阵，忽略历元。"""
        del et
        return np.eye(6)


class _LinearPool:
    """匀速直线传播的模型池替身。

    状态 ``[r, v]`` 在时间间隔 ``dt`` 后变为 ``[r + v dt, v]``。
    """

    def _result(self, state: np.ndarray, t1: float, t2: float) -> dict[str, np.ndarray]:
        """返回起止两个状态。"""
        initial = np.asarray(state, dtype=float)
        terminal = initial.copy()
        terminal[:3] += initial[3:] * (float(t2) - float(t1))
        return {
            "time": np.array([float(t1), float(t2)]),
            "states": np.vstack([initial, terminal]),
        }

    def propagate_many(
        self,
        states: list[np.ndarray],
        t1: float,
        t2: float,
        *,
        t_eval: object,
        tol: float = 0.0,
    ) -> list[dict[str, np.ndarray]]:
        """逐个返回起止状态。"""
        del t_eval, tol
        return [self._result(state, t1, t2) for state in states]

    def propagate(
        self,
        state: np.ndarray,
        t1: float,
        t2: float,
        *,
        t_eval: object,
        tol: float = 0.0,
    ) -> dict[str, np.ndarray]:
        """返回单个起止状态。"""
        del t_eval, tol
        return self._result(state, t1, t2)


@pytest.mark.orchestration
def test_line_of_sight_range_rate_and_angles() -> None:
    """距离、距离率与赤经赤纬按目标减追踪器计算。"""
    target = np.array([3.0, 4.0, 0.0, 3.0, 4.0, 0.0])
    tracker = np.zeros(6)

    distance, range_rate, ra, dec = line_of_sight(target, tracker)

    assert distance == pytest.approx(5.0)
    assert range_rate == pytest.approx(5.0)
    assert ra == pytest.approx(math.atan2(4.0, 3.0))
    assert dec == pytest.approx(0.0)

    pole = np.array([0.0, 0.0, 5.0, 0.0, 0.0, 0.0])
    _, _, _, dec_pole = line_of_sight(pole, tracker)
    assert dec_pole == pytest.approx(0.5 * math.pi)


@pytest.mark.orchestration
def test_line_of_sight_rejects_zero_separation() -> None:
    """目标与追踪器重合时视线退化，应显式报错。"""
    with pytest.raises(ValueError, match="视线退化"):
        line_of_sight(np.zeros(6), np.zeros(6))


@pytest.mark.orchestration
def test_wrap_angle_crosses_both_branches() -> None:
    """角度卷绕把跨分支值折回 [-pi, pi]。"""
    assert wrap_angle(math.pi + 0.1) == pytest.approx(-math.pi + 0.1)
    assert wrap_angle(-math.pi - 0.1) == pytest.approx(math.pi - 0.1)
    assert wrap_angle(0.0) == pytest.approx(0.0)
    assert wrap_angle(2.0 * math.pi) == pytest.approx(0.0, abs=1e-15)


@pytest.mark.orchestration
def test_measurement_wraps_optical_right_ascension() -> None:
    """光学赤经跨过 pi 时量测仍落在 [-pi, pi]。"""
    target = np.array([-1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    tracker = np.zeros(6)
    sensor = SensorNoise(angle_arcsec=30.0)
    draw = np.array([0.0, 0.0, 5.0, 0.0])

    radar, optical = _measurement(target, tracker, sensor, draw)

    assert radar[0] == pytest.approx(1.0)
    assert -math.pi <= optical[0] <= math.pi
    assert abs(optical[0]) == pytest.approx(math.pi, abs=1e-3)
    assert optical[0] < 0.0


@pytest.mark.orchestration
def test_initial_covariance_uses_km_and_km_per_s() -> None:
    """初始协方差把位置 km 与速度 mm/s 换算为 km/s。"""
    boundary = OdErrorBoundary(position_km=2.0, velocity_mm_s=10.0)

    covariance = initial_covariance(boundary)

    expected = np.diag([4.0, 4.0, 4.0, 1.0e-10, 1.0e-10, 1.0e-10])
    np.testing.assert_allclose(covariance, expected)


@pytest.mark.orchestration
def test_process_noise_matches_white_noise_blocks() -> None:
    """过程噪声按连续白噪声加速度的三块结构构造。"""
    accel_m_s2 = 7.05e-8
    dt_s = 1800.0
    accel_km_s2 = accel_m_s2 * 1.0e-3

    covariance = process_noise_covariance(accel_m_s2, dt_s)

    identity = np.eye(3)
    expected = np.zeros((6, 6))
    expected[:3, :3] = accel_km_s2**2 * dt_s**3 / 3.0 * identity
    expected[:3, 3:] = accel_km_s2**2 * dt_s**2 / 2.0 * identity
    expected[3:, :3] = accel_km_s2**2 * dt_s**2 / 2.0 * identity
    expected[3:, 3:] = accel_km_s2**2 * dt_s * identity
    np.testing.assert_allclose(covariance, expected)
    assert np.all(np.linalg.eigvalsh(covariance) >= -1e-30)


@pytest.mark.orchestration
def test_process_noise_rejects_negative_inputs_and_handles_zero() -> None:
    """负加速度与负间隔应报错，零间隔返回零矩阵。"""
    np.testing.assert_allclose(process_noise_covariance(0.0, 10.0), np.zeros((6, 6)))
    np.testing.assert_allclose(process_noise_covariance(1.0e-8, 0.0), np.zeros((6, 6)))
    with pytest.raises(ValueError, match="过程噪声加速度"):
        process_noise_covariance(-1.0, 10.0)
    with pytest.raises(ValueError, match="时间间隔"):
        process_noise_covariance(1.0e-8, -1.0)


@pytest.mark.orchestration
def test_ukf_covariance_propagation_matches_linear_analytic() -> None:
    """线性传播下 UKF 预测协方差等于 Phi P Phi^T 加 Q。"""
    dt = 100.0
    phi = np.eye(6)
    phi[:3, 3:] = dt * np.eye(3)
    q = process_noise_covariance(1.0e-8, dt)
    boundary = OdErrorBoundary(position_km=1.0, velocity_mm_s=10.0)
    covariance = initial_covariance(boundary)
    state = np.zeros(6)

    def propagate(sigma: np.ndarray, t1: float, t2: float) -> np.ndarray:
        del t1, t2
        return sigma @ phi.T

    mean, predicted = ukf_predict(state, covariance, 0.0, dt, q, propagate)

    np.testing.assert_allclose(mean, np.zeros(6), atol=1e-12)
    np.testing.assert_allclose(predicted, phi @ covariance @ phi.T + q, rtol=1e-9, atol=1e-12)


@pytest.mark.orchestration
def test_ukf_angle_update_does_not_jump_branch() -> None:
    """观测角在 pi 附近跨分支时，新息卷绕后仍给出小角度修正。"""
    state = np.array([-1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    covariance = np.diag([1.0e-4, 1.0e-4, 1.0e-4, 1.0e-8, 1.0e-8, 1.0e-8])
    measurement = np.array([wrap_angle(math.pi + 0.05), 0.0])
    noise = np.diag([1.0e-6, 1.0e-6])

    def observe(point: np.ndarray) -> np.ndarray:
        return np.array([math.atan2(point[1], point[0]), point[2]])

    updated, _, innovation, _ = ukf_update(
        state,
        covariance,
        measurement,
        noise,
        (True, False),
        observe,
    )

    assert abs(innovation[0] - 0.05) < 1.0e-6
    angle = math.atan2(updated[1], updated[0])
    error = wrap_angle(angle - wrap_angle(math.pi + 0.05))
    assert abs(error) < 0.01
    assert updated[1] < 0.0


@pytest.mark.orchestration
def test_desired_relative_state_applies_frame_linear_part() -> None:
    """会合系相对状态经 6x6 线性映射换到 J2000。"""
    matrix = np.arange(36, dtype=float).reshape(6, 6) * 1.0e-3 + np.eye(6)
    state = np.array([1.0, -2.0, 0.5, 1.0e-3, -2.0e-3, 3.0e-3])

    transformed = desired_relative_state_j2000(matrix, state)

    np.testing.assert_allclose(transformed, matrix @ state)


@pytest.mark.orchestration
def test_targeting_impulse_nulls_linear_position_error() -> None:
    """响应矩阵可逆时脉冲把线性位置误差压到零。"""
    response = np.diag([2.0, 1.0, 0.5])
    predicted = np.array([1.0, -1.0, 0.0])
    desired = np.array([3.0, 3.0, 1.0])

    dv, residual, condition = targeting_impulse(response, predicted, desired)

    np.testing.assert_allclose(dv, [1.0, 4.0, 2.0])
    np.testing.assert_allclose(residual, np.zeros(3), atol=1e-12)
    assert condition == pytest.approx(4.0, rel=1e-12)


@pytest.mark.orchestration
def test_targeting_impulse_rejects_singular_response() -> None:
    """奇异响应矩阵没有有限条件数，应显式报错。"""
    response = np.diag([1.0, 1.0, 0.0])
    with pytest.raises(ValueError, match="条件数"):
        targeting_impulse(response, np.zeros(3), np.ones(3))


@pytest.mark.orchestration
def test_arc_offsets_place_arcs_at_period_starts() -> None:
    """观测弧按周期开头放置，弧内等间距。"""
    offsets = arc_offsets(100.0, 3, arc_hours=0.02, points=5)

    assert offsets.shape == (3, 5)
    np.testing.assert_allclose(offsets[0], [0.0, 18.0, 36.0, 54.0, 72.0])
    np.testing.assert_allclose(offsets[1], offsets[0] + 100.0)
    np.testing.assert_allclose(offsets[2], offsets[0] + 200.0)


@pytest.mark.orchestration
def test_arc_offsets_reject_invalid_geometry() -> None:
    """弧长不短于周期、点数为 1 或周期非正时应报错。"""
    with pytest.raises(ValueError, match="观测弧长"):
        arc_offsets(100.0, 2, arc_hours=1.0, points=5)
    with pytest.raises(ValueError, match="至少为 2"):
        arc_offsets(100.0, 2, arc_hours=0.01, points=1)
    with pytest.raises(ValueError, match="周期须为正"):
        arc_offsets(0.0, 2)


@pytest.mark.orchestration
def test_control_impulse_recomputes_against_posterior_target() -> None:
    """控制脉冲按后验目标重算标称计划，目标平移后相对终端仍命中期望值。"""
    pool = _LinearPool()
    frame = _IdentityFrame()
    desired = np.array([2.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    tracker = np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    target = np.zeros(6)

    dv, residual, condition = _control_impulse(
        pool,
        frame,
        tracker,
        target,
        0.0,
        10.0,
        desired,
        1.0e-11,
    )

    np.testing.assert_allclose(dv, [0.1, 0.0, 0.0], atol=1e-12)
    assert residual == pytest.approx(0.0, abs=1e-8)
    assert condition == pytest.approx(1.0, rel=1e-12)

    shifted_target = np.array([5.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    dv_shifted, residual_shifted, _ = _control_impulse(
        pool,
        frame,
        tracker,
        shifted_target,
        0.0,
        10.0,
        desired,
        1.0e-11,
    )

    np.testing.assert_allclose(dv_shifted, [0.6, 0.0, 0.0], atol=1e-12)
    assert residual_shifted == pytest.approx(0.0, abs=1e-8)


class _FakeSpice:
    """返回零月球状态的 SPICE 替身，供可见性方向测试使用。"""

    def get_body_state(self, body: str, et: float, frame: str, origin: str) -> np.ndarray:
        """忽略查询参数，返回零状态。"""
        del body, et, frame, origin
        return np.zeros(6)


class _StuckPool:
    """验证传播忽略脉冲的模型池替身。

    目标状态按匀速直线传播，追踪器终端始终等于初值。响应矩阵非奇异，
    但实际相对位置不随脉冲改变，用于触发控制残差超限。
    """

    def propagate_many(
        self,
        states: list[np.ndarray],
        t1: float,
        t2: float,
        *,
        t_eval: object,
        tol: float = 0.0,
    ) -> list[dict[str, np.ndarray]]:
        """前四个状态按线性传播，追踪器保持初值。"""
        del t_eval, tol
        linear = _LinearPool()
        results = []
        for index, state in enumerate(states):
            if index < 4:
                results.append(linear._result(state, t1, t2))
            else:
                initial = np.asarray(state, dtype=float)
                results.append(
                    {
                        "time": np.array([float(t1), float(t2)]),
                        "states": np.vstack([initial, initial]),
                    }
                )
        return results

    def propagate(
        self,
        state: np.ndarray,
        t1: float,
        t2: float,
        *,
        t_eval: object,
        tol: float = 0.0,
    ) -> dict[str, np.ndarray]:
        """返回不随脉冲改变的终端状态。"""
        del t_eval, tol
        initial = np.asarray(state, dtype=float)
        return {
            "time": np.array([float(t1), float(t2)]),
            "states": np.vstack([initial, initial]),
        }


@pytest.mark.orchestration
def test_visibility_uses_target_to_tracker_line_of_sight() -> None:
    """视线取追踪器减目标，与 #961 的方向一致。"""
    target = np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    behind = np.zeros(6)
    ahead = np.array([2.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    offsets = np.array([0.0])

    backward = _visibility(target[None, :], behind[None, :], offsets, 0.0, _FakeSpice(), (60.0,))
    forward = _visibility(target[None, :], ahead[None, :], offsets, 0.0, _FakeSpice(), (60.0,))

    assert backward[60.0] == pytest.approx(0.0)
    assert forward[60.0] == pytest.approx(1.0)


class _BiasPool(_LinearPool):
    """验证传播在终端叠加固定 10 m 偏差的模型池替身。"""

    def propagate(
        self,
        state: np.ndarray,
        t1: float,
        t2: float,
        *,
        t_eval: object,
        tol: float = 0.0,
    ) -> dict[str, np.ndarray]:
        """在线性终端状态上叠加 0.01 km 偏差。"""
        result = super().propagate(state, t1, t2, t_eval=t_eval, tol=tol)
        result["states"][-1][0] += 0.01
        return result


def _failed_case() -> CaseResult:
    """构造一个失败算例，所有终端指标为非有限值。"""
    return CaseResult(
        boundary=OdErrorBoundary(0.1, 1.0),
        status="FILTER_ERROR",
        message="测试失败",
        terminal_position_error_km=math.nan,
        terminal_velocity_error_m_s=math.nan,
        terminal_error_lvlh=np.full(6, math.nan),
        terminal_distance_km=math.nan,
        terminal_speed_m_s=math.nan,
        total_dv_m_s=math.nan,
        correction_dv_m_s=(math.nan,),
        initial_dv_m_s=math.nan,
        min_distance_km=math.nan,
        keep_out_violation_fraction=math.nan,
        visibility={60.0: math.nan},
        final_estimate_position_km=math.nan,
        final_estimate_velocity_m_s=math.nan,
        final_sigma_position_km=math.nan,
        final_sigma_velocity_m_s=math.nan,
        steps=(),
        runtime_s=math.nan,
    )


@pytest.mark.orchestration
def test_json_payload_turns_nan_into_null() -> None:
    """失败算例的非有限浮点在 JSON 中写为 null，严格解析器可读。"""
    seed = QuasiDroSeed(
        section_synodic=np.zeros(6),
        period_tu=1.0,
        rotation_number=0.0,
        amplitude=0.1,
        grid=9,
    )
    study = StudyResult(
        mission=MissionModel(),
        seed=seed,
        epoch="2026-01-01T00:00:00",
        et0=0.0,
        period_s=1.0,
        terminal_s=2.0,
        sensor=SensorNoise(),
        arc_hours=2.0,
        arc_points=5,
        process_noise_accel_m_s2=1.0e-8,
        prior_seed=1,
        noise_seed=2,
        nominal_total_dv_m_s=0.5,
        nominal_terminal_lvlh=np.zeros(6),
        cases=(_failed_case(),),
        runtime_s=1.0,
    )

    payload = _json_payload(study)

    case = payload["cases"][0]
    assert case["terminal_position_error_km"] is None
    assert case["terminal_error_lvlh"] == [None] * 6
    assert case["visibility"] == {"60.0": None}
    json.dumps(payload, allow_nan=False)


@pytest.mark.orchestration
def test_control_impulse_rejects_residual_over_tolerance() -> None:
    """实际相对位置不随脉冲改变时，控制残差超限应中止。"""
    pool = _StuckPool()
    frame = _IdentityFrame()
    desired = np.array([2.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    tracker = np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0])

    with pytest.raises(ControlResidualError, match="控制残差"):
        _control_impulse(
            pool,
            frame,
            tracker,
            np.zeros(6),
            0.0,
            10.0,
            desired,
            1.0e-11,
        )


@pytest.mark.orchestration
def test_control_impulse_accepts_residual_within_terminal_threshold() -> None:
    """实际残差 10 m 低于 0.1 km 阈值时返回脉冲与残差，不中止。"""
    pool = _BiasPool()
    frame = _IdentityFrame()
    desired = np.array([2.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    tracker = np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0])

    dv, residual, _ = _control_impulse(
        pool,
        frame,
        tracker,
        np.zeros(6),
        0.0,
        10.0,
        desired,
        1.0e-11,
    )

    np.testing.assert_allclose(dv, [0.1, 0.0, 0.0], atol=1e-12)
    assert residual == pytest.approx(0.01, abs=1e-12)
