"""``scripts/qiao_ukf.py`` 的数值与 golden 检查测试。

qiao golden 属 ADR 0055 的 ⑦ 类结果性数据。本文件只用它检查解析、META
输入、观测序列与 Q 构造，不对 err_km、diverged、diverge_day 等结果列作
断言。结果列的人工对照由 ``scripts/qiao_ukf.py`` 的命令行输出打印，只供
人工查看，不给阈值与判定（ADR 0066）。

完整闭环重放需要 qiao 的传播器与测站架构，不在本文件覆盖范围内。
"""

from __future__ import annotations

import importlib.util
import math
import os
import sys
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.aux

_SCRIPT_PATH = Path(__file__).resolve().parents[2] / "scripts" / "qiao_ukf.py"
_SPEC = importlib.util.spec_from_file_location("qiao_ukf_under_test", _SCRIPT_PATH)
assert _SPEC is not None and _SPEC.loader is not None
qiao_ukf = importlib.util.module_from_spec(_SPEC)
sys.modules[_SPEC.name] = qiao_ukf
_SPEC.loader.exec_module(qiao_ukf)

_GOLDEN_ENV = "QIAO_UKF_GOLDEN"


def _external_golden_path() -> Path | None:
    """返回环境变量指向的 golden 文件，未设置或不存在时返回 None。"""
    raw = os.environ.get(_GOLDEN_ENV)
    if not raw:
        return None
    path = Path(raw).expanduser()
    return path if path.is_file() else None


_GOLDEN_PATH = _external_golden_path()
requires_golden = pytest.mark.skipif(
    _GOLDEN_PATH is None,
    reason=f"未设置 {_GOLDEN_ENV} 或文件不存在",
)


def _psd_from(diagonal: list[float]) -> np.ndarray:
    """由对角线向量构造对角阵的平方，与 qiao 单测的 psd_from 一致。"""
    matrix = np.diag(np.asarray(diagonal, dtype=np.float64))
    return matrix @ matrix


def _orthogonal_matrix() -> np.ndarray:
    """固定的 6 阶正交矩阵，用于构造带负特征值的对称矩阵。"""
    base = np.array(
        [
            [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
            [6.0, 5.0, 4.0, 3.0, 2.0, 1.0],
            [2.0, -1.0, 0.5, 7.0, -3.0, 2.5],
            [0.5, 3.0, -2.0, 1.0, 4.0, -1.5],
            [-2.0, 1.0, 2.5, -0.5, 3.0, 6.0],
            [3.0, -4.0, 1.5, 2.0, -2.5, 0.5],
        ],
        dtype=np.float64,
    )
    orthogonal, _ = np.linalg.qr(base)
    return orthogonal


def test_weights_match_qiao_paper_config() -> None:
    """权重逐值对齐 qiao 单测：lambda = -4.5 时 Wm0 = -3，Wc0 = -0.25。"""
    wm, wc = qiao_ukf.weight_calculate()
    assert wm.shape == (13,)
    assert wc.shape == (13,)
    assert wm[0] == pytest.approx(-3.0, abs=1e-15)
    assert wc[0] == pytest.approx(-0.25, abs=1e-15)
    assert np.allclose(wm[1:], 1.0 / 3.0, rtol=0.0, atol=1e-15)
    assert np.allclose(wc[1:], 1.0 / 3.0, rtol=0.0, atol=1e-15)
    assert float(wm.sum()) == pytest.approx(1.0, abs=1e-12)
    assert float(wc.sum()) == pytest.approx(3.75, abs=1e-12)


def test_weights_follow_general_formula() -> None:
    """非默认参数下权重按 lambda 公式计算，不只对默认配置成立。"""
    params = qiao_ukf.UkfParams(alpha=0.3, beta=1.5, kappa=1.0)
    wm, wc = qiao_ukf.weight_calculate(params)
    lam = 0.3**2 * (6 + 1.0) - 6.0
    denominator = 6.0 + lam
    assert wm[0] == pytest.approx(lam / denominator)
    assert wc[0] == pytest.approx(lam / denominator + 1.0 - 0.3**2 + 1.5)
    assert np.allclose(wm[1:], 1.0 / (2.0 * denominator))
    assert np.allclose(wc[1:], 1.0 / (2.0 * denominator))


def test_sigma_points_reconstruct_covariance() -> None:
    """按 Wc 加权重组必须复原 P，均值按 Wm 复原 x。"""
    params = qiao_ukf.UkfParams()
    p = _psd_from([1.0, 2.0, 0.5, 0.05, 0.02, 0.01])
    x = np.array([0.1, -0.2, 0.3, 1e-3, -2e-3, 5e-4], dtype=np.float64)
    sigma = qiao_ukf.generate_sigma_points(x, p, params)
    wm, wc = qiao_ukf.weight_calculate(params)

    assert sigma.shape == (13, 6)
    assert np.allclose(wm @ sigma, x, rtol=0.0, atol=1e-13)
    deviation = sigma - x
    reconstructed = np.einsum("i,ij,ik->jk", wc, deviation, deviation)
    assert np.allclose(reconstructed, p, rtol=0.0, atol=1e-12)
    assert np.allclose(sigma[1:7] + sigma[7:], 2.0 * x, rtol=0.0, atol=1e-13)


def test_sigma_points_fall_back_when_cholesky_fails() -> None:
    """非正定缩放矩阵触发特征分解回退，负特征值钳零后仍生成实数点。"""
    eigenvalues = np.array([1.0, 0.5, 0.1, 0.01, 0.001, -1e-3], dtype=np.float64)
    rotation = _orthogonal_matrix()
    p = rotation @ np.diag(eigenvalues) @ rotation.T
    with pytest.raises(np.linalg.LinAlgError):
        np.linalg.cholesky(1.5 * p)

    sigma = qiao_ukf.generate_sigma_points(np.zeros(6), p)
    assert sigma.shape == (13, 6)
    assert np.all(np.isfinite(sigma))

    _, wc = qiao_ukf.weight_calculate()
    reconstructed = np.einsum("i,ij,ik->jk", wc, sigma, sigma)
    expected = rotation @ np.diag(np.clip(eigenvalues, 0.0, None)) @ rotation.T
    assert np.allclose(reconstructed, expected, rtol=0.0, atol=1e-12)


def test_predict_identity_propagator_adds_q() -> None:
    """恒等传播时预测返回 (x, P + Q)，协方差保持对称。"""
    p = _psd_from([1.0, 1.0, 1.0, 1e-2, 1e-2, 1e-2])
    q = _psd_from([1e-6, 1e-6, 1e-6, 1e-8, 1e-8, 1e-8])
    x = np.array([0.1, 0.2, 0.3, 1e-3, 1e-3, 1e-3], dtype=np.float64)
    seen: dict[str, object] = {}

    def propagate(sigma: np.ndarray, t1: float, t2: float) -> np.ndarray:
        seen["shape"] = sigma.shape
        seen["times"] = (t1, t2)
        return sigma

    mean, cov = qiao_ukf.ukf_predict(x, p, 0.0, 1.0, q, propagate)
    assert seen["shape"] == (13, 6)
    assert seen["times"] == (0.0, 1.0)
    assert np.allclose(mean, x, rtol=0.0, atol=1e-13)
    assert np.allclose(cov, p + q, rtol=0.0, atol=1e-12)
    assert np.array_equal(cov, cov.T)


def test_predict_linear_map_matches_analytic_covariance() -> None:
    """线性传播回调下预测均值与协方差等于 F x 与 F P F^T + Q。"""
    p = _psd_from([0.5, 0.4, 0.3, 1e-2, 1e-2, 1e-2])
    q = _psd_from([1e-7, 1e-7, 1e-7, 1e-9, 1e-9, 1e-9])
    x = np.array([0.2, -0.1, 0.4, 2e-3, -1e-3, 5e-4], dtype=np.float64)
    f = np.eye(6)
    f[:3, 3:] = 0.1 * np.eye(3)

    def propagate(sigma: np.ndarray, _t1: float, _t2: float) -> np.ndarray:
        return sigma @ f.T

    mean, cov = qiao_ukf.ukf_predict(x, p, 0.0, 1.0, q, propagate)
    assert np.allclose(mean, f @ x, rtol=0.0, atol=1e-13)
    assert np.allclose(cov, f @ p @ f.T + q, rtol=0.0, atol=1e-12)
    assert np.array_equal(cov, cov.T)


def test_linear_chain_matches_analytic_kalman_filter() -> None:
    """线性动力学与线性观测下，多步预测更新与解析卡尔曼滤波一致。"""
    f = np.eye(6)
    f[:3, 3:] = 0.05 * np.eye(3)
    h = np.zeros((2, 6))
    h[0, 0] = 1.0
    h[1, 1] = 1.0
    q = qiao_ukf.q_discrete_white_noise(1e-9, 0.1)
    r = np.diag([0.04, 0.09])
    x = np.array([0.5, -0.5, 0.2, 1e-3, 1e-3, -1e-3], dtype=np.float64)
    p = _psd_from([1.0, 1.0, 1.0, 1e-2, 1e-2, 1e-2])
    x_ref = x.copy()
    p_ref = p.copy()

    for step in range(4):
        z = np.array([0.52 + 0.01 * step, -0.48 - 0.01 * step], dtype=np.float64)
        x, p = qiao_ukf.ukf_predict(
            x, p, step * 0.1, (step + 1) * 0.1, q, lambda sigma, _t1, _t2: sigma @ f.T
        )
        x_ref = f @ x_ref
        p_ref = f @ p_ref @ f.T + q

        x, p, innovation, s = qiao_ukf.ukf_update(
            x, p, z, r, (False, False), lambda state: h @ state
        )
        s_ref = h @ p_ref @ h.T + r
        k_ref = p_ref @ h.T @ np.linalg.inv(s_ref)
        innovation_ref = z - h @ x_ref
        x_ref = x_ref + k_ref @ innovation_ref
        p_ref = (np.eye(6) - k_ref @ h) @ p_ref

        assert np.allclose(innovation, innovation_ref, rtol=0.0, atol=1e-10)
        assert np.allclose(s, s_ref, rtol=0.0, atol=1e-10)
        assert np.allclose(x, x_ref, rtol=0.0, atol=1e-10)
        assert np.allclose(p, p_ref, rtol=0.0, atol=1e-9)


def test_update_linear_observation_matches_analytic_kalman_filter() -> None:
    """线性观测下 UKF 更新与解析卡尔曼滤波一致，无角度卷绕。"""
    p = _psd_from([1.0, 1.0, 1.0, 1e-2, 1e-2, 1e-2])
    x = np.array([0.5, -0.5, 0.2, 1e-3, 1e-3, -1e-3], dtype=np.float64)
    r = np.diag([0.04, 0.09])
    z = np.array([0.53, -0.47], dtype=np.float64)

    def observe(state: np.ndarray) -> np.ndarray:
        return state[:2]

    x_est, p_est, innovation, s = qiao_ukf.ukf_update(x, p, z, r, (False, False), observe)

    s_ref = p[:2, :2] + r
    k_ref = p[:, :2] @ np.linalg.inv(s_ref)
    innovation_ref = z - x[:2]
    x_ref = x + k_ref @ innovation_ref
    h = np.zeros((2, 6))
    h[0, 0] = 1.0
    h[1, 1] = 1.0
    p_ref = (np.eye(6) - k_ref @ h) @ p

    assert np.allclose(innovation, innovation_ref, rtol=0.0, atol=1e-12)
    assert np.allclose(s, s_ref, rtol=0.0, atol=1e-12)
    assert np.allclose(x_est, x_ref, rtol=0.0, atol=1e-12)
    assert np.allclose(p_est, p_ref, rtol=0.0, atol=1e-10)
    assert np.array_equal(p_est, p_est.T)


def test_update_wraps_only_requested_angle_components() -> None:
    """角度分量的新息卷绕到 [-pi, pi]，未请求的分量保持原值。"""
    p = _psd_from([1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4])
    r = np.diag([1e-6, 1e-6])
    z = np.array([1.5 * np.pi, 1.5 * np.pi], dtype=np.float64)

    def observe(_state: np.ndarray) -> np.ndarray:
        return np.zeros(2)

    _, _, wrapped, _ = qiao_ukf.ukf_update(np.zeros(6), p, z, r, (True, False), observe)
    expected = np.arctan2(np.sin(z[0]), np.cos(z[0]))
    assert wrapped[0] == pytest.approx(expected, abs=1e-12)
    assert -np.pi <= wrapped[0] <= np.pi
    assert wrapped[1] == pytest.approx(1.5 * np.pi, abs=1e-12)

    _, _, unwrapped, _ = qiao_ukf.ukf_update(np.zeros(6), p, z, r, (False, False), observe)
    assert unwrapped[0] == pytest.approx(1.5 * np.pi, abs=1e-12)


def test_update_aligns_angle_sigma_points_across_branch_cut() -> None:
    """中心观测接近 +pi 且 Sigma 点落到 -pi 侧时，角度分量先折算到同一分支。

    qiao Rust 实现只卷绕新息，未折算 z_sigma。跨分支时 z_pred 与 dz 会带上
    约 2 pi 的偏差，新息协方差与增益失真。这里用局部线性的角度观测与解析
    卡尔曼滤波对照。
    """
    p = _psd_from([0.03, 0.01, 0.01, 1e-3, 1e-3, 1e-3])
    x = np.array([np.pi - 0.02, 0.0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    r = np.diag([1e-4, 1e-4])
    z = np.array([np.pi - 0.015, 0.005], dtype=np.float64)

    def observe(state: np.ndarray) -> np.ndarray:
        return np.array(
            [
                math.atan2(math.sin(state[0]), math.cos(state[0])),
                math.atan2(math.sin(state[1]), math.cos(state[1])),
            ],
            dtype=np.float64,
        )

    sigma = qiao_ukf.generate_sigma_points(x, p)
    center_observation = observe(sigma[0])
    crossing_observation = observe(sigma[1])
    assert center_observation[0] > 3.0
    assert crossing_observation[0] < -3.0

    x_est, p_est, innovation, s = qiao_ukf.ukf_update(x, p, z, r, (True, True), observe)
    assert s[0, 0] > 0.0
    assert s[1, 1] > 0.0
    assert np.linalg.det(s) > 0.0

    h = np.zeros((2, 6))
    h[0, 0] = 1.0
    h[1, 1] = 1.0
    s_ref = h @ p @ h.T + r
    k_ref = p @ h.T @ np.linalg.inv(s_ref)
    innovation_ref = z - h @ x
    x_ref = x + k_ref @ innovation_ref
    p_ref = (np.eye(6) - k_ref @ h) @ p

    assert np.allclose(innovation, innovation_ref, rtol=0.0, atol=1e-12)
    assert np.allclose(s, s_ref, rtol=0.0, atol=1e-12)
    assert np.allclose(x_est, x_ref, rtol=0.0, atol=1e-12)
    assert np.allclose(p_est, p_ref, rtol=0.0, atol=1e-10)
    assert np.array_equal(p_est, p_est.T)


def test_q_discrete_white_noise_block_structure_and_units() -> None:
    """Q 按连续白噪声加速度块结构构造，并正确做 km/s^2 到无量纲的换算。"""
    sa_km_s2 = 2.0e-9
    dt = 0.7
    tu_s = 1000.0
    lu_km = 400_000.0
    q = qiao_ukf.q_discrete_white_noise(sa_km_s2, dt, tu_s, lu_km)

    sa = sa_km_s2 * tu_s**2 / lu_km
    s2 = sa * sa
    identity = np.eye(3)
    expected = np.block(
        [
            [s2 * dt**3 / 3.0 * identity, s2 * dt**2 / 2.0 * identity],
            [s2 * dt**2 / 2.0 * identity, s2 * dt * identity],
        ]
    )
    assert np.allclose(q, expected, rtol=1e-14, atol=1e-30)
    assert np.array_equal(q, q.T)
    assert np.all(np.linalg.eigvalsh(q) >= -1e-30)
    assert np.allclose(qiao_ukf.q_discrete_white_noise(sa_km_s2, 0.0, tu_s, lu_km), 0.0)


def test_q_discrete_white_noise_uses_qiao_units_by_default() -> None:
    """默认单位取 qiao 的 TU 与 LU，与无量纲构造逐位一致。"""
    q = qiao_ukf.q_discrete_white_noise(1e-9, 0.5)
    sa = 1e-9 * qiao_ukf.TU_S**2 / qiao_ukf.LU_KM
    expected = qiao_ukf.q_discrete_normalized(sa, 0.5)
    assert np.array_equal(q, expected)


_SYNTHETIC_GOLDEN = """\
# 合成 golden，仅用于解析测试
META seed=7 pred_days=3 sa_eph=1e-9 sa_param=2e-9 alpha=0.5 beta=2 kappa=0

TRUTH 2
0.0 0.1 0.2 0.3 0.4 0.5 0.6
1.0 0.2 0.3 0.4 0.5 0.6 0.7
OBS 2
1 0.0 0 1.0 2.0 0.01 0.02
2 0.5 1 3.0 4.0 0.03 0.04
X0 0.1 0.2 0.3 0.4 0.5 0.6
EPH 2
0.0 0.1 0.2 0.3 0.4 0.5 0.6 1.0 2.0 3.0 4.0
0.5 0.2 0.3 0.4 0.5 0.6 0.7 5.0 6.0 7.0 8.0
EPH_PRED 1
1.0 9.0
EPH_DIV 1 2.5 0.1
PARAM 1
0.5 0.2 0.3 0.4 0.5 0.6 0.7 5.0 6.0 7.0 8.0
PARAM_PRED 1
1.0 9.0
PARAM_DIV 0 NaN 0.2
"""


def test_load_golden_parses_sections(tmp_path: Path) -> None:
    """golden 解析器读取 META、TRUTH、OBS、X0、EPH 与 PARAM 各段。"""
    path = tmp_path / "golden.txt"
    path.write_text(_SYNTHETIC_GOLDEN, encoding="utf-8")
    golden = qiao_ukf.load_golden(path)

    assert golden.seed == 7
    assert golden.pred_days == pytest.approx(3.0)
    assert golden.sa_eph_km_s2 == pytest.approx(1e-9)
    assert golden.sa_param_km_s2 == pytest.approx(2e-9)
    assert golden.params == qiao_ukf.UkfParams()
    assert golden.truth_t.shape == (2,)
    assert golden.truth_x.shape == (2, 6)
    assert golden.x0.shape == (6,)
    assert len(golden.observations) == 2
    assert golden.observations[1].station == 1
    assert np.array_equal(golden.observations[0].z, np.array([1.0, 2.0]))
    assert np.array_equal(golden.observations[0].r_sigma, np.array([0.01, 0.02]))
    assert [run.tag for run in golden.runs] == ["EPH", "PARAM"]

    eph = golden.runs[0]
    assert eph.t.shape == (2,)
    assert eph.x.shape == (2, 6)
    assert eph.pred_t.shape == (1,)
    assert eph.pred_err_km[0] == pytest.approx(9.0)
    assert eph.diverged is True
    assert eph.diverge_day == pytest.approx(2.5)
    assert golden.runs[1].diverged is False
    assert np.isnan(golden.runs[1].diverge_day)


def test_load_golden_rejects_unknown_section(tmp_path: Path) -> None:
    """未知段头直接报错，避免静默忽略错位的数据。"""
    path = tmp_path / "bad.txt"
    path.write_text(
        "TRUTH 1\n0 0 0 0 0 0 0\nX0 0 0 0 0 0 0\nBOGUS 1\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="未知段头"):
        qiao_ukf.load_golden(path)


@requires_golden
def test_qiao_golden_metadata_and_observation_schedule() -> None:
    """检查 golden 的 META 输入、观测序列与离散 Q。

    golden 是 ADR 0055 的 ⑦ 类结果性数据，只在设置 ``QIAO_UKF_GOLDEN``
    时运行。这里只断言场景输入与 Q 构造，不对结果列作断言。
    """
    assert _GOLDEN_PATH is not None
    golden = qiao_ukf.load_golden(_GOLDEN_PATH)

    assert golden.seed == 20260101
    assert golden.pred_days == pytest.approx(10.0)
    assert golden.sa_eph_km_s2 == pytest.approx(1e-9)
    assert golden.sa_param_km_s2 == pytest.approx(1e-9)
    assert golden.params == qiao_ukf.UkfParams()
    assert golden.x0.shape == (6,)
    assert len(golden.observations) == 9

    arcsecond = np.pi / 648_000.0
    for observation in golden.observations:
        if observation.station in (2, 3):
            assert np.allclose(observation.r_sigma, arcsecond, rtol=0.0, atol=1e-18)
        elif observation.station in (0, 1):
            assert observation.r_sigma[0] == pytest.approx(0.005)
            assert observation.r_sigma[1] == pytest.approx(0.005 / 60.0)
        else:
            raise AssertionError(f"未知测站编号 {observation.station}")

    assert [run.tag for run in golden.runs] == ["EPH", "PARAM"]

    wm, wc = qiao_ukf.weight_calculate(golden.params)
    assert wm[0] == pytest.approx(-3.0, abs=1e-15)
    assert wc[0] == pytest.approx(-0.25, abs=1e-15)

    times = np.asarray([item.t for item in golden.observations])
    assert np.all(np.diff(times) >= 0.0)
    intervals = qiao_ukf.observation_intervals(golden)
    assert intervals.shape == (8,)
    assert np.count_nonzero(intervals == 0.0) == 3

    for dt in intervals:
        q = qiao_ukf.q_discrete_white_noise(golden.sa_eph_km_s2, dt)
        assert q.shape == (6, 6)
        assert np.array_equal(q, q.T)
        assert np.all(np.linalg.eigvalsh(q) >= -1e-30)
