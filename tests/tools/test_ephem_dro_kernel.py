"""星历 DRO 数值内核的回归（#990）。

内核只读 DE430 的 SPK 类型 2 记录，不经过 SPICE。测试按研究包 dm_selftest 的
六项检查组织：星历一致性、积分器对比、STM 辛性与差分对照、前后向往返、月心距。
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from kernel_helpers import (  # noqa: E402
    de430_kernel_file,
    requires_de430,
    requires_native_symbols,
    requires_spice,
)

from scripts.research.ephem_dro_kernel import (  # noqa: E402
    DE430_EXTERNAL_BODIES,
    EXTERNAL_MU,
    LU,
    MU_EARTH,
    NODE_S,
    S46M_X0,
    TU,
    BatchIntegrator,
    De430Ephemeris,
    PointMassForceModel,
    main,
    run_selftest,
)

DAY_S = 86400.0
YEAR_S = 365.25 * DAY_S
#: DE430 的覆盖区间，TDB 秒（1549-12-31 至 2650-01-25）。
DE430_START_S = -14200747200.0
DE430_END_S = 20514081600.0


@pytest.fixture(scope="module")
def ephemeris() -> De430Ephemeris:
    """DE430 记录，内核缺失时整模块跳过。"""
    path = de430_kernel_file()
    if path is None:
        pytest.skip("DE430 kernel (de430.bsp) not available")
    return De430Ephemeris.from_file(path)


@requires_de430
@pytest.mark.data
def test_split_and_double_epoch_agree_near_j2000(ephemeris: De430Ephemeris) -> None:
    """分裂历元与单一双精度历元在 J2000 附近一致，量级与研究包自检相同。"""
    node_et = (2 * np.arange(-5, 6) - 0.5) * DAY_S
    offset = 0.7 * DAY_S
    split = ephemeris.evaluate_split(node_et, np.full(node_et.shape, offset))
    double = ephemeris.evaluate_double(node_et + offset)

    rel = np.abs(split.positions - double.positions) / np.maximum(np.abs(double.positions), 1e-3)
    assert rel.max() < 1e-14
    rel_v = np.abs(split.velocities - double.velocities) / np.maximum(
        np.abs(double.velocities), 1e-3
    )
    assert rel_v.max() < 1e-14


def _node_near(et_s: float) -> float:
    """离 ``et_s`` 最近的 2 天节点 ET = (2m - 0.5) 天，s。"""
    return round((et_s + 0.5 * DAY_S) / NODE_S) * NODE_S - 0.5 * DAY_S


def _max_rel_diff(a: np.ndarray, b: np.ndarray) -> float:
    """研究包自检的相对差：逐元素除以 ``max(|b|, 1e-3)`` 后取最大值。"""
    return float(np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-3)))


@requires_de430
@pytest.mark.data
def test_split_and_double_epoch_agree_over_three_centuries(ephemeris: De430Ephemeris) -> None:
    """±300 年内，偏移可精确表示时两种求值一致，量级与研究包自检相同。"""
    nodes = np.array([_node_near(year * YEAR_S) for year in (-300, -150, 0, 150, 300)])
    # 0.75 s 在 |ET| < 2^51 s 时与整数节点相加不丢精度，两种求值面对同一个历元。
    offset = 0.75
    split = ephemeris.evaluate_split(nodes, offset)
    double = ephemeris.evaluate_double(nodes + offset)

    assert _max_rel_diff(split.positions, double.positions) < 1e-14
    assert _max_rel_diff(split.velocities, double.velocities) < 1e-14


@requires_de430
@pytest.mark.data
def test_split_epoch_difference_is_only_double_quantization(ephemeris: De430Ephemeris) -> None:
    """±300 年内，偏移不可精确表示时，两种求值之差不超过双精度历元的时间量化。"""
    nodes = np.array([_node_near(year * YEAR_S) for year in (-300, -150, 0, 150, 300)])
    offset = 0.1
    split = ephemeris.evaluate_split(nodes, offset)
    et = nodes + offset
    double = ephemeris.evaluate_double(et)

    # 单一双精度历元的舍入不超过半个 ulp，位置差因此不超过速率乘半个 ulp，
    # 速度差不超过加速度乘半个 ulp。加速度取 ±0.05 s 的中心差分，偏移留在段内。
    step = 0.05
    acc = (
        ephemeris.evaluate_split(nodes, offset + step).velocities
        - ephemeris.evaluate_split(nodes, offset - step).velocities
    ) / (2.0 * step)
    half_ulp = 0.5 * np.spacing(np.abs(et))
    speed = np.linalg.norm(double.velocities, axis=-1) / TU
    acc_norm = np.linalg.norm(acc, axis=-1)
    bound_pos = 1.01 * (speed * half_ulp[:, None])[..., None]
    bound_pos = bound_pos + 4e-15 * np.maximum(np.abs(double.positions), 1e-3)
    bound_vel = 1.01 * (acc_norm * half_ulp[:, None])[..., None]
    bound_vel = bound_vel + 4e-15 * np.maximum(np.abs(double.velocities), 1e-3)
    assert np.all(np.abs(split.positions - double.positions) <= bound_pos)
    assert np.all(np.abs(split.velocities - double.velocities) <= bound_vel)


@requires_de430
@pytest.mark.data
def test_boundary_epochs(ephemeris: De430Ephemeris) -> None:
    """覆盖起点、末条记录末端与记录边界上的历元都可求值。"""
    assert ephemeris.coverage == (DE430_START_S, DE430_END_S)

    # 覆盖起点：第一个节点段 [start, start + 2 d]。
    split = ephemeris.evaluate_split(DE430_START_S, np.array([0.0, NODE_S]))
    double = ephemeris.evaluate_double(np.array([DE430_START_S, DE430_START_S + NODE_S]))
    assert _max_rel_diff(split.positions, double.positions) < 1e-14

    # 覆盖终点：最后一个完整节点段 [end - 2 d, end]，偏移到段末时 x = 1。
    split = ephemeris.evaluate_split(DE430_END_S - NODE_S, np.array([0.0, NODE_S]))
    double = ephemeris.evaluate_double(np.array([DE430_END_S - NODE_S, DE430_END_S]))
    assert _max_rel_diff(split.positions, double.positions) < 1e-14

    # 记录边界上的节点：偏移为 0 时取边界之后的那条记录。
    boundary = DE430_START_S + 40.0 * DAY_S
    split = ephemeris.evaluate_split(boundary, 0.0)
    double = ephemeris.evaluate_double(boundary)
    assert _max_rel_diff(split.positions, double.positions) < 1e-14


@requires_de430
@pytest.mark.data
def test_epoch_outside_coverage_or_off_grid_is_rejected(ephemeris: De430Ephemeris) -> None:
    """节点不是整数秒、节点段跨记录边界或历元超出覆盖时报错。"""
    with pytest.raises(ValueError, match="整数秒"):
        ephemeris.evaluate_split(DE430_START_S + 0.5, 0.0)
    # (2m + 0.5) 天的节点段跨月球 4 天记录的边界。
    with pytest.raises(ValueError, match="跨记录边界"):
        ephemeris.evaluate_split(DE430_START_S + 3.0 * DAY_S, 0.0)
    with pytest.raises(ValueError, match="超出"):
        ephemeris.evaluate_split(DE430_END_S, 0.0)
    with pytest.raises(ValueError, match="超出"):
        ephemeris.evaluate_double(DE430_END_S + 1.0)
    with pytest.raises(ValueError, match="超出"):
        ephemeris.evaluate_double(DE430_START_S - 1.0)


@requires_de430
@pytest.mark.data
def test_double_epoch_rejects_nonzero_offset(ephemeris: De430Ephemeris) -> None:
    """单一双精度历元求值拒绝非零偏移，零偏移与分裂历元的非零偏移照常求值。"""
    evaluation = ephemeris.epoch_double(np.array([0.0, 3.0 * DAY_S]))
    nb = len(DE430_EXTERNAL_BODIES)

    with pytest.raises(ValueError, match="非零偏移"):
        evaluation.positions(1.0)
    with pytest.raises(ValueError, match="非零偏移"):
        evaluation.states(np.array([0.0, 1.0]))

    assert evaluation.positions(0.0).shape == (2, nb, 3)
    assert evaluation.states().positions.shape == (2, nb, 3)
    split = ephemeris.epoch((2 * np.arange(2) - 0.5) * DAY_S)
    assert split.positions(1.0).shape == (2, nb, 3)


@requires_de430
@requires_spice
@requires_native_symbols("spice_furnsh", "spice_spkezr", "spice_unload")
@pytest.mark.data
@pytest.mark.spice
def test_double_epoch_matches_spice(ephemeris: De430Ephemeris) -> None:
    """单一双精度历元的链式与 SPICE ``spkezr``（观测者 399）一致。"""
    from e2m2e.integrators import spice_furnsh, spice_spkezr, spice_unload

    path = str(ephemeris.path)
    spice_furnsh(path)
    try:
        ets = np.array([0.0, 1.0e8, -9.0e9, 2.0e10, 123456789.123])
        states = ephemeris.evaluate_double(ets)
        for i, et in enumerate(ets):
            for b, body in enumerate(DE430_EXTERNAL_BODIES):
                state, _lt = spice_spkezr(str(body.target), float(et), "J2000", "NONE", "399")
                pos_km = states.positions[i, b] * LU
                vel_kms = states.velocities[i, b] * LU / TU
                scale = max(float(np.linalg.norm(state[:3])), 1.0)
                assert np.all(np.abs(pos_km - state[:3]) < 1e-14 * scale)
                assert np.all(
                    np.abs(vel_kms - state[3:])
                    < 1e-13 * max(float(np.linalg.norm(state[3:])), 1e-3)
                )
    finally:
        spice_unload(path)


# ---------------------------------------------------------------------------
# 力模型：点质量直接项、间接项与变分矩阵
# ---------------------------------------------------------------------------


def _synthetic_bodies() -> np.ndarray:
    """十个外部天体的合成位置（LU），量级取地月距离与日地距离。"""
    return np.array(
        [
            [1.0, 0.05, 0.02],
            [389.0, 12.0, -4.0],
            [-180.0, 60.0, 20.0],
            [-170.0, 55.0, 18.0],
            [200.0, -140.0, -30.0],
            [-700.0, -300.0, -110.0],
            [1300.0, 800.0, 250.0],
            [2700.0, 1200.0, 400.0],
            [4300.0, -900.0, -300.0],
            [4900.0, -1300.0, -1100.0],
        ]
    )


def _potential(
    r: np.ndarray, bodies: np.ndarray, mu_earth: float, external_mu: np.ndarray
) -> float:
    """单位质量的势：-mu_E/|r| - sum_b mu_b (1/|r - R_b| - r.R_b/|R_b|^3)。"""
    total = -mu_earth / np.linalg.norm(r)
    for mu_b, r_b in zip(external_mu, bodies, strict=True):
        total -= mu_b * (1.0 / np.linalg.norm(r - r_b) - float(r @ r_b) / np.linalg.norm(r_b) ** 3)
    return float(total)


@pytest.mark.force
def test_variational_matrix_matches_finite_difference() -> None:
    """6x6 变分矩阵与状态导数的中心差分一致。"""
    model = PointMassForceModel(MU_EARTH, EXTERNAL_MU)
    r = np.array([[-0.68, -0.62, -0.18]])
    bodies = _synthetic_bodies()[None, :, :]
    state = np.hstack([r, [[0.88, -0.88, -0.40]]])

    analytic = model.variational(r, bodies)[0]
    h = 1e-5
    fd = np.empty((6, 6))
    for j in range(6):
        e = np.zeros(6)
        e[j] = h
        fd[:, j] = (
            model.derivative(state + e, bodies)[0] - model.derivative(state - e, bodies)[0]
        ) / (2.0 * h)

    assert np.linalg.norm(fd - analytic) / np.linalg.norm(analytic) < 1e-8


@pytest.mark.force
def test_acceleration_is_negative_gradient_of_potential() -> None:
    """加速度是势的负梯度，势含直接项与间接项。"""
    model = PointMassForceModel(MU_EARTH, EXTERNAL_MU)
    r = np.array([[-0.68, -0.62, -0.18]])
    bodies = _synthetic_bodies()

    acc = model.acceleration(r, bodies[None, :, :])[0]
    # 势的量级由太阳项决定（约 850 LU^2/TU^2），差分步长取截断误差与舍入误差的平衡点。
    h = 5e-5
    grad = np.empty(3)
    for j in range(3):
        e = np.zeros(3)
        e[j] = h
        plus = _potential(r[0] + e, bodies, MU_EARTH, EXTERNAL_MU)
        minus = _potential(r[0] - e, bodies, MU_EARTH, EXTERNAL_MU)
        grad[j] = (plus - minus) / (2.0 * h)

    assert np.linalg.norm(-grad - acc) / np.linalg.norm(acc) < 1e-8


@pytest.mark.force
def test_far_body_direct_and_indirect_terms_leave_tidal_acceleration() -> None:
    """远处天体的直接项与间接项相消，剩下潮汐加速度。"""
    mu_b = 1.0
    model = PointMassForceModel(0.0, [mu_b])
    r_b = np.array([[1.0e5, 0.0, 0.0]])
    r = np.array([[0.3, -0.5, 0.2]])

    acc = model.acceleration(r, r_b)[0]
    r_hat = r_b[0] / np.linalg.norm(r_b[0])
    tidal = -mu_b * (r[0] - 3.0 * float(r[0] @ r_hat) * r_hat) / np.linalg.norm(r_b[0]) ** 3

    # 潮汐近似省掉的下一阶项相对潮汐项是 r/R 量级。
    assert np.linalg.norm(acc - tidal) / np.linalg.norm(tidal) < 1e-5


# ---------------------------------------------------------------------------
# 积分器：GBS 外推、STM、前后向与批量
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def integrator(ephemeris: De430Ephemeris) -> BatchIntegrator:
    """默认设置的积分器：宏步长 0.125 天，子步序列 2、4、6、8、10。"""
    return BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)


def _symplectic_defect(phi: np.ndarray) -> float:
    """相对辛缺陷 ||Phi^T J Phi - J||_F / ||Phi||_F^2。"""
    j = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])
    return float(np.linalg.norm(phi.T @ j @ phi - j) / np.linalg.norm(phi) ** 2)


@requires_de430
@pytest.mark.integrator
def test_single_segment_stm_is_symplectic(integrator: BatchIntegrator) -> None:
    """单个 2 天节点段的 STM 相对辛缺陷不超过 1e-14。"""
    t0 = -0.5 * DAY_S / TU
    t1 = 1.5 * DAY_S / TU
    _x, phi = integrator.integrate(S46M_X0, t0, t1, with_stm=True)

    assert phi is not None
    assert _symplectic_defect(phi[0]) <= 1e-14


@requires_de430
@pytest.mark.integrator
def test_ten_day_propagation_matches_variable_step_integrator(integrator: BatchIntegrator) -> None:
    """10 天传播与独立变步长积分器（DOP853）的位置差在研究包自检量级内。"""
    t1 = 10.0 * DAY_S / TU
    x_gbs, _ = integrator.integrate(S46M_X0, 0.0, t1)

    sol = solve_ivp(
        lambda t, y: integrator.rhs_at(t, y[None, :])[0],
        (0.0, t1),
        S46M_X0,
        method="DOP853",
        rtol=2.3e-14,
        atol=1e-16,
        max_step=0.05,
    )

    assert sol.success
    assert np.linalg.norm(x_gbs[0, :3] - sol.y[:3, -1]) * LU < 1e-6


@requires_de430
@pytest.mark.integrator
def test_forward_backward_round_trip(integrator: BatchIntegrator) -> None:
    """前向 10 天再后向 10 天回到起点，位置差不超过 1e-8 km。"""
    t1 = 10.0 * DAY_S / TU
    x1, _ = integrator.integrate(S46M_X0, 0.0, t1)
    x0, _ = integrator.integrate(x1, t1, 0.0)

    assert np.linalg.norm(x0[0, :3] - S46M_X0[:3]) * LU <= 1e-8


@requires_de430
@pytest.mark.integrator
def test_batch_matches_column_by_column(integrator: BatchIntegrator) -> None:
    """批量积分与逐列积分一致，覆盖前向、后向与节点上起步。"""
    rng = np.random.default_rng(990)
    states = S46M_X0 + 1e-3 * rng.standard_normal((4, 6))
    day = DAY_S / TU
    cases = (
        (0.0, 3.0 * day),  # 前向，起点不在节点上
        (0.0, -2.5 * day),  # 后向
        (1.5 * day, 5.0 * day),  # 节点上起步，前向跨两个节点段
        (1.5 * day, -1.0 * day),  # 节点上起步，后向跨一个节点段
    )
    for t0, t1 in cases:
        batch_x, batch_phi = integrator.integrate(states, t0, t1, with_stm=True)
        for i in range(states.shape[0]):
            single_x, single_phi = integrator.integrate(states[i], t0, t1, with_stm=True)
            assert np.array_equal(batch_x[i], single_x[0])
            assert batch_phi is not None and single_phi is not None
            assert np.array_equal(batch_phi[i], single_phi[0])


@requires_de430
@pytest.mark.integrator
def test_zero_length_interval_returns_input(integrator: BatchIntegrator) -> None:
    """起止时刻相同时原样返回，STM 为单位阵。"""
    x, phi = integrator.integrate(S46M_X0, 0.0, 0.0, with_stm=True)

    assert np.array_equal(x[0], S46M_X0)
    assert phi is not None
    assert np.array_equal(phi[0], np.eye(6))


@requires_de430
@pytest.mark.integrator
def test_segments_match_integrate_from_each_node(integrator: BatchIntegrator) -> None:
    """各段从自己的节点历元积分到段末，与逐段调用 ``integrate`` 的结果一致。"""
    rng = np.random.default_rng(991)
    m = np.arange(-3, 4)
    node_et = (2 * m - 0.5) * DAY_S
    states = S46M_X0 + 1e-3 * rng.standard_normal((m.size, 6))
    day = DAY_S / TU

    result = integrator.integrate_segments(node_et, states, with_stm=True)

    assert result.states.shape == (m.size, 6)
    assert result.stm is not None and result.stm.shape == (m.size, 6, 6)
    assert result.samples is None and result.sample_stm is None
    for j in range(m.size):
        t0 = node_et[j] / TU
        x, phi = integrator.integrate(states[j], t0, t0 + 2.0 * day, with_stm=True)
        assert phi is not None
        assert np.max(np.abs(result.states[j] - x[0])) <= 1e-13
        assert np.max(np.abs(result.stm[j] - phi[0])) <= 1e-12


@requires_de430
@pytest.mark.integrator
def test_segment_samples_match_integrate_to_each_sample(integrator: BatchIntegrator) -> None:
    """段内保留步的状态与 STM 等于积分到该时刻的结果。"""
    node_et = (2 * np.arange(-1, 2) - 0.5) * DAY_S
    states = np.tile(S46M_X0, (node_et.size, 1))
    day = DAY_S / TU

    result = integrator.integrate_segments(node_et, states, with_stm=True, keep=(4, 8, 12, 16))

    assert result.samples is not None and result.samples.shape == (4, node_et.size, 6)
    assert result.sample_stm is not None and result.sample_stm.shape == (4, node_et.size, 6, 6)
    for j in range(node_et.size):
        for k in range(4):
            t0 = node_et[j] / TU
            x, phi = integrator.integrate(S46M_X0, t0, t0 + (k + 1) * 0.5 * day, with_stm=True)
            assert phi is not None
            assert np.max(np.abs(result.samples[k, j] - x[0])) <= 1e-13
            assert np.max(np.abs(result.sample_stm[k, j] - phi[0])) <= 1e-12
        assert np.max(np.abs(result.samples[3, j] - result.states[j])) <= 1e-13


@pytest.mark.integrator
def test_segments_reject_invalid_requests(ephemeris: De430Ephemeris) -> None:
    """宏步长不整除节点段、保留步越界或状态与节点数不符时报错。"""
    force = PointMassForceModel(MU_EARTH, EXTERNAL_MU)
    node_et = np.array([-0.5 * DAY_S])

    with pytest.raises(ValueError, match="整除"):
        BatchIntegrator(force, ephemeris, macro_days=0.3).integrate_segments(node_et, S46M_X0)
    with pytest.raises(ValueError, match="保留步"):
        BatchIntegrator(force, ephemeris).integrate_segments(node_et, S46M_X0, keep=(0, 4))
    with pytest.raises(ValueError, match="保留步"):
        BatchIntegrator(force, ephemeris).integrate_segments(node_et, S46M_X0, keep=(17,))
    with pytest.raises(ValueError, match="形状"):
        BatchIntegrator(force, ephemeris).integrate_segments(node_et, np.zeros((2, 6)))


@pytest.mark.integrator
def test_invalid_integrator_settings_are_rejected(ephemeris: De430Ephemeris) -> None:
    """子步序列不严格递增或宏步长不为正时报错。"""
    force = PointMassForceModel(MU_EARTH, EXTERNAL_MU)
    with pytest.raises(ValueError, match="子步序列"):
        BatchIntegrator(force, ephemeris, sequence=(2, 4, 4, 8))
    with pytest.raises(ValueError, match="子步序列"):
        BatchIntegrator(force, ephemeris, sequence=(2, 0, 4))
    with pytest.raises(ValueError, match="宏步长"):
        BatchIntegrator(force, ephemeris, macro_days=0.0)


# ---------------------------------------------------------------------------
# 自检入口
# ---------------------------------------------------------------------------


@requires_de430
@pytest.mark.orchestration
def test_selftest_reports_every_check(capsys: pytest.CaptureFixture[str]) -> None:
    """自检入口无参数运行，返回逐项实测值与判定，命令行输出包含每一项。"""
    report = run_selftest()

    assert report.passed
    assert [check.name for check in report.checks] == [
        "eph_split_vs_double",
        "moon_distance_j2000_km",
        "gbs_vs_variable_step_km",
        "gbs_settings_km",
        "stm_symplectic_rel",
        "stm_vs_finite_diff",
        "round_trip_km",
        "moon_distance_min_km",
        "moon_distance_max_km",
    ]
    assert all(math.isfinite(check.value) for check in report.checks)

    assert main(["--selftest"]) == 0
    out = capsys.readouterr().out
    for check in report.checks:
        assert check.description in out
