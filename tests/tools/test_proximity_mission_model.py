"""抵近观测任务模型与标称开环脚本的低阶回归（#961）。

用 CR3BP 周期轨道与小规模合成数据验证任务模型几何、模态分类、包络求解、
两脉冲拼接与走廊统计，不加载 SPICE 内核。全模型十周期算例留在研究脚本。
"""

from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.proximity.relative_dynamics import RelativeDynamics, TargetOrbit
from e2m2e.data.templates.enums import LVLHReference
from e2m2e.data.templates.seed import _DRO_SEED_X0
from e2m2e.data.types.orbit import Orbit
from e2m2e.status import ConvergenceState

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.proximity_mission_model import (  # noqa: E402
    MissionModel,
    _antisun_visibility,
    _relative_metrics,
    _scan_flyaround_phases,
    _target_states_at_times,
    classify_modal_pairs,
    evaluate_success,
    flyaround_positions,
    keep_out_violation_fraction,
    los_angles,
    modal_basis_from_stm,
    select_flyaround_phases,
    solve_flyaround_amplitudes,
    solve_transfer,
    synodic_velocity_increment_to_j2000,
    visibility_fraction,
)

_LU = 384400.0


def _dro_orbit() -> tuple[CR3BPDynamics, Orbit]:
    """返回地月 CR3BP 与一周期 DRO 采样轨道。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    orbit = _correct_dro(dynamics, _DRO_SEED_X0, None)
    assert orbit.period is not None
    period = float(orbit.period)
    grid = np.linspace(0.0, period, 201)
    states = np.asarray(
        dynamics.propagate(np.asarray(orbit.states[0], dtype=float), (0.0, period), t_eval=grid)[
            "states"
        ],
        dtype=float,
    )
    sampled = Orbit(states=states, times=grid, system=dynamics.system)
    sampled.period = period
    return dynamics, sampled


@pytest.mark.orchestration
def test_mission_model_window_and_minimum_distance() -> None:
    """十周期窗口按接近、绕飞与撤离分配，设计最小距离为禁入球两倍。"""
    model = MissionModel()
    model.validate()
    assert model.flyaround_periods == pytest.approx(8.0)
    assert model.minimum_distance_km == pytest.approx(0.2)
    assert model.corridor_deg == pytest.approx(60.0)
    assert model.corridor_scan_deg == (30.0, 45.0, 60.0, 75.0)


@pytest.mark.orchestration
def test_mission_model_rejects_nonpositive_flyaround() -> None:
    """接近与撤离占满窗口时没有绕飞段，模型校验应拒绝。"""
    model = MissionModel(periods=2.0, approach_periods=1.0, departure_periods=1.0)
    with pytest.raises(ValueError, match="绕飞时长"):
        model.validate()


@pytest.mark.orchestration
def test_mission_model_rejects_approach_inside_flyaround_scale() -> None:
    """接近距离不得小于绕飞面内尺度，否则几何不自洽。"""
    model = MissionModel(approach_km=0.5)
    with pytest.raises(ValueError, match="接近与撤离距离"):
        model.validate()


@pytest.mark.orchestration
def test_mission_model_rejects_duplicate_corridor_angles() -> None:
    """走廊扫描半角重复时拒绝，避免字典键与配置元组形状不一致。"""
    model = MissionModel(corridor_scan_deg=(45.0, 60.0, 60.0))
    with pytest.raises(ValueError, match="重复"):
        model.validate()


@pytest.mark.orchestration
def test_classify_modal_pairs_separates_planar_and_normal_modes() -> None:
    """DRO 单值矩阵的两个复对按 LVLH 位置内容分到面内与法向。"""
    dynamics, orbit = _dro_orbit()
    relative = RelativeDynamics(TargetOrbit(orbit), dynamics)
    rotation = relative.lvlh_rotation(0.0, LVLHReference.SECONDARY)
    period = float(orbit.period)
    monodromy = np.asarray(
        dynamics.propagate(
            np.asarray(orbit.states[0], dtype=float),
            (0.0, period),
            t_eval=[period],
            with_stm=True,
        )["stm"],
        dtype=float,
    )[-1]

    inplane, normal, pairs = classify_modal_pairs(monodromy, rotation)

    assert len(pairs) == 2
    assert abs(inplane.eigenvalue) == pytest.approx(1.0, abs=1e-9)
    assert abs(normal.eigenvalue) == pytest.approx(1.0, abs=1e-9)
    assert inplane.radial > normal.radial
    assert normal.normal > inplane.normal
    assert inplane.normal < 1e-6
    assert normal.radial < 1e-6


@pytest.mark.orchestration
def test_classify_modal_pairs_rejects_off_circle_pair() -> None:
    """模偏离单位圆的复对不是有界模态，应确定性拒绝。"""
    angle = 0.7
    unit = np.array(
        [[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]],
        dtype=float,
    )
    monodromy = np.zeros((6, 6))
    monodromy[0:2, 0:2] = 1.5 * unit
    monodromy[2:4, 2:4] = np.eye(2)
    monodromy[4:6, 4:6] = unit

    with pytest.raises(ValueError, match="单位圆"):
        classify_modal_pairs(monodromy, np.eye(3))


@pytest.mark.orchestration
def test_modal_basis_returns_to_initial_pair_after_one_period() -> None:
    """周期化模态基在整周期后回到特征向量实部与虚部。"""
    dynamics, orbit = _dro_orbit()
    relative = RelativeDynamics(TargetOrbit(orbit), dynamics)
    rotation = relative.lvlh_rotation(0.0, LVLHReference.SECONDARY)
    period = float(orbit.period)
    grid = np.linspace(0.0, period, 101)
    result = dynamics.propagate(
        np.asarray(orbit.states[0], dtype=float),
        (0.0, period),
        t_eval=grid,
        with_stm=True,
    )
    stm = np.asarray(result["stm"], dtype=float)
    inplane, _, _ = classify_modal_pairs(stm[-1], rotation)

    u, v = modal_basis_from_stm(stm, grid, inplane.alpha, (inplane.a, inplane.b), period)

    np.testing.assert_allclose(u[-1], inplane.a, rtol=0.0, atol=1e-10)
    np.testing.assert_allclose(v[-1], inplane.b, rtol=0.0, atol=1e-10)
    np.testing.assert_allclose(u[0], inplane.a, rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(v[0], inplane.b, rtol=0.0, atol=1e-12)


def _synthetic_modes(
    period: float = 1.0,
) -> tuple[
    tuple[np.ndarray, np.ndarray],
    tuple[np.ndarray, np.ndarray],
    np.ndarray,
]:
    """构造周期为 period 的合成 LVLH 模态位置采样。"""
    modal_grid = np.linspace(0.0, period, 200)
    phase = 2.0 * np.pi * modal_grid / period
    zero = np.zeros_like(phase)
    positions_in = (
        np.column_stack([np.cos(phase), np.sin(phase), zero]),
        np.column_stack([-np.sin(phase), np.cos(phase), zero]),
    )
    positions_out = (
        np.column_stack([0.1 * np.cos(phase), zero, np.cos(phase)]),
        np.column_stack([zero, 0.1 * np.sin(phase), -np.sin(phase)]),
    )
    return positions_in, positions_out, modal_grid


@pytest.mark.orchestration
def test_solve_flyaround_amplitudes_hits_both_envelopes() -> None:
    """模态相位推进下，两维振幅迭代把面内与法向包络压到目标值。"""
    positions_in, positions_out, modal_grid = _synthetic_modes()
    period = 1.0
    times = np.linspace(0.0, 2.0, 400)

    amplitude_in, amplitude_out = solve_flyaround_amplitudes(
        positions_in,
        positions_out,
        modal_grid,
        period,
        times,
        alpha_in=2.4,
        alpha_out=1.5,
        phase_in=0.3,
        phase_out=1.1,
        target_inplane=1.0,
        target_normal=0.4,
    )
    planar, normal, _, _ = flyaround_positions(
        positions_in,
        positions_out,
        modal_grid,
        period,
        times,
        alpha_in=2.4,
        alpha_out=1.5,
        phase_in=0.3,
        phase_out=1.1,
        amplitude_in=amplitude_in,
        amplitude_out=amplitude_out,
    )

    assert float(planar.max()) == pytest.approx(1.0, rel=1e-5)
    assert float(normal.max()) == pytest.approx(0.4, rel=1e-5)


@pytest.mark.orchestration
def test_phase_selection_meets_minimum_distance_and_envelope() -> None:
    """相位扫描选出的设计满足最小距离下限，且振幅命中双包络。"""
    positions_in, positions_out, modal_grid = _synthetic_modes()
    period = 1.0
    times = np.linspace(0.0, 2.0, 400)

    phase_in, phase_out, amplitude_in, amplitude_out, minimum, visibility = select_flyaround_phases(
        positions_in,
        positions_out,
        modal_grid,
        period,
        times,
        alpha_in=2.4,
        alpha_out=1.5,
        target_inplane=1.0,
        target_normal=0.4,
        keep_out_margin=0.3,
        corridor_deg=60.0,
        scan_points=8,
    )

    assert minimum >= 0.3
    assert 0.0 <= visibility <= 1.0
    planar, normal, _, _ = flyaround_positions(
        positions_in,
        positions_out,
        modal_grid,
        period,
        times,
        alpha_in=2.4,
        alpha_out=1.5,
        phase_in=phase_in,
        phase_out=phase_out,
        amplitude_in=amplitude_in,
        amplitude_out=amplitude_out,
    )
    assert float(planar.max()) == pytest.approx(1.0, rel=1e-5)
    assert float(normal.max()) == pytest.approx(0.4, rel=1e-5)


@pytest.mark.orchestration
def test_phase_selection_matches_exhaustive_max_visibility() -> None:
    """选择规则应等于穷举候选中满足最小距离且可见比例最高的一项。"""
    positions_in, positions_out, modal_grid = _synthetic_modes()
    period = 1.0
    times = np.linspace(0.0, 2.0, 400)
    keyword = dict(
        alpha_in=2.4,
        alpha_out=1.5,
        target_inplane=1.0,
        target_normal=0.4,
        corridor_deg=60.0,
        scan_points=8,
    )

    records = _scan_flyaround_phases(
        positions_in, positions_out, modal_grid, period, times, **keyword
    )
    feasible = [record for record in records if record[4] >= 0.3]
    expected = max(feasible, key=lambda record: (record[5], record[4]))
    result = select_flyaround_phases(
        positions_in,
        positions_out,
        modal_grid,
        period,
        times,
        keep_out_margin=0.3,
        **keyword,
    )

    assert result[0] == pytest.approx(expected[0])
    assert result[1] == pytest.approx(expected[1])
    assert result[4] == pytest.approx(expected[4])
    assert result[5] == pytest.approx(expected[5])


@pytest.mark.orchestration
def test_los_angles_and_visibility_boundary() -> None:
    """视线夹角按参考方向计算，半角边界计入可见。"""
    los = np.array([[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]])
    reference = np.array([[1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 0.0]])

    angles = los_angles(los, reference)

    np.testing.assert_allclose(angles, [0.0, 45.0, 90.0], atol=1e-12)
    assert visibility_fraction([0.0, 45.0, 60.0, 90.0], 60.0) == pytest.approx(0.75)
    with pytest.raises(ValueError, match="零矢量"):
        los_angles(np.zeros((1, 3)), np.ones((1, 3)))


@pytest.mark.orchestration
def test_keep_out_violation_excludes_the_boundary() -> None:
    """距离恰好等于禁入球半径时不计入违约。"""
    fraction = keep_out_violation_fraction([0.05, 0.1, 0.1001, 0.2], 0.1)
    assert fraction == pytest.approx(0.25)
    assert keep_out_violation_fraction([0.1, 0.2], 0.1) == pytest.approx(0.0)


class _AntisunFrame:
    """最小帧接口，记录被查询的历元。"""

    et0 = 1000.0
    time_unit = 10.0

    def et(self, t: float) -> float:
        return self.et0 + float(t) * self.time_unit

    def to_j2000(self, state: np.ndarray, et: float) -> np.ndarray:
        return np.asarray(state, dtype=float)

    def to_j2000_matrix(self, et: float) -> np.ndarray:
        return np.eye(6)


class _AntisunSpice:
    """记录太阳查询历元的 SPICE 替身。"""

    def __init__(self) -> None:
        self.epochs: list[float] = []

    def get_body_state(self, body: str, et: float, frame: str, origin: str) -> np.ndarray:
        self.epochs.append(float(et))
        return np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0])


@pytest.mark.orchestration
def test_antisun_visibility_converts_tu_to_et() -> None:
    """会合系分支的反太阳查询先把 TU 换成 ET，不把 TU 当 ET 用。"""
    target = np.zeros((2, 6))
    relative = np.tile(np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0]), (2, 1))
    model = MissionModel(corridor_scan_deg=(60.0,))
    frame = _AntisunFrame()
    spice = _AntisunSpice()

    _antisun_visibility(target, relative, np.array([0.0, 2.0]), model, "synodic", frame, spice)

    assert spice.epochs == [1000.0, 1020.0]


@pytest.mark.orchestration
def test_target_states_use_seed_at_first_node() -> None:
    """首节点直接取种子状态，其余节点按正向传播得到。"""
    dynamics, orbit = _dro_orbit()
    period = float(orbit.period)
    seed_state = np.asarray(orbit.states[0], dtype=float)
    times = np.array([0.0, 0.25 * period, period])

    states = _target_states_at_times(dynamics, seed_state, times)
    expected = np.asarray(
        dynamics.propagate(seed_state, (0.0, period), t_eval=[period])["states"],
        dtype=float,
    )[-1]

    np.testing.assert_allclose(states[0], seed_state, rtol=0.0, atol=0.0)
    np.testing.assert_allclose(states[-1], expected, rtol=0.0, atol=1e-12)


@pytest.mark.orchestration
def test_success_flags_separate_design_and_actual_replay() -> None:
    """线性设计达标不代表实际复飞达标，两个判据分开返回。"""
    model = MissionModel()
    plan = SimpleNamespace(dvs_synodic=np.zeros((4, 3)))
    design = SimpleNamespace(max_inplane_km=1.0, max_normal_km=0.4, min_distance_km=0.21)
    actual_pass = SimpleNamespace(
        flyaround_max_inplane_km=1.05,
        flyaround_max_normal_km=0.42,
        flyaround_min_distance_km=0.21,
        terminal_relative_lvlh=np.array([50.0, 0.1, 0.0, 0.0, 0.0, 0.0]),
        terminal_velocity_m_s=0.37,
        keep_out_violation_fraction=0.0,
    )
    actual_fail = SimpleNamespace(
        flyaround_max_inplane_km=5.15,
        flyaround_max_normal_km=0.50,
        flyaround_min_distance_km=0.186,
        terminal_relative_lvlh=np.array([50.1, 0.1, 0.0, 0.0, 0.0, 0.0]),
        terminal_velocity_m_s=0.37,
        keep_out_violation_fraction=0.0,
    )
    transverse_fail = SimpleNamespace(
        flyaround_max_inplane_km=1.05,
        flyaround_max_normal_km=0.42,
        flyaround_min_distance_km=0.21,
        terminal_relative_lvlh=np.array([50.0, 2.0, 0.0, 0.0, 0.0, 0.0]),
        terminal_velocity_m_s=0.37,
        keep_out_violation_fraction=0.0,
    )

    assert evaluate_success(model, design, actual_pass, plan) == (True, True)
    design_ok, nominal_ok = evaluate_success(model, design, actual_fail, plan)
    assert design_ok is True
    assert nominal_ok is False
    design_ok, nominal_ok = evaluate_success(model, design, transverse_fail, plan)
    assert design_ok is True
    assert nominal_ok is False


@pytest.mark.orchestration
def test_relative_metrics_flyaround_envelope_only_uses_window() -> None:
    """绕飞包络只统计绕飞窗口，且面内与法向不互换。"""
    model = MissionModel()
    mu = 0.012150585350562453
    moon = np.array([1.0 - mu, 0.0, 0.0])
    target_state = np.concatenate([moon + np.array([0.1, 0.0, 0.0]), [0.0, 0.5, 0.0]])
    target = np.tile(target_state, (4, 1))
    relative = np.array(
        [
            [10.0, 0.0, 5.0, 0.0, 0.0, 0.0],
            [0.1, 1.0, 0.4, 0.0, 0.0, 0.0],
            [0.1, 0.6, 0.3, 0.0, 0.0, 0.0],
            [20.0, 0.0, 8.0, 0.0, 0.0, 0.0],
        ]
    )
    tracker = target + relative

    metrics = _relative_metrics(
        target,
        tracker,
        np.array([0.0, 1.0, 2.0, 3.0]),
        model,
        characteristic_length_km=1.0,
        mu=mu,
        t1=1.0,
        t2=2.0,
        terminal_relative_lvlh=np.zeros(6),
        terminal_distance_km=0.0,
        frame=None,
        spice=None,
        coordinates="synodic",
    )

    assert metrics.flyaround_max_inplane_km == pytest.approx(np.hypot(0.1, 1.0))
    assert metrics.flyaround_max_normal_km == pytest.approx(0.4)
    assert metrics.flyaround_min_distance_km == pytest.approx(np.linalg.norm([0.1, 0.6, 0.3]))
    assert metrics.flyaround_max_inplane_km < 2.0


@pytest.mark.orchestration
def test_solve_transfer_hits_the_end_position_and_velocity() -> None:
    """两脉冲解在相对 STM 下命中末位置，到达速度用于计算到达脉冲。"""
    dynamics, orbit = _dro_orbit()
    relative = RelativeDynamics(TargetOrbit(orbit), dynamics)
    period = float(orbit.period)
    start = np.array([1.0 / _LU, 0.0, 0.0])
    end = np.array([0.0, 0.5 / _LU, 0.2 / _LU])
    end_velocity = np.array([1e-6, 0.0, 0.0])

    solution = solve_transfer(
        orbit,
        dynamics,
        start,
        np.zeros(3),
        end,
        end_velocity,
        0.0,
        0.5 * period,
    )

    assert solution.status is ConvergenceState.CONVERGED
    assert solution.departure_dv == pytest.approx(solution.post_impulse_velocity)
    assert solution.arrival_dv == pytest.approx(end_velocity - solution.arrival_velocity)
    _, states, _ = relative.propagate_with_stm(
        np.concatenate([start, solution.departure_dv]), (0.0, 0.5 * period)
    )
    np.testing.assert_allclose(states[-1][:3], end, rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(states[-1][3:], solution.arrival_velocity, rtol=0.0, atol=1e-12)


@pytest.mark.orchestration
def test_synodic_velocity_increment_uses_velocity_block() -> None:
    """会合系速度增量只乘 6x6 线性映射的速度块。"""

    class _Frame:
        matrix = np.arange(36, dtype=float).reshape(6, 6)

        def to_j2000_matrix(self, et: float) -> np.ndarray:
            assert et == pytest.approx(12.5)
            return self.matrix

    dv = np.array([1.0, -2.0, 0.5])
    result = synodic_velocity_increment_to_j2000(_Frame(), 12.5, dv)
    np.testing.assert_allclose(result, _Frame.matrix[3:, 3:] @ dv)
