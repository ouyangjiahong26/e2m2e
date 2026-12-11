"""多脉冲相对运动编排与参考几何测试（#833）。

几何断言按定义验收：圆上的点在 LVLH 系内落到给定圆心、半径与法平面，
安全转移参考曲线的端点、长度线性插值与安全距离按论文式(14)(15) 复核。
多脉冲解验证节点命中、脉冲拼接约定与分段轨迹重建。

论文算例（杨驰航等，航空学报 2023 年 44 卷 5 期 326563 的 4.2 节）报告
2 d 总脉冲 0.097 m/s、燃耗最小值 0.046 m/s。论文数值是他人仿真输出
（结果性，ADR 0055），不在断言里当 oracle。本文件固定仓库复现值并
记录与论文的差异。
"""

from __future__ import annotations

import numpy as np
import pytest

from e2m2e.algorithm.proximity import (
    RelativeDynamics,
    TargetOrbit,
    circular_reference_nodes,
    multi_impulse_relative,
    safe_transfer_reference_nodes,
)
from e2m2e.data.templates.enums import LVLHReference
from e2m2e.data.types.orbit import Orbit

pytestmark = pytest.mark.orchestration

#: 两点安全转移算例的端点（km），论文 4.2 节。
_R0_KM = np.array([-3.0, 1.0, 2.0])
_RF_KM = np.array([1.0, 2.0, -2.0])


@pytest.fixture(scope="module")
def dro21_extended(dro21_raw):
    """2:1 DRO 与地月动力学，目标轨道按 3 个周期采样以便覆盖长转移。"""
    orbit, dynamics = dro21_raw
    period = float(orbit.period)
    times = np.linspace(0.0, 3.0 * period, 6001)
    result = dynamics.propagate(orbit.states[0], (0.0, 3.0 * period), t_eval=times)
    extended = Orbit(
        states=np.asarray(result["states"], dtype=float),
        times=np.asarray(result["time"], dtype=float),
        system=dynamics.system,
    )
    # 三周期采样会被零交叉估计成别的周期，显式保留轨道周期。
    extended.period = period
    return extended, dynamics


def _lvlh_positions(
    nodes: np.ndarray,
    times: np.ndarray,
    orbit: Orbit,
    dynamics,
    reference: LVLHReference = LVLHReference.SECONDARY,
) -> np.ndarray:
    """把会合系节点位置转回 LVLH 系位置。"""
    relative = RelativeDynamics(TargetOrbit(orbit), dynamics)
    return np.array(
        [
            relative.to_lvlh(np.concatenate([node, np.zeros(3)]), float(t), reference=reference)[0]
            for node, t in zip(nodes, times, strict=True)
        ]
    )


class TestCircularReferenceNodes:
    """LVLH 空间圆参考轨迹节点。"""

    def test_points_lie_on_circle(self, dro21_extended) -> None:
        """节点落回 LVLH 系后位于给定圆心、半径与法平面。"""
        orbit, dynamics = dro21_extended
        du = dynamics.system.DU
        period = float(orbit.period)
        times = 0.5 * period + np.linspace(0.0, 1.0, 9)
        normal = np.array([0.0, 1.0, 1.0]) / np.sqrt(2.0)
        center = np.array([0.5, -0.3, 0.2]) / du
        radius = 2.0 / du

        nodes = circular_reference_nodes(
            orbit,
            dynamics,
            times,
            normal=normal,
            radius=radius,
            center=center,
            reference=LVLHReference.SECONDARY,
        )
        lvlh = _lvlh_positions(nodes, times, orbit, dynamics)
        offset = lvlh - center

        np.testing.assert_allclose(np.linalg.norm(offset, axis=1), radius, rtol=1e-12)
        np.testing.assert_allclose(offset @ normal, 0.0, atol=1e-14)

        # 9 个节点覆盖一整圈，相邻节点夹角为 2 pi/8。
        dots = np.sum(offset[:-1] * offset[1:], axis=1) / radius**2
        np.testing.assert_allclose(dots, np.cos(np.pi / 4.0), rtol=1e-12)

    def test_phase_rotates_start_point(self, dro21_extended) -> None:
        """相位偏移在平面内旋转起点。"""
        orbit, dynamics = dro21_extended
        du = dynamics.system.DU
        times = 0.5 * float(orbit.period) + np.linspace(0.0, 1.0, 2)
        kwargs = dict(normal=np.array([0.0, 0.0, 1.0]), radius=1.0 / du)
        base = _lvlh_positions(
            circular_reference_nodes(orbit, dynamics, times, **kwargs), times, orbit, dynamics
        )
        shifted = _lvlh_positions(
            circular_reference_nodes(orbit, dynamics, times, phase=np.pi / 2.0, **kwargs),
            times,
            orbit,
            dynamics,
        )
        cos_angle = float(np.dot(base[0], shifted[0])) / (
            np.linalg.norm(base[0]) * np.linalg.norm(shifted[0])
        )
        assert abs(cos_angle) < 1e-10

    @pytest.mark.parametrize(
        ("kwargs", "match"),
        [
            ({"normal": np.zeros(3), "radius": 1.0}, "normal 不能为零向量"),
            ({"normal": np.array([0.0, 0.0, 1.0]), "radius": 0.0}, "半径必须为正"),
            (
                {"normal": np.array([0.0, 0.0, 1.0]), "radius": 1.0, "center": [0.0]},
                "center 形状",
            ),
        ],
    )
    def test_invalid_parameters(self, dro21_extended, kwargs, match) -> None:
        """法向量、半径与圆心非法时报错。"""
        orbit, dynamics = dro21_extended
        times = 0.5 * float(orbit.period) + np.array([0.0, 0.1])
        with pytest.raises(ValueError, match=match):
            circular_reference_nodes(orbit, dynamics, times, **kwargs)

    def test_times_must_strictly_increase(self, dro21_extended) -> None:
        """时刻非严格递增时报错。"""
        orbit, dynamics = dro21_extended
        times = np.array([1.0, 1.0])
        with pytest.raises(ValueError, match="严格递增"):
            circular_reference_nodes(
                orbit, dynamics, times, normal=np.array([0.0, 0.0, 1.0]), radius=1.0
            )


class TestSafeTransferReferenceNodes:
    """两点安全转移参考曲线节点。"""

    def _nodes(self, orbit, dynamics, times):
        du = dynamics.system.DU
        return safe_transfer_reference_nodes(
            orbit,
            dynamics,
            times,
            _R0_KM / du,
            _RF_KM / du,
            reference=LVLHReference.SECONDARY,
        )

    def test_endpoints_lengths_and_safety(self, dro21_extended) -> None:
        """端点命中、长度线性插值，全程距离不小于两端点较小者。"""
        orbit, dynamics = dro21_extended
        du = dynamics.system.DU
        times = 0.5 * float(orbit.period) + np.linspace(0.0, 0.46, 6)
        nodes = self._nodes(orbit, dynamics, times)
        lvlh = _lvlh_positions(nodes, times, orbit, dynamics)

        np.testing.assert_allclose(lvlh[0], _R0_KM / du, rtol=1e-12, atol=1e-15)
        np.testing.assert_allclose(lvlh[-1], _RF_KM / du, rtol=1e-12, atol=1e-15)

        fractions = np.linspace(0.0, 1.0, times.shape[0])
        expected = (1.0 - fractions) * np.linalg.norm(_R0_KM / du) + fractions * np.linalg.norm(
            _RF_KM / du
        )
        np.testing.assert_allclose(np.linalg.norm(lvlh, axis=1), expected, rtol=1e-12)
        assert (
            np.min(np.linalg.norm(lvlh, axis=1))
            >= min(np.linalg.norm(_R0_KM / du), np.linalg.norm(_RF_KM / du)) - 1e-15
        )

    def test_direction_stays_between_endpoints(self, dro21_extended) -> None:
        """方向始终位于两端点单位矢量的正锥内（沿短弧转移）。"""
        orbit, dynamics = dro21_extended
        times = 0.5 * float(orbit.period) + np.linspace(0.0, 0.46, 6)
        nodes = self._nodes(orbit, dynamics, times)
        lvlh = _lvlh_positions(nodes, times, orbit, dynamics)
        directions = lvlh / np.linalg.norm(lvlh, axis=1)[:, None]
        u0 = _R0_KM / np.linalg.norm(_R0_KM)
        uf = _RF_KM / np.linalg.norm(_RF_KM)
        normal = np.cross(u0, uf)
        normal = normal / np.linalg.norm(normal)

        np.testing.assert_allclose(directions @ normal, 0.0, atol=1e-12)
        # 方向按端点夹角等分作罗德里格旋转。
        theta = float(np.arccos(np.clip(np.dot(u0, uf), -1.0, 1.0)))
        steps = np.sum(directions[:-1] * directions[1:], axis=1)
        np.testing.assert_allclose(steps, np.cos(theta / 5.0), rtol=1e-12)

    def test_collinear_endpoints_give_straight_line(self, dro21_extended) -> None:
        """同向共线端点退化为直线（式(14)）。"""
        orbit, dynamics = dro21_extended
        du = dynamics.system.DU
        times = 0.5 * float(orbit.period) + np.linspace(0.0, 0.46, 5)
        r0 = np.array([-3.0, 1.0, 2.0]) / du
        rf = 2.0 * r0
        nodes = safe_transfer_reference_nodes(
            orbit, dynamics, times, r0, rf, reference=LVLHReference.SECONDARY
        )
        lvlh = _lvlh_positions(nodes, times, orbit, dynamics)
        fractions = np.linspace(0.0, 1.0, times.shape[0])
        expected = (1.0 - fractions)[:, None] * r0 + fractions[:, None] * rf
        np.testing.assert_allclose(lvlh, expected, rtol=1e-12, atol=1e-15)

    @pytest.mark.parametrize(
        ("r0", "rf", "match"),
        [
            (np.array([1.0, 0.0, 0.0]), np.array([-2.0, 0.0, 0.0]), "反向共线"),
            (np.zeros(3), np.array([1.0, 0.0, 0.0]), "非零"),
        ],
    )
    def test_invalid_endpoints(self, dro21_extended, r0, rf, match) -> None:
        """反向共线与零端点报错。"""
        orbit, dynamics = dro21_extended
        times = 0.5 * float(orbit.period) + np.array([0.0, 0.1])
        with pytest.raises(ValueError, match=match):
            safe_transfer_reference_nodes(orbit, dynamics, times, r0, rf)


class TestMultiImpulseRelative:
    """多脉冲两点边值编排。"""

    def _case(self, dro21_extended):
        orbit, dynamics = dro21_extended
        du = dynamics.system.DU
        times = 0.5 * float(orbit.period) + np.linspace(0.0, 0.46, 5)
        nodes = safe_transfer_reference_nodes(
            orbit,
            dynamics,
            times,
            _R0_KM / du,
            _RF_KM / du,
            reference=LVLHReference.SECONDARY,
        )
        return orbit, dynamics, nodes, times

    def test_maneuver_accounting(self, dro21_extended) -> None:
        """两种定义分别累计全部脉冲与仅中间节点脉冲。"""
        orbit, dynamics, nodes, times = self._case(dro21_extended)
        full = multi_impulse_relative(orbit, nodes, times, dynamics)
        interior = multi_impulse_relative(
            orbit, nodes, times, dynamics, include_endpoint_impulses=False
        )

        assert full.status.value == "converged"
        assert len(full.maneuvers) == times.shape[0]
        norms = np.array([np.linalg.norm(m.dv) for m in full.maneuvers])
        assert full.total_dv == pytest.approx(float(norms.sum()), rel=1e-12)
        assert len(interior.maneuvers) == times.shape[0]
        np.testing.assert_allclose(
            [np.linalg.norm(m.dv) for m in interior.maneuvers], norms, rtol=1e-12
        )
        assert interior.total_dv == pytest.approx(float(norms[1:-1].sum()), rel=1e-12)
        assert full.total_dv - interior.total_dv == pytest.approx(
            float(norms[0] + norms[-1]), rel=1e-12
        )
        assert np.allclose([m.t for m in full.maneuvers], times)

    def test_trajectory_hits_every_node(self, dro21_extended) -> None:
        """重建轨迹在每个节点时刻命中节点位置并返回末端停泊速度。"""
        orbit, dynamics, nodes, times = self._case(dro21_extended)
        solution = multi_impulse_relative(orbit, nodes, times, dynamics)
        traj_times, traj_states = solution.trajectory(samples_per_segment=21)

        assert np.all(np.diff(traj_times) > 0.0)
        assert traj_times[0] == pytest.approx(times[0])
        assert traj_times[-1] == pytest.approx(times[-1])
        for node, t in zip(nodes, times, strict=True):
            index = int(np.flatnonzero(np.isclose(traj_times, t, rtol=0.0, atol=0.0))[0])
            np.testing.assert_allclose(traj_states[index, :3], node, rtol=0.0, atol=1e-12)
        np.testing.assert_allclose(traj_states[-1, 3:], 0.0, atol=1e-12)

    def test_state_at_matches_trajectory(self, dro21_extended) -> None:
        """任意时刻的状态查询与分段传播重建一致。"""
        orbit, dynamics, nodes, times = self._case(dro21_extended)
        solution = multi_impulse_relative(orbit, nodes, times, dynamics)
        traj_times, traj_states = solution.trajectory(samples_per_segment=11)

        # 采样点上的线性传播与 STM 路径一致。
        np.testing.assert_allclose(
            solution.state_at(traj_times[2]), traj_states[2], rtol=1e-9, atol=1e-11
        )
        # 中间节点取脉冲后状态的分支。
        for node_index in (1, 2):
            index = int(
                np.flatnonzero(np.isclose(traj_times, times[node_index], rtol=0.0, atol=0.0))[0]
            )
            np.testing.assert_allclose(
                solution.state_at(times[node_index]),
                traj_states[index],
                rtol=0.0,
                atol=1e-12,
            )
        # 末节点停泊分支返回零相对速度。
        final = solution.state_at(times[-1])
        np.testing.assert_allclose(final[:3], nodes[-1], rtol=0.0, atol=1e-12)
        np.testing.assert_allclose(final[3:], 0.0, atol=1e-12)

    def test_singular_stm_returns_failed_solution(self, dro21_extended, monkeypatch) -> None:
        """段内位置-速度块奇异时返回失败解而不抛异常。"""
        orbit, dynamics, nodes, times = self._case(dro21_extended)

        def singular(self, rho0, t_span, **kwargs):
            stm = np.eye(6)
            stm[:3, 3:] = 0.0
            sample_times = np.linspace(*t_span, 2)
            return sample_times, np.zeros((2, 6)), np.repeat(stm[None, :, :], 2, axis=0)

        monkeypatch.setattr(RelativeDynamics, "propagate_with_stm", singular)
        solution = multi_impulse_relative(orbit, nodes, times, dynamics)
        assert solution.status.value == "failed"
        assert solution.cause.value == "singular_jacobian"
        assert solution.maneuvers == []
        with pytest.raises(ValueError, match="未收敛"):
            solution.trajectory()

    @pytest.mark.parametrize(
        ("nodes", "times", "match"),
        [
            (np.zeros((2, 2)), np.array([0.0, 1.0]), "nodes 形状"),
            (np.zeros((3, 3)), np.array([0.0, 1.0]), "nodes 形状"),
            (np.zeros((2, 3)), np.array([1.0, 1.0]), "严格递增"),
            (np.zeros((2, 3)), np.array([0.0]), "至少 2 个点"),
            (np.zeros((2, 3)), np.array([0.0, np.inf]), "非有限值"),
        ],
    )
    def test_input_validation(self, dro21_extended, nodes, times, match) -> None:
        """节点与时刻形状、递增性校验。"""
        orbit, dynamics = dro21_extended
        with pytest.raises(ValueError, match=match):
            multi_impulse_relative(orbit, nodes, times, dynamics)

    def test_state_at_outside_range_raises(self, dro21_extended) -> None:
        """查询时刻越界报错。"""
        orbit, dynamics, nodes, times = self._case(dro21_extended)
        solution = multi_impulse_relative(orbit, nodes, times, dynamics)
        with pytest.raises(ValueError, match="超出转移范围"):
            solution.state_at(float(times[0]) - 1.0)


class TestPaperSafeTransferCase:
    """论文 4.2 节两点安全转移算例的仓库复现。

    初始时刻取 2:1 DRO 的半周期点（月心会合系远月侧 x 轴穿越）。参考
    曲线上取 4 个中间变轨点（加上首末节点共 6 个节点），总脉冲计入首末
    停泊脉冲。论文报告 2 d 总脉冲 0.097 m/s、总时间 8 d 附近最小
    0.046 m/s。仓库复现 2 d 约 0.1027 m/s，最小值约 0.0461 m/s 出现在
    6 d。差异来自论文未给出的 DRO 初值与时间网格，量级与趋势一致。
    """

    def _nodes_and_times(self, orbit, dynamics, total_days: float):
        du = dynamics.system.DU
        t_start = 0.5 * float(orbit.period)
        tof = total_days * 86400.0 / dynamics.system.characteristic_time
        times = t_start + np.linspace(0.0, tof, 6)
        nodes = safe_transfer_reference_nodes(
            orbit,
            dynamics,
            times,
            _R0_KM / du,
            _RF_KM / du,
            reference=LVLHReference.SECONDARY,
        )
        return nodes, times

    def test_two_day_total_dv(self, dro21_extended) -> None:
        """2 d 转移总脉冲与仓库复现值一致。"""
        orbit, dynamics = dro21_extended
        nodes, times = self._nodes_and_times(orbit, dynamics, 2.0)
        solution = multi_impulse_relative(orbit, nodes, times, dynamics)
        total_ms = solution.total_dv * dynamics.system.VU
        assert total_ms == pytest.approx(0.1027, rel=2e-3)

    def test_burn_curve_decreases_then_increases(self, dro21_extended) -> None:
        """燃耗随总时间先降后升，最小值约 0.046 m/s。"""
        orbit, dynamics = dro21_extended
        durations = np.arange(2.0, 10.5, 0.5)
        values = np.empty_like(durations)
        for i, total_days in enumerate(durations):
            nodes, times = self._nodes_and_times(orbit, dynamics, float(total_days))
            solution = multi_impulse_relative(orbit, nodes, times, dynamics)
            values[i] = solution.total_dv * dynamics.system.VU

        index = int(np.argmin(values))
        assert 0 < index < values.shape[0] - 1
        assert 5.0 <= durations[index] <= 8.0
        assert values[index] == pytest.approx(0.0461, rel=5e-2)
        assert values[0] > values[index]
        assert values[-1] > values[index]
