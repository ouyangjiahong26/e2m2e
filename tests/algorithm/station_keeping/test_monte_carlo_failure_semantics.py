"""蒙特卡洛控制律失败样本语义测试。

控制律未产出机动（``compute_maneuver`` 返回 None）时，样本必须计为
失败、其 Delta v 不进统计：不得把失败样本当成功处理而压低失败率，
禁止把失败样本计入成功统计。

用确定性假组件（返回 None 的控制律、自由运动假传播器、假工厂/标称视
图）运行 ``SingleSampleSimulation.run()``，不依赖 SPICE 与 Rust 扩展。
"""

from __future__ import annotations

import numpy as np
import pytest

from e2m2e.algorithm.station_keeping.controller import control_orbit
from e2m2e.algorithm.station_keeping.error_models import (
    BoxMullerSampler,
    NavigationErrorModel,
    SrpErrorModel,
    ThrustExecutionError,
)
from e2m2e.algorithm.station_keeping.monte_carlo import (
    MonteCarloResult,
    SingleSampleSimulation,
    run_monte_carlo,
)
from e2m2e.data.types import SKStatistic

pytestmark = pytest.mark.orchestration

_SECONDS_PER_DAY = 86400.0


class NoManeuverLaw:
    """控制律假实现：永不产出机动（返回 None，模拟不收敛/未找到穿越点）。"""

    def compute_maneuver(self, state0, t0, *, propagator, nominal):
        return None


class FixedManeuverLaw:
    """控制律假实现：返回固定 Delta v（0.01 km/s = 10 m/s，落在执行误差段内）。"""

    def compute_maneuver(self, state0, t0, *, propagator, nominal):
        return np.array([0.01, 0.0, 0.0])


class FreeMotionPropagator:
    """自由运动假传播器：r(t) = r0 + v·(t-t0)。"""

    def propagate(self, state0, t0, t_eval):
        t_eval = np.asarray(t_eval, dtype=float)
        state0 = np.asarray(state0, dtype=float)
        dt = t_eval - t0
        states = np.empty((len(t_eval), 6))
        states[:, :3] = state0[:3] + np.outer(dt, state0[3:])
        states[:, 3:] = state0[3:]
        return states


class FakeFactory:
    """传播器工厂假实现：任何力配置都返回自由运动传播器。"""

    def make(self, force_config, srp_cr_scale=1.0):
        return FreeMotionPropagator()


class RecordingFactory(FakeFactory):
    """记录每次工厂调用的力配置与光压乘子。"""

    def __init__(self):
        self.calls = []

    def make(self, force_config, srp_cr_scale=1.0):
        self.calls.append((force_config, srp_cr_scale))
        return FreeMotionPropagator()


class NominalStub:
    """标称轨道视图假实现（t_start 固定、常值状态）。"""

    def __init__(self):
        self._state = np.zeros(6)

    @property
    def t_start(self):
        return 0.0

    def state_at(self, t):
        return self._state.copy()


def _build_sim(law, factory=None, seed=7, srp_offset_m=None, srp_torque_nm=None):
    """纯轨道控制（无角动量管理）单样本仿真，单个控制事件。"""
    return SingleSampleSimulation(
        nominal=NominalStub(),
        law=law,
        control_interval_sec=30.0 * _SECONDS_PER_DAY,
        num_controls=3,  # events = [t0 + 1·间隔]，一次控制
        output_step_sec=_SECONDS_PER_DAY,
        nav_error=NavigationErrorModel(),
        thrust_error=ThrustExecutionError(),
        srp_error=SrpErrorModel(),
        thrust_total_mps=1000.0,
        factory=FakeFactory() if factory is None else factory,
        force_config_ctrl={"role": "ctrl"},
        force_config_true={"role": "true"},
        sampler=BoxMullerSampler(seed=seed),
        srp_offset_m=srp_offset_m,
        srp_torque_nm=srp_torque_nm,
    )


class TestNoManeuverSampleIsFailure:
    def test_control_law_none_flags_sample_failed(self):
        """控制律返回 None（未产出机动）时样本标记失败。"""
        result = _build_sim(NoManeuverLaw()).run()
        assert result.failed is True

    def test_no_maneuver_records_no_maneuver_row(self):
        """失败时提前返回：机动表只有 t0 参考行（Delta v=0），无虚假机动记录。"""
        result = _build_sim(NoManeuverLaw()).run()
        assert result.maneuver_times.tolist() == [0.0]
        assert result.maneuver_dv_mps.tolist() == [0.0]

    def test_failed_sample_excluded_from_statistics(self):
        """失败样本不进 SK_STATISTIC 统计行（不把失败计成功）。"""
        sample = _build_sim(NoManeuverLaw()).run()
        assert sample.failed is True
        mc = MonteCarloResult(
            total_delta_v=np.array([sample.total_delta_v_mps]),
            max_delta_v=np.array([sample.max_delta_v_mps]),
            failed_mask=np.array([sample.failed]),
            num_failed=1,
        )
        stat = mc.sk_statistic()
        assert isinstance(stat, SKStatistic)
        assert stat.num_failed == 1
        assert stat.rows.shape[0] == 0


class TestNormalManeuverNotAffected:
    def test_control_law_returns_maneuver_keeps_success(self):
        """回归：控制律正常产出机动时样本仍为成功（不影响正常路径）。"""
        result = _build_sim(FixedManeuverLaw()).run()
        assert result.failed is False

    def test_orbital_maneuver_delta_v_accumulated_without_momentum_management(self):
        """回归：无角动量管理时机动 Delta v 必须累计并记录。

        无角动量管理（``has_mm=False``）时若 ``is_orbital`` 恒为 False，
        机动 Delta v 会既不进统计也不施加于真实轨道（10 m/s 输入下输出统计
        为 0），统计系统性偏低。本测试固定机动进入机动表并累计进总 Delta v 的行为。
        """
        result = _build_sim(FixedManeuverLaw()).run()
        assert result.failed is False
        assert result.total_delta_v_mps > 0.0
        assert len(result.maneuver_dv_mps) == 2  # t0 参考行 + 一次机动
        assert result.maneuver_dv_mps[1] > 0.0


class TestSrpErrorReproducibility:
    @staticmethod
    def _run(seed):
        factory = RecordingFactory()
        result = _build_sim(FixedManeuverLaw(), factory=factory, seed=seed).run()
        true_scales = [s for cfg, s in factory.calls if cfg.get("role") == "true"]
        ctrl_scales = [s for cfg, s in factory.calls if cfg.get("role") == "ctrl"]
        return result, true_scales, ctrl_scales

    def test_fixed_seed_reproduces_srp_scales(self):
        """同种子下真实轨道的逐弧段光压乘子与结果可复现。"""
        result1, true1, _ = self._run(21)
        result2, true2, _ = self._run(21)
        assert len(true1) == 1
        assert true1 == true2
        assert result1.total_delta_v_mps == result2.total_delta_v_mps
        assert result1.max_delta_v_mps == result2.max_delta_v_mps
        assert result1.failed == result2.failed

    def test_control_track_keeps_unit_srp_scale(self):
        """控制轨道不加光压误差：工厂以默认乘子 1.0 构造控制传播器。"""
        _, _, ctrl_scales = self._run(21)
        assert ctrl_scales == [1.0]


class TestUnsupportedSrpOffset:
    def test_control_orbit_rejects_offset_without_torque(self):
        """只给 srp_offset_m 时入口显式报错，不再静默得到零力矩。"""
        with pytest.raises(ValueError, match="srp_offset_m"):
            control_orbit("unused", srp_offset_m=[0.2, 0.0, 0.0])

    def test_run_monte_carlo_rejects_offset_without_torque(self):
        with pytest.raises(ValueError, match="srp_offset_m"):
            run_monte_carlo(
                None,
                spice=None,
                system=None,
                force_config_ctrl={},
                force_config_true={},
                srp_offset_m=[0.2, 0.0, 0.0],
            )

    def test_single_sample_rejects_offset_without_torque(self):
        """直接构造导出的 SingleSampleSimulation 也不能静默丢弃压心偏移。"""
        with pytest.raises(ValueError, match="srp_offset_m"):
            _build_sim(FixedManeuverLaw(), srp_offset_m=[0.2, 0.0, 0.0])

    def test_single_sample_accepts_offset_with_torque(self):
        """同时给常值力矩时压心偏移被接受，力矩取 srp_torque_nm。"""
        sim = _build_sim(
            FixedManeuverLaw(),
            srp_offset_m=[0.2, 0.0, 0.0],
            srp_torque_nm=[1e-6, 0.0, 0.0],
        )
        assert sim.srp_offset_m is not None
