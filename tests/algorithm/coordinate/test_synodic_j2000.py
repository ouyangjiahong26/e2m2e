"""CR3BP 旋转系与 J2000 惯性系之间的坐标转换测试。

覆盖初始化、单向/双向转换、批量转换与往返一致性。
"""

import numpy as np
import pytest
from numpy.testing import assert_allclose

from e2m2e.algorithm.coordinate import SynodicJ2000System
from e2m2e.algorithm.dynamics import CR3BPSystem
from e2m2e.data.constants import Datum

pytestmark = [
    pytest.mark.data,
    pytest.mark.spice,
]


# =============================================================================
# 测试装置（fixtures）
# =============================================================================
MU = Datum.DE421.mu

# 公共 SPICE fixtures 来自 tests/conftest.py:
#   spice_manager, spice_eph_system, spice_eph_dynamics, spice_syn_j2000,
#   reference_epoch, spice_kernel_path


@pytest.fixture
def cr3bp_system():
    """创建地月 CR3BP 系统"""
    return CR3BPSystem(mu=MU, primary="earth", secondary="moon")


@pytest.fixture
def reference_et(spice_manager, reference_epoch):
    """参考历元 ET"""
    return spice_manager.utc_to_et(reference_epoch)


@pytest.fixture
def dro_synodic_state():
    """3:1 DRO 初始状态 (CR3BP 旋转系, 无量纲)"""
    return np.array([1.1202109158830986, 0.0, 0.0, 0.0, -0.46178983697629084, 0.0])


@pytest.fixture
def varying_epoch(spice_manager, spice_syn_j2000):
    """返回地月距变化率非零的历元 (2026-01-01T00:00:00)。"""
    et = spice_manager.utc_to_et("2026-01-01T00:00:00")
    l_c, l_c_dot = spice_syn_j2000.synodic_axes.characteristic_length_and_rate(et)
    assert l_c > 0.0
    assert abs(l_c_dot) > 1e-3, "所选历元地月距变化率应显著非零"
    return et


# =============================================================================
# 测试 SynodicJ2000System 初始化
# =============================================================================
class TestSynodicJ2000Init:
    """测试坐标转换器的创建"""

    def test_create_instance(self, cr3bp_system, spice_manager):
        """应能创建 SynodicJ2000System"""
        transform = SynodicJ2000System(
            cr3bp_system=cr3bp_system,
            spice=spice_manager,
        )
        assert transform is not None

    def test_has_synodic_to_j2000_method(self, spice_syn_j2000):
        """应有 synodic_to_j2000 方法"""
        assert hasattr(spice_syn_j2000, "synodic_to_j2000")
        assert callable(spice_syn_j2000.synodic_to_j2000)

    def test_has_j2000_to_synodic_method(self, spice_syn_j2000):
        """应有 j2000_to_synodic 方法"""
        assert hasattr(spice_syn_j2000, "j2000_to_synodic")
        assert callable(spice_syn_j2000.j2000_to_synodic)

    def test_system_reference(self, spice_syn_j2000, earth_moon_system):
        """应持有标准 CR3BP 系统引用"""
        assert spice_syn_j2000.cr3bp_system is earth_moon_system

    def test_spice_reference(self, spice_syn_j2000, spice_manager):
        """应持有 SPICEManager 引用"""
        assert spice_syn_j2000.spice is spice_manager


# =============================================================================
# 测试 synodic 转 J2000 的转换
# =============================================================================
class TestSynodicToJ2000:
    """测试 synodic 转 J2000 的坐标转换"""

    def test_output_shape(self, spice_syn_j2000, reference_et, dro_synodic_state):
        """输出应为 6 维状态向量"""
        state_j2000 = spice_syn_j2000.synodic_to_j2000(
            state_syn=dro_synodic_state,
            t_syn=0.0,
            et0=reference_et,
        )
        assert state_j2000.shape == (6,)

    def test_output_is_finite(self, spice_syn_j2000, reference_et, dro_synodic_state):
        """输出不应包含 NaN 或 Inf"""
        state_j2000 = spice_syn_j2000.synodic_to_j2000(
            state_syn=dro_synodic_state,
            t_syn=0.0,
            et0=reference_et,
        )
        assert np.all(np.isfinite(state_j2000))

    def test_position_physical_range(self, spice_syn_j2000, reference_et, dro_synodic_state):
        """DRO 在 J2000 下的位置应在月球距离附近"""
        state_j2000 = spice_syn_j2000.synodic_to_j2000(
            state_syn=dro_synodic_state,
            t_syn=0.0,
            et0=reference_et,
        )
        r_from_earth = np.linalg.norm(state_j2000[:3])
        assert 300000 < r_from_earth < 500000, f"DRO距地球 {r_from_earth:.0f} km，超出合理范围"

    def test_velocity_physical_range(self, spice_syn_j2000, reference_et, dro_synodic_state):
        """DRO 在 J2000 下的速度应合理"""
        state_j2000 = spice_syn_j2000.synodic_to_j2000(
            state_syn=dro_synodic_state,
            t_syn=0.0,
            et0=reference_et,
        )
        v = np.linalg.norm(state_j2000[3:])
        assert 0.01 < v < 5.0, f"DRO速度 {v:.3f} km/s，超出合理范围"

    def test_origin_at_moon_position(self, spice_syn_j2000, reference_et):
        """CR3BP 中月球位置 (1-mu, 0, 0) 转换到 J2000 后应接近 SPICE 月球位置"""
        mu = MU
        moon_synodic = np.array([1 - mu, 0, 0, 0, 0, 0])
        state_j2000 = spice_syn_j2000.synodic_to_j2000(
            state_syn=moon_synodic,
            t_syn=0.0,
            et0=reference_et,
        )
        spice_moon = spice_syn_j2000.spice.get_body_state(
            target="MOON", et=reference_et, frame="J2000", observer="EARTH"
        )
        r_transform = np.linalg.norm(state_j2000[:3])
        r_spice = np.linalg.norm(spice_moon[:3])
        assert_allclose(r_transform, r_spice, rtol=0.01)

    def test_different_times_different_positions(
        self, spice_syn_j2000, reference_et, dro_synodic_state
    ):
        """不同 CR3BP 时刻转换到 J2000 应给出不同位置"""
        state_t0 = spice_syn_j2000.synodic_to_j2000(
            state_syn=dro_synodic_state, t_syn=0.0, et0=reference_et
        )
        state_t1 = spice_syn_j2000.synodic_to_j2000(
            state_syn=dro_synodic_state, t_syn=1.0, et0=reference_et
        )
        assert not np.allclose(state_t0[:3], state_t1[:3])


# =============================================================================
# 测试 J2000 转 synodic 的转换
# =============================================================================
class TestJ2000ToSynodic:
    """测试 J2000 转 synodic 的坐标转换"""

    def test_output_shape(self, spice_syn_j2000, reference_et, dro_synodic_state):
        """输出应为 6 维状态向量"""
        state_j2000 = spice_syn_j2000.synodic_to_j2000(
            state_syn=dro_synodic_state,
            t_syn=0.0,
            et0=reference_et,
        )
        state_back = spice_syn_j2000.j2000_to_synodic(
            state_j2000=state_j2000,
            t_syn=0.0,
            et0=reference_et,
        )
        assert state_back.shape == (6,)

    def test_output_is_finite(self, spice_syn_j2000, reference_et, dro_synodic_state):
        """输出不应包含 NaN 或 Inf"""
        state_j2000 = spice_syn_j2000.synodic_to_j2000(
            state_syn=dro_synodic_state,
            t_syn=0.0,
            et0=reference_et,
        )
        state_back = spice_syn_j2000.j2000_to_synodic(
            state_j2000=state_j2000,
            t_syn=0.0,
            et0=reference_et,
        )
        assert np.all(np.isfinite(state_back))


# =============================================================================
# 测试往返转换（round-trip）
# =============================================================================
class TestSynodicJ2000RoundTrip:
    """测试正向+反向转换应恢复原始状态"""

    def test_round_trip_at_t0(self, spice_syn_j2000, reference_et, dro_synodic_state):
        """synodic 转 J2000 再转回 synodic，在 t=0 应恢复原始状态"""
        state_j2000 = spice_syn_j2000.synodic_to_j2000(
            state_syn=dro_synodic_state, t_syn=0.0, et0=reference_et
        )
        state_back = spice_syn_j2000.j2000_to_synodic(
            state_j2000=state_j2000, t_syn=0.0, et0=reference_et
        )
        assert_allclose(state_back, dro_synodic_state, atol=1e-8)

    def test_round_trip_at_nonzero_time(self, spice_syn_j2000, reference_et, dro_synodic_state):
        """synodic 转 J2000 再转回 synodic，在 t != 0 应恢复原始状态"""
        t_syn = 1.0475  # 约半 DRO 周期
        state_j2000 = spice_syn_j2000.synodic_to_j2000(
            state_syn=dro_synodic_state, t_syn=t_syn, et0=reference_et
        )
        state_back = spice_syn_j2000.j2000_to_synodic(
            state_j2000=state_j2000, t_syn=t_syn, et0=reference_et
        )
        assert_allclose(state_back, dro_synodic_state, atol=1e-8)

    def test_inverse_round_trip(self, spice_syn_j2000, reference_et):
        """J2000 转 synodic 再转回 J2000 应恢复原始状态"""
        spice_state = spice_syn_j2000.spice.get_body_state(
            target="MOON", et=reference_et, frame="J2000", observer="EARTH"
        )
        state_syn = spice_syn_j2000.j2000_to_synodic(
            state_j2000=spice_state, t_syn=0.0, et0=reference_et
        )
        state_back = spice_syn_j2000.synodic_to_j2000(
            state_syn=state_syn, t_syn=0.0, et0=reference_et
        )
        assert_allclose(state_back, spice_state, atol=1e-3)


# =============================================================================
# 测试长度尺度脉动项（l_c 为瞬时地月距）
# =============================================================================
class TestPulsationTerm:
    """l_c 随时间变化时，速度转换必须含 (r_syn + mu)·dl_c/dt 脉动项。"""

    def test_moon_position_maps_to_moon_velocity(self, spice_syn_j2000, varying_epoch):
        """会合系固定的月球点 (1-mu,0,0,0,0,0) 应转出 SPICE 月球速度。

        月球在会合系中坐标不变，其 J2000 速度完全来自轴旋转与长度尺度
        脉动。缺脉动项时速度会少 dl_c/dt·e1。
        """
        mu = spice_syn_j2000.cr3bp_system.mu
        moon_syn = np.array([1 - mu, 0.0, 0.0, 0.0, 0.0, 0.0])
        state_j2000 = spice_syn_j2000.synodic_to_j2000(
            state_syn=moon_syn, t_syn=0.0, et0=varying_epoch
        )
        moon_spice = spice_syn_j2000.spice.get_body_state("MOON", varying_epoch, "J2000", "EARTH")
        assert_allclose(state_j2000[:3], moon_spice[:3], atol=1e-3)
        assert_allclose(state_j2000[3:], moon_spice[3:], atol=1e-6)

    def test_moon_velocity_maps_to_zero_synodic_velocity(self, spice_syn_j2000, varying_epoch):
        """SPICE 月球状态反向转换后应为 (1-mu,0,0) 且 synodic 速度为零。"""
        mu = spice_syn_j2000.cr3bp_system.mu
        moon_spice = spice_syn_j2000.spice.get_body_state("MOON", varying_epoch, "J2000", "EARTH")
        state_syn = spice_syn_j2000.j2000_to_synodic(
            state_j2000=moon_spice, t_syn=0.0, et0=varying_epoch
        )
        assert_allclose(state_syn[:3], [1 - mu, 0.0, 0.0], atol=1e-9)
        assert_allclose(state_syn[3:], np.zeros(3), atol=1e-6)

    @pytest.mark.parametrize("transform", ["pointwise", "batch"])
    def test_round_trip_machine_precision(
        self, spice_syn_j2000, varying_epoch, dro_synodic_state, transform
    ):
        """dl_c/dt 非零历元上往返残差应为机器精度量级。"""
        t_syn = 1.0475
        if transform == "pointwise":
            state_j2000 = spice_syn_j2000.synodic_to_j2000(dro_synodic_state, t_syn, varying_epoch)
            state_back = spice_syn_j2000.j2000_to_synodic(state_j2000, t_syn, varying_epoch)
        else:
            t_arr = np.array([t_syn])
            state_j2000 = spice_syn_j2000.batch_synodic_to_j2000(
                dro_synodic_state.reshape(1, 6), t_arr, varying_epoch
            )[0]
            state_back = spice_syn_j2000.batch_j2000_to_synodic(
                state_j2000.reshape(1, 6), t_arr, varying_epoch
            )[0]
        assert_allclose(state_back, dro_synodic_state, atol=1e-12)

    def test_batch_matches_pointwise(self, spice_syn_j2000, varying_epoch, dro_synodic_state):
        """批量路径与逐点路径在脉动项上一致（两个方向）。"""
        t_syn_arr = np.linspace(0.0, 2.095, 9)
        # 每个历元用不同的 synodic 状态，避免仅在同一状态下抵消误差
        states_syn = np.array([dro_synodic_state * (1.0 + 0.01 * i) for i in range(len(t_syn_arr))])
        pointwise_j2000 = np.array(
            [
                spice_syn_j2000.synodic_to_j2000(states_syn[i], t_syn_arr[i], varying_epoch)
                for i in range(len(t_syn_arr))
            ]
        )
        batch_j2000 = spice_syn_j2000.batch_synodic_to_j2000(states_syn, t_syn_arr, varying_epoch)
        assert_allclose(batch_j2000, pointwise_j2000, rtol=1e-12, atol=1e-9)

        pointwise_syn = np.array(
            [
                spice_syn_j2000.j2000_to_synodic(pointwise_j2000[i], t_syn_arr[i], varying_epoch)
                for i in range(len(t_syn_arr))
            ]
        )
        batch_syn = spice_syn_j2000.batch_j2000_to_synodic(batch_j2000, t_syn_arr, varying_epoch)
        assert_allclose(batch_syn, pointwise_syn, rtol=1e-12, atol=1e-12)
        # 反向逐点应回到原始 synodic 状态
        assert_allclose(pointwise_syn, states_syn, atol=1e-12)


# =============================================================================
# 测试批量转换
# =============================================================================
class TestBatchConversion:
    """测试批量坐标转换"""

    def test_batch_synodic_to_j2000(self, spice_syn_j2000, reference_et, dro_synodic_state):
        """应能批量转换多个时间点的状态"""
        t_syn_arr = np.linspace(0, 2.095, 50)
        states_syn = np.array([dro_synodic_state] * 50)

        states_j2000 = spice_syn_j2000.batch_synodic_to_j2000(
            states_syn=states_syn,
            t_syn_arr=t_syn_arr,
            et0=reference_et,
        )
        assert states_j2000.shape == (50, 6)
        assert np.all(np.isfinite(states_j2000))

    def test_batch_round_trip(self, spice_syn_j2000, reference_et, dro_synodic_state):
        """批量 synodic 转 J2000 再转回 synodic 应恢复"""
        t_syn_arr = np.linspace(0, 1.0, 20)
        states_syn = np.array([dro_synodic_state] * 20)

        states_j2000 = spice_syn_j2000.batch_synodic_to_j2000(
            states_syn=states_syn,
            t_syn_arr=t_syn_arr,
            et0=reference_et,
        )
        states_back = spice_syn_j2000.batch_j2000_to_synodic(
            states_j2000=states_j2000,
            t_syn_arr=t_syn_arr,
            et0=reference_et,
        )
        assert_allclose(states_back, states_syn, atol=1e-8)

    def test_batch_moon_position_definition(self, spice_syn_j2000, reference_et):
        """会合系月球位置 (1-mu,0,0) 批量转 J2000 应落在 SPICE 月球位置上。

        地月连线即会合轴 x 向（物理定义），批量版与逐点版共享该定义。
        """
        mu = spice_syn_j2000.cr3bp_system.mu
        t_syn_arr = np.array([0.0, 0.5, 2.095])
        states_syn = np.tile(np.array([1 - mu, 0.0, 0.0, 0.0, 0.0, 0.0]), (3, 1))
        states_j2000 = spice_syn_j2000.batch_synodic_to_j2000(
            states_syn=states_syn, t_syn_arr=t_syn_arr, et0=reference_et
        )
        for i, t_syn in enumerate(t_syn_arr):
            t_c = spice_syn_j2000.cr3bp_system.characteristic_time
            et = reference_et + t_syn * t_c
            moon = spice_syn_j2000.spice.get_body_state("MOON", et, "J2000", "EARTH")
            assert_allclose(states_j2000[i, :3], moon[:3], rtol=1e-9, atol=1e-3)

    def test_batch_scale_definition(self, spice_syn_j2000, reference_et):
        """批量转换的特征尺度：月球位置范数应等于地月距离（l_c 定义）。"""
        mu = spice_syn_j2000.cr3bp_system.mu
        t_syn_arr = np.linspace(0.0, 3.0, 12)
        states_syn = np.tile(np.array([1 - mu, 0.0, 0.0, 0.0, 0.0, 0.0]), (12, 1))
        states_j2000 = spice_syn_j2000.batch_synodic_to_j2000(
            states_syn=states_syn, t_syn_arr=t_syn_arr, et0=reference_et
        )
        norms = np.linalg.norm(states_j2000[:, :3], axis=1)
        # 地月距离在 ~3 个周期内变化 < 1%（月球轨道近圆）
        assert np.all(norms > 3.5e5) and np.all(norms < 4.2e5)


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
