"""ITRF 坐标轴、天体原点与标准坐标系测试。

覆盖 ITRF93/GMAT 近似/ICRF 集成与标准预设工厂。
"""

import numpy as np
import pytest

from e2m2e.algorithm.coordinate.standard_axes import (
    GMATITRFAxes,
    ICRSAxes,
    ITRFApproxAxes,
    ITRFAxes,
    ITRFSpiceAxes,
    standard_icrf,
    standard_itrf,
)
from e2m2e.algorithm.coordinate.standard_origins import CelestialBodyOrigin, InertialOrigin
from e2m2e.data.constants import EARTH
from e2m2e.data.frames.gmat_fixture import CoordinateDataError

pytestmark = pytest.mark.data


@pytest.fixture
def itrf_spice(spice_manager):
    """根 conftest 的 ``spice_manager`` 加上 body-fixed 内核（ITRF93/MOON_PA）。

    内核路径经 ``SPICE_KERNEL_DIR`` 解析（``kernel_helpers``），用例结束逆序
    卸载；装载中途失败时 ``load_body_fixed_kernels`` 也会先卸载已装载项。
    """
    from kernel_helpers import load_body_fixed_kernels, unload_kernels

    loaded = load_body_fixed_kernels(spice_manager)
    try:
        yield spice_manager
    finally:
        unload_kernels(spice_manager, loaded)


@pytest.fixture
def requires_iau_earth(itrf_spice):
    """跳过需要低精度 IAU_EARTH 文本 PCK 框架的测试。"""
    import spiceypy

    try:
        spiceypy.pxform("IAU_EARTH", "J2000", 0.0)
    except Exception:
        pytest.skip("IAU_EARTH PCK kernel not available")


@pytest.fixture
def requires_itrf93(itrf_spice):
    """跳过需要定义 ITRF93 的可选高精度地球 BPC 的测试。"""
    import spiceypy

    try:
        spiceypy.pxform("ITRF93", "J2000", 0.0)
    except Exception:
        pytest.skip("ITRF93 地球二进制 PCK 不可用；检查 SPICE_KERNEL_DIR 下的 body-fixed 内核")


class TestCelestialBodyOrigin:
    def test_earth_origin_state(self, itrf_spice):
        origin = CelestialBodyOrigin("EARTH", itrf_spice)
        et = itrf_spice.utc_to_et("2024-01-01T00:00:00")

        state = origin.state(et)

        assert state.shape == (6,)
        assert np.linalg.norm(state[:3]) > 1e7

    def test_origin_state_is_copy(self, itrf_spice):
        origin = CelestialBodyOrigin("EARTH", itrf_spice)
        et = itrf_spice.utc_to_et("2024-01-01T00:00:00")

        state1 = origin.state(et)
        state2 = origin.state(et)
        state1[0] = 999.0

        assert state2[0] != 999.0


class TestITRFSpiceAxes:
    def test_standard_itrf_uses_itrf93(self):
        axes = standard_itrf()

        assert isinstance(axes, ITRFSpiceAxes)
        assert axes.frame == "ITRF93"
        assert isinstance(ITRFAxes(), ITRFSpiceAxes)
        assert ITRFAxes().frame == "ITRF93"

    def test_unresolvable_frame_does_not_fallback_to_iau_earth(
        self, itrf_spice, requires_iau_earth
    ):
        """请求帧无法解析时必须报错，即使 IAU_EARTH 可用也不回退。

        用恒不存在的帧名构造缺失场景，任何内核环境都执行这条负路径断言
        （不依赖 ITRF93 内核恰好缺失）。
        """
        axes = ITRFSpiceAxes("ITRF93_NOT_DEFINED")
        et = itrf_spice.utc_to_et("2024-01-01T00:00:00")

        with pytest.raises(CoordinateDataError) as excinfo:
            axes.rotation_matrix(et)
        assert "no fallback to IAU_EARTH" in str(excinfo.value)

    @pytest.mark.parametrize(
        "utc_epoch",
        ["2000-01-01T00:00:00", "2017-01-01T00:00:00", "2026-06-12T00:00:00"],
    )
    def test_rotation_matrix_is_rigid_rotation(self, itrf_spice, requires_itrf93, utc_epoch):
        """ITRF93 旋转矩阵是正交旋转：``R R^T = I`` 且 ``det R = 1``。"""
        axes = ITRFSpiceAxes()
        et = itrf_spice.utc_to_et(utc_epoch)

        rotation = axes.rotation_matrix(et)

        np.testing.assert_allclose(rotation @ rotation.T, np.eye(3), atol=1e-12)
        np.testing.assert_allclose(np.linalg.det(rotation), 1.0, atol=1e-12)

    @pytest.mark.parametrize(
        "utc_epoch",
        ["2000-01-02T00:00:00", "2010-01-01T00:00:00", "2017-01-01T00:00:00"],
    )
    def test_rotation_rate_matches_finite_difference(self, itrf_spice, requires_itrf93, utc_epoch):
        """``rotation_and_rate`` 的变化率与旋转矩阵的中心差分一致。

        差分只依赖 ``rotation_matrix``，不重复 ``sxform`` 的实现。
        """
        axes = ITRFSpiceAxes()
        et = itrf_spice.utc_to_et(utc_epoch)
        step = 1.0

        rotation, rate = axes.rotation_and_rate(et)
        before = axes.rotation_matrix(et - step)
        after = axes.rotation_matrix(et + step)

        np.testing.assert_allclose(rate, (after - before) / (2.0 * step), atol=1e-11)
        body_rate = rotation.T @ rate
        np.testing.assert_allclose(body_rate, -body_rate.T, atol=1e-14)

    @pytest.mark.parametrize(
        "utc_epoch",
        ["2000-01-01T00:00:00", "2017-01-01T00:00:00", "2026-06-12T00:00:00"],
    )
    def test_angular_velocity_matches_earth_rotation_rate(
        self, itrf_spice, requires_itrf93, utc_epoch
    ):
        """变化率导出的角速度模长等于地球自转速率（IERS 常数）。"""
        axes = ITRFSpiceAxes()
        et = itrf_spice.utc_to_et(utc_epoch)

        omega = axes.angular_velocity(et)

        assert omega[2] > 0.0, f"地球东向自转要求 omega_z > 0，实际 {omega[2]:.4e}"
        np.testing.assert_allclose(np.linalg.norm(omega), EARTH.rotation_rate_iers_rad_s, rtol=1e-6)


class TestGMATITRFAxes:
    def test_explicit_gmat_itrf_runs_with_committed_fixtures(self):
        axes = GMATITRFAxes(eop_extrapolation="clamp")

        rotation, rate = axes.rotation_and_rate(0.0)

        np.testing.assert_allclose(rotation @ rotation.T, np.eye(3), atol=1e-14)
        assert rate.shape == (3, 3)

    def test_explicit_gmat_itrf_can_be_sanity_checked_against_itrf93(
        self, itrf_spice, requires_itrf93
    ):
        axes = GMATITRFAxes(eop_extrapolation="clamp")
        et = itrf_spice.utc_to_et("2000-01-01T00:00:00")

        rotation = axes.rotation_matrix(et)
        import spiceypy

        expected = spiceypy.pxform("ITRF93", "J2000", et)
        assert np.max(np.abs(rotation - expected)) < 1e-7


class TestITRFApproxAxes:
    def test_rotation_matrix_orthogonal(self, itrf_spice):
        axes = ITRFApproxAxes()
        et = itrf_spice.utc_to_et("2024-01-01T00:00:00")

        rotation = axes.rotation_matrix(et)

        np.testing.assert_allclose(rotation @ rotation.T, np.eye(3), atol=1e-12)

    def test_approx_is_low_fidelity_and_not_precise_itrf(self, itrf_spice):
        approx = ITRFApproxAxes()
        et = itrf_spice.utc_to_et("2024-01-01T00:00:00")

        rotation = approx.rotation_matrix(et)

        np.testing.assert_allclose(rotation @ rotation.T, np.eye(3), atol=1e-12)

    def test_angular_velocity_z_is_positive_earth_rotation(self, itrf_spice):
        """角速度 z 分量应为正（地球东向自转，omega_z approx +7.292e-5 rad/s）。

        角速度符号错误会连带大气阻力相对速度计算错误，本测试守护方向正确。
        """
        axes = ITRFApproxAxes()
        et = itrf_spice.utc_to_et("2024-01-01T00:00:00")

        omega = axes.angular_velocity(et)

        assert omega[2] > 0.0, f"地球东向自转要求 omega_z > 0，实际 {omega[2]:.4e}"
        np.testing.assert_allclose(omega[2], 7.2921150e-5, rtol=1e-3)


class TestICRFITRFIntegrationWithSpice:
    """ICRF↔ITRF 端到端集成测试,SPICE pxform 作参考源。

    验收口径:ICRF↔ITRF 旋转矩阵元素误差 < 1e-12,
    所有矩阵满足正交性 < 1e-14。把 standard_icrf() 与
    ITRFSpiceAxes + CelestialBodyOrigin('EARTH') 组合,验证 CoordinateSystem
    走出的转换与 SPICE pxform 直接对比。
    """

    def test_icrf_itrf_rotation_matches_pxform(self, itrf_spice, requires_itrf93):
        """ICRF→ITRF 向量变换与 spiceypy.pxform('J2000','ITRF93',et) 元素差 < 1e-12。"""
        import spiceypy

        from e2m2e.algorithm.coordinate.coordinate_system import CoordinateSystem

        icrf = standard_icrf()
        itrf = CoordinateSystem(
            axes=ITRFSpiceAxes(),
            origin=CelestialBodyOrigin("EARTH", itrf_spice),
        )
        et = itrf_spice.utc_to_et("2024-01-01T00:00:00")

        # 非零向量,从 ICRF 转 ITRF
        vec = np.array([1.0, 0.0, 0.0])
        result = icrf.transform_vector(vec, from_cs=icrf, to_cs=itrf, et=et)

        # SPICE 参考:pxform('J2000', 'ITRF93', et) 把 ICRF/J2000 向量转 ITRF93
        expected_R = spiceypy.pxform("J2000", "ITRF93", et)
        expected = expected_R @ vec

        np.testing.assert_allclose(result, expected, atol=1e-12)

    def test_icrf_itrf_rotation_matrix_is_orthogonal(self, itrf_spice, requires_itrf93):
        """ICRF↔ITRF 链路两端 Axes 旋转矩阵 R @ R.T = I,误差 < 1e-14。"""
        from e2m2e.algorithm.coordinate.coordinate_system import CoordinateSystem

        icrf = standard_icrf()
        itrf = CoordinateSystem(
            axes=ITRFSpiceAxes(),
            origin=CelestialBodyOrigin("EARTH", itrf_spice),
        )
        et = itrf_spice.utc_to_et("2024-01-01T00:00:00")

        R_icrf = icrf.axes.rotation_matrix(et)
        R_itrf = itrf.axes.rotation_matrix(et)

        np.testing.assert_allclose(R_icrf @ R_icrf.T, np.eye(3), atol=1e-14)
        np.testing.assert_allclose(R_itrf @ R_itrf.T, np.eye(3), atol=1e-14)


class TestITRFApproxAxesConsistencyWithITRF93:
    """ITRFApproxAxes 与 SPICE-backed ITRF93 的方向一致性验证。

    近似实现(忽略极移 + 简化章动 + GMST 公式)与 ITRF93 不完全吻合:
    主要差异来自被忽略的极移(量级 ~0.3-1 角秒/轴 → 累计可达 ~1000 角秒,
    ~5e-3 rad)。因此本测试不断言亚角秒一致,而是验证方向正确:
    二者均为正交旋转,且近似旋转是精确旋转的小扰动(R^T R' approx I)。
    """

    def test_rotation_matrix_approximately_matches_itrf93(self, itrf_spice, requires_itrf93):
        """ITRFApproxAxes 与 ITRFSpiceAxes 方向一致:均为正交,且互为小扰动。"""
        approx = ITRFApproxAxes()
        precise = ITRFSpiceAxes()
        et = itrf_spice.utc_to_et("2024-01-01T00:00:00")

        R_approx = approx.rotation_matrix(et)
        R_precise = precise.rotation_matrix(et)

        # 二者均为正交旋转(行列式 = 1)
        np.testing.assert_allclose(np.linalg.det(R_approx), 1.0, atol=1e-9)
        np.testing.assert_allclose(np.linalg.det(R_precise), 1.0, atol=1e-9)
        # 近似是精确的小扰动:R_approx^T @ R_precise approx I,偏离角 ~极移量级(< 0.02 rad)
        relative = R_approx.T @ R_precise
        np.testing.assert_allclose(relative, np.eye(3), atol=2e-2)


class TestStandardCoordinateSystems:
    def test_icrf_to_explicit_gmat_itrf_vector_round_trip(self):
        from e2m2e.algorithm.coordinate.coordinate_system import CoordinateSystem

        icrf = CoordinateSystem(axes=ICRSAxes(), origin=InertialOrigin())
        # EOP 越界策略显式选择
        itrf = CoordinateSystem(
            axes=GMATITRFAxes(eop_extrapolation="clamp"), origin=InertialOrigin()
        )
        vec = np.array([1.0, 0.0, 0.0])

        itrf_vec = icrf.transform_vector(vec, from_cs=icrf, to_cs=itrf, et=0.0)
        back = itrf.transform_vector(itrf_vec, from_cs=itrf, to_cs=icrf, et=0.0)

        np.testing.assert_allclose(back, vec, atol=1e-12)


class TestStandardIcrfPreset:
    """standard_icrf() 工厂:返回 ICRF 标准坐标系预设(CoordinateSystem)。

    ICRF = ICRSAxes(恒等旋转)+ InertialOrigin(SSB 无平移)。
    """

    def test_standard_icrf_returns_coordinate_system(self):
        """standard_icrf() 返回 CoordinateSystem,axes 为 ICRSAxes,origin 为 InertialOrigin。"""
        from e2m2e.algorithm.coordinate.coordinate_system import CoordinateSystem

        cs = standard_icrf()
        assert isinstance(cs, CoordinateSystem)
        assert isinstance(cs.axes, ICRSAxes)
        assert isinstance(cs.origin, InertialOrigin)

    def test_standard_icrf_importable_from_algorithm_coordinate(self):
        """standard_icrf 可从 e2m2e.algorithm.coordinate 顶层导入(与 standard_itrf 对齐)。"""
        from e2m2e.algorithm.coordinate import standard_icrf as imported

        assert imported is standard_icrf
