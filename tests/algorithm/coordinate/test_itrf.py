"""ITRF 坐标轴、天体原点与标准坐标系测试。

覆盖 ITRF93/GMAT 近似/ICRF 集成与标准预设工厂。
"""

import erfa
import numpy as np
import pytest

from e2m2e.algorithm.coordinate.gmat_itrf import J2000_JD, J2000_MJD, GmatItrfReduction
from e2m2e.algorithm.coordinate.gmat_time import TimeSystemConverter
from e2m2e.algorithm.coordinate.iau_2006 import nutation_angles
from e2m2e.algorithm.coordinate.standard_axes import (
    GMATITRFAxes,
    IAU2000EqAxes,
    ICRSAxes,
    ITRFApproxAxes,
    ITRFAxes,
    ITRFSpiceAxes,
    standard_icrf,
    standard_itrf,
)
from e2m2e.algorithm.coordinate.standard_origins import CelestialBodyOrigin, InertialOrigin
from e2m2e.algorithm.coordinate.xys import ErfaXysProvider
from e2m2e.data.constants import DAYS_PER_JULIAN_CENTURY, EARTH, SECONDS_PER_DAY
from e2m2e.data.frames.eop import EopFile
from e2m2e.data.frames.gmat_fixture import CoordinateDataError, gmat_fixture_path
from e2m2e.data.frames.leap_seconds import TaiUtcTable

pytestmark = pytest.mark.data


@pytest.fixture
def itrf_spice(spice_manager):
    """根 conftest 的 ``spice_manager`` 加上 body-fixed 内核（ITRF93/MOON_PA）。

    内核路径经 ``SPICE_KERNEL_DIR`` 解析（``kernel_helpers``），用例结束逆序
    卸载。装载中途失败时 ``load_body_fixed_kernels`` 也会先卸载已装载项。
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
        pytest.skip("ITRF93 地球二进制 PCK 不可用，检查 SPICE_KERNEL_DIR 下的 body-fixed 内核")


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
        """请求帧无法解析时必须报错，即使 IAU_EARTH 可用也不降级。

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
    @pytest.fixture
    def gmat_reduction(self):
        """由公开工厂组装的 GMAT 原生 ITRF 约化与它的时间换算器。"""
        converter = TimeSystemConverter(TaiUtcTable.from_file(gmat_fixture_path("tai-utc.dat")))
        eop = EopFile.from_file(gmat_fixture_path("eopc04_08.62-now.trimmed"))
        reduction = GmatItrfReduction(converter, eop, ErfaXysProvider(), eop_extrapolation="clamp")
        return converter, reduction

    def test_explicit_gmat_itrf_runs_with_committed_fixtures(self):
        axes = GMATITRFAxes(eop_extrapolation="clamp")

        rotation, rate = axes.rotation_and_rate(0.0)

        np.testing.assert_allclose(rotation @ rotation.T, np.eye(3), atol=1e-14)
        assert rate.shape == (3, 3)

    @pytest.mark.parametrize(
        "utc_epoch",
        ["2000-01-01T00:00:00", "2017-01-01T00:00:00", "2026-06-12T00:00:00"],
    )
    def test_rotation_matches_the_cio_reduction_of_its_inputs(
        self, spice_manager, gmat_reduction, utc_epoch
    ):
        """旋转矩阵等于约化各阶段的同一组输入经 ERFA ``c2t06a`` 组出的矩阵的转置。

        约化由时间换算给出的 TT 与 UT1、EOP 给出的极移、IAU 2006/2000A 的 ``X,Y,s``
        与地球自转角组成。``c2t06a`` 用同一组 TT、UT1 与极移按同一模型组出天球到
        地球的矩阵，是这条计算流程的定义性参照。两侧是同一模型，比较只看合成是否正确
        （#932）。
        """
        converter, reduction = gmat_reduction
        et = spice_manager.utc_to_et(utc_epoch)
        sample = reduction.eop_sample_for_et(et)
        tt_jd = converter.et_to_tt_mjd(et) + 2400000.5
        ut1_jd = converter.et_to_utc_mjd(et) + sample.ut1_utc / SECONDS_PER_DAY + 2400000.5
        tt1, tt2 = float(np.floor(tt_jd)), tt_jd - float(np.floor(tt_jd))
        ut11, ut12 = float(np.floor(ut1_jd)), ut1_jd - float(np.floor(ut1_jd))
        expected = np.asarray(erfa.c2t06a(tt1, tt2, ut11, ut12, sample.x_rad, sample.y_rad)).T

        rotation, _rate = reduction.rotation_and_rate(et)
        np.testing.assert_allclose(rotation, expected, rtol=0.0, atol=1e-10)
        np.testing.assert_allclose(
            GMATITRFAxes(eop_extrapolation="clamp").rotation_matrix(et),
            expected,
            rtol=0.0,
            atol=1e-10,
        )


class TestITRFApproxAxes:
    def test_rotation_matrix_orthogonal(self, itrf_spice):
        axes = ITRFApproxAxes()
        et = itrf_spice.utc_to_et("2024-01-01T00:00:00")

        rotation = axes.rotation_matrix(et)

        np.testing.assert_allclose(rotation @ rotation.T, np.eye(3), atol=1e-12)
        np.testing.assert_allclose(np.linalg.det(rotation), 1.0, atol=1e-12)

    def test_angular_velocity_z_is_positive_earth_rotation(self, itrf_spice):
        """角速度 z 分量应为正（地球东向自转，omega_z approx +7.292e-5 rad/s）。

        角速度符号错误会连带大气阻力相对速度计算错误，本测试检查方向是否正确。
        """
        axes = ITRFApproxAxes()
        et = itrf_spice.utc_to_et("2024-01-01T00:00:00")

        omega = axes.angular_velocity(et)

        assert omega[2] > 0.0, f"地球东向自转要求 omega_z > 0，实际 {omega[2]:.4e}"
        np.testing.assert_allclose(omega[2], 7.2921150e-5, rtol=1e-3)

    def test_rotation_applies_gmst_after_precession(self, itrf_spice):
        """旋转矩阵由岁差矩阵右乘绕 z 轴的恒星时角合成。

        左乘 ``IAU2000EqAxes`` 岁差矩阵的转置消去岁差后，残余是绕 z 轴的纯旋转，转角
        是以 TDB 日数代入的 GMST82 多项式加黄经章动在赤道上的投影 ``dpsi cos eps0``。
        转角与该多项式之差和模块自己的章动角逐位一致，恒星时角里丢掉这一项时用例
        失败。本用例不核对以 UT1 日为自变量的已发表 GMST82 公式，两者的差由
        ``test_rotation_angle_takes_tdb_days`` 核对。
        """
        et = itrf_spice.utc_to_et("2024-01-01T00:00:00")

        rotation = ITRFApproxAxes().rotation_matrix(et)
        residual = IAU2000EqAxes().rotation_matrix(et).T @ rotation
        angle = np.arctan2(residual[1, 0], residual[0, 0])
        cos_angle, sin_angle = np.cos(angle), np.sin(angle)
        about_z = np.array(
            [[cos_angle, -sin_angle, 0.0], [sin_angle, cos_angle, 0.0], [0.0, 0.0, 1.0]]
        )
        np.testing.assert_allclose(residual, about_z, rtol=0.0, atol=1e-12)

        days = et / SECONDS_PER_DAY
        centuries = et / (DAYS_PER_JULIAN_CENTURY * SECONDS_PER_DAY)
        gmst_deg = (
            280.46061837
            + 360.98564736629 * days
            + 0.000387933 * centuries**2
            - centuries**3 / 38710000.0
        )
        expected = np.deg2rad(gmst_deg % 360.0)
        wrapped = (angle - expected + np.pi) % (2.0 * np.pi) - np.pi
        dpsi, _deps, eps0 = nutation_angles(centuries)
        assert wrapped == pytest.approx(dpsi * np.cos(eps0), abs=1e-12)

    @pytest.mark.parametrize("utc_epoch", ["2000-01-01T12:00:00", "2017-01-01T12:00:00"])
    def test_rotation_angle_takes_tdb_days(self, itrf_spice, utc_epoch):
        """自转角按 TDB 日数代入多项式，与按 UT1 日数代入的自转角之差等于时间差折算的转角。

        ``erfa.gmst82`` 是已发表公式的独立实现。删去黄经章动投影后，实现角与代 UT1 日
        的公式之差，应等于同一公式代 TDB 日与代 UT1 日之差，也等于 360.98564736629 度
        每天乘 TDB 与 UT1 的时间差。实测 2000-01-01 为 0.2667 度，2017-01-01 为 0.2866
        度，即 ``ITRFApproxAxes`` 文档记录的约 0.29 度。实现改取 UT1 日时本用例失败，
        类文档与 ADR 0003 的修订小节须随之改写。
        """
        et = itrf_spice.utc_to_et(utc_epoch)
        converter = TimeSystemConverter(TaiUtcTable.from_file(gmat_fixture_path("tai-utc.dat")))
        eop = EopFile.from_file(gmat_fixture_path("eopc04_08.62-now.trimmed"))
        reduction = GmatItrfReduction(converter, eop, ErfaXysProvider(), eop_extrapolation="raise")
        sample = reduction.eop_sample_for_et(et)
        ut1_jd = converter.et_to_utc_mjd(et) + sample.ut1_utc / SECONDS_PER_DAY + 2400000.5
        ut1_days = ut1_jd - J2000_JD
        tdb_days = converter.et_to_tdb_mjd(et) - J2000_MJD

        rotation = ITRFApproxAxes().rotation_matrix(et)
        residual = IAU2000EqAxes().rotation_matrix(et).T @ rotation
        angle = np.arctan2(residual[1, 0], residual[0, 0])
        centuries = et / (DAYS_PER_JULIAN_CENTURY * SECONDS_PER_DAY)
        dpsi, _deps, eps0 = nutation_angles(centuries)
        gmst = angle - dpsi * np.cos(eps0)

        measured = np.angle(np.exp(1j * (gmst - erfa.gmst82(J2000_JD, ut1_days))))
        expected = np.angle(
            np.exp(1j * (erfa.gmst82(J2000_JD, tdb_days) - erfa.gmst82(J2000_JD, ut1_days)))
        )
        assert measured == pytest.approx(expected, abs=1e-8)
        assert measured == pytest.approx(
            np.deg2rad(360.98564736629 * (tdb_days - ut1_days)), abs=1e-8
        )


class TestICRFITRFIntegrationWithSpice:
    """ICRF 与 ITRF 之间经 CoordinateSystem 的集成测试,SPICE pxform 作参考源。

    验收判据:ICRF 与 ITRF 之间的旋转矩阵元素误差 < 1e-12,
    所有矩阵满足正交性 < 1e-14。把 standard_icrf() 与
    ITRFSpiceAxes + CelestialBodyOrigin('EARTH') 组合,验证 CoordinateSystem
    走出的转换与 SPICE pxform 直接对比。
    """

    def test_icrf_itrf_rotation_matches_pxform(self, itrf_spice, requires_itrf93):
        """ICRF 转 ITRF 的向量变换与 spiceypy.pxform('J2000','ITRF93',et) 元素差 < 1e-12。"""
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
        """ICRF 与 ITRF 之间计算流程两端的 Axes 旋转矩阵 R @ R.T = I,误差 < 1e-14。"""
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
        """standard_icrf 可从 e2m2e.algorithm.coordinate 顶层导入(与 standard_itrf 一致)。"""
        from e2m2e.algorithm.coordinate import standard_icrf as imported

        assert imported is standard_icrf
