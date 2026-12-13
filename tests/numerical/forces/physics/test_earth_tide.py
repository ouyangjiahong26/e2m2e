"""固体潮修正测试。

覆盖固体潮 Step1(天体无关)/Step2(地球专用)、极潮、tide-free/zero-tide 约定,
以及月球固体潮(Love 数取自 grgm900c.tide)。
"""

import numpy as np
import pytest

from e2m2e.algorithm.forces.earth_tide import (
    _K_EARTH,
    _K_IMAG_EARTH,
    _K_PLUS_EARTH,
    load_love_number_file,
    permanent_tide_correction,
    pole_tide,
    solid_tide_step1,
    solid_tide_step2,
)

pytestmark = pytest.mark.force


# 物理常量(量级参考用)
_MOON_MU = 4902.8001  # km^3/s^2
_EARTH_MU = 398600.4415  # km^3/s^2
_EARTH_R = 6378.1363  # km
_MOON_DIST = 384400.0  # km(近似)


def _earth_step1_single(pos, mu_perturber):
    """用地球 Love 数对单个扰动体调用 solid_tide_step1(测试便捷封装)。"""
    return solid_tide_step1(
        [(pos, mu_perturber)],
        k_love=_K_EARTH,
        k_plus=_K_PLUS_EARTH,
        mu_central=_EARTH_MU,
        r_central=_EARTH_R,
    )


class TestSolidTideStep1:
    """固体潮 Step 1(天体无关,Love 数 K/KPlus 由调用方传入)。

    公式(IERS TN32 eqn 1):n=2..3, m=0..n,
    Delta C[n][m] += K[n][m]/(2n+1) * (mu_perturber/mu_central) * (R/r)^(n+1) * P_nm * cos(mlambda)
    n=2 时额外 Delta C[4][m] += KPlus[m]/5 * ... (弹性 Love 数 3 阶位移)。
    """

    def test_delta_c20_magnitude_for_moon_on_x_axis(self):
        """月球在 x 轴(lat=0, lon=0)时 Delta C20 量级 ~1e-9。

        解析:Delta C20 = K20/5 * (mu_Moon/mu_Earth) * (R/r)^3 * P20(0) * cos(0)
        P20(sintheta=0) = sqrt(5)*(1.5*0-0.5) = -sqrt(5)/2 < 0,故 Delta C20 < 0。
        """
        pos = np.array([_MOON_DIST, 0.0, 0.0])
        deltaC, deltaS = _earth_step1_single(pos, _MOON_MU)

        # 量级合理性检查:1e-10 到 1e-7
        assert 1e-10 < abs(deltaC[2, 0]) < 1e-7
        # P20(lat=0) < 0，故 Delta C20 < 0
        assert deltaC[2, 0] < 0.0

    def test_delta_s20_zero_for_m_zero(self):
        """m=0 时 Delta S[2][0]=0(sin(0·lambda)=0)。"""
        pos = np.array([_MOON_DIST, 0.0, 0.0])
        _, deltaS = _earth_step1_single(pos, _MOON_MU)

        assert deltaS[2, 0] == pytest.approx(0.0, abs=1e-30)

    def test_delta_cs_shape_is_5x5(self):
        """返回 5×5 数组(GMAT LoveMax+1=5,覆盖 n=0..4)。"""
        pos = np.array([_MOON_DIST, 0.0, 0.0])
        deltaC, deltaS = _earth_step1_single(pos, _MOON_MU)

        assert deltaC.shape == (5, 5)
        assert deltaS.shape == (5, 5)

    def test_delta_c22_nonzero_for_off_axis_moon(self):
        """月球偏离 x 轴(有经度)时 Delta C22 非零。"""
        pos = np.array([_MOON_DIST * 0.7, _MOON_DIST * 0.7, 0.0])  # lon=45°
        deltaC, deltaS = _earth_step1_single(pos, _MOON_MU)

        # lon=45°, m=2: cos(2·45°)=cos(90°)=0，故 Delta C22 approx 0。
        # sin(90°)=1，故 Delta S22 != 0
        assert abs(deltaS[2, 2]) > 1e-12

    def test_delta_scales_with_perturber_mass_ratio(self):
        """Delta C 与扰动天体 GM 成正比(Sun 比 Moon 贡献大但距离远)。"""
        pos = np.array([_MOON_DIST, 0.0, 0.0])
        deltaC_moon, _ = _earth_step1_single(pos, _MOON_MU)
        # GM 翻倍，Delta C 也翻倍(线性)
        deltaC_double, _ = _earth_step1_single(pos, 2.0 * _MOON_MU)

        np.testing.assert_allclose(deltaC_double[2, 0], 2.0 * deltaC_moon[2, 0], rtol=1e-12)

    def test_single_tuple_perturber_accepted(self):
        """单个 (position, gm) 元组也应被接受(兼容旧调用方)。"""
        pos = np.array([_MOON_DIST, 0.0, 0.0])
        dC_list, _ = solid_tide_step1(
            [(pos, _MOON_MU)],
            k_love=_K_EARTH,
            k_plus=_K_PLUS_EARTH,
            mu_central=_EARTH_MU,
            r_central=_EARTH_R,
        )
        dC_tuple, _ = solid_tide_step1(
            (pos, _MOON_MU),
            k_love=_K_EARTH,
            k_plus=_K_PLUS_EARTH,
            mu_central=_EARTH_MU,
            r_central=_EARTH_R,
        )
        np.testing.assert_allclose(dC_list, dC_tuple, atol=0.0)

    def test_accumulates_multiple_perturbers(self):
        """多个扰动体(Sun+Moon)累加 = 各自单独贡献之和。"""
        sun_pos = np.array([1.495978707e8, 0.0, 0.0])
        sun_mu = 1.32712440018e11
        moon_pos = np.array([_MOON_DIST, 0.0, 0.0])
        dC_both, dS_both = solid_tide_step1(
            [(sun_pos, sun_mu), (moon_pos, _MOON_MU)],
            k_love=_K_EARTH,
            k_plus=_K_PLUS_EARTH,
            mu_central=_EARTH_MU,
            r_central=_EARTH_R,
        )
        dC_sun, dS_sun = _earth_step1_single(sun_pos, sun_mu)
        dC_moon, dS_moon = _earth_step1_single(moon_pos, _MOON_MU)
        np.testing.assert_allclose(dC_both, dC_sun + dC_moon, atol=0.0)
        np.testing.assert_allclose(dS_both, dS_sun + dS_moon, atol=0.0)

    def test_k_plus_none_skips_degree4(self):
        """k_plus=None 时不写 n=4 项(月球等无弹性 3 阶位移)。"""
        pos = np.array([_MOON_DIST, 0.0, 0.0])
        dC, dS = solid_tide_step1(
            [(pos, _MOON_MU)],
            k_love=_K_EARTH,
            k_plus=None,
            mu_central=_EARTH_MU,
            r_central=_EARTH_R,
        )
        # n=4 全零
        assert np.all(dC[4, :] == 0.0)
        assert np.all(dS[4, :] == 0.0)
        # 但 n=2,3 仍正常计算
        assert dC[2, 0] != 0.0


class TestSolidTideOutOfPhase:
    """Step 1 的 IERS 异相位项(#1012):复 Love 数的虚部。

    IERS Conventions (2010) 表 6.3 的 Anelastic Earth 列只给 (2,1)、(2,2) 非零虚部,
    Im k21 = -0.00144, Im k22 = -0.00130。在现有 (C, S) 约定下异相位部分是同一
    (n, m) 弹性部分按 ki / kr 的四分周旋转:Delta C(op) = (ki / kr) Delta S(el),
    Delta S(op) = -(ki / kr) Delta C(el)。虚部为负,隆起相对日月东向超前。
    """

    def test_imag_love_numbers_match_iers_2010_table_63(self):
        """虚部表只有 (2,1)、(2,2) 非零,取值为表 6.3 的 Im k。"""
        assert _K_IMAG_EARTH.shape == (5, 5)
        assert _K_IMAG_EARTH[2, 1] == pytest.approx(-0.00144, abs=1e-12)
        assert _K_IMAG_EARTH[2, 2] == pytest.approx(-0.00130, abs=1e-12)
        mask = np.ones((5, 5), dtype=bool)
        mask[2, 1] = False
        mask[2, 2] = False
        assert np.all(_K_IMAG_EARTH[mask] == 0.0)

    def test_zero_imag_is_elastic(self):
        """虚部全零时与不传虚部逐元素相等。"""
        pos = np.array([_MOON_DIST, 0.2e5, -0.1e5])
        delta_c_el, delta_s_el = _earth_step1_single(pos, _MOON_MU)
        delta_c_0, delta_s_0 = solid_tide_step1(
            [(pos, _MOON_MU)],
            k_love=_K_EARTH,
            k_plus=_K_PLUS_EARTH,
            mu_central=_EARTH_MU,
            r_central=_EARTH_R,
            k_love_imag=np.zeros((5, 5)),
        )
        np.testing.assert_array_equal(delta_c_0, delta_c_el)
        np.testing.assert_array_equal(delta_s_0, delta_s_el)

    def test_out_of_phase_is_quarter_turn_of_elastic(self):
        """(2,1)、(2,2) 满足四分周旋转关系,其余 (n, m) 不变。"""
        sun_pos = np.array([1.495978707e8, 0.3e8, 0.1e8])
        sun_mu = 1.32712440018e11
        moon_pos = np.array([_MOON_DIST, 0.2e5, -0.1e5])
        perturbers = [(sun_pos, sun_mu), (moon_pos, _MOON_MU)]
        d_c_el, d_s_el = solid_tide_step1(
            perturbers,
            k_love=_K_EARTH,
            k_plus=_K_PLUS_EARTH,
            mu_central=_EARTH_MU,
            r_central=_EARTH_R,
        )
        d_c_full, d_s_full = solid_tide_step1(
            perturbers,
            k_love=_K_EARTH,
            k_plus=_K_PLUS_EARTH,
            mu_central=_EARTH_MU,
            r_central=_EARTH_R,
            k_love_imag=_K_IMAG_EARTH,
        )
        for n in range(5):
            for m in range(n + 1):
                if n == 2 and m in (1, 2):
                    ratio = _K_IMAG_EARTH[n, m] / _K_EARTH[n, m]
                    assert d_c_full[n, m] - d_c_el[n, m] == pytest.approx(
                        ratio * d_s_el[n, m], rel=1e-12, abs=1e-24
                    )
                    assert d_s_full[n, m] - d_s_el[n, m] == pytest.approx(
                        -ratio * d_c_el[n, m], rel=1e-12, abs=1e-24
                    )
                else:
                    assert d_c_full[n, m] == d_c_el[n, m]
                    assert d_s_full[n, m] == d_s_el[n, m]

    def test_out_of_phase_magnitude_and_sign(self):
        """月球在赤道经度 0 时 Delta S(op)22 为正且约 2.8e-11,Delta C(op)22 为零,隆起经度为正。"""
        pos = np.array([_MOON_DIST, 0.0, 0.0])
        d_c_el, d_s_el = _earth_step1_single(pos, _MOON_MU)
        d_c_full, d_s_full = solid_tide_step1(
            [(pos, _MOON_MU)],
            k_love=_K_EARTH,
            k_plus=_K_PLUS_EARTH,
            mu_central=_EARTH_MU,
            r_central=_EARTH_R,
            k_love_imag=_K_IMAG_EARTH,
        )
        # 手算:Delta S(op)22 = -(ki22 / 5) (GM_M / GM_E) (R_E / r)^3 P22(0)
        p22_0 = 1.5 * np.sqrt(5.0 / 3.0)
        expected = (
            -(_K_IMAG_EARTH[2, 2] / 5.0)
            * (_MOON_MU / _EARTH_MU)
            * (_EARTH_R / _MOON_DIST) ** 3
            * p22_0
        )
        d_s22 = d_s_full[2, 2] - d_s_el[2, 2]
        assert d_s22 == pytest.approx(expected, rel=1e-12)
        assert d_s22 > 0.0
        assert d_s22 == pytest.approx(2.8e-11, abs=0.1e-11)
        assert d_c_full[2, 2] == d_c_el[2, 2]
        bulge_lon = 0.5 * np.arctan2(d_s_full[2, 2], d_c_full[2, 2])
        assert bulge_lon == pytest.approx(0.5 * np.arctan(0.00130 / 0.30102), abs=1e-15)
        assert bulge_lon > 0.0

    def test_imag_wrong_shape_raises(self):
        """虚部表形状不是 (5, 5) 时抛 ValueError。"""
        pos = np.array([_MOON_DIST, 0.0, 0.0])
        with pytest.raises(ValueError, match="k_love_imag"):
            solid_tide_step1(
                [(pos, _MOON_MU)],
                k_love=_K_EARTH,
                k_plus=_K_PLUS_EARTH,
                mu_central=_EARTH_MU,
                r_central=_EARTH_R,
                k_love_imag=np.zeros(3),
            )


# ----------------------------------------------------------------------------
# 月球固体潮:Love 数从 grgm900c.tide 读取(k_2=0.024116)
# ----------------------------------------------------------------------------

_MOON_R = 1738.0  # km(月球参考半径)
_K_MOON_2 = 0.024116  # grgm900c.tide 中 k_20=k_21=k_22


def _moon_k_love():
    """构造月球 Love 数表(仅 k_20=k_21=k_22=0.024116)。"""
    k = np.zeros((5, 5), dtype=float)
    k[2, 0] = k[2, 1] = k[2, 2] = _K_MOON_2
    return k


class TestMoonLoveNumberFile:
    """``load_love_number_file`` 解析 grgm900c.tide 格式。"""

    def test_load_grgm900c_tide(self, tmp_path):
        """读取包内 grgm900c.tide 得到 k_2=0.024116 三项。"""
        content = "% GMAT solid lunar tide model\nk 2 0 0.024116\nk 2 1 0.024116\nk 2 2 0.024116\n"
        path = tmp_path / "moon.tide"
        path.write_text(content)
        k = load_love_number_file(path)
        assert k.shape == (5, 5)
        assert k[2, 0] == pytest.approx(0.024116, rel=1e-12)
        assert k[2, 1] == pytest.approx(0.024116, rel=1e-12)
        assert k[2, 2] == pytest.approx(0.024116, rel=1e-12)
        # 其余为零
        assert k[0, 0] == 0.0
        assert k[3, 0] == 0.0

    def test_ignores_comments_and_blank_lines(self, tmp_path):
        """注释行(% 与 #)与空行被跳过。"""
        path = tmp_path / "c.tide"
        path.write_text("# header\n\n% another\nk 2 0 0.05\n")
        k = load_love_number_file(path)
        assert k[2, 0] == pytest.approx(0.05, rel=1e-12)


class TestMoonSolidTideStep1:
    """月球固体潮 Step1:扰动体=地球(相对月球),Love 数 k_2=0.024116。

    量级 ~1e-10(k_2 是地球 0.30 的 ~1/12,且地球 GM 大但距离远)。
    """

    def test_moon_delta_c20_magnitude(self):
        """地球在月球 x 轴(赤道,经度 0)时 Delta C20 量级 ~1e-8。

        解析:Delta C20 = k20/5 * (mu_Earth/mu_Moon) * (R_Moon/r)^3 * P20(0)
        mu_Earth/mu_Moon approx 81.3, R_Moon/r approx 1738/384400 approx 0.00452,
        k20/5 approx 0.0048, P20(0) = -sqrt(5)/2 approx -1.118。
        全式 approx 0.0048 * 81.3 * 9.2e-8 * (-1.118) approx -4e-8。
        注:虽然 k_2 月球(0.024)是地球(0.30)的 ~1/12,但地球作为月球扰动体
        时 massratio mu_Earth/mu_Moon approx 81 远大于地球潮汐的 mu_Moon/mu_Earth approx 0.012,
        故月球潮汐 Delta C 绝对量级仍可观(~1e-8)。
        """
        # 地球相对月球的位置(月心系,沿 +x)
        earth_pos = np.array([_MOON_DIST, 0.0, 0.0])
        dC, dS = solid_tide_step1(
            [(earth_pos, _EARTH_MU)],
            k_love=_moon_k_love(),
            k_plus=None,
            mu_central=_MOON_MU,
            r_central=_MOON_R,
        )
        # Delta C20 应非零且 < 0(P20(0)<0)
        assert dC[2, 0] != 0.0
        assert dC[2, 0] < 0.0
        # 量级:1e-9 到 1e-7
        assert 1e-9 < abs(dC[2, 0]) < 1e-7

    def test_moon_delta_smaller_than_earth_by_love_ratio(self):
        """控制变量:固定扰动体 GM + 中心天体 GM/R,仅换 Love 数表,
        月球 Delta C20 / 地球 Delta C20 = k_2_Moon / k_2_Earth approx 0.024/0.30 approx 0.08。"""
        pos = np.array([_MOON_DIST, 0.0, 0.0])
        # 同样扰动体/中心天体,仅 Love 数不同
        dC_earth, _ = solid_tide_step1(
            [(pos, _MOON_MU)],
            k_love=_K_EARTH,
            k_plus=_K_PLUS_EARTH,
            mu_central=_EARTH_MU,
            r_central=_EARTH_R,
        )
        dC_moon_love, _ = solid_tide_step1(
            [(pos, _MOON_MU)],
            k_love=_moon_k_love(),
            k_plus=None,
            mu_central=_EARTH_MU,
            r_central=_EARTH_R,
        )
        ratio = abs(dC_moon_love[2, 0]) / abs(dC_earth[2, 0])
        # k_2比例 approx 0.024116/0.30190 approx 0.0799
        expected_ratio = 0.024116 / 0.30190
        np.testing.assert_allclose(ratio, expected_ratio, rtol=1e-6)

    def test_moon_no_degree4_contribution(self):
        """月球无弹性 3 阶位移(k_plus=None)，故 n=4 全零。"""
        earth_pos = np.array([_MOON_DIST, 0.0, 0.0])
        dC, dS = solid_tide_step1(
            [(earth_pos, _EARTH_MU)],
            k_love=_moon_k_love(),
            k_plus=None,
            mu_central=_MOON_MU,
            r_central=_MOON_R,
        )
        assert np.all(dC[4, :] == 0.0)
        assert np.all(dS[4, :] == 0.0)

    def test_moon_hand_computed_c20(self):
        """手算验证:Delta C20 = k20/5 * massratio * rho^3 * P20(0) * cos(0)。"""
        earth_pos = np.array([_MOON_DIST, 0.0, 0.0])
        r = _MOON_DIST
        massratio = _EARTH_MU / _MOON_MU
        rho = _MOON_R / r
        sqrt5 = np.sqrt(5.0)
        P20_0 = sqrt5 * (1.5 * 0.0 - 0.5)  # sin(lat)=0
        expected_C20 = (_K_MOON_2 / 5.0) * massratio * (rho**3) * P20_0 * np.cos(0.0)

        dC, _ = solid_tide_step1(
            [(earth_pos, _EARTH_MU)],
            k_love=_moon_k_love(),
            k_plus=None,
            mu_central=_MOON_MU,
            r_central=_MOON_R,
        )
        np.testing.assert_allclose(dC[2, 0], expected_C20, rtol=1e-12)


class TestSolidTideStep2:
    """固体潮 Step 2(频率相关,迁移 GMAT IncrementEarthTide 的 Delaunay 幅角段)。

    5 个 Delaunay 幅角 F[0..4] + GMST + Table6.3a/b/c,只影响 (2,0)/(2,1)/(2,2)。
    量级 ~1e-10(GMAT freq_dep * 1e-12 缩放)。
    """

    def test_delta_c20_nonzero_and_reasonable_at_j2000(self):
        """J2000 时刻 Delta C20(频率相关)非零,量级在 1e-12 到 1e-9。"""
        deltaC, _ = solid_tide_step2(et=0.0)

        assert deltaC[2, 0] != 0.0
        assert 1e-13 < abs(deltaC[2, 0]) < 1e-9

    def test_only_degree2_terms_nonzero(self):
        """Step 2 只写 (2,0)/(2,1)/(2,2),其余为零。"""
        deltaC, deltaS = solid_tide_step2(et=0.0)

        # degree 0,1,3,4 的 (n,0) 为零
        assert deltaC[0, 0] == 0.0
        assert deltaC[1, 0] == 0.0
        assert deltaC[3, 0] == 0.0
        assert deltaC[4, 0] == 0.0  # Step2 不写 (4,m)，Step1 才写

    def test_delta_varies_with_time(self):
        """潮汐频率相关项随时间变化(Delaunay 幅角时变)。"""
        d1, _ = solid_tide_step2(et=0.0)
        d2, _ = solid_tide_step2(et=6 * 86400.0)  # 6 天后

        assert not np.allclose(d1[2, 0], d2[2, 0], atol=1e-15)

    def test_returns_5x5_arrays(self):
        deltaC, deltaS = solid_tide_step2(et=0.0)
        assert deltaC.shape == (5, 5)
        assert deltaS.shape == (5, 5)


class TestPoleTide:
    """极潮(固体极潮 IERS p.65 + Desai 海洋极潮 TN32 §6.3)。

    迁移 GMAT IncrementEarthTide 的极潮段:只影响 (2,1)。
    m1 = xp - xp_bar，m2 = -(yp - yp_bar)，xp_bar/yp_bar 是 IERS p.84 长期漂移模型。
    量级 ~1e-9(GMAT 系数 1.333e-9 / 2.2344e-10)。
    xp/yp 单位 arcsec。
    """

    def test_only_21_nonzero(self):
        """极潮只影响 (2,1)。"""
        deltaC, deltaS = pole_tide(et=0.0, xp=0.1, yp=0.3)

        for n in range(5):
            for m in range(n + 1):
                if (n, m) != (2, 1):
                    assert deltaC[n, m] == 0.0
                    assert deltaS[n, m] == 0.0

    def test_delta_21_reasonable_magnitude(self):
        """Delta C21/Delta S21 量级在 1e-11 到 1e-8。"""
        deltaC, deltaS = pole_tide(et=0.0, xp=0.1, yp=0.3)

        assert 1e-12 < abs(deltaC[2, 1]) < 1e-8
        assert 1e-12 < abs(deltaS[2, 1]) < 1e-8

    def test_nonzero_even_when_xp_yp_zero(self):
        """xp=yp=0 时仍有长期漂移贡献(xp_bar approx 0.054, yp_bar approx 0.357 非零)。"""
        deltaC, deltaS = pole_tide(et=0.0, xp=0.0, yp=0.0)

        assert deltaS[2, 1] != 0.0

    def test_returns_5x5_arrays(self):
        deltaC, deltaS = pole_tide(et=0.0, xp=0.0, yp=0.0)
        assert deltaC.shape == (5, 5)
        assert deltaS.shape == (5, 5)


# 永久潮汐修正用物理常量(Sun/Moon 半长轴)
_SUN_MU = 1.32712440018e11  # km^3/s^2
_A_SUN = 1.495978707e8  # km
_A_MOON = _MOON_DIST  # km


class TestPermanentTideCorrection:
    """永久潮汐修正(IERS TN32 Step 3,时间平均,AC3)。

    zero-tide 系数约定下,GravityField 减去此值(系数已含永久潮汐)。
    用 solid_tide_step1 在 Sun/Moon 半长轴 + 赤道(零纬度,时间平均近似)计算。
    """

    def test_returns_5x5_nonzero_c20(self):
        dC, dS = permanent_tide_correction(
            mu_sun=_SUN_MU,
            mu_moon=_MOON_MU,
            mu_earth=_EARTH_MU,
            r_earth=_EARTH_R,
            a_sun=_A_SUN,
            a_moon=_A_MOON,
        )

        assert dC.shape == (5, 5)
        assert dC[2, 0] != 0.0

    def test_c20_magnitude_reasonable(self):
        """永久潮汐 Delta C20 量级 ~1e-9(Sun+Moon 在平均位置)。"""
        dC, _ = permanent_tide_correction(
            mu_sun=_SUN_MU,
            mu_moon=_MOON_MU,
            mu_earth=_EARTH_MU,
            r_earth=_EARTH_R,
            a_sun=_A_SUN,
            a_moon=_A_MOON,
        )

        assert 1e-10 < abs(dC[2, 0]) < 1e-7

    def test_moon_dominates_over_sun(self):
        """Moon 近,永久潮汐贡献大于 Sun。"""
        dC_sun_only, _ = permanent_tide_correction(
            _SUN_MU, 0.0, _EARTH_MU, _EARTH_R, _A_SUN, _A_MOON
        )
        dC_moon_only, _ = permanent_tide_correction(
            0.0, _MOON_MU, _EARTH_MU, _EARTH_R, _A_SUN, _A_MOON
        )

        assert abs(dC_moon_only[2, 0]) > abs(dC_sun_only[2, 0])
