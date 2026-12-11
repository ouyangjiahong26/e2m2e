"""简化岁差章动模块的同模型测试。

岁差角与章动角的期望值只能取模块多项式在 T = 1 处的字面值，作为回归基准值固定系数与
角秒换算。与 IAU 2006 的 Fukushima-Williams 参数相比，模块的岁差角多项式不含正负
2.650545 角秒的常数项，zeta_A 的二次与三次项、theta_A 的三次项系数也不同，章动只取
月球升交点项，两者都没有第二份独立实现可作参照。平黄赤交角的多项式是 IAU 2006 的
多项式截断到三次项，按已发表系数核对。矩阵与模块文档给出的旋转合成比较，另核对正交性
与行列式。岁差矩阵不含帧偏差，在 J2000 为单位阵，该约定由
test_mean_equator_matrix_has_no_frame_bias 固定。不与 SOFA 的完整级数比较，两侧不是
同一模型（#932）。章动矩阵的合成与同一组角度的真赤道到平赤道旋转相差 13.7 角秒，
记在模块文档与 ADR 0003 的 #942 修订小节。
"""

from __future__ import annotations

import numpy as np
import pytest
from numpy.testing import assert_allclose

from e2m2e.algorithm.coordinate.iau_2006 import (
    iau2000eq_matrix,
    iau2000eq_true_matrix,
    mean_obliquity,
    nutation_angles,
    nutation_matrix,
    precession_angles,
    precession_matrix,
)
from e2m2e.data.constants import DAYS_PER_JULIAN_CENTURY, SECONDS_PER_DAY

pytestmark = pytest.mark.data

ARCSEC = np.pi / (180.0 * 3600.0)
SECONDS_PER_JULIAN_CENTURY = DAYS_PER_JULIAN_CENTURY * SECONDS_PER_DAY

#: 测试历元的儒略世纪数，对应 2100 年。
T_TEST = 1.0
#: 三个岁差角 (zeta, theta, z) 在 T_TEST 的回归基准值，角秒，即模块多项式在该历元的字面值。
#: 与 IAU 2006 的 Fukushima-Williams 参数相比，模块的 zeta 与 z 不含正负 2.650545 角秒
#: 的常数项，zeta 的二次与三次项、theta 的三次项系数也不同。T_TEST 处 zeta 与 z 各差
#: 约 2.65 角秒，来自常数项，theta 差约 2.2e-5 角秒。两个常数项在矩阵合成
#: R3(-z) R2(theta) R3(-zeta) 中大部分抵消，用 IAU 2006 的参数合成岁差矩阵，保留常数项
#: 时与模块矩阵的元素差是 1.25e-7，去掉常数项后是 1.07e-10。
EXPECTED_PRECESSION_ARCSEC = (2306.40011428, 2003.72060896, 2307.18818417)
#: 平黄赤交角在 T_TEST 的期望值，角秒，IAU 2006 的多项式截断到三次项：
#: 84381.406 - 46.836769 - 0.0001831 + 0.00200340。
EXPECTED_OBLIQUITY_ARCSEC = 84334.5710513
#: 章动 (dpsi, deps) 在 T_TEST 的回归基准值，角秒。模块只取月球升交点项，升交点黄经
#: 取 450160.398036 - 6962890.5431 + 7.4722 + 0.007702，即 -6512722.665162 角秒。
EXPECTED_NUTATION_ARCSEC = (2.71720308, 9.08963753)


def _rotate_about_x(angle: float) -> np.ndarray:
    cos_angle, sin_angle = np.cos(angle), np.sin(angle)
    return np.array([[1.0, 0.0, 0.0], [0.0, cos_angle, -sin_angle], [0.0, sin_angle, cos_angle]])


def _rotate_about_y(angle: float) -> np.ndarray:
    cos_angle, sin_angle = np.cos(angle), np.sin(angle)
    return np.array([[cos_angle, 0.0, sin_angle], [0.0, 1.0, 0.0], [-sin_angle, 0.0, cos_angle]])


def _rotate_about_z(angle: float) -> np.ndarray:
    cos_angle, sin_angle = np.cos(angle), np.sin(angle)
    return np.array([[cos_angle, -sin_angle, 0.0], [sin_angle, cos_angle, 0.0], [0.0, 0.0, 1.0]])


class TestAngles:
    def test_precession_angles_are_pinned_at_the_test_epoch(self):
        """T_TEST 处三个岁差角等于模块多项式的字面值。"""
        expected = np.asarray(EXPECTED_PRECESSION_ARCSEC) * ARCSEC

        assert_allclose(precession_angles(T_TEST), expected, rtol=1e-12)

    def test_mean_obliquity_matches_published_coefficients(self):
        """平黄赤交角在 T = 0 取 J2000 值，在 T_TEST 等于 IAU 2006 多项式截断到三次项的值。"""
        assert mean_obliquity(0.0) == pytest.approx(84381.406 * ARCSEC, rel=1e-12)
        assert mean_obliquity(T_TEST) == pytest.approx(
            EXPECTED_OBLIQUITY_ARCSEC * ARCSEC, rel=1e-12
        )

    def test_nutation_angles_are_pinned_at_the_test_epoch(self):
        """T_TEST 处两个章动角等于模块月球升交点主项的字面值。"""
        dpsi, deps, _eps0 = nutation_angles(T_TEST)

        assert dpsi == pytest.approx(EXPECTED_NUTATION_ARCSEC[0] * ARCSEC, rel=1e-8)
        assert deps == pytest.approx(EXPECTED_NUTATION_ARCSEC[1] * ARCSEC, rel=1e-8)


class TestMatrices:
    def test_precession_matrix_is_the_documented_composition(self):
        """岁差矩阵等于 R3(-z) R2(theta) R3(-zeta)。"""
        zeta, theta, z = precession_angles(T_TEST)

        expected = _rotate_about_z(-z) @ _rotate_about_y(theta) @ _rotate_about_z(-zeta)

        assert_allclose(precession_matrix(T_TEST), expected, rtol=0.0, atol=1e-15)

    def test_nutation_matrix_is_the_documented_composition(self):
        """章动矩阵等于 R1(-(eps0 + deps)) R3(-dpsi) R1(eps0)。"""
        dpsi, deps, eps0 = nutation_angles(T_TEST)

        expected = _rotate_about_x(-(eps0 + deps)) @ _rotate_about_z(-dpsi) @ _rotate_about_x(eps0)

        assert_allclose(nutation_matrix(T_TEST), expected, rtol=0.0, atol=1e-15)

    def test_mean_equator_matrix_has_no_frame_bias(self):
        """iau2000eq_matrix 不含帧偏差，在 J2000 为单位阵，输出指向 J2000 平赤道。"""
        assert_allclose(iau2000eq_matrix(0.0), np.eye(3), rtol=0.0, atol=0.0)

    def test_mean_equator_matrix_equals_precession_matrix(self):
        """iau2000eq_matrix 只含岁差，等于同一历元的岁差矩阵。"""
        et = T_TEST * SECONDS_PER_JULIAN_CENTURY

        assert_allclose(iau2000eq_matrix(et), precession_matrix(T_TEST), rtol=0.0, atol=1e-15)

    def test_true_equator_matrix_is_nutation_times_precession(self):
        """iau2000eq_true_matrix 含岁差与章动，等于章动矩阵左乘岁差矩阵。"""
        et = T_TEST * SECONDS_PER_JULIAN_CENTURY

        expected = nutation_matrix(T_TEST) @ precession_matrix(T_TEST)

        assert_allclose(iau2000eq_true_matrix(et), expected, rtol=0.0, atol=1e-15)

    @pytest.mark.parametrize(
        ("builder", "argument"),
        [
            (precession_matrix, T_TEST),
            (nutation_matrix, T_TEST),
            (iau2000eq_matrix, T_TEST * SECONDS_PER_JULIAN_CENTURY),
            (iau2000eq_true_matrix, T_TEST * SECONDS_PER_JULIAN_CENTURY),
        ],
        ids=["precession", "nutation", "iau2000eq", "iau2000eq_true"],
    )
    def test_matrix_is_a_proper_rotation(self, builder, argument):
        """四个矩阵在 T_TEST 处满足 R R^T = I 且 det R = 1。"""
        rotation = builder(argument)

        assert_allclose(rotation @ rotation.T, np.eye(3), rtol=0.0, atol=1e-14)
        assert_allclose(np.linalg.det(rotation), 1.0, rtol=0.0, atol=1e-14)
