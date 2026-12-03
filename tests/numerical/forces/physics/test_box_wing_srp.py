"""平板、球面与 box-wing 光压的解析与几何验证（#979）。

断言只用解析公式、几何守恒与独立数值积分。文献数值只作人工对照，不进入断言。
平板符号约定固定为 ``e_S`` 由面元指向太阳、``e_N`` 为受照面外法向，
``cos(theta) = e_N . e_S > 0``，并用力学极限锁定方向。
"""

from __future__ import annotations

import numpy as np
import pytest
from numpy.testing import assert_allclose

from e2m2e.data.constants import SOLAR_PRESSURE_1AU
from scripts.research_box_wing_srp import (
    BoxWingSpacecraft,
    FlatPlateSpacecraft,
    Plate,
    box_wing_force,
    cannonball_acceleration,
    convex_box_plates,
    plate_equivalent_cr,
    plate_force,
    projected_area,
    projected_area_analytic,
    spherical_cr,
    spherical_cr_quadrature,
    validate_optical_coefficients,
)

pytestmark = pytest.mark.force

P = SOLAR_PRESSURE_1AU
E_S = np.array([1.0, 0.0, 0.0])


def test_pure_absorption_limit_points_along_light_direction() -> None:
    """纯吸收时力沿入射光传播方向，法向入射为 P A s_light。"""
    force = plate_force(2.0, E_S, E_S, 1.0, 0.0, 0.0)
    assert_allclose(force, -P * 2.0 * E_S, rtol=0.0, atol=1e-18)

    theta = np.radians(60.0)
    normal = np.array([np.cos(theta), np.sin(theta), 0.0])
    force = plate_force(2.0, normal, E_S, 1.0, 0.0, 0.0)
    assert_allclose(force, -P * 2.0 * np.cos(theta) * E_S, rtol=0.0, atol=1e-18)


def test_pure_specular_limit_is_twice_projected_area_along_normal() -> None:
    """纯镜面时力为 -2 P A cos^2(theta) e_N，法向入射为 2 P A s_light。"""
    force = plate_force(2.0, E_S, E_S, 0.0, 1.0, 0.0)
    assert_allclose(force, -2.0 * P * 2.0 * E_S, rtol=0.0, atol=1e-18)

    theta = np.radians(60.0)
    normal = np.array([np.cos(theta), np.sin(theta), 0.0])
    force = plate_force(2.0, normal, E_S, 0.0, 1.0, 0.0)
    expected = -2.0 * P * 2.0 * np.cos(theta) ** 2 * normal
    assert_allclose(force, expected, rtol=0.0, atol=1e-18)


def test_pure_diffuse_limit_has_normal_retention() -> None:
    """纯漫反射时法向入射为 (5/3) P A s_light。"""
    force = plate_force(2.0, E_S, E_S, 0.0, 0.0, 1.0)
    assert_allclose(force, -(5.0 / 3.0) * P * 2.0 * E_S, rtol=0.0, atol=1e-18)

    theta = np.radians(60.0)
    normal = np.array([np.cos(theta), np.sin(theta), 0.0])
    force = plate_force(2.0, normal, E_S, 0.0, 0.0, 1.0)
    expected = P * 2.0 * np.cos(theta) * (-E_S - (2.0 / 3.0) * normal)
    assert_allclose(force, expected, rtol=0.0, atol=1e-18)


@pytest.mark.parametrize(
    ("alpha", "rho", "delta"),
    [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0), (0.3, 0.1, 0.6)],
)
def test_normal_incidence_cr_is_one_plus_rho_plus_two_delta_over_three(
    alpha: float,
    rho: float,
    delta: float,
) -> None:
    """法向入射的平板等效 Cr 等于 1 + rho + 2 delta / 3。"""
    cr_from_formula = plate_equivalent_cr(0.0, alpha, rho, delta)
    assert cr_from_formula == pytest.approx(1.0 + rho + 2.0 * delta / 3.0)

    force = plate_force(3.0, E_S, E_S, alpha, rho, delta)
    cr_from_force = float(np.dot(force, -E_S)) / (P * 3.0)
    assert cr_from_force == pytest.approx(cr_from_formula, rel=1e-14)


@pytest.mark.parametrize("delta", [0.0, 0.2, 0.6, 1.0])
def test_spherical_cr_closed_form(delta: float) -> None:
    """球面等效 Cr 只依赖漫反射率，等于 1 + 4 delta / 9。"""
    assert spherical_cr(delta) == pytest.approx(1.0 + 4.0 * delta / 9.0)


@pytest.mark.parametrize("delta", [0.0, 0.2, 0.6, 1.0])
def test_spherical_cr_matches_hemisphere_quadrature(delta: float) -> None:
    """受照半球数值积分与球面 Cr 闭式公式一致。"""
    numerical = spherical_cr_quadrature(delta, n_theta=200, n_phi=400)
    assert numerical == pytest.approx(1.0 + 4.0 * delta / 9.0, abs=1e-4)


def test_spherical_cr_quadrature_is_independent_of_specular_fraction() -> None:
    """球面 Cr 与镜面反射率无关，数值积分同样如此。"""
    zero_specular = spherical_cr_quadrature(0.2, rho=0.0)
    some_specular = spherical_cr_quadrature(0.2, rho=0.3)
    # 纯镜面必须取 delta=0，否则 alpha=1-rho-delta 为负。
    full_specular = spherical_cr_quadrature(0.0, rho=1.0)
    assert some_specular == pytest.approx(zero_specular, abs=1e-12)
    assert full_specular == pytest.approx(1.0, abs=1e-4)


def test_convex_box_face_sum_equals_analytic_projection() -> None:
    """凸长方体 6 面投影面积求和等于解析投影面积。"""
    size = (2.0, 3.0, 4.0)
    plates = convex_box_plates(size, (0.3, 0.1, 0.6))
    rng = np.random.default_rng(979)
    for _ in range(24):
        direction = rng.normal(size=3)
        direction /= np.linalg.norm(direction)
        assert projected_area(plates, direction) == pytest.approx(
            projected_area_analytic(size, direction),
            abs=1e-12,
        )


def test_convex_box_force_equals_manual_plate_sum() -> None:
    """面元组总力等于逐块平板力之和，且不受加总顺序影响。"""
    size = (2.0, 3.0, 4.0)
    optics = (0.3, 0.1, 0.6)
    plates = convex_box_plates(size, optics)
    rng = np.random.default_rng(979)
    for _ in range(8):
        direction = rng.normal(size=3)
        direction /= np.linalg.norm(direction)
        total = box_wing_force(plates, direction)
        manual = np.zeros(3)
        for plate in plates:
            manual += plate_force(
                plate.area_m2,
                plate.normal,
                direction,
                plate.alpha,
                plate.rho,
                plate.delta,
            )
        assert_allclose(total, manual, rtol=0.0, atol=1e-15)


def test_panel_front_and_back_are_lit_only_on_the_side_facing_sun() -> None:
    """零厚度帆板正面与反面只在 n . e_S > 0 时受力。"""
    front = Plate(8.0, (1.0, 0.0, 0.0), 0.8, 0.1, 0.1)
    back = Plate(8.0, (-1.0, 0.0, 0.0), 0.3, 0.1, 0.6)

    sunward = box_wing_force([front, back], E_S)
    expected_front = plate_force(8.0, (1.0, 0.0, 0.0), E_S, 0.8, 0.1, 0.1)
    assert_allclose(sunward, expected_front, rtol=0.0, atol=1e-18)

    anti_sunward = box_wing_force([front, back], -E_S)
    expected_back = plate_force(8.0, (-1.0, 0.0, 0.0), -E_S, 0.3, 0.1, 0.6)
    assert_allclose(anti_sunward, expected_back, rtol=0.0, atol=1e-18)

    edge_on = box_wing_force([front, back], np.array([0.0, 1.0, 0.0]))
    assert_allclose(edge_on, np.zeros(3), rtol=0.0, atol=0.0)


def test_optical_coefficients_must_be_non_negative_and_sum_to_one() -> None:
    """alpha + rho + delta 不等于 1 或出现负值时显式报错。"""
    with pytest.raises(ValueError, match="equal 1"):
        plate_force(1.0, E_S, E_S, 0.3, 0.3, 0.3)
    with pytest.raises(ValueError, match="equal 1"):
        Plate(1.0, (1.0, 0.0, 0.0), 0.5, 0.5, 0.5)
    with pytest.raises(ValueError, match="non-negative"):
        validate_optical_coefficients(1.1, -0.1, 0.0)


def test_box_wing_force_is_continuous_in_panel_angle() -> None:
    """帆板转角变化时总力连续，中点与两侧结果一致。"""
    spacecraft = BoxWingSpacecraft(
        mass_kg=1000.0,
        body_size_m=(2.0, 2.0, 2.0),
        body_optics=(0.3, 0.1, 0.6),
    )
    middle = spacecraft.force(E_S, E_S, np.pi / 4.0)
    lower = spacecraft.force(E_S, E_S, np.pi / 4.0 - 1e-6)
    upper = spacecraft.force(E_S, E_S, np.pi / 4.0 + 1e-6)
    assert np.linalg.norm(upper - lower) < 1e-5 * np.linalg.norm(middle)
    assert np.linalg.norm(middle - 0.5 * (lower + upper)) < 1e-8 * np.linalg.norm(middle)

    edge = spacecraft.force(E_S, E_S, np.pi / 2.0)
    edge_lower = spacecraft.force(E_S, E_S, np.pi / 2.0 - 1e-7)
    edge_upper = spacecraft.force(E_S, E_S, np.pi / 2.0 + 1e-7)
    assert np.linalg.norm(edge_upper - edge_lower) < 1e-6 * np.linalg.norm(edge)


def test_box_wing_degrades_to_body_only_when_panels_are_edge_on() -> None:
    """帆板转角 90 度时帆板投影为零，总力退化到本体 6 面。"""
    spacecraft = BoxWingSpacecraft(
        mass_kg=1000.0,
        body_size_m=(2.0, 2.0, 2.0),
        body_optics=(0.3, 0.1, 0.6),
    )
    body_only = box_wing_force(
        convex_box_plates((2.0, 2.0, 2.0), (0.3, 0.1, 0.6)),
        E_S,
    )
    assert_allclose(
        spacecraft.force(E_S, E_S, np.pi / 2.0),
        body_only,
        rtol=0.0,
        atol=1e-18,
    )


def test_box_wing_degrades_to_body_only_without_panels() -> None:
    """帆板数量为零时 box-wing 只保留本体 6 面。"""
    spacecraft = BoxWingSpacecraft(
        mass_kg=1000.0,
        body_size_m=(2.0, 2.0, 2.0),
        body_optics=(0.3, 0.1, 0.6),
        panel_count=0,
    )
    body_only = box_wing_force(
        convex_box_plates((2.0, 2.0, 2.0), (0.3, 0.1, 0.6)),
        E_S,
    )
    assert_allclose(spacecraft.force(E_S, E_S, 0.4), body_only, rtol=0.0, atol=1e-18)


def test_pure_absorption_plate_degrades_to_unit_cr_cannonball() -> None:
    """法向入射的纯吸收平板等于 Cr = 1 的同面积 cannonball。"""
    plate = FlatPlateSpacecraft(
        mass_kg=200.0,
        area_m2=100.0,
        optics=(1.0, 0.0, 0.0),
    )
    force = plate.force(E_S, 0.0)
    assert_allclose(force, -P * 100.0 * E_S, rtol=0.0, atol=1e-16)

    acceleration = cannonball_acceleration(
        E_S,
        cr=1.0,
        area_m2=100.0,
        mass_kg=200.0,
    )
    assert_allclose(acceleration, force / 200.0 / 1000.0, rtol=1e-15, atol=0.0)
