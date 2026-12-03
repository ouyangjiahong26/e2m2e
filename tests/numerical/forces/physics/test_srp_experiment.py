"""光压实验规格：参考辐照度、阴影半径与单点加速度查询。

覆盖 #980 的公共实验契约。物理对照用解析 cannonball 与 ECOM 的 dyb[0]
退化，不引入外部软件输出。
"""

from __future__ import annotations

import numpy as np
import pytest

from e2m2e.algorithm.forces import ForceModel, PointMassGravity
from e2m2e.algorithm.forces.ecom_srp import EcomSolarRadiationPressure
from e2m2e.algorithm.forces.shadow import ConicalShadowModel
from e2m2e.algorithm.forces.srp import SolarRadiationPressure
from e2m2e.data.constants import AU_KM, SOLAR_PRESSURE_1AU
from e2m2e.data.constants.bodies import EARTH
from e2m2e.integrators import RkMethod, propagate_compiled
from tests.numerical.forces.conftest import EARTH_MU

pytestmark = pytest.mark.force


def test_srp_spec_carries_reference_irradiance_and_shadow_radii() -> None:
    """实验规格把参考辐照度与自定义阴影半径写进力元组。"""
    shadow = ConicalShadowModel(bodies=["EARTH"], radii={"EARTH": 7000.0})
    srp = SolarRadiationPressure(
        area=10.0,
        mass=1000.0,
        cr=1.5,
        shadow=shadow,
        reference_irradiance_w_m2=1361.0,
    )

    assert srp.reference_irradiance_w_m2 == pytest.approx(1361.0)
    assert srp.to_rust_spec(None) == (
        "srp",
        10.0,
        1000.0,
        1.5,
        ["EARTH"],
        {"EARTH": 7000.0},
        1361.0,
    )


def test_ecom_spec_carries_reference_irradiance_and_shadow_radii() -> None:
    """ECOM 实验规格同样携带参考辐照度与自定义阴影半径。"""
    shadow = ConicalShadowModel(bodies=["MOON"], radii={"MOON": 1800.0})
    ecom = EcomSolarRadiationPressure(
        dyb=[0.01] + [0.0] * 8,
        shadow=shadow,
        reference_irradiance_w_m2=1361.0,
    )

    assert ecom.reference_irradiance_w_m2 == pytest.approx(1361.0)
    assert ecom.to_rust_spec(None) == (
        "ecom_srp",
        [0.01] + [0.0] * 8,
        ["MOON"],
        {"MOON": 1800.0},
        1361.0,
    )


def test_reference_irradiance_must_be_positive() -> None:
    """参考辐照度必须为正的有限值。"""
    with pytest.raises(ValueError, match="reference_irradiance"):
        SolarRadiationPressure(area=10.0, mass=1000.0, reference_irradiance_w_m2=0.0)
    with pytest.raises(ValueError, match="reference_irradiance"):
        EcomSolarRadiationPressure(dyb=[0.01] * 9, reference_irradiance_w_m2=-1.0)


def test_shadow_rejects_sun_as_occulting_body() -> None:
    """SUN 是光源，不能作为遮挡体。"""
    with pytest.raises(ValueError, match="SUN"):
        ConicalShadowModel(bodies=["SUN"])


def test_unknown_shadow_body_requires_explicit_radius() -> None:
    """未知遮挡体没有显式半径时报错，给出半径后可构造。"""
    with pytest.raises(ValueError, match="PLUTO"):
        ConicalShadowModel(bodies=["PLUTO"])

    model = ConicalShadowModel(bodies=["PLUTO"], radii={"PLUTO": 1188.3})
    assert model.body_radius("PLUTO") == pytest.approx(1188.3)


@pytest.mark.spice
def test_reference_irradiance_scales_single_point_acceleration(earth_icrf_system) -> None:
    """1367 与 1361 W/m^2 的单点加速度比等于辐照度比。"""
    system = earth_icrf_system
    et = system.spice.utc_to_et("2025-06-21T11:00:06")
    state = np.array([6778.0, 0.0, 0.0, 0.0, 7.7, 0.0])

    legacy = SolarRadiationPressure(
        area=10.0, mass=1000.0, cr=1.5, reference_irradiance_w_m2=1367.0
    ).compute_acceleration(et, state, "EARTH")
    tsi = SolarRadiationPressure(
        area=10.0, mass=1000.0, cr=1.5, reference_irradiance_w_m2=1361.0
    ).compute_acceleration(et, state, "EARTH")

    assert np.linalg.norm(legacy) / np.linalg.norm(tsi) == pytest.approx(1367.0 / 1361.0)


@pytest.mark.spice
def test_cannonball_single_point_matches_analytic(earth_icrf_system) -> None:
    """单点查询的 cannonball 加速度与解析式一致。"""
    system = earth_icrf_system
    et = system.spice.utc_to_et("2025-06-21T11:00:06")
    state = np.array([6778.0, 0.0, 0.0, 0.0, 7.7, 0.0])
    area, mass, cr = 10.0, 1000.0, 1.5

    acceleration = SolarRadiationPressure(area=area, mass=mass, cr=cr).compute_acceleration(
        et, state, "EARTH"
    )

    sun_pos = np.asarray(system.spice.get_body_state("SUN", et, "J2000", "EARTH")[:3])
    sun_to_sc = state[:3] - sun_pos
    distance = np.linalg.norm(sun_to_sc)
    expected_magnitude = SOLAR_PRESSURE_1AU * (AU_KM / distance) ** 2 * cr * area / mass / 1000.0
    expected_direction = sun_to_sc / distance

    assert np.linalg.norm(acceleration) == pytest.approx(expected_magnitude, rel=1e-10)
    assert np.dot(acceleration, expected_direction) == pytest.approx(
        np.linalg.norm(acceleration), rel=1e-12
    )


@pytest.mark.spice
def test_ecom_dyb0_matches_cannonball_single_point(earth_icrf_system) -> None:
    """ECOM 仅 dyb[0] 非零时与 cannonball 的单点加速度逐分量一致。"""
    system = earth_icrf_system
    et = system.spice.utc_to_et("2025-06-21T11:00:06")
    state = np.array([6778.0, 0.0, 0.0, 0.0, 7.7, 0.0])
    area, mass, cr = 10.0, 1000.0, 1.5

    srp = SolarRadiationPressure(area=area, mass=mass, cr=cr)
    ecom = EcomSolarRadiationPressure(dyb=[cr * area / mass] + [0.0] * 8)

    np.testing.assert_allclose(
        ecom.compute_acceleration(et, state, "EARTH"),
        srp.compute_acceleration(et, state, "EARTH"),
        rtol=1e-12,
        atol=0.0,
    )


@pytest.mark.spice
def test_custom_shadow_radius_changes_single_point_acceleration(earth_icrf_system) -> None:
    """自定义地球半径改变半影区的单点光压加速度。"""
    system = earth_icrf_system
    et = system.spice.utc_to_et("2025-06-21T11:00:06")
    sun_pos = np.asarray(system.spice.get_body_state("SUN", et, "J2000", "EARTH")[:3])
    sun_dir = sun_pos / np.linalg.norm(sun_pos)
    perp = np.cross(sun_dir, [0.0, 0.0, 1.0])
    if np.linalg.norm(perp) < 1e-9:
        perp = np.cross(sun_dir, [1.0, 0.0, 0.0])
    perp /= np.linalg.norm(perp)

    position = -sun_dir * 1.0e6 + perp * 7000.0
    state = np.array([*position, 0.0, 0.0, 0.0])
    default = SolarRadiationPressure(
        area=100.0,
        mass=100.0,
        cr=2.0,
        shadow=ConicalShadowModel(bodies=["EARTH"]),
    ).compute_acceleration(et, state, "EARTH")
    enlarged = SolarRadiationPressure(
        area=100.0,
        mass=100.0,
        cr=2.0,
        shadow=ConicalShadowModel(
            bodies=["EARTH"],
            radii={"EARTH": 2.0 * EARTH.gravity_ref_radius_km},
        ),
    ).compute_acceleration(et, state, "EARTH")

    assert np.linalg.norm(enlarged) < np.linalg.norm(default)
    assert np.linalg.norm(enlarged - default) > 1e-12


@pytest.mark.spice
def test_custom_shadow_radius_reaches_compiled_propagation(earth_icrf_system) -> None:
    """自定义阴影半径在编译传播路径生效，轨迹与默认半径可区分。"""
    system = earth_icrf_system
    et = system.spice.utc_to_et("2025-06-21T11:00:06")
    sun_pos = np.asarray(system.spice.get_body_state("SUN", et, "J2000", "EARTH")[:3])
    sun_dir = sun_pos / np.linalg.norm(sun_pos)
    perp = np.cross(sun_dir, [0.0, 0.0, 1.0])
    if np.linalg.norm(perp) < 1e-9:
        perp = np.cross(sun_dir, [1.0, 0.0, 0.0])
    perp /= np.linalg.norm(perp)

    position = -sun_dir * 1.0e6 + perp * 7000.0
    radius = np.linalg.norm(position)
    velocity_dir = np.cross(position, [0.0, 0.0, 1.0])
    if np.linalg.norm(velocity_dir) < 1e-9:
        velocity_dir = np.cross(position, [1.0, 0.0, 0.0])
    velocity_dir /= np.linalg.norm(velocity_dir)
    state = np.concatenate([position, velocity_dir * np.sqrt(EARTH_MU / radius)])

    def propagate(shadow: ConicalShadowModel) -> np.ndarray:
        model = ForceModel(
            system,
            [
                PointMassGravity("EARTH", mu=EARTH_MU),
                SolarRadiationPressure(area=100.0, mass=100.0, cr=2.0, shadow=shadow),
            ],
        )
        result = model.propagate(state, (et, et + 600.0), t_eval=[et, et + 600.0])
        return np.asarray(result["states"][-1])

    default = propagate(ConicalShadowModel(bodies=["EARTH"]))
    enlarged = propagate(
        ConicalShadowModel(
            bodies=["EARTH"],
            radii={"EARTH": 2.0 * EARTH.gravity_ref_radius_km},
        )
    )

    assert np.linalg.norm(enlarged[:3] - default[:3]) > 1e-8


@pytest.mark.spice
def test_empty_shadow_list_means_full_sun(earth_icrf_system) -> None:
    """空遮挡体列表与无阴影模型给出同一单点加速度。"""
    system = earth_icrf_system
    et = system.spice.utc_to_et("2025-06-21T11:00:06")
    state = np.array([6778.0, 0.0, 0.0, 0.0, 7.7, 0.0])

    no_shadow = SolarRadiationPressure(area=10.0, mass=1000.0, cr=1.5)
    empty = SolarRadiationPressure(
        area=10.0,
        mass=1000.0,
        cr=1.5,
        shadow=ConicalShadowModel(bodies=[]),
    )

    np.testing.assert_allclose(
        empty.compute_acceleration(et, state, "EARTH"),
        no_shadow.compute_acceleration(et, state, "EARTH"),
        rtol=1e-12,
        atol=0.0,
    )


@pytest.mark.spice
def test_compiled_parser_accepts_legacy_srp_and_ecom_tuples(earth_icrf_system) -> None:
    """旧短力元组与显式 None 的新元组经编译传播得到同一结果。"""
    system = earth_icrf_system
    et = system.spice.utc_to_et("2025-06-21T11:00:06")
    state = [6778.0, 0.0, 0.0, 0.0, 7.7, 0.0]
    t_eval = [et, et + 600.0]

    def propagate(forces: list[tuple]) -> np.ndarray:
        result = propagate_compiled(
            RkMethod.PD45,
            et,
            state,
            60.0,
            1e-12,
            t_eval,
            "EARTH",
            forces,
            1000,
        )
        return np.asarray(result["states"])

    legacy_srp = [("point_mass", EARTH_MU), ("srp", 10.0, 1000.0, 1.5, [])]
    explicit_srp = [
        ("point_mass", EARTH_MU),
        ("srp", 10.0, 1000.0, 1.5, [], None, None),
    ]
    np.testing.assert_array_equal(propagate(legacy_srp), propagate(explicit_srp))

    dyb = [1.0e-5] + [0.0] * 8
    legacy_ecom = [("point_mass", EARTH_MU), ("ecom_srp", dyb, [])]
    explicit_ecom = [("point_mass", EARTH_MU), ("ecom_srp", dyb, [], None, None)]
    np.testing.assert_array_equal(propagate(legacy_ecom), propagate(explicit_ecom))
