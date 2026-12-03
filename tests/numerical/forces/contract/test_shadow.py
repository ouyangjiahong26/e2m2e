"""ConicalShadowModel 构造与半径表契约。

验证默认遮挡体、body 大写规范化、半径表与 radii 覆盖；阴影几何物理见
``physics/test_shadow.py``。
"""

from __future__ import annotations

import pytest

from e2m2e.algorithm.forces.shadow import ConicalShadowModel

pytestmark = pytest.mark.force


def test_default_bodies_is_earth_only() -> None:
    """默认遮挡体仅地球。"""
    model = ConicalShadowModel()
    assert model.bodies == ("EARTH",)


def test_bodies_normalized_uppercase() -> None:
    """遮挡体名大写规范化。"""
    model = ConicalShadowModel(bodies=["earth", "Moon"])
    assert model.bodies == ("EARTH", "MOON")


def test_radii_table_has_earth_and_moon() -> None:
    """半径表含地球与月球（验收：支持地球和月球两个遮挡天体）。"""
    model = ConicalShadowModel(bodies=["EARTH", "MOON"])
    assert model.body_radius("EARTH") == pytest.approx(6378.1363)
    assert model.body_radius("MOON") == pytest.approx(1737.4)


def test_unknown_body_without_override_raises() -> None:
    """未知遮挡体未提供 radii 覆盖 → ValueError。"""
    with pytest.raises(ValueError, match="MARS"):
        ConicalShadowModel(bodies=["MARS"])


def test_unknown_body_with_radii_override_ok() -> None:
    """未知遮挡体通过 radii 覆盖可构造。"""
    model = ConicalShadowModel(bodies=["MARS"], radii={"MARS": 3389.5})
    assert model.body_radius("MARS") == pytest.approx(3389.5)


def test_sun_cannot_be_occulting_body() -> None:
    """SUN 是光源，不能作为遮挡体。"""
    with pytest.raises(ValueError, match="SUN"):
        ConicalShadowModel(bodies=["SUN"])


def test_builtin_body_radius_override() -> None:
    """内置天体的默认半径可以被 radii 覆盖。"""
    model = ConicalShadowModel(bodies=["EARTH"], radii={"EARTH": 7000.0})
    assert model.body_radius("EARTH") == pytest.approx(7000.0)
    assert model.radii == {"EARTH": 7000.0}


@pytest.mark.parametrize("bad_radius", [0.0, -1.0, float("nan"), float("inf")])
def test_radii_must_be_positive_and_finite(bad_radius: float) -> None:
    """自定义半径必须为正的有限值。"""
    with pytest.raises(ValueError, match="positive and finite"):
        ConicalShadowModel(bodies=["EARTH"], radii={"EARTH": bad_radius})


def test_empty_bodies_means_full_sun() -> None:
    """空遮挡体列表表示无遮挡，合成份额为 1.0。"""
    model = ConicalShadowModel(bodies=[])
    assert model.bodies == ()
    assert model._combine_body_fluxes([], [], []) == pytest.approx(1.0)
