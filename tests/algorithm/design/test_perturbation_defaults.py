"""设计模块部分摄动字典的默认值语义（#985）。

设计模块缺省用炮弹光压与关闭耦合项，站保模块相同。部分字典必须按各自
模块的默认补齐，不能回落到数据模板的 ECOM 与耦合项默认。
"""

from __future__ import annotations

import pytest

from e2m2e.algorithm.design.design_orbit import (
    DEFAULT_DESIGN_PERTURBATION,
    _resolve_design_perturbation,
)
from e2m2e.algorithm.forces.force_mapping import perturbation_to_force_config
from e2m2e.algorithm.station_keeping.controller import _DEFAULT_CTRL_PERTURBATION

pytestmark = pytest.mark.orchestration


def test_design_and_control_defaults_match():
    assert DEFAULT_DESIGN_PERTURBATION == _DEFAULT_CTRL_PERTURBATION


@pytest.mark.parametrize(
    "partial",
    [
        None,
        {},
        {"tide": 0},
        {"sun_body": 1, "planets": 1},
        {"solar_radiation": 2},
        {"atmosphere": 1},
    ],
)
def test_same_partial_dict_yields_same_force_config(partial):
    design = _resolve_design_perturbation(partial)
    control = {**_DEFAULT_CTRL_PERTURBATION, **(partial or {})}
    assert design == control
    assert perturbation_to_force_config(design) == perturbation_to_force_config(control)


def test_partial_dict_missing_srp_keeps_cannonball_and_coupling_off():
    switches = _resolve_design_perturbation({"tide": 0})
    assert switches["solar_radiation"] == 1
    assert switches["coupling"] == 0

    config = perturbation_to_force_config(switches)
    types = [force["type"] for force in config["forces"]]
    assert "SolarRadiationPressure" in types
    assert "EcomSolarRadiationPressure" not in types
    earth_field = next(
        force
        for force in config["forces"]
        if force["type"] == "GravityField" and force["params"]["body"] == "EARTH"
    )
    assert earth_field["params"]["tide_mode"] == "none"


def test_partial_dict_with_body_switches_keeps_cannonball():
    """含 sun_body 与 planets 但缺 solar_radiation、coupling 时仍取炮弹光压与关闭耦合。"""
    switches = _resolve_design_perturbation({"sun_body": 1, "planets": 1})
    assert switches["solar_radiation"] == 1
    assert switches["coupling"] == 0

    config = perturbation_to_force_config(switches)
    types = [force["type"] for force in config["forces"]]
    assert "SolarRadiationPressure" in types
    assert "EcomSolarRadiationPressure" not in types
