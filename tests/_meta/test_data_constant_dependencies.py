"""数据层单一来源的架构约束测试。"""

from __future__ import annotations

import ast
import importlib
import inspect
import pathlib

import pytest

from e2m2e.data.constants import (
    SECONDS_PER_DAY,
    SECONDS_PER_JULIAN_YEAR,
    SPEED_OF_LIGHT_KMS,
    Datum,
)
from e2m2e.data.constants.bodies import EARTH, MOON, SUN
from e2m2e.data.templates import CHAR_LENGTH_KM, EARTH_MOON_MU

pytestmark = pytest.mark.aux


def test_algorithm_defaults_are_sourced_from_data_constants():
    """算法默认值必须从 data.constants 取值，不能在算法层重新定义。"""
    from e2m2e.algorithm.dynamics.bcr4bp_system import BCR4BPSystem
    from e2m2e.algorithm.dynamics.cr3bp_system import CR3BPSystem
    from e2m2e.algorithm.family.orbits.walk import CHAR_LENGTH_KM as family_char_length
    from e2m2e.algorithm.forces.force_mapping import perturbation_to_force_config
    from e2m2e.algorithm.forces.gravity_file import _DEFAULT_MU
    from e2m2e.algorithm.propagation import _DEFAULT_FORCE_CONFIG
    from e2m2e.algorithm.transfer import orchestrator
    from e2m2e.algorithm.transfer.hohmann import eci_to_synodic_display

    assert SUN.gm_by_datum["DE440"] == BCR4BPSystem.SUN_GM_KM3_S2
    assert CR3BPSystem.DAY == SECONDS_PER_DAY
    assert CR3BPSystem.YEAR == SECONDS_PER_JULIAN_YEAR
    assert EARTH.gm_by_datum["DE421"] == _DEFAULT_MU
    assert family_char_length == CHAR_LENGTH_KM
    assert orchestrator._MU_EM == EARTH_MOON_MU
    display_sig = inspect.signature(eci_to_synodic_display)
    assert display_sig.parameters["mu_em"].default == EARTH_MOON_MU
    assert display_sig.parameters["du_km"].default == CHAR_LENGTH_KM

    from e2m2e.algorithm.transfer.transfer_optimization import DROTRONLPOptimizer

    assert EARTH.mean_radius_km / CHAR_LENGTH_KM == DROTRONLPOptimizer.EARTH_RADIUS_ND
    assert MOON.mean_radius_km / CHAR_LENGTH_KM == DROTRONLPOptimizer.MOON_RADIUS_ND
    assert _DEFAULT_FORCE_CONFIG["forces"][0]["params"]["mu"] == Datum.DE440.earth_gm

    relativity_cfg = perturbation_to_force_config({"relativity": 1})
    relativity = next(
        force for force in relativity_cfg["forces"] if force["type"] == "RelativisticCorrection"
    )
    assert relativity["params"]["c"] == SPEED_OF_LIGHT_KMS


def test_retired_1965_mu_literal_absent_from_package_source():
    """ADR 0022 退役的 1965 年地月质量比不得再以数值字面量进入 e2m2e/。

    符号级断言覆盖不到函数局部变量与默认参数写法，这里按 AST 数值常量
    对全包作补充扫描。docstring 与注释是字符串节点，说明废弃历史的文字
    引用不受影响。
    """
    retired_mu = 0.0121506683
    package_dir = pathlib.Path(importlib.import_module("e2m2e").__file__).parent
    offenders: list[str] = []
    for source_path in sorted(package_dir.rglob("*.py")):
        tree = ast.parse(source_path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and node.value == retired_mu:
                offenders.append(f"{source_path.relative_to(package_dir.parent)}:{node.lineno}")
    assert not offenders, (
        "e2m2e/ 内仍有退役的 1965 年地月质量比数值字面量（ADR 0022，"
        "应取 data.templates 的 EARTH_MOON_MU）：\n" + "\n".join(f"  {site}" for site in offenders)
    )
