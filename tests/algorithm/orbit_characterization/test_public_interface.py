"""地月空间轨道表征包的公开导入路径与 extra 名称测试。"""

from __future__ import annotations

import importlib
from pathlib import Path

import pytest
import tomllib

pytestmark = pytest.mark.interface


def test_orbit_characterization_package_exports_public_names() -> None:
    package = importlib.import_module("e2m2e.algorithm.orbit_characterization")

    for name in (
        "OrbitCharacterizationContext",
        "OrbitCharacterizationPipeline",
        "OrbitCharacterizationResult",
        "DynamicalSubstituteCorrector",
        "QuasiFloquetReducer",
        "CenterManifoldReducer",
        "LibrationCatalogTransformer",
    ):
        assert name in package.__all__
        assert getattr(package, name) is not None


def test_legacy_normal_form_package_removed() -> None:
    with pytest.raises(ModuleNotFoundError):
        importlib.import_module("e2m2e.algorithm.normal_form")
    with pytest.raises(ModuleNotFoundError):
        importlib.import_module("e2m2e.algorithm.normal_form.constants")


def test_pyproject_extra_renamed() -> None:
    pyproject = tomllib.loads(Path("pyproject.toml").read_text(encoding="utf-8"))
    extras = pyproject["project"]["optional-dependencies"]

    assert "orbit-characterization" in extras
    assert "normal-form" not in extras
    assert any(dep.startswith("sympy") for dep in extras["orbit-characterization"])
