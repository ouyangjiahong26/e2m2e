"""对象化轨道设计任务入口的公共接口。"""

from __future__ import annotations

import pytest

import e2m2e.api.models as models
from e2m2e.algorithm.catalog_sweep import supported_orbit_types
from e2m2e.api import default_tool_providers, tool_inventory
from e2m2e.api.execution import requires_binary_frames, requires_worker
from e2m2e.api.models import DesignOrbitRequest, OrbitFamilySpec

pytestmark = pytest.mark.interface


def test_design_orbit_selects_the_single_orbit_task_and_exposes_one_tool() -> None:
    request = DesignOrbitRequest.model_validate(
        {
            "kind": "orbit_design",
            "orbit_type": "dro",
            "amplitude": 10000.0,
        }
    )

    assert request.root.kind == "orbit_design"
    assert request.root.orbit_type == "dro"

    tools = {item.name: item for item in tool_inventory(default_tool_providers())}
    assert tools["design_orbit"].request_model is DesignOrbitRequest
    assert tools["design_orbit"].long_running is True
    assert "orbit_family_generation" not in tools
    assert "catalog_sweep" not in tools
    assert not hasattr(models, "FamilyGenerationRequest")
    assert not hasattr(models, "CatalogSweepRequest")


def test_family_task_and_sweep_share_the_complete_family_dispatch() -> None:
    model_families = {orbit_type for orbit_type, _ in OrbitFamilySpec.valid_range_contexts()}

    assert supported_orbit_types() == model_families
    assert len(model_families) == 15


def test_sweep_accepts_a_complete_family_request_outside_the_legacy_grids() -> None:
    request = DesignOrbitRequest.model_validate(
        {
            "kind": "orbit_sweep",
            "family_requests": [
                {
                    "orbit_type": "figure_eight",
                    "libration_point": 2,
                    "north_south": 1,
                    "min_x0_km": 388900.0,
                    "max_x0_km": 393000.0,
                    "n_orbits": 1,
                }
            ],
        }
    )

    assert request.root.family_requests[0].orbit_type == "figure_eight"


@pytest.mark.parametrize(
    "extra",
    [
        {"libration_points": [1]},
        {"n_orbits": 3},
    ],
)
def test_sweep_rejects_top_level_overrides_with_family_requests(
    extra: dict[str, object],
) -> None:
    with pytest.raises(ValueError, match="不能同时给出"):
        DesignOrbitRequest.model_validate(
            {
                "kind": "orbit_sweep",
                "family_requests": [{"orbit_type": "dro", "n_orbits": 1}],
                **extra,
            }
        )


def test_sweep_rejects_a_grid_deprecated_by_the_family_request_form() -> None:
    with pytest.raises(ValueError, match="不支持扫描维度"):
        DesignOrbitRequest.model_validate(
            {
                "kind": "orbit_sweep",
                "orbit_types": ["dro"],
                "max_amplitudes_km": [3000.0],
                "n_orbits": 1,
            }
        )


@pytest.mark.parametrize(
    ("payload", "expected"),
    [
        (
            {"kind": "orbit_design", "orbit_type": "dro", "amplitude": 10000.0, "n_orbits": 2},
            "n_orbits",
        ),
        (
            {"kind": "orbit_family", "orbit_type": "dro", "amplitude": 10000.0},
            "amplitude",
        ),
    ],
)
def test_task_kind_rejects_fields_owned_by_another_task(
    payload: dict[str, object], expected: str
) -> None:
    with pytest.raises(ValueError, match=expected):
        DesignOrbitRequest.model_validate(payload)


def test_only_family_and_sweep_tasks_use_the_worker_process() -> None:
    assert requires_worker("design_orbit", {"kind": "orbit_design"}) is False
    assert requires_worker("design_orbit", {"kind": "orbit_family"}) is True
    assert requires_worker("design_orbit", {"kind": "orbit_sweep"}) is True
    assert requires_worker("design_orbit", []) is False
    assert requires_binary_frames("design_orbit", {"kind": "orbit_design"}) is False
    assert requires_binary_frames("design_orbit", {"kind": "orbit_family"}) is True
