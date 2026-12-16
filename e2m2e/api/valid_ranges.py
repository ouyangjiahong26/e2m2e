"""请求侧条件值域清单（valid_ranges）。"""

from __future__ import annotations

from e2m2e.status import ConvergenceState, FailureCause

from .models import (
    BuiltinDroSeed,
    OrbitDesignTaskRequest,
    OrbitFamilySpec,
    QuasiDroBranch,
    QuasiDroContinuationRequest,
    QuasiDroDesignRequest,
    RangeSpec,
    ValidRangesResponse,
)
from .tooling import mcp_exposed

__all__ = ["valid_ranges"]


@mcp_exposed
def valid_ranges() -> ValidRangesResponse:
    """请求侧条件值域清单：design_orbit 与族生成的合法参数区间及离散选项，无参数。

    包版本即值域版本，调用方每会话取一次、升级后刷新。区间与校验器同源，
    直接使用请求模型的 valid_ranges/valid_options，不另存副本。区间携带字段
    单位，缺省为无量纲或计数值。
    """

    def context_key(orbit_type: str, point: int | None) -> str:
        return orbit_type if point is None else f"{orbit_type}_L{point}"

    design_units = OrbitDesignTaskRequest.field_units()
    design_orbit = {
        context_key(orbit_type, point): {
            field: RangeSpec.from_numeric_range(numeric_range, unit=design_units.get(field))
            for field, numeric_range in OrbitDesignTaskRequest.valid_ranges(
                orbit_type, collinear_point=point
            ).items()
        }
        for orbit_type, point in OrbitDesignTaskRequest.valid_range_contexts()
    }
    family_contexts = OrbitFamilySpec.valid_range_contexts()
    family_units = OrbitFamilySpec.field_units()
    orbit_family_ranges = {
        context_key(orbit_type, point): {
            field: RangeSpec.from_numeric_range(numeric_range, unit=family_units.get(field))
            for field, numeric_range in OrbitFamilySpec.valid_ranges(
                orbit_type, libration_point=point
            ).items()
        }
        for orbit_type, point in family_contexts
    }
    orbit_family_options = {
        orbit_type: {
            field: list(values)
            for field, values in OrbitFamilySpec.valid_options(orbit_type).items()
        }
        for orbit_type, _ in family_contexts
    }

    quasi_dro_ranges: dict[str, dict[str, RangeSpec]] = {}
    quasi_dro_options: dict[str, dict[str, list[str]]] = {}
    for task_name, model in (
        ("quasi_dro_design", QuasiDroDesignRequest),
        ("quasi_dro_continuation", QuasiDroContinuationRequest),
    ):
        units = model.field_units()
        options = {field: list(values) for field, values in model.valid_options().items()}
        for branch in QuasiDroBranch:
            context = f"{task_name}:{branch.value}"
            quasi_dro_ranges[context] = {
                field: RangeSpec.from_numeric_range(numeric_range, unit=units.get(field))
                for field, numeric_range in model.valid_ranges_for_branch(branch).items()
            }
            quasi_dro_options[context] = options
    quasi_dro_ranges["builtin_dro_seed"] = {
        field: RangeSpec.from_numeric_range(numeric_range, unit="km")
        for field, numeric_range in BuiltinDroSeed.valid_ranges().items()
    }
    return ValidRangesResponse(
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message=(
            f"条件值域：design_orbit {len(design_orbit)} 类 / "
            f"族生成 {len(orbit_family_ranges)} 组 / "
            f"离散选项 {len(orbit_family_options)} 族 / "
            f"拟 DRO {len(quasi_dro_ranges)} 组"
        ),
        design_orbit=design_orbit,
        orbit_family_ranges=orbit_family_ranges,
        orbit_family_options=orbit_family_options,
        quasi_dro_ranges=quasi_dro_ranges,
        quasi_dro_options=quasi_dro_options,
    )
