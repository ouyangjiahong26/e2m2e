"""轨道保持（control_orbit）任务入口。"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from . import catalog_ingest
from .catalog import Catalog
from .config import Config
from .models import ControlOrbitRequest, ControlOrbitResponse, OrbitError
from .serialization import ephemeris_to_dict, tool_failure_orbit_error
from .tooling import mcp_exposed

__all__ = ["control_orbit"]

if TYPE_CHECKING:
    from e2m2e.algorithm.station_keeping import ControlOrbitResult


def _control_result_to_response(
    result: ControlOrbitResult, *, mu: float | None
) -> ControlOrbitResponse:
    """把 ``ControlOrbitResult`` 翻译为 ``ControlOrbitResponse``（含几何字段）。

    ``controlled_ephemeris`` 来自最后一次蒙特卡洛样本（全失败时 None）。
    ``mu`` 由请求原样传递，算法层不产 mu，design 与 control 链式调用时由调用方注入。
    """
    return ControlOrbitResponse(
        status=result.status,
        cause=result.cause,
        message=result.message,
        num_failed=result.num_failed,
        sk_statistic={
            "rows": result.sk_statistic.rows.tolist(),
            "num_failed": result.sk_statistic.num_failed,
        },
        maneuvers={
            "mjd_tdb": result.maneuvers.mjd_tdb.tolist(),
            "delta_v_mps": result.maneuvers.delta_v_mps.tolist(),
        },
        controlled_ephemeris=ephemeris_to_dict(result.controlled_ephemeris),
        mu=mu,
    )


@mcp_exposed(request_model=ControlOrbitRequest)
def control_orbit(
    request: ControlOrbitRequest,
    *,
    config: Config | None = None,
    catalog: Catalog | None = None,
) -> ControlOrbitResponse:
    """轨道保持蒙特卡洛仿真。

    薄封装 ``algorithm/station_keeping/control_orbit``。``config`` 与 ``catalog``
    由进程内调用方显式传入，或由传输层注入，不进请求模型。
    """
    resolved_config = config or (catalog.config if catalog is not None else Config())
    resolved_catalog = catalog if catalog is not None else Catalog(resolved_config)
    try:
        from e2m2e.algorithm.station_keeping import control_orbit as _control

        source_meta: dict[str, Any] | None = None
        input_ephemeris = request.input_ephemeris
        if request.input_record_id is not None:
            source_meta, input_ephemeris = resolved_catalog.load_record_ephemeris(
                request.input_record_id
            )

        result = _control(
            input_ephemeris,
            control_mode=request.control_mode,
            is_nrho=request.is_nrho,
            special_mode=request.special_mode,
            control_interval=request.control_interval,
            feedback_arc=request.feedback_arc,
            special_crossings=request.special_crossings,
            num_controls=request.num_controls,
            num_monte_carlo=request.num_monte_carlo,
            output_step=request.output_step,
            position_accuracy=request.position_accuracy,
            velocity_accuracy=request.velocity_accuracy,
            thrust_angle_err=request.thrust_angle_err,
            thrust_mean=request.thrust_mean,
            thrust_rel_err=request.thrust_rel_err,
            thrust_abs_err=request.thrust_abs_err,
            thrust_min=request.thrust_min,
            thrust_max=request.thrust_max,
            thrust_total=request.thrust_total,
            srp_error_level=request.srp_error_level,
            perturbation=request.perturbation,
            dyb=request.dyb,
            earth_degree=request.earth_degree,
            moon_degree=request.moon_degree,
            real_perturbation=request.real_perturbation,
            real_dyb=request.real_dyb,
            real_earth_degree=request.real_earth_degree,
            real_moon_degree=request.real_moon_degree,
            kernel_dir=resolved_config.kernel_dir,
            engine_layout=request.engine_layout,
            momentum_interval=request.momentum_interval,
            srp_offset_m=request.srp_offset_m,
            spacecraft_mass=request.spacecraft_mass,
            srp_torque=request.srp_torque,
            tight_tolerance_km=request.tight_tolerance_km,
            tight_max_iter=request.tight_max_iter,
            special_damping_factor=request.special_damping_factor,
        )
        response = _control_result_to_response(result, mu=request.mu)
    except OrbitError:
        raise
    except Exception as exc:
        raise tool_failure_orbit_error(exc, "CONTROL_FAILED") from exc
    response.record_id = resolved_catalog.auto_ingest(
        lambda: catalog_ingest.build_control_record(request, result, source_meta=source_meta)
    )
    return response
