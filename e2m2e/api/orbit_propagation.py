"""轨道预报（orbit_propagation）任务入口。"""

from __future__ import annotations

from e2m2e.data.constants import SECONDS_PER_DAY
from e2m2e.status import ConvergenceState, FailureCause

from .config import Config
from .models import (
    OrbitError,
    PropagationRequest,
    PropagationResponse,
    propagation_failure_details,
)
from .serialization import (
    exception_triplet,
    result_triplet,
    tool_failure_orbit_error,
)
from .tooling import mcp_exposed

__all__ = ["orbit_propagation"]


@mcp_exposed(request_model=PropagationRequest)
def orbit_propagation(
    request: PropagationRequest,
    *,
    config: Config | None = None,
) -> PropagationResponse:
    """轨道预报。

    薄封装 ``algorithm/propagation/propagate_orbit``：传播并把
    ``EphemerisTable`` 翻译为响应。``config`` 由调用方或传输层注入，不进
    请求模型。
    """
    resolved_config = config or Config()
    try:
        from e2m2e.algorithm.propagation import propagate_orbit

        result = propagate_orbit(
            initial_state=request.initial_state,
            epoch=request.epoch,
            duration=request.duration,
            force_config=request.force_config,
            output_step=request.output_step,
            direction=request.direction,
            kernel_dir=resolved_config.kernel_dir,
        )
        ephemeris = result.ephemeris
        times_jd = ephemeris.times_jd_tdb
        assert times_jd is not None  # propagate_orbit 始终填充
        status, cause, message = result_triplet(result)
        vel_km_s = ephemeris.velocity_mps / 1000.0
        return PropagationResponse(
            status=status,
            cause=cause,
            message=message,
            epoch_utc=str(request.epoch) if isinstance(request.epoch, str) else "",
            duration_sec=float(request.duration),
            direction=request.direction,
            output_step=float(request.output_step),
            n_points=len(ephemeris.year),
            time_sec=((times_jd - times_jd[0]) * SECONDS_PER_DAY).tolist(),
            times_jd_tdb=times_jd.tolist(),
            position_km=ephemeris.position_km.tolist(),
            velocity_km_s=vel_km_s.tolist(),
            final_state=ephemeris.position_km[-1].tolist() + vel_km_s[-1].tolist(),
        )
    except OrbitError:
        raise
    except NotImplementedError as exc:
        raise OrbitError(
            "NOT_IMPLEMENTED",
            str(exc),
            status=ConvergenceState.FAILED,
            cause=FailureCause.BACKEND_FAILURE,
            details={"exception": type(exc).__name__},
        ) from exc
    except Exception as exc:
        status, cause, message = exception_triplet(exc)
        raise tool_failure_orbit_error(
            exc,
            "PROPAGATION_FAILED",
            details=propagation_failure_details(message, status, cause),
        ) from exc
