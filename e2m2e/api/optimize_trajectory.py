"""多体轨迹优化任务入口（optimize_trajectory）。

把请求模型翻译为旋转脉动系同伦序列凸规划求解器输入，并把结果转换为
公开响应。rpnbp 模型通过 SPICEManager 与 Config.kernel_dir 加载星历内核。
"""

from __future__ import annotations

from e2m2e.algorithm.dynamics.rotating_pulsating import RotatingPulsatingDynamics
from e2m2e.algorithm.transfer.convex_scp import (
    ConvexSCPSolver,
    ConvexSolverUnavailableError,
    HomotopyConfig,
    MinimumDistanceConfig,
    SundmanConfig,
)
from e2m2e.exceptions import E2M2EError
from e2m2e.status import ConvergenceState, FailureCause

from .config import Config
from .models import (
    OrbitError,
    TrajectoryOptimizationHomotopyStep,
    TrajectoryOptimizationRequest,
    TrajectoryOptimizationResponse,
)
from .serialization import (
    exception_details,
    invalid_params_orbit_error,
    tool_failure_orbit_error,
)
from .tooling import mcp_exposed

__all__ = ["optimize_trajectory"]


def _build_model(
    request: TrajectoryOptimizationRequest,
    config: Config,
) -> RotatingPulsatingDynamics:
    if request.dynamics_model == "crtbp":
        return RotatingPulsatingDynamics.crtbp(
            request.mu,
            gravitational_parameter_km3_s2=request.gravitational_parameter_km3_s2,
            length_unit_km=request.length_unit_km,
        )
    if request.dynamics_model == "bcrfbp":
        return RotatingPulsatingDynamics.bcrfbp(
            request.mu,
            sun_mass=request.sun_mass,
            sun_distance=request.sun_distance,
            sun_angular_rate=request.sun_angular_rate,
            sun_phase0=request.sun_phase0,
            gravitational_parameter_km3_s2=request.gravitational_parameter_km3_s2,
            length_unit_km=request.length_unit_km,
        )
    from e2m2e.algorithm.design.design_orbit import load_design_kernels
    from e2m2e.data.kernels.manager import SPICEManager

    spice = SPICEManager()
    try:
        load_design_kernels(spice, config.kernel_dir)
    except E2M2EError:
        raise
    except Exception as exc:
        raise tool_failure_orbit_error(exc, "KERNEL_UNAVAILABLE") from exc
    try:
        epoch_et = spice.utc_to_et(request.epoch_utc)
    except Exception as exc:
        raise invalid_params_orbit_error(f"无法解析出发历元 epoch_utc：{exc}") from exc
    bodies = (request.primary_body, request.secondary_body, *request.perturber_bodies)
    try:
        for body in bodies:
            spice.get_gm(body)
        gm_primary = float(spice.get_gm(request.primary_body))
        gm_secondary = float(spice.get_gm(request.secondary_body))
    except Exception as exc:
        raise invalid_params_orbit_error(f"无法解析星历天体名称或 GM：{exc}") from exc
    ephemeris_mu = gm_secondary / (gm_primary + gm_secondary)
    if abs(request.mu - ephemeris_mu) > 1e-6 * abs(ephemeris_mu):
        raise invalid_params_orbit_error(
            f"rpnbp 模式 mu 与星历主天体 GM 比例不一致：请求 {request.mu}，星历 {ephemeris_mu}"
        )
    try:
        return RotatingPulsatingDynamics.from_ephemeris(
            spice=spice,
            epoch_et=epoch_et,
            duration_s=request.time_of_flight,
            primary=request.primary_body,
            secondary=request.secondary_body,
            perturbers=request.perturber_bodies,
            mu=request.mu,
            n_grid=request.ephemeris_grid_points,
        )
    except E2M2EError:
        raise
    except Exception as exc:
        raise tool_failure_orbit_error(exc, "KERNEL_UNAVAILABLE") from exc


@mcp_exposed(request_model=TrajectoryOptimizationRequest)
def optimize_trajectory(
    request: TrajectoryOptimizationRequest,
    config: Config | None = None,
) -> TrajectoryOptimizationResponse:
    """求解旋转脉动系多体脉冲或连续推力最优转移轨迹。"""
    resolved_config = config or Config()
    model = _build_model(request, resolved_config)
    time_of_flight = (
        model.nondimensional_duration()
        if request.dynamics_model == "rpnbp"
        else request.time_of_flight
    )
    homotopy = HomotopyConfig(
        strategy=request.homotopy_strategy,
        step=request.homotopy_step,
        max_steps=request.homotopy_max_steps,
        tolerance_guess=request.homotopy_tolerance_guess,
    )
    sundman = SundmanConfig(
        enabled=request.sundman_enabled,
        exponent=request.sundman_exponent,
        smooth_weight=request.sundman_smooth_weight,
    )
    min_distance = None
    if request.min_distance_radius is not None:
        bodies = (
            tuple(request.min_distance_bodies) if request.min_distance_bodies is not None else None
        )
        min_distance = MinimumDistanceConfig(
            radius=request.min_distance_radius,
            bodies=bodies,
        )
    try:
        solver = ConvexSCPSolver(
            model,
            request.initial_state,
            request.target_state,
            time_of_flight,
            mode=request.mode,
            num_segments=request.num_segments,
            homotopy=homotopy,
            sundman=sundman,
            min_distance=min_distance,
            max_iterations=request.max_iterations,
            tolerance=request.tolerance,
            trust_region=request.trust_region,
            max_delta_v=request.max_delta_v,
            max_thrust_n=request.max_thrust_n,
            initial_mass_kg=request.initial_mass_kg,
            specific_impulse_s=request.specific_impulse_s,
        )
        result = solver.solve()
    except OrbitError:
        raise
    except ConvexSolverUnavailableError as exc:
        raise OrbitError(
            "CONVEX_SOLVER_UNAVAILABLE",
            str(exc),
            details=exception_details(exc),
            status=ConvergenceState.FAILED,
            cause=FailureCause.BACKEND_FAILURE,
        ) from exc
    except E2M2EError as exc:
        raise tool_failure_orbit_error(exc, "E2M2E_ERROR") from exc
    except Exception as exc:
        raise tool_failure_orbit_error(exc, "OPTIMIZATION_FAILED") from exc
    sundman_s = None
    sundman_tau = None
    if result.sundman_mapping is not None:
        sundman_s = [float(value) for value in result.sundman_mapping[0]]
        sundman_tau = [float(value) for value in result.sundman_mapping[1]]
    steps = [
        TrajectoryOptimizationHomotopyStep(
            epsilon=float(step.epsilon),
            iterations=int(step.iterations),
            max_violation=float(step.max_violation),
            objective=float(step.objective),
            trust_region=float(step.trust_region),
            converged=bool(step.converged),
            message=step.message,
        )
        for step in result.homotopy_steps
    ]
    return TrajectoryOptimizationResponse(
        status=result.status,
        cause=result.cause,
        message=result.message,
        mode=result.mode,
        dynamics_model=model.kind,
        trajectory=result.trajectory.tolist(),
        trajectory_times=result.trajectory_times.tolist(),
        physical_times_s=result.physical_times_s.tolist(),
        impulses=result.impulses.tolist(),
        controls=result.controls.tolist(),
        final_mass_kg=result.final_mass_kg,
        homotopy_steps=steps,
        sundman_s=sundman_s,
        sundman_tau=sundman_tau,
        solver_stats=dict(result.solver_stats),
        epsilon_final=float(result.epsilon_final),
        min_distance_margin=result.min_distance_margin,
    )
