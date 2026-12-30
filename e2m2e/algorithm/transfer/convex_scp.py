"""旋转脉动系同伦序列凸规划（homotopic SCP）求解器。

在旋转脉动系多体动力学上实现序列凸规划，支持脉冲机动与连续推力两种
模式。每个离散段用状态转移矩阵线性化，连续推力采用 first-order-hold
控制插值。同伦参数把 CRTBP 系数线性过渡到 BCRFBP 或星历 RPNBP 系数。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Literal

import numpy as np
import numpy.typing as npt
from scipy.integrate import cumulative_trapezoid, solve_ivp

from e2m2e.exceptions import E2M2EError
from e2m2e.status import ConvergenceState, FailureCause, ResultStatus

from ..dynamics.rotating_pulsating import RotatingPulsatingDynamics

__all__ = [
    "ConvexSCPSolver",
    "ConvexSolverUnavailableError",
    "HomotopyConfig",
    "HomotopyStep",
    "MinimumDistanceConfig",
    "SCPSolution",
    "SundmanConfig",
    "sundman_time_map",
]

_G0_KM_S2 = 0.00980665
_IMPULSE_MATRIX = np.vstack([np.zeros((3, 3)), np.eye(3)])


class ConvexSolverUnavailableError(E2M2EError, RuntimeError):
    """凸求解器 cvxpy 或 Clarabel 不可用时抛出，不静默回退到其他求解器。"""


def _load_cvxpy() -> Any:
    try:
        import cvxpy as cp
    except Exception as exc:
        raise ConvexSolverUnavailableError(
            "凸优化求解需要可选依赖 cvxpy 与 clarabel，请安装 convex 可选依赖组后重试"
        ) from exc
    try:
        import clarabel  # noqa: F401
    except Exception as exc:
        raise ConvexSolverUnavailableError(
            "凸优化求解需要 Clarabel 求解器，请安装 clarabel 后重试"
        ) from exc
    return cp


@dataclass(frozen=True)
class HomotopyConfig:
    """同伦策略配置。"""

    strategy: Literal["none", "fixed", "dynamic_resolution"] = "none"
    step: float = 0.1
    max_steps: int = 25
    tolerance_guess: float = 1e-2

    def __post_init__(self) -> None:
        if self.strategy not in {"none", "fixed", "dynamic_resolution"}:
            raise ValueError(f"unknown homotopy strategy: {self.strategy}")
        if not 0.0 < self.step <= 1.0:
            raise ValueError("homotopy step must lie in (0, 1]")
        if self.max_steps < 1:
            raise ValueError("homotopy max_steps must be >= 1")


@dataclass(frozen=True)
class SundmanConfig:
    """Sundman 时间变换配置。"""

    enabled: bool = False
    exponent: float = 2.0
    smooth_weight: float = 1.0
    sample_count: int = 401

    def __post_init__(self) -> None:
        if self.exponent <= 0.0:
            raise ValueError("Sundman exponent must be positive")
        if self.smooth_weight <= 0.0:
            raise ValueError("Sundman smooth_weight must be positive")
        if self.sample_count < 16:
            raise ValueError("Sundman sample_count must be at least 16")


@dataclass(frozen=True)
class MinimumDistanceConfig:
    """最小飞越距离约束配置，半径采用无量纲长度单位。"""

    radius: float
    bodies: tuple[str, ...] | None = None

    def __post_init__(self) -> None:
        if self.radius <= 0.0:
            raise ValueError("minimum distance radius must be positive")


@dataclass(frozen=True)
class HomotopyStep:
    """单个同伦步的诊断记录。"""

    epsilon: float
    iterations: int
    max_violation: float
    objective: float
    trust_region: float
    converged: bool
    message: str = ""


@dataclass
class SCPSolution:
    """序列凸规划求解结果。"""

    mode: Literal["impulsive", "low_thrust"]
    status: ConvergenceState
    cause: FailureCause
    message: str
    trajectory: npt.NDArray[np.float64]
    trajectory_times: npt.NDArray[np.float64]
    physical_times_s: npt.NDArray[np.float64]
    impulses: npt.NDArray[np.float64]
    controls: npt.NDArray[np.float64]
    final_mass_kg: float | None
    homotopy_steps: tuple[HomotopyStep, ...]
    sundman_mapping: tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]] | None
    solver_stats: dict[str, Any]
    epsilon_final: float
    min_distance_margin: float | None = None


def sundman_time_map(
    model: RotatingPulsatingDynamics,
    tau_uniform: npt.ArrayLike,
    positions: npt.ArrayLike,
    *,
    exponent: float = 2.0,
    smooth_weight: float = 1.0,
    sample_count: int = 201,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """计算旋转脉动系的 Sundman 时间映射。

    输入均匀无量纲时间网格与对应的航天器位置，按论文的加权有效距离
    r_eff 构造 dtau/ds 正比于 r_eff^n，返回均匀独立变量 s 上的归一化
    时间节点。近主天体的位置对应更小的 tau 间距。
    """
    tau = np.asarray(tau_uniform, dtype=float)
    pos = np.asarray(positions, dtype=float)
    if tau.ndim != 1 or pos.shape != (tau.size, 3):
        raise ValueError("tau_uniform must be 1D and positions must have shape (len(tau), 3)")
    if tau.size < 2 or np.any(np.diff(tau) <= 0.0):
        raise ValueError("tau_uniform must be strictly increasing")
    mu = model.mu
    primary = np.array([-mu, 0.0, 0.0])
    secondary = np.array([1.0 - mu, 0.0, 0.0])
    r_p = np.maximum(np.linalg.norm(pos - primary, axis=1), 1e-10)
    r_s = np.maximum(np.linalg.norm(pos - secondary, axis=1), 1e-10)
    ratio = np.power(r_p / r_s, smooth_weight)
    weight = 1.0 / (1.0 + ratio)
    r_eff_power = weight * np.power(r_p, exponent) + (1.0 - weight) * np.power(r_s, exponent)
    r_eff_power = np.maximum(r_eff_power, 1e-30)
    integrand = 1.0 / r_eff_power
    s_raw = cumulative_trapezoid(integrand, tau, initial=0.0)
    total = float(s_raw[-1])
    if total <= 0.0 or not np.isfinite(total):
        raise ValueError("Sundman integrand produced a non-positive total")
    s_normalized = s_raw / total
    s_uniform = np.linspace(0.0, 1.0, sample_count)
    tau_mapped = np.interp(s_uniform, s_normalized, tau)
    tau_mapped[0] = tau[0]
    tau_mapped[-1] = tau[-1]
    return s_uniform, tau_mapped


def _low_thrust_rhs(
    model: RotatingPulsatingDynamics,
    tau: float,
    state7: npt.NDArray[np.float64],
    control4: npt.NDArray[np.float64],
    epsilon: float,
    vex_dim: float,
) -> npt.NDArray[np.float64]:
    acceleration = control4[:3]
    gamma = control4[3]
    dx6 = model.rhs(tau, state7[:6], epsilon, acceleration=acceleration)
    domega = -gamma / vex_dim
    return np.concatenate([dx6, [domega]])


def _vex_dim(model: RotatingPulsatingDynamics, tau: float, specific_impulse_s: float) -> float:
    velocity_unit = model.velocity_unit_km_s(tau)
    return _G0_KM_S2 * specific_impulse_s / velocity_unit


def _numeric_jacobian(
    function: Any,
    point: npt.NDArray[np.float64],
    step: float = 1e-6,
) -> npt.NDArray[np.float64]:
    dim = point.size
    jac = np.zeros((dim, dim))
    for index in range(dim):
        plus = point.copy()
        minus = point.copy()
        plus[index] += step
        minus[index] -= step
        jac[:, index] = (function(plus) - function(minus)) / (2.0 * step)
    return jac


class ConvexSCPSolver:
    """旋转脉动系序列凸规划求解器。"""

    _max_delta_v: float | None
    _max_thrust_n: float | None
    _initial_mass_kg: float | None
    _specific_impulse_s: float | None

    def __init__(
        self,
        model: RotatingPulsatingDynamics,
        initial_state: npt.ArrayLike,
        target_state: npt.ArrayLike,
        time_of_flight: float,
        *,
        mode: Literal["impulsive", "low_thrust"] = "impulsive",
        num_segments: int = 20,
        homotopy: HomotopyConfig | None = None,
        sundman: SundmanConfig | None = None,
        min_distance: MinimumDistanceConfig | None = None,
        max_iterations: int = 25,
        tolerance: float = 1e-5,
        trust_region: float = 0.3,
        max_delta_v: float | None = None,
        max_thrust_n: float | None = None,
        initial_mass_kg: float | None = None,
        specific_impulse_s: float | None = None,
        initial_controls: npt.ArrayLike | None = None,
        initial_impulses: npt.ArrayLike | None = None,
    ) -> None:
        if mode not in {"impulsive", "low_thrust"}:
            raise ValueError(f"mode must be 'impulsive' or 'low_thrust', got {mode!r}")
        if num_segments < 2:
            raise ValueError("num_segments must be at least 2")
        if time_of_flight <= 0.0:
            raise ValueError("time_of_flight must be positive")
        if max_iterations < 1:
            raise ValueError("max_iterations must be at least 1")
        if tolerance <= 0.0:
            raise ValueError("tolerance must be positive")
        if trust_region <= 0.0:
            raise ValueError("trust_region must be positive")
        self._model = model
        self._initial_state = np.asarray(initial_state, dtype=float)
        self._target_state = np.asarray(target_state, dtype=float)
        if self._initial_state.shape != (6,) or self._target_state.shape != (6,):
            raise ValueError("initial_state and target_state must both have shape (6,)")
        self._tof = float(time_of_flight)
        self._mode = mode
        self._n = int(num_segments)
        self._homotopy = homotopy or HomotopyConfig()
        self._sundman = sundman or SundmanConfig()
        self._min_distance = min_distance
        self._max_iterations = int(max_iterations)
        self._tolerance = float(tolerance)
        self._trust_region = float(trust_region)
        if mode == "impulsive":
            if max_delta_v is None or max_delta_v <= 0.0:
                raise ValueError("impulsive mode requires positive max_delta_v")
            self._max_delta_v = float(max_delta_v)
            self._max_thrust_n = None
            self._initial_mass_kg = None
            self._specific_impulse_s = None
            state_dim = 6
            self._source_state = self._initial_state.copy()
        else:
            if max_thrust_n is None or max_thrust_n <= 0.0:
                raise ValueError("low_thrust mode requires positive max_thrust_n")
            if initial_mass_kg is None or initial_mass_kg <= 0.0:
                raise ValueError("low_thrust mode requires positive initial_mass_kg")
            if specific_impulse_s is None or specific_impulse_s <= 0.0:
                raise ValueError("low_thrust mode requires positive specific_impulse_s")
            self._max_delta_v = None
            self._max_thrust_n = float(max_thrust_n)
            self._initial_mass_kg = float(initial_mass_kg)
            self._specific_impulse_s = float(specific_impulse_s)
            state_dim = 7
            self._source_state = np.concatenate([self._initial_state, [0.0]])
        self._state_dim = state_dim
        self._initial_controls: Any = None
        if mode == "impulsive" and initial_impulses is not None:
            candidate = np.asarray(initial_impulses, dtype=float)
            if candidate.shape != (self._n, 3):
                raise ValueError(f"initial_impulses must have shape ({self._n}, 3)")
            self._initial_controls = candidate
        if mode == "low_thrust" and initial_controls is not None:
            candidate = np.asarray(initial_controls, dtype=float)
            if candidate.shape != (self._n + 1, 4):
                raise ValueError(f"initial_controls must have shape ({self._n + 1}, 4)")
            self._initial_controls = candidate

    # ---- 公共求解入口 ----

    def solve(self) -> SCPSolution:
        cp = _load_cvxpy()
        tau_nodes, sundman_mapping = self._build_tau_nodes()
        homotopy = self._homotopy
        if homotopy.strategy == "none":
            result = self._run_scp_at_epsilon(
                cp,
                tau_nodes,
                epsilon=1.0,
                controls_ref=self._initial_controls,
                tolerance=self._tolerance,
            )
            step = HomotopyStep(
                epsilon=1.0,
                iterations=result["iterations"],
                max_violation=result["max_violation"],
                objective=result["objective"],
                trust_region=result["trust_region"],
                converged=result["status"] is ConvergenceState.CONVERGED,
                message=result["message"],
            )
            return self._assemble_solution(result, (step,), 1.0, sundman_mapping)
        return self._solve_homotopy(cp, tau_nodes, sundman_mapping)

    def _build_tau_nodes(
        self,
    ) -> tuple[
        npt.NDArray[np.float64], tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]] | None
    ]:
        if not self._sundman.enabled:
            return np.linspace(0.0, self._tof, self._n + 1), None
        epsilon_initial = 0.0 if self._homotopy.strategy != "none" else 1.0
        sample_count = 401
        tau_base = np.linspace(0.0, self._tof, sample_count)

        def rhs(tau: float, state: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
            return self._model.rhs(tau, state, epsilon_initial)

        sol = solve_ivp(
            rhs,
            (0.0, self._tof),
            self._initial_state,
            t_eval=tau_base,
            method="DOP853",
            rtol=1e-10,
            atol=1e-11,
        )
        if not sol.success:
            raise E2M2EError(f"Sundman 参考轨迹传播失败：{sol.message}")
        positions = sol.y[:3, :].T
        s_fine, tau_fine = sundman_time_map(
            self._model,
            tau_base,
            positions,
            exponent=self._sundman.exponent,
            smooth_weight=self._sundman.smooth_weight,
            sample_count=self._sundman.sample_count,
        )
        uniform_s = np.linspace(0.0, 1.0, self._n + 1)
        tau_nodes = np.interp(uniform_s, s_fine, tau_fine)
        tau_nodes[0] = 0.0
        tau_nodes[-1] = self._tof
        return tau_nodes, (s_fine, tau_fine)

    # ---- 线性化与参考轨迹 ----

    def _rollout_reference(
        self,
        tau_nodes: npt.NDArray[np.float64],
        epsilon: float,
        controls: Any,
    ) -> dict[str, Any]:
        if self._mode == "impulsive":
            return self._rollout_impulsive(tau_nodes, epsilon, controls)
        return self._rollout_low_thrust(tau_nodes, epsilon, controls)

    def _rollout_impulsive(
        self,
        tau_nodes: npt.NDArray[np.float64],
        epsilon: float,
        controls: npt.NDArray[np.float64],
    ) -> dict[str, Any]:
        n = self._n
        xbar = np.zeros((n + 1, 6))
        xbar[0] = self._initial_state
        A_list = np.zeros((n, 6, 6))
        q_list = np.zeros((n, 6))
        for k in range(n):
            tau0 = float(tau_nodes[k])
            tau1 = float(tau_nodes[k + 1])

            def augmented_rhs(tau: float, y: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
                state = y[:6]
                phi = y[6:].reshape(6, 6)
                f = self._model.rhs(tau, state, epsilon)
                jac = self._model.jacobian(tau, state, epsilon)
                return np.concatenate([f, (jac @ phi).ravel()])

            y0 = np.concatenate([xbar[k], np.eye(6).ravel()])
            sol = solve_ivp(augmented_rhs, (tau0, tau1), y0, method="DOP853", rtol=1e-9, atol=1e-10)
            if not sol.success:
                raise E2M2EError(f"动力学传播失败：{sol.message}")
            y_end = sol.y[:, -1]
            pre = y_end[:6]
            A_k = y_end[6:].reshape(6, 6)
            A_list[k] = A_k
            q_list[k] = pre - A_k @ xbar[k]
            xbar[k + 1] = pre + _IMPULSE_MATRIX @ controls[k]
        return {"xbar": xbar, "A": A_list, "q": q_list}

    def _rollout_low_thrust(
        self,
        tau_nodes: npt.NDArray[np.float64],
        epsilon: float,
        controls: npt.NDArray[np.float64],
    ) -> dict[str, Any]:
        n = self._n
        specific_impulse_s = self._specific_impulse_s
        if specific_impulse_s is None:
            raise E2M2EError("low_thrust 模式缺少 specific_impulse_s")
        xbar = np.zeros((n + 1, 7))
        xbar[0] = self._source_state
        A_list = np.zeros((n, 7, 7))
        Bminus = np.zeros((n, 7, 4))
        Bplus = np.zeros((n, 7, 4))
        q_list = np.zeros((n, 7))
        for k in range(n):
            tau0 = float(tau_nodes[k])
            tau1 = float(tau_nodes[k + 1])
            dt = tau1 - tau0
            c_left = controls[k]
            c_right = controls[k + 1]

            def control_at(
                tau: float,
                tau0: float = tau0,
                dt: float = dt,
                c_left: npt.NDArray[np.float64] = c_left,
                c_right: npt.NDArray[np.float64] = c_right,
            ) -> npt.NDArray[np.float64]:
                lam = (tau - tau0) / dt
                return (1.0 - lam) * c_left + lam * c_right

            def full_rhs(tau: float, state7: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
                c = control_at(tau)
                vex = _vex_dim(self._model, tau, specific_impulse_s)
                return _low_thrust_rhs(self._model, tau, state7, c, epsilon, vex)

            def augmented_rhs(
                tau: float,
                y: npt.NDArray[np.float64],
                tau0: float = tau0,
                dt: float = dt,
            ) -> npt.NDArray[np.float64]:
                state7 = y[:7]
                phi = y[7:56].reshape(7, 7)
                bm = y[56:84].reshape(7, 4)
                bp = y[84:112].reshape(7, 4)
                c = control_at(tau)
                vex = _vex_dim(self._model, tau, specific_impulse_s)
                f = _low_thrust_rhs(self._model, tau, state7, c, epsilon, vex)

                def trial_state(trial: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
                    return _low_thrust_rhs(self._model, tau, trial, c, epsilon, vex)

                jac_x = _numeric_jacobian(trial_state, state7)
                jac_c = np.zeros((7, 4))
                m13 = self._model.coefficients(tau, epsilon).m13
                jac_c[3:6, :3] = m13 * np.eye(3)
                jac_c[6, 3] = -1.0 / vex
                lam = (tau - tau0) / dt
                dphi = jac_x @ phi
                dbm = jac_x @ bm + jac_c * (1.0 - lam)
                dbp = jac_x @ bp + jac_c * lam
                return np.concatenate([f, dphi.ravel(), dbm.ravel(), dbp.ravel()])

            y0 = np.zeros(112)
            y0[:7] = xbar[k]
            y0[7:56] = np.eye(7).ravel()
            sol = solve_ivp(augmented_rhs, (tau0, tau1), y0, method="DOP853", rtol=1e-8, atol=1e-9)
            if not sol.success:
                raise E2M2EError(f"低推力动力学传播失败：{sol.message}")
            y_end = sol.y[:, -1]
            xbar[k + 1] = y_end[:7]
            A_k = y_end[7:56].reshape(7, 7)
            bm = y_end[56:84].reshape(7, 4)
            bp = y_end[84:112].reshape(7, 4)
            A_list[k] = A_k
            Bminus[k] = bm
            Bplus[k] = bp
            q_list[k] = xbar[k + 1] - A_k @ xbar[k] - bm @ c_left - bp @ c_right
        return {"xbar": xbar, "A": A_list, "q": q_list, "Bminus": Bminus, "Bplus": Bplus}

    # ---- 单次凸子问题 ----

    def _obstacles(
        self,
        tau_nodes: npt.NDArray[np.float64],
    ) -> list[npt.NDArray[np.float64]]:
        """返回各时间节点的天体位置，供最小距离约束使用。

        天体位置始终调用 ``body_positions_rpf(tau, 1.0)`` 按高保真模型求值
        （epsilon = 1.0），不随同伦参数 epsilon 混合摄动体。动力学在中间
        同伦步使用混合模型，而安全约束对照真实星历位置检查，因此该取值是保守的。
        """
        if self._min_distance is None:
            return []
        configured = self._min_distance.bodies
        bodies: list[str]
        if configured is None:
            positions_at_zero = self._model.body_positions_rpf(0.0, 1.0)
            bodies = list(positions_at_zero.keys())
        else:
            bodies = []
            for name in configured:
                if name == "primary":
                    bodies.append(self._model.primary_body)
                elif name == "secondary":
                    bodies.append(self._model.secondary_body)
                else:
                    bodies.append(name)
        obstacles = []
        for k in range(1, self._n):
            tau = float(tau_nodes[k])
            available = self._model.body_positions_rpf(tau, 1.0)
            for name in bodies:
                if name not in available:
                    raise ValueError(f"min_distance body {name!r} is not present in model")
                obstacles.append((k, name, np.asarray(available[name], dtype=float)))
        return obstacles  # type: ignore[return-value]

    def _solve_convex_subproblem(
        self,
        cp: Any,
        tau_nodes: npt.NDArray[np.float64],
        linearization: dict[str, Any],
        controls_ref: npt.NDArray[np.float64],
        trust_radius: float,
        epsilon: float,
    ) -> tuple[dict[str, Any] | None, dict[str, Any]]:
        xbar = linearization["xbar"]
        n = self._n
        if self._mode == "impulsive":
            X = cp.Variable((n + 1, 6))
            U = cp.Variable((n, 3))
            nu = cp.Variable((n, 6))
            constraints = [X[0] == self._initial_state, X[n] == self._target_state]
            for k in range(n):
                constraints.append(
                    X[k + 1]
                    == linearization["A"][k] @ X[k]
                    + _IMPULSE_MATRIX @ U[k]
                    + linearization["q"][k]
                    + nu[k]
                )
                constraints.append(cp.norm(U[k], 2) <= self._max_delta_v)
            constraints.append(cp.sum(cp.abs(X - xbar)) <= trust_radius)
            distance_slack = self._append_min_distance_constraints(
                cp, constraints, X, xbar, tau_nodes, "impulsive"
            )
            objective = cp.sum_squares(U) + 1e6 * cp.sum(cp.abs(nu))
            if distance_slack is not None:
                objective = objective + 1e4 * cp.sum(distance_slack)
            problem = cp.Problem(cp.Minimize(objective), constraints)
        else:
            max_thrust_n = self._max_thrust_n
            initial_mass_kg = self._initial_mass_kg
            if max_thrust_n is None or initial_mass_kg is None:
                raise E2M2EError("low_thrust 模式缺少推力或质量参数")
            X = cp.Variable((n + 1, 7))
            C = cp.Variable((n + 1, 4))
            nu = cp.Variable((n, 7))
            slack_t = cp.Variable(n + 1, nonneg=True)
            constraints = [
                X[0] == self._source_state,
                X[n, :6] == self._target_state,
            ]
            for k in range(n):
                constraints.append(
                    X[k + 1]
                    == linearization["A"][k] @ X[k]
                    + linearization["Bminus"][k] @ C[k]
                    + linearization["Bplus"][k] @ C[k + 1]
                    + linearization["q"][k]
                    + nu[k]
                )
            max_thrust_n = self._max_thrust_n
            initial_mass_kg = self._initial_mass_kg
            if max_thrust_n is None or initial_mass_kg is None:
                raise E2M2EError("low_thrust 模式缺少推力或质量参数")
            for k in range(n + 1):
                tau = float(tau_nodes[k])
                constraints.append(C[k, 3] >= 0.0)
                constraints.append(cp.norm(C[k, :3], 2) <= C[k, 3])
                accel_unit = self._model.acceleration_unit_km_s2(tau)
                max_accel_dimless = (max_thrust_n / (initial_mass_kg * 1000.0)) / accel_unit
                omega_bar = float(xbar[k, 6])
                upper = max_accel_dimless * np.exp(-omega_bar) * (1.0 - (X[k, 6] - omega_bar))
                constraints.append(C[k, 3] <= upper + slack_t[k])
            constraints.append(cp.sum(cp.abs(X - xbar)) <= trust_radius)
            distance_slack = self._append_min_distance_constraints(
                cp, constraints, X, xbar, tau_nodes, "low_thrust"
            )
            objective = -X[n, 6] + 1e6 * cp.sum(cp.abs(nu)) + 1e4 * cp.sum(slack_t)
            if distance_slack is not None:
                objective = objective + 1e4 * cp.sum(distance_slack)
            problem = cp.Problem(cp.Minimize(objective), constraints)
        try:
            problem.solve(solver=cp.CLARABEL, verbose=False)
        except Exception as exc:
            return None, {
                "status": ConvergenceState.FAILED,
                "cause": FailureCause.BACKEND_FAILURE,
                "message": f"凸子问题求解失败：{exc}",
                "iterations": 0,
                "max_violation": float("inf"),
                "objective": float("nan"),
                "trust_region": trust_radius,
            }
        status_text = str(problem.status)
        if status_text not in {"optimal", "optimal_inaccurate"}:
            if status_text in {"infeasible", "infeasible_inaccurate"}:
                return None, {
                    "status": ConvergenceState.INFEASIBLE,
                    "cause": FailureCause.CONSTRAINT_VIOLATION,
                    "message": f"凸子问题不可行：{status_text}",
                    "iterations": 0,
                    "max_violation": float("inf"),
                    "objective": float("nan"),
                    "trust_region": trust_radius,
                }
            return None, {
                "status": ConvergenceState.FAILED,
                "cause": FailureCause.BACKEND_FAILURE,
                "message": f"凸子问题求解状态异常：{status_text}",
                "iterations": 0,
                "max_violation": float("inf"),
                "objective": float("nan"),
                "trust_region": trust_radius,
            }
        if self._mode == "impulsive":
            values = {
                "X": np.asarray(X.value, dtype=float),
                "controls": np.asarray(U.value, dtype=float),
            }
        else:
            values = {
                "X": np.asarray(X.value, dtype=float),
                "controls": np.asarray(C.value, dtype=float),
            }
        return values, {
            "status": ConvergenceState.CONVERGED,
            "cause": FailureCause.NONE,
            "message": status_text,
            "iterations": 0,
            "max_violation": 0.0,
            "objective": float(problem.value),
            "trust_region": trust_radius,
        }

    def _append_min_distance_constraints(
        self,
        cp: Any,
        constraints: list[Any],
        X: Any,
        xbar: npt.NDArray[np.float64],
        tau_nodes: npt.NDArray[np.float64],
        mode: str,
    ) -> Any:
        if self._min_distance is None:
            return None
        obstacles = self._obstacles(tau_nodes)
        if not obstacles:
            return None
        radius = self._min_distance.radius
        count = len(obstacles)
        slack = cp.Variable(count, nonneg=True)
        for index, (node_index, _body, body_position) in enumerate(obstacles):
            reference_position = np.asarray(xbar[node_index, :3], dtype=float)
            diff = reference_position - body_position
            norm = float(np.linalg.norm(diff))
            normal = diff / norm if norm > 1e-12 else np.array([1.0, 0.0, 0.0])
            constraints.append(
                normal @ (X[node_index, :3] - body_position) >= radius - slack[index]
            )
        return slack

    # ---- SCP 外层迭代 ----

    def _true_merit(
        self,
        trajectory: npt.NDArray[np.float64],
        controls: npt.NDArray[np.float64],
        tau_nodes: npt.NDArray[np.float64],
    ) -> tuple[float, float]:
        n = self._n
        if self._mode == "impulsive":
            terminal_error = float(np.max(np.abs(trajectory[-1] - self._target_state)))
            max_control_violation = float(
                max(
                    0.0,
                    np.max(np.linalg.norm(controls, axis=1)) - self._max_delta_v,
                )
            )
            distance_violation = self._true_distance_violation(trajectory, tau_nodes)
            objective = float(np.sum(controls**2))
        else:
            max_thrust_n = self._max_thrust_n
            initial_mass_kg = self._initial_mass_kg
            if max_thrust_n is None or initial_mass_kg is None:
                raise E2M2EError("low_thrust 模式缺少推力或质量参数")
            terminal_error = float(np.max(np.abs(trajectory[-1, :6] - self._target_state)))
            control_norm = np.linalg.norm(controls[:, :3], axis=1)
            gamma = controls[:, 3]
            max_control_violation = float(max(0.0, np.max(control_norm - gamma), np.max(-gamma)))
            for k in range(n + 1):
                tau = float(tau_nodes[k])
                accel_unit = self._model.acceleration_unit_km_s2(tau)
                max_accel_dimless = (max_thrust_n / (initial_mass_kg * 1000.0)) / accel_unit
                omega = trajectory[k, 6]
                allowed = max_accel_dimless * np.exp(-omega)
                max_control_violation = max(max_control_violation, float(gamma[k] - allowed))
            final_mass = initial_mass_kg * float(np.exp(trajectory[-1, 6]))
            objective = float(final_mass)
            distance_violation = self._true_distance_violation(trajectory, tau_nodes)
        merit = max(terminal_error, max_control_violation, distance_violation)
        return max(0.0, merit), objective

    def _run_scp_at_epsilon(
        self,
        cp: Any,
        tau_nodes: npt.NDArray[np.float64],
        *,
        epsilon: float,
        controls_ref: Any,
        tolerance: float,
    ) -> dict[str, Any]:
        n = self._n
        if controls_ref is None:
            controls = np.zeros((n, 3)) if self._mode == "impulsive" else np.zeros((n + 1, 4))
        else:
            controls = np.array(controls_ref, dtype=float, copy=True)
        trust = self._trust_region
        linearization = self._rollout_reference(tau_nodes, epsilon, controls)
        current_merit, current_objective = self._true_merit(
            linearization["xbar"], controls, tau_nodes
        )
        iterations = 0
        last_change = float("inf")
        for iteration in range(1, self._max_iterations + 1):
            iterations = iteration
            if current_merit <= tolerance:
                return {
                    "status": ConvergenceState.CONVERGED,
                    "cause": FailureCause.NONE,
                    "message": "序列凸规划收敛",
                    "iterations": iteration,
                    "max_violation": current_merit,
                    "objective": current_objective,
                    "trust_region": trust,
                    "trajectory": linearization["xbar"],
                    "controls": controls,
                    "epsilon": epsilon,
                }
            accepted = False
            sub_solution: dict[str, Any] | None = None
            sub_info: dict[str, Any] = {}
            new_controls = controls
            true_linearization = linearization
            new_merit = current_merit
            new_objective = current_objective
            for _attempt in range(7):
                sub_solution, sub_info = self._solve_convex_subproblem(
                    cp, tau_nodes, linearization, controls, trust, epsilon
                )
                if sub_solution is None:
                    if sub_info["status"] is ConvergenceState.INFEASIBLE:
                        trust *= 0.5
                        if trust < 1e-5:
                            return self._failure_result(
                                controls, linearization, sub_info, iterations, trust
                            )
                        continue
                    return self._failure_result(
                        controls, linearization, sub_info, iterations, trust
                    )
                candidate_controls = sub_solution["controls"]
                candidate_linearization = self._rollout_reference(
                    tau_nodes, epsilon, candidate_controls
                )
                candidate_merit, candidate_objective = self._true_merit(
                    candidate_linearization["xbar"], candidate_controls, tau_nodes
                )
                if candidate_merit <= current_merit + 1e-9 * max(1.0, current_merit):
                    new_controls = candidate_controls
                    true_linearization = candidate_linearization
                    new_merit = candidate_merit
                    new_objective = candidate_objective
                    accepted = True
                    break
                trust *= 0.5
                if trust < 1e-6:
                    break
            if not accepted:
                stagnation = {
                    "status": ConvergenceState.STAGNATED,
                    "cause": FailureCause.STAGNATION_DETECTED,
                    "message": "序列凸规划步被拒绝，约束未满足",
                    "iterations": iterations,
                    "max_violation": current_merit,
                    "objective": current_objective,
                    "trust_region": trust,
                    "trajectory": linearization["xbar"],
                    "controls": controls,
                    "epsilon": epsilon,
                }
                return stagnation
            assert sub_solution is not None
            step_change = float(np.max(np.abs(sub_solution["X"] - true_linearization["xbar"])))
            last_change = step_change
            controls = new_controls
            linearization = true_linearization
            current_merit = new_merit
            current_objective = new_objective
            if current_merit <= tolerance:
                return {
                    "status": ConvergenceState.CONVERGED,
                    "cause": FailureCause.NONE,
                    "message": "序列凸规划收敛",
                    "iterations": iteration,
                    "max_violation": current_merit,
                    "objective": current_objective,
                    "trust_region": trust,
                    "trajectory": linearization["xbar"],
                    "controls": controls,
                    "epsilon": epsilon,
                }
        return {
            "status": ConvergenceState.MAX_ITERATIONS,
            "cause": FailureCause.MAX_ITERATIONS_REACHED,
            "message": (
                f"序列凸规划达到最大迭代次数 {self._max_iterations}，"
                f"最大约束违反 {current_merit:.3e}，步长变化 {last_change:.3e}"
            ),
            "iterations": iterations,
            "max_violation": current_merit,
            "objective": current_objective,
            "trust_region": trust,
            "trajectory": linearization["xbar"],
            "controls": controls,
            "epsilon": epsilon,
        }

    def _failure_result(
        self,
        controls: npt.NDArray[np.float64],
        linearization: dict[str, Any],
        info: dict[str, Any],
        iterations: int,
        trust: float,
    ) -> dict[str, Any]:
        return {
            "status": info.get("status", ConvergenceState.FAILED),
            "cause": info.get("cause", FailureCause.BACKEND_FAILURE),
            "message": info.get("message", "序列凸规划求解失败"),
            "iterations": iterations,
            "max_violation": float("inf"),
            "objective": float("nan"),
            "trust_region": trust,
            "trajectory": linearization["xbar"],
            "controls": controls,
            "epsilon": 1.0,
        }

    def _true_distance_violation(
        self,
        trajectory: npt.NDArray[np.float64],
        tau_nodes: npt.NDArray[np.float64],
    ) -> float:
        if self._min_distance is None:
            return 0.0
        obstacles = self._obstacles(tau_nodes)
        violation = 0.0
        for node_index, _body, body_position in obstacles:
            distance = float(np.linalg.norm(trajectory[node_index, :3] - body_position))
            violation = max(violation, self._min_distance.radius - distance)
        return max(0.0, violation)

    def _min_distance_margin(
        self,
        trajectory: npt.NDArray[np.float64],
        tau_nodes: npt.NDArray[np.float64],
    ) -> float | None:
        if self._min_distance is None:
            return None
        obstacles = self._obstacles(tau_nodes)
        if not obstacles:
            return None
        distances = [
            float(np.linalg.norm(trajectory[node_index, :3] - body_position))
            for node_index, _body, body_position in obstacles
        ]
        return min(distances) - self._min_distance.radius

    # ---- 同伦外层 ----

    def _solve_homotopy(
        self,
        cp: Any,
        tau_nodes: npt.NDArray[np.float64],
        sundman_mapping: tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]] | None,
    ) -> SCPSolution:
        config = self._homotopy
        epsilon_converged = 0.0
        step = float(config.step)
        controls: Any = self._initial_controls
        steps: list[HomotopyStep] = []
        result: dict[str, Any] | None = None
        total_steps = 0
        first_stage = True
        while True:
            if total_steps >= config.max_steps:
                return self._assemble_homotopy_failure(
                    result, steps, epsilon_converged, sundman_mapping, "同伦步数超过上限"
                )
            candidate = 0.0 if first_stage else min(1.0, epsilon_converged + step)
            if config.strategy == "dynamic_resolution":
                log_tol = np.log(self._tolerance) * candidate + np.log(config.tolerance_guess) * (
                    1.0 - candidate
                )
                tolerance = max(float(np.exp(log_tol)), self._tolerance)
            else:
                tolerance = self._tolerance
            result = self._run_scp_at_epsilon(
                cp,
                tau_nodes,
                epsilon=candidate,
                controls_ref=controls,
                tolerance=tolerance,
            )
            total_steps += 1
            step_record = HomotopyStep(
                epsilon=candidate,
                iterations=result["iterations"],
                max_violation=result["max_violation"],
                objective=result["objective"],
                trust_region=result["trust_region"],
                converged=result["status"] is ConvergenceState.CONVERGED,
                message=result["message"],
            )
            steps.append(step_record)
            if result["status"] is ConvergenceState.CONVERGED:
                epsilon_converged = candidate
                controls = result["controls"]
                first_stage = False
                if candidate >= 1.0 - 1e-12:
                    return self._assemble_solution(result, tuple(steps), candidate, sundman_mapping)
                continue
            if candidate == 0.0:
                return self._assemble_solution(result, tuple(steps), candidate, sundman_mapping)
            step = step * 0.5
            if step < 1e-3 or total_steps >= config.max_steps:
                return self._assemble_solution(
                    result, tuple(steps), epsilon_converged, sundman_mapping
                )

    def _assemble_homotopy_failure(
        self,
        result: dict[str, Any] | None,
        steps: list[HomotopyStep],
        epsilon: float,
        sundman_mapping: tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]] | None,
        message: str,
    ) -> SCPSolution:
        failure = result or {
            "status": ConvergenceState.FAILED,
            "cause": FailureCause.MAX_ITERATIONS_REACHED,
            "message": message,
            "iterations": 0,
            "max_violation": float("inf"),
            "objective": float("nan"),
            "trust_region": self._trust_region,
            "trajectory": np.tile(self._source_state, (self._n + 1, 1)),
            "controls": np.zeros((self._n, 3))
            if self._mode == "impulsive"
            else np.zeros((self._n + 1, 4)),
            "epsilon": epsilon,
        }
        if failure["status"] is ConvergenceState.CONVERGED:
            failure = dict(failure)
            failure["status"] = ConvergenceState.MAX_ITERATIONS
            failure["cause"] = FailureCause.MAX_ITERATIONS_REACHED
            failure["message"] = message
        return self._assemble_solution(failure, tuple(steps), epsilon, sundman_mapping)

    # ---- 结果组装 ----

    def _assemble_solution(
        self,
        result: dict[str, Any],
        homotopy_steps: tuple[HomotopyStep, ...],
        epsilon: float,
        sundman_mapping: tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]] | None,
    ) -> SCPSolution:
        tau_nodes, used_mapping = self._resolve_times(epsilon, sundman_mapping)
        trajectory = np.asarray(result["trajectory"], dtype=float)
        controls = np.asarray(result["controls"], dtype=float)
        if trajectory.shape[0] != tau_nodes.size:
            interpolation = np.linspace(0.0, 1.0, trajectory.shape[0])
            target = np.linspace(0.0, 1.0, tau_nodes.size)
            trajectory = np.column_stack(
                [
                    np.interp(target, interpolation, trajectory[:, col])
                    for col in range(trajectory.shape[1])
                ]
            )
        status = result["status"]
        cause = result["cause"]
        message = result["message"]
        ResultStatus(status, cause, message)
        if self._mode == "impulsive":
            impulses = controls
            impulse_linearization = self._rollout_impulsive(tau_nodes, epsilon, impulses)
            trajectory = impulse_linearization["xbar"]
            emission_controls = np.zeros((0, 4))
            final_mass = None
        else:
            low_linearization = self._rollout_low_thrust(tau_nodes, epsilon, controls)
            trajectory = low_linearization["xbar"]
            impulses = np.zeros((0, 3))
            emission_controls = controls
            assert self._initial_mass_kg is not None
            final_mass = self._initial_mass_kg * float(np.exp(trajectory[-1, 6]))
        physical_times = np.array(
            [self._model.physical_time(float(tau)) for tau in tau_nodes], dtype=float
        )
        margin = self._min_distance_margin(trajectory, tau_nodes)
        stats = {
            "iterations": int(result["iterations"]),
            "max_violation": float(result["max_violation"]),
            "objective": float(result["objective"]),
            "trust_region": float(result["trust_region"]),
            "num_segments": self._n,
            "model_kind": self._model.kind,
        }
        return SCPSolution(
            mode=self._mode,
            status=status,
            cause=cause,
            message=message,
            trajectory=trajectory,
            trajectory_times=tau_nodes,
            physical_times_s=physical_times,
            impulses=impulses,
            controls=emission_controls,
            final_mass_kg=final_mass,
            homotopy_steps=homotopy_steps,
            sundman_mapping=used_mapping,
            solver_stats=stats,
            epsilon_final=epsilon,
            min_distance_margin=margin,
        )

    def _resolve_times(
        self,
        epsilon: float,
        sundman_mapping: tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]] | None,
    ) -> tuple[
        npt.NDArray[np.float64], tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]] | None
    ]:
        if sundman_mapping is None:
            return np.linspace(0.0, self._tof, self._n + 1), None
        s_fine, tau_fine = sundman_mapping
        uniform_s = np.linspace(0.0, 1.0, self._n + 1)
        tau_nodes = np.interp(uniform_s, s_fine, tau_fine)
        tau_nodes[0] = 0.0
        tau_nodes[-1] = self._tof
        return tau_nodes, sundman_mapping
