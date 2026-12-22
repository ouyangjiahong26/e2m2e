"""旋转脉动系多体动力学（rotating-pulsating frame）。

按 Hofmann 等人的层级运动方程，把 CRTBP、BCRFBP 与星历 RPNBP 写成统一的
系数 m1 到 m13 与势函数梯度形式。模型对象同时提供同伦参数 epsilon 下的
线性混合，以及星历模型的无量纲时间与物理时间映射。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Literal

import numpy as np
import numpy.typing as npt
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import CubicSpline

from ...data.constants import AU_KM
from ...data.constants.bodies import EMB, SUN

__all__ = ["RPFCoefficients", "RotatingPulsatingDynamics"]

_DEFAULT_GM = float(EMB.gm_by_datum["DE440"])
_DEFAULT_LENGTH_KM = 384405.0
_DEFAULT_YEAR_S = 365.25 * 86400.0


@dataclass(frozen=True)
class RPFCoefficients:
    """层级运动方程的十三个系数与显式矩阵。

    标量 m1 到 m3 是平移加速度向量分量，m4 到 m12 按论文式 (11) 的矩阵
    结构排布，m13 是势函数梯度系数。星历模型的三维旋转矩阵结构可能无法
    由标量完整表示，此时 M2 与 M3 保存原始矩阵，标量字段只作诊断与同伦
    线性插值。
    """

    m1: float
    m2: float
    m3: float
    m4: float
    m5: float
    m6: float
    m7: float
    m8: float
    m9: float
    m10: float
    m11: float
    m12: float
    m13: float
    M2_explicit: npt.NDArray[np.float64] | None = None
    M3_explicit: npt.NDArray[np.float64] | None = None

    @property
    def offset(self) -> npt.NDArray[np.float64]:
        return np.array([self.m1, self.m2, self.m3], dtype=float)

    @property
    def M2(self) -> npt.NDArray[np.float64]:
        if self.M2_explicit is not None:
            return self.M2_explicit
        return np.array(
            [
                [self.m4, self.m5, 0.0],
                [-self.m5, self.m4, self.m6],
                [0.0, -self.m6, self.m4],
            ],
            dtype=float,
        )

    @property
    def M3(self) -> npt.NDArray[np.float64]:
        if self.M3_explicit is not None:
            return self.M3_explicit
        return np.array(
            [
                [self.m7, self.m9, self.m8],
                [-self.m9, self.m10, self.m11],
                [self.m8, -self.m11, self.m12],
            ],
            dtype=float,
        )


def _crtbp_coefficients() -> RPFCoefficients:
    return RPFCoefficients(
        m1=0.0,
        m2=0.0,
        m3=0.0,
        m4=0.0,
        m5=2.0,
        m6=0.0,
        m7=1.0,
        m8=0.0,
        m9=0.0,
        m10=1.0,
        m11=0.0,
        m12=0.0,
        m13=1.0,
    )


def _extract_m2_matrix(matrix: npt.NDArray[np.float64]) -> tuple[float, float, float, np.ndarray]:
    m4 = float(np.trace(matrix) / 3.0)
    m5 = float(0.5 * (matrix[0, 1] - matrix[1, 0]))
    m6 = float(0.5 * (matrix[1, 2] - matrix[2, 1]))
    return m4, m5, m6, matrix


def _extract_m3_matrix(
    matrix: npt.NDArray[np.float64],
) -> tuple[float, float, float, float, float, float, npt.NDArray[np.float64]]:
    m7 = float(matrix[0, 0])
    m10 = float(matrix[1, 1])
    m12 = float(matrix[2, 2])
    m8 = float(0.5 * (matrix[0, 2] + matrix[2, 0]))
    m9 = float(0.5 * (matrix[0, 1] - matrix[1, 0]))
    m11 = float(0.5 * (matrix[1, 2] - matrix[2, 1]))
    return m7, m8, m9, m10, m11, m12, matrix


def _blend(low: RPFCoefficients, high: RPFCoefficients, epsilon: float) -> RPFCoefficients:
    if epsilon <= 0.0:
        return low
    if epsilon >= 1.0:
        return high
    m_low = [
        low.m1,
        low.m2,
        low.m3,
        low.m4,
        low.m5,
        low.m6,
        low.m7,
        low.m8,
        low.m9,
        low.m10,
        low.m11,
        low.m12,
        low.m13,
    ]
    m_high = [
        high.m1,
        high.m2,
        high.m3,
        high.m4,
        high.m5,
        high.m6,
        high.m7,
        high.m8,
        high.m9,
        high.m10,
        high.m11,
        high.m12,
        high.m13,
    ]
    blended = [(1.0 - epsilon) * a + epsilon * b for a, b in zip(m_low, m_high, strict=True)]
    M2 = (1.0 - epsilon) * low.M2 + epsilon * high.M2
    M3 = (1.0 - epsilon) * low.M3 + epsilon * high.M3
    return RPFCoefficients(
        m1=blended[0],
        m2=blended[1],
        m3=blended[2],
        m4=blended[3],
        m5=blended[4],
        m6=blended[5],
        m7=blended[6],
        m8=blended[7],
        m9=blended[8],
        m10=blended[9],
        m11=blended[10],
        m12=blended[11],
        m13=blended[12],
        M2_explicit=M2,
        M3_explicit=M3,
    )


class RotatingPulsatingDynamics:
    """旋转脉动系多体动力学模型。

    支持三类构造方式：crtbp 只含两个主天体，bcrfbp 叠加解析太阳摄动，
    from_ephemeris 从 SPICE 星历构造 RPNBP 系数与时间映射。
    状态是无量纲旋转脉动系状态 [rho(3), drho/dtau(3)]。
    """

    def __init__(
        self,
        kind: Literal["crtbp", "bcrfbp", "rpnbp"],
        mu: float,
        *,
        gravitational_parameter_km3_s2: float = _DEFAULT_GM,
        length_unit_km: float = _DEFAULT_LENGTH_KM,
    ) -> None:
        if not 0.0 < mu < 1.0:
            raise ValueError(f"mu must lie in (0, 1), got {mu}")
        if gravitational_parameter_km3_s2 <= 0.0:
            raise ValueError("gravitational_parameter_km3_s2 must be positive")
        if length_unit_km <= 0.0:
            raise ValueError("length_unit_km must be positive")
        self.kind = kind
        self.mu = float(mu)
        self.gravitational_parameter_km3_s2 = float(gravitational_parameter_km3_s2)
        self.length_unit_km = float(length_unit_km)
        self.sun_mass: float | None = None
        self.sun_distance: float | None = None
        self.sun_angular_rate: float | None = None
        self.sun_phase0: float = 0.0
        self.primary_body = "primary"
        self.secondary_body = "secondary"
        self.perturber_bodies: tuple[str, ...] = ()
        self._spice: Any = None
        self._epoch_et: float = 0.0
        self._duration_s: float = 0.0
        self._tau_of_time: CubicSpline | None = None
        self._time_of_tau: CubicSpline | None = None
        self._tau_total: float = 0.0
        self._b_spline: CubicSpline | None = None
        self._c_spline: CubicSpline | None = None
        self._ell_spline: CubicSpline | None = None
        self._perturber_splines: dict[str, CubicSpline] = {}
        self._perturber_gms: dict[str, float] = {}
        self._gm_primary = 0.0
        self._gm_secondary = 0.0

    @classmethod
    def crtbp(
        cls,
        mu: float,
        *,
        gravitational_parameter_km3_s2: float = _DEFAULT_GM,
        length_unit_km: float = _DEFAULT_LENGTH_KM,
    ) -> RotatingPulsatingDynamics:
        return cls(
            "crtbp",
            mu,
            gravitational_parameter_km3_s2=gravitational_parameter_km3_s2,
            length_unit_km=length_unit_km,
        )

    @classmethod
    def bcrfbp(
        cls,
        mu: float,
        *,
        sun_mass: float | None = None,
        sun_distance: float | None = None,
        sun_angular_rate: float | None = None,
        sun_phase0: float = 0.0,
        gravitational_parameter_km3_s2: float = _DEFAULT_GM,
        length_unit_km: float = _DEFAULT_LENGTH_KM,
    ) -> RotatingPulsatingDynamics:
        model = cls(
            "bcrfbp",
            mu,
            gravitational_parameter_km3_s2=gravitational_parameter_km3_s2,
            length_unit_km=length_unit_km,
        )
        if sun_mass is None:
            sun_mass = float(SUN.gm_by_datum["DE440"]) / _DEFAULT_GM
        if sun_distance is None:
            sun_distance = float(AU_KM) / _DEFAULT_LENGTH_KM
        if sun_angular_rate is None:
            period_s = 27.32 * 86400.0
            sun_angular_rate = period_s / _DEFAULT_YEAR_S - 1.0
        model.sun_mass = float(sun_mass)
        model.sun_distance = float(sun_distance)
        model.sun_angular_rate = float(sun_angular_rate)
        model.sun_phase0 = float(sun_phase0)
        model.perturber_bodies = ("SUN",)
        return model

    @classmethod
    def from_ephemeris(
        cls,
        spice: Any,
        epoch_et: float,
        duration_s: float,
        *,
        primary: str = "EARTH",
        secondary: str = "MOON",
        perturbers: tuple[str, ...] | list[str] = ("SUN",),
        frame: str = "J2000",
        origin: str = "SSB",
        mu: float | None = None,
        n_grid: int = 401,
        length_unit_km: float = _DEFAULT_LENGTH_KM,
    ) -> RotatingPulsatingDynamics:
        if duration_s <= 0.0:
            raise ValueError("duration_s must be positive")
        if n_grid < 8:
            raise ValueError("n_grid must be at least 8")
        gm_primary = float(spice.get_gm(primary))
        gm_secondary = float(spice.get_gm(secondary))
        gm_total = gm_primary + gm_secondary
        if mu is None:
            mu = gm_secondary / gm_total
        model = cls(
            "rpnbp",
            mu,
            gravitational_parameter_km3_s2=gm_total,
            length_unit_km=length_unit_km,
        )
        model.primary_body = primary
        model.secondary_body = secondary
        model.perturber_bodies = tuple(perturbers)
        model._spice = spice
        model._epoch_et = float(epoch_et)
        model._duration_s = float(duration_s)
        model._gm_primary = gm_primary
        model._gm_secondary = gm_secondary

        times = np.linspace(0.0, duration_s, n_grid)
        pos_primary = np.empty((n_grid, 3))
        vel_primary = np.empty((n_grid, 3))
        pos_secondary = np.empty((n_grid, 3))
        vel_secondary = np.empty((n_grid, 3))
        for index, relative_time in enumerate(times):
            state_p = np.asarray(
                spice.get_body_state(primary, epoch_et + relative_time, frame, origin), dtype=float
            )
            state_s = np.asarray(
                spice.get_body_state(secondary, epoch_et + relative_time, frame, origin),
                dtype=float,
            )
            pos_primary[index] = state_p[:3]
            vel_primary[index] = state_p[3:6]
            pos_secondary[index] = state_s[:3]
            vel_secondary[index] = state_s[3:6]

        weight_primary = gm_primary / gm_total
        weight_secondary = gm_secondary / gm_total
        barycenter = weight_primary * pos_primary + weight_secondary * pos_secondary
        relative_position = pos_secondary - pos_primary
        relative_velocity = vel_secondary - vel_primary
        ell = np.linalg.norm(relative_position, axis=1)
        basis = np.empty((n_grid, 3, 3))
        for index in range(n_grid):
            ix = relative_position[index] / ell[index]
            cross = np.cross(relative_position[index], relative_velocity[index])
            iz = cross / np.linalg.norm(cross)
            iy = np.cross(iz, ix)
            basis[index] = np.column_stack([ix, iy, iz])
        model._b_spline = CubicSpline(times, barycenter, axis=0)
        model._c_spline = CubicSpline(times, basis.reshape(n_grid, 9), axis=0)
        model._ell_spline = CubicSpline(times, ell)
        for body in model.perturber_bodies:
            positions = np.empty((n_grid, 3))
            for index, relative_time in enumerate(times):
                state = np.asarray(
                    spice.get_body_state(body, epoch_et + relative_time, frame, origin), dtype=float
                )
                positions[index] = state[:3]
            model._perturber_splines[body] = CubicSpline(times, positions, axis=0)
            model._perturber_gms[body] = float(spice.get_gm(body))

        fine_times = np.linspace(0.0, duration_s, 4001)
        fine_ell = model._ell_spline(fine_times)
        tau_dot = np.sqrt(gm_total / fine_ell**3)
        tau_grid = cumulative_trapezoid(tau_dot, fine_times, initial=0.0)
        model._tau_total = float(tau_grid[-1])
        model._tau_of_time = CubicSpline(fine_times, tau_grid)
        model._time_of_tau = CubicSpline(tau_grid, fine_times)
        return model

    def nondimensional_duration(self) -> float:
        if self.kind == "rpnbp":
            return self._tau_total
        return 0.0

    def physical_time(self, tau: float) -> float:
        """把无量纲时间 tau 映射到相对出发历元的物理秒数。"""
        if self.kind == "rpnbp":
            assert self._time_of_tau is not None
            return float(self._time_of_tau(tau))
        time_unit_s = float(np.sqrt(self.length_unit_km**3 / self.gravitational_parameter_km3_s2))
        return float(tau) * time_unit_s

    def nondimensional_time(self, physical_seconds: float) -> float:
        """把相对出发历元的物理秒数映射到无量纲时间。"""
        if self.kind == "rpnbp":
            assert self._tau_of_time is not None
            return float(self._tau_of_time(physical_seconds))
        time_unit_s = float(np.sqrt(self.length_unit_km**3 / self.gravitational_parameter_km3_s2))
        return float(physical_seconds) / time_unit_s

    def acceleration_unit_km_s2(self, tau: float) -> float:
        if self.kind == "rpnbp":
            t_rel = self.physical_time(tau)
            assert self._ell_spline is not None
            ell = float(self._ell_spline(t_rel))
            return self.gravitational_parameter_km3_s2 / ell**2
        return self.gravitational_parameter_km3_s2 / self.length_unit_km**2

    def velocity_unit_km_s(self, tau: float) -> float:
        if self.kind == "rpnbp":
            t_rel = self.physical_time(tau)
            assert self._ell_spline is not None
            ell = float(self._ell_spline(t_rel))
            return float(np.sqrt(self.gravitational_parameter_km3_s2 / ell))
        return float(np.sqrt(self.gravitational_parameter_km3_s2 / self.length_unit_km))

    def _high_coefficients(self, tau: float) -> RPFCoefficients:
        if self.kind == "crtbp":
            return _crtbp_coefficients()
        if self.kind == "bcrfbp":
            assert self.sun_mass is not None
            assert self.sun_distance is not None
            assert self.sun_angular_rate is not None
            theta = self.sun_phase0 + self.sun_angular_rate * float(tau)
            scale = -self.sun_mass / self.sun_distance**2
            return RPFCoefficients(
                m1=scale * float(np.cos(theta)),
                m2=scale * float(np.sin(theta)),
                m3=0.0,
                m4=0.0,
                m5=2.0,
                m6=0.0,
                m7=1.0,
                m8=0.0,
                m9=0.0,
                m10=1.0,
                m11=0.0,
                m12=0.0,
                m13=1.0,
            )
        if self.kind != "rpnbp":
            raise ValueError(f"unknown RPF model kind: {self.kind}")
        assert self._time_of_tau is not None
        assert self._b_spline is not None
        assert self._c_spline is not None
        assert self._ell_spline is not None
        t_rel = float(self._time_of_tau(tau))
        ell = float(self._ell_spline(t_rel))
        ell_dot = float(self._ell_spline(t_rel, 1))
        ell_ddot = float(self._ell_spline(t_rel, 2))
        b_ddot = self._b_spline(t_rel, 2)
        c_flat = self._c_spline(t_rel)
        c_dot_flat = self._c_spline(t_rel, 1)
        c_ddot_flat = self._c_spline(t_rel, 2)
        C = c_flat.reshape(3, 3)
        C_dot = c_dot_flat.reshape(3, 3)
        C_ddot = c_ddot_flat.reshape(3, 3)
        gm_total = self.gravitational_parameter_km3_s2
        tau_dot = float(np.sqrt(gm_total / ell**3))
        tau_ddot = -1.5 * float(np.sqrt(gm_total / ell**5)) * ell_dot
        ct_cdot = C.T @ C_dot
        ct_cddot = C.T @ C_ddot
        eye = np.eye(3)
        M2 = -(1.0 / tau_dot) * ((2.0 * ell_dot / ell + tau_ddot / tau_dot) * eye + 2.0 * ct_cdot)
        M3 = -(1.0 / tau_dot**2) * (
            (ell_ddot / ell) * eye + 2.0 * (ell_dot / ell) * ct_cdot + ct_cddot
        )
        offset = -(1.0 / (ell * tau_dot**2)) * (C.T @ b_ddot)
        m4, m5, m6, M2 = _extract_m2_matrix(M2)
        m7, m8, m9, m10, m11, m12, M3 = _extract_m3_matrix(M3)
        return RPFCoefficients(
            m1=float(offset[0]),
            m2=float(offset[1]),
            m3=float(offset[2]),
            m4=m4,
            m5=m5,
            m6=m6,
            m7=m7,
            m8=m8,
            m9=m9,
            m10=m10,
            m11=m11,
            m12=m12,
            m13=1.0,
            M2_explicit=M2,
            M3_explicit=M3,
        )

    def coefficients(self, tau: float, epsilon: float = 1.0) -> RPFCoefficients:
        if not 0.0 <= epsilon <= 1.0:
            raise ValueError(f"epsilon must lie in [0, 1], got {epsilon}")
        low = _crtbp_coefficients()
        high = self._high_coefficients(tau)
        return _blend(low, high, float(epsilon))

    def _ephemeris_state_in_rpf(
        self, body: str, tau: float
    ) -> tuple[npt.NDArray[np.float64], float]:
        assert self._time_of_tau is not None
        assert self._ell_spline is not None
        assert self._c_spline is not None
        assert self._b_spline is not None
        t_rel = float(self._time_of_tau(tau))
        ell = float(self._ell_spline(t_rel))
        C = self._c_spline(t_rel).reshape(3, 3)
        b = self._b_spline(t_rel)
        spline = self._perturber_splines[body]
        inertial_position = spline(t_rel)
        rpf_relative = (C.T @ (inertial_position - b)) / ell
        gm_total = self.gravitational_parameter_km3_s2
        gm_dimless = self._perturber_gms[body] / gm_total
        return rpf_relative, gm_dimless

    def potential_gradient(
        self,
        rho: npt.ArrayLike,
        tau: float,
        epsilon: float = 1.0,
    ) -> npt.NDArray[np.float64]:
        position = np.asarray(rho, dtype=float)
        if position.shape != (3,):
            raise ValueError(f"rho must have shape (3,), got {position.shape}")
        gradient = np.zeros(3)
        mu = self.mu
        primary_position = np.array([-mu, 0.0, 0.0])
        secondary_position = np.array([1.0 - mu, 0.0, 0.0])
        for body_position, gm in (
            (primary_position, 1.0 - mu),
            (secondary_position, mu),
        ):
            diff = position - body_position
            distance = max(float(np.linalg.norm(diff)), 1e-10)
            gradient -= gm * diff / distance**3
        if epsilon <= 0.0:
            return gradient
        if self.kind == "bcrfbp":
            assert self.sun_mass is not None
            assert self.sun_distance is not None
            assert self.sun_angular_rate is not None
            theta = self.sun_phase0 + self.sun_angular_rate * float(tau)
            sun_position = self.sun_distance * np.array([np.cos(theta), np.sin(theta), 0.0])
            diff = position - sun_position
            distance = max(float(np.linalg.norm(diff)), 1e-10)
            gradient -= epsilon * self.sun_mass * diff / distance**3
            return gradient
        if self.kind == "rpnbp":
            for body in self.perturber_bodies:
                body_position, gm_dimless = self._ephemeris_state_in_rpf(body, tau)
                diff = position - body_position
                distance = max(float(np.linalg.norm(diff)), 1e-10)
                gradient -= epsilon * gm_dimless * diff / distance**3
        return gradient

    def rhs(
        self,
        tau: float,
        state: npt.ArrayLike,
        epsilon: float = 1.0,
        acceleration: npt.ArrayLike | None = None,
    ) -> npt.NDArray[np.float64]:
        state_array = np.asarray(state, dtype=float)
        if state_array.shape != (6,):
            raise ValueError(f"state must have shape (6,), got {state_array.shape}")
        coeffs = self.coefficients(tau, epsilon)
        rho = state_array[:3]
        velocity = state_array[3:]
        gradient = self.potential_gradient(rho, tau, epsilon)
        accel = coeffs.offset + coeffs.M2 @ velocity + coeffs.M3 @ rho + coeffs.m13 * gradient
        if acceleration is not None:
            accel = accel + coeffs.m13 * np.asarray(acceleration, dtype=float)
        return np.concatenate([velocity, accel])

    def jacobian(
        self, tau: float, state: npt.ArrayLike, epsilon: float = 1.0
    ) -> npt.NDArray[np.float64]:
        state_array = np.asarray(state, dtype=float)
        jac = np.zeros((6, 6))
        jac[:3, 3:] = np.eye(3)
        step = 1e-6
        for index in range(6):
            plus = state_array.copy()
            minus = state_array.copy()
            plus[index] += step
            minus[index] -= step
            jac[:, index] = (self.rhs(tau, plus, epsilon) - self.rhs(tau, minus, epsilon)) / (
                2.0 * step
            )
        return jac

    def body_positions_rpf(
        self,
        tau: float,
        epsilon: float = 1.0,
    ) -> dict[str, npt.NDArray[np.float64]]:
        """返回旋转脉动系下各天体的位置，主天体恒参与，摄动体按 epsilon 判定。"""
        mu = self.mu
        positions: dict[str, npt.NDArray[np.float64]] = {
            self.primary_body: np.array([-mu, 0.0, 0.0]),
            self.secondary_body: np.array([1.0 - mu, 0.0, 0.0]),
        }
        if epsilon <= 0.0:
            return positions
        if self.kind == "bcrfbp":
            assert self.sun_distance is not None
            assert self.sun_angular_rate is not None
            theta = self.sun_phase0 + self.sun_angular_rate * float(tau)
            positions["SUN"] = self.sun_distance * np.array([np.cos(theta), np.sin(theta), 0.0])
        elif self.kind == "rpnbp":
            for body in self.perturber_bodies:
                positions[body], _ = self._ephemeris_state_in_rpf(body, tau)
        return positions
