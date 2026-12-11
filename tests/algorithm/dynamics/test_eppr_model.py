"""EPPR 帧量与动力学：解析退化、惯性参照等价与 Jacobi 拒绝。

1. 圆形合成星历下 EPPR EOM 精确退化为 CR3BP EOM。
2. 椭圆合成星历（含倾角）下 EPPR 传播经解析逆变换到惯性，与惯性二体参照等价。
3. 真实星历下 EPPR 传播与同一物理模型的惯性参照等价，第三体为空时退回地月两体
   模型。一个会合周期的一致性由 ``scripts/verify_eppr_synodic_period.py`` 校核。
4. 两主星的 GM 跟随已加载星历内核，与第三体所用星历相同，不带星历 GM 的合成帧量模型
   退回 CR3BP 约定。
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest
from kernel_helpers import SPICE_KERNEL_DIR, requires_de421, requires_spice
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp

from e2m2e.algorithm.coordinate import EPPRJ2000System
from e2m2e.algorithm.coordinate.eppr_frame import EPPRFrameModel, EPPRFrameState
from e2m2e.algorithm.design.design_orbit import load_design_kernels
from e2m2e.algorithm.dynamics import (
    CR3BPDynamics,
    EPPRDynamics,
    EPPRSystem,
)
from e2m2e.data.constants import SECONDS_PER_DAY, Datum
from e2m2e.data.kernels.manager import SPICEManager

pytestmark = pytest.mark.theory

#: 合成帧量模型的物理尺度，与 CR3BP 无量纲约定一致（两主星 GM 之和 lstar^3/t_c^2）。
MU = Datum.DE421.mu
LSTAR = Datum.DE421.char_length_km
TIME_UNIT = Datum.DE421.char_time_s
GM_EFF = LSTAR**3 / TIME_UNIT**2


def _tilt_matrix(inclination: float) -> np.ndarray:
    """绕 x 轴倾斜 ``inclination`` 的旋转矩阵。"""
    cos_i, sin_i = np.cos(inclination), np.sin(inclination)
    return np.array([[1.0, 0.0, 0.0], [0.0, cos_i, -sin_i], [0.0, sin_i, cos_i]])


def _solve_kepler(mean_anomaly: float, eccentricity: float) -> float:
    """牛顿迭代解开普勒方程 ``E - e·sinE = M``。"""
    mean = float(np.mod(mean_anomaly, 2.0 * np.pi))
    eccentric_anomaly = mean if eccentricity < 0.8 else np.pi
    for _ in range(100):
        delta = (eccentric_anomaly - eccentricity * np.sin(eccentric_anomaly) - mean) / (
            1.0 - eccentricity * np.cos(eccentric_anomaly)
        )
        eccentric_anomaly -= delta
        if abs(delta) < 1e-15:
            break
    return eccentric_anomaly


class SyntheticEPPRFrameModel(EPPRFrameModel):
    """解析质心二体星历的帧量模型（不经 SPICE）。

    月球相对地球走开普勒轨道（半长轴 ``distance``、偏心率 ``eccentricity``、
    倾角 ``tilt_deg``），两主星绕惯性中静止的质心对称分布，故
    ``barycenter_accel equiv 0``。``distance`` 与 ``time_unit`` 满足
    ``n = sqrt(GM_eff/a^3) = 1/time_unit``，即圆形模式下 W_nd = (0,0,1)，
    与 CR3BP 的约定逐位一致。
    """

    def __init__(
        self,
        *,
        mu: float,
        distance: float,
        time_unit: float,
        eccentricity: float = 0.0,
        tilt_deg: float = 0.0,
    ) -> None:
        super().__init__(None, mu, third_bodies=())
        self.distance = float(distance)
        self.time_unit = float(time_unit)
        self.eccentricity = float(eccentricity)
        self.tilt = np.deg2rad(float(tilt_deg))
        self.mean_motion = float(np.sqrt(GM_EFF / self.distance**3))

    def moon_state(self, et: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """月球相对地球的 J2000 ``(位置, 速度, 加速度)``（开普勒闭式）。"""
        semi_major = self.distance
        eccentricity = self.eccentricity
        eccentric_anomaly = _solve_kepler(self.mean_motion * et, eccentricity)
        cos_e, sin_e = np.cos(eccentric_anomaly), np.sin(eccentric_anomaly)
        root = np.sqrt(1.0 - eccentricity * eccentricity)
        denominator = 1.0 - eccentricity * cos_e
        r_perifocal = semi_major * np.array([cos_e - eccentricity, root * sin_e, 0.0])
        v_perifocal = (
            semi_major
            * self.mean_motion
            * np.array([-sin_e / denominator, root * cos_e / denominator, 0.0])
        )
        r_norm = float(np.linalg.norm(r_perifocal))
        a_perifocal = -GM_EFF * r_perifocal / r_norm**3
        tilt = _tilt_matrix(self.tilt)
        return tilt @ r_perifocal, tilt @ v_perifocal, tilt @ a_perifocal

    def primary_states(self, et: float) -> tuple[np.ndarray, np.ndarray]:
        """两主星在惯性（质心固定）中的绝对状态 ``(地球, 月球)``。"""
        r_moon, v_moon, _ = self.moon_state(et)
        earth = np.concatenate([-self._mu * r_moon, -self._mu * v_moon])
        moon = np.concatenate([(1.0 - self._mu) * r_moon, (1.0 - self._mu) * v_moon])
        return earth, moon

    def frame_state(self, et: float) -> EPPRFrameState:
        r, v, acc = self.moon_state(et)
        distance = float(np.linalg.norm(r))
        h_vec = np.cross(r, v)
        h_norm = float(np.linalg.norm(h_vec))
        e1 = r / distance
        e3 = h_vec / h_norm
        e2 = np.cross(e3, e1)
        e1_rate = v / distance - r * (float(np.dot(r, v)) / distance**3)
        # 平面开普勒轨道：角动量方向恒定，故 e_dot_3 = 0、e_dot_2 = e3 × e_dot_1。
        e2_rate = np.cross(e3, e1_rate)
        rotation = np.column_stack([e1, e2, e3])
        rotation_rate = np.column_stack([e1_rate, e2_rate, np.zeros(3)])
        skew = rotation.T @ rotation_rate
        d_rate = float(np.dot(r, v)) / distance
        return EPPRFrameState(
            et=float(et),
            distance=distance,
            distance_rate=d_rate,
            distance_accel=(float(np.dot(v, v)) + float(np.dot(r, acc))) / distance
            - d_rate**2 / distance,
            rotation=rotation,
            rotation_rate=rotation_rate,
            angular_velocity=np.array([skew[2, 1], skew[0, 2], skew[1, 0]]),
            angular_acceleration=np.array([0.0, 0.0, -2.0 * h_norm * d_rate / distance**3]),
            barycenter_accel=np.zeros(3),
        )


def _eppr_to_inertial(
    model: SyntheticEPPRFrameModel, converter: EPPRJ2000System, state_eppr: np.ndarray, et: float
) -> np.ndarray:
    """由 EPPR 状态换算为惯性（质心固定）状态：加地球绝对状态到地心转换结果。"""
    t_nd = et / TIME_UNIT
    earth_absolute = model.primary_states(et)[0]
    return converter.eppr_to_j2000(state_eppr, t_nd, 0.0) + earth_absolute


_SAMPLE_STATES = [
    np.array([1.12, 0.02, 0.05, 0.0, 0.85, 0.03]),
    np.array([0.83, -0.11, 0.07, 0.21, 0.42, -0.06]),
    np.array([-0.45, -0.36, 0.12, 0.05, -0.28, 0.09]),
]


def test_circular_ephemeris_reduces_to_cr3bp(earth_moon_system):
    """圆形合成星历（d equiv lstar、W=(0,0,1)、脉冲项全零）下 EPPR EOM equiv CR3BP EOM。"""
    model = SyntheticEPPRFrameModel(mu=MU, distance=LSTAR, time_unit=TIME_UNIT)
    system = EPPRSystem(earth_moon_system, et0=0.0, frame_model=model)
    eppr = EPPRDynamics(system)
    cr3bp = CR3BPDynamics(earth_moon_system)
    for state in _SAMPLE_STATES:
        for tau in (0.0, 0.7, 3.3):
            assert_allclose(
                eppr.equations_of_motion(tau, state),
                cr3bp.equations_of_motion(tau, state),
                atol=1e-10,
            )


def test_elliptic_inertial_equivalence(earth_moon_system):
    """椭圆（e=0.05、i=20°）合成星历：EPPR 传播 equiv 惯性二体参照。"""
    model = SyntheticEPPRFrameModel(
        mu=MU, distance=LSTAR, time_unit=TIME_UNIT, eccentricity=0.05, tilt_deg=20.0
    )
    system = EPPRSystem(earth_moon_system, et0=0.0, frame_model=model)
    dynamics = EPPRDynamics(system)
    dynamics.rtol = 1e-12
    dynamics.atol = 1e-12
    dynamics.max_step = 0.002
    converter = EPPRJ2000System(cr3bp_system=earth_moon_system, frame_model=model)

    state_eppr0 = _SAMPLE_STATES[0]
    inertial0 = _eppr_to_inertial(model, converter, state_eppr0, 0.0)

    gm_primary = (1.0 - MU) * GM_EFF
    gm_secondary = MU * GM_EFF

    def rhs(t_seconds: float, state: np.ndarray) -> np.ndarray:
        earth, moon = model.primary_states(t_seconds)
        position = state[:3]
        to_earth = position - earth[:3]
        to_moon = position - moon[:3]
        acceleration = (
            -gm_primary * to_earth / np.linalg.norm(to_earth) ** 3
            - gm_secondary * to_moon / np.linalg.norm(to_moon) ** 3
        )
        return np.concatenate([state[3:], acceleration])

    tau_end = 2.0
    reference = solve_ivp(
        rhs,
        (0.0, tau_end * TIME_UNIT),
        inertial0,
        method="DOP853",
        rtol=1e-12,
        atol=1e-12,
    )
    assert reference.success

    result = dynamics.propagate(state_eppr0, (0.0, tau_end), t_eval=np.linspace(0.0, tau_end, 21))
    final_eppr = result["states"][-1]
    inertial_final = _eppr_to_inertial(model, converter, final_eppr, tau_end * TIME_UNIT)

    assert_allclose(inertial_final[:3] / LSTAR, reference.y[:3, -1] / LSTAR, atol=1e-8)
    assert_allclose(
        inertial_final[3:] * TIME_UNIT / LSTAR,
        reference.y[3:, -1] * TIME_UNIT / LSTAR,
        atol=1e-8,
    )


def test_jacobi_rejected(earth_moon_system):
    """时变系统：Jacobi 两条路径都必须显式拒绝。"""
    model = SyntheticEPPRFrameModel(mu=MU, distance=LSTAR, time_unit=TIME_UNIT)
    system = EPPRSystem(earth_moon_system, et0=0.0, frame_model=model)
    dynamics = EPPRDynamics(system)
    state = _SAMPLE_STATES[0]
    with pytest.raises(NotImplementedError):
        dynamics.compute_jacobi_constant(state)
    with pytest.raises(NotImplementedError):
        dynamics.propagate(state, (0.0, 0.1), with_jacobi=True)
    with pytest.raises(NotImplementedError):
        dynamics.propagate(state, (0.0, 0.1), with_stm=True)


@pytest.mark.spice
@requires_spice
class TestEPPREphemerisComparison:
    """真实星历下的 EPPR 与同一物理模型的惯性参照对比。

    参照取太阳系质心系里地月日点质量三体的直接积分。它与 EPPR 的运动方程是同一
    力模型在不同参考系中的表示，比较前把 EPPR 末态换算到同一惯性系。
    """

    ET0 = (2459000.0 - 2451545.0) * SECONDS_PER_DAY
    INITIAL_J2000 = np.array([380000.0, 0.0, 0.0, 0.0, 1.0, 0.0])

    def _system(self, spice_manager, earth_moon_system, **kwargs):
        return EPPRSystem(earth_moon_system, spice_manager, et0=self.ET0, **kwargs)

    @staticmethod
    def _configure(dynamics, max_step):
        dynamics.rtol = 1e-11
        dynamics.atol = 1e-11
        dynamics.max_step = max_step

    def _inertial_reference(self, spice_manager, bodies, tau_end):
        """太阳系质心系里所列天体的点质量直接积分，返回末态 (6,)。"""
        gms = {body: spice_manager.get_gm(body) for body in bodies}
        earth0 = spice_manager.get_body_state("EARTH", self.ET0, "J2000", "SOLAR SYSTEM BARYCENTER")

        def rhs(t_seconds: float, state: np.ndarray) -> np.ndarray:
            acceleration = np.zeros(3)
            for body in bodies:
                body_position = spice_manager.get_body_state(
                    body, t_seconds, "J2000", "SOLAR SYSTEM BARYCENTER"
                )[:3]
                offset = state[:3] - body_position
                acceleration -= gms[body] * offset / np.linalg.norm(offset) ** 3
            return np.concatenate([state[3:], acceleration])

        solution = solve_ivp(
            rhs,
            (self.ET0, self.ET0 + tau_end * TIME_UNIT),
            earth0 + self.INITIAL_J2000,
            method="DOP853",
            rtol=1e-12,
            atol=1e-9,
        )
        assert solution.success
        return solution.y[:, -1]

    def _eppr_inertial_final(self, spice_manager, earth_moon_system, tau_end, **kwargs):
        """EPPR 传播末态换算到太阳系质心系，返回 (6,)。"""
        dynamics = EPPRDynamics(self._system(spice_manager, earth_moon_system, **kwargs))
        self._configure(dynamics, max_step=0.002)
        converter = EPPRJ2000System(cr3bp_system=earth_moon_system, spice=spice_manager)
        state_eppr0 = converter.j2000_to_eppr(self.INITIAL_J2000, 0.0, self.ET0)
        result = dynamics.propagate(
            state_eppr0, (0.0, tau_end), t_eval=np.linspace(0.0, tau_end, 6)
        )
        geocentric = converter.eppr_to_j2000(result["states"][-1], tau_end, self.ET0)
        earth_end = spice_manager.get_body_state(
            "EARTH", self.ET0 + tau_end * TIME_UNIT, "J2000", "SOLAR SYSTEM BARYCENTER"
        )
        return earth_end + geocentric

    def test_inertial_reference_equivalence(self, spice_manager, earth_moon_system):
        """0.05 TU：EPPR 与地月日点质量惯性参照在 1e-6 DU 内一致。"""
        tau_end = 0.05
        eppr_final = self._eppr_inertial_final(spice_manager, earth_moon_system, tau_end)
        reference = self._inertial_reference(spice_manager, ("EARTH", "MOON", "SUN"), tau_end)

        assert_allclose(eppr_final[:3] / LSTAR, reference[:3] / LSTAR, atol=1e-6)
        assert_allclose(
            eppr_final[3:] * TIME_UNIT / LSTAR,
            reference[3:] * TIME_UNIT / LSTAR,
            atol=1e-6,
        )

    def test_two_body_configuration_matches_inertial_reference(
        self, spice_manager, earth_moon_system
    ):
        """第三体为空：EPPR 与地月两体惯性参照在 1e-6 DU 内一致。"""
        tau_end = 0.05
        eppr_final = self._eppr_inertial_final(
            spice_manager, earth_moon_system, tau_end, third_bodies=()
        )
        reference = self._inertial_reference(spice_manager, ("EARTH", "MOON"), tau_end)

        assert_allclose(eppr_final[:3] / LSTAR, reference[:3] / LSTAR, atol=1e-6)
        assert_allclose(
            eppr_final[3:] * TIME_UNIT / LSTAR,
            reference[3:] * TIME_UNIT / LSTAR,
            atol=1e-6,
        )

    def test_default_includes_solar_perturbation(self, spice_manager, earth_moon_system):
        """默认配置与第三体为空配置的差在 0.05 TU 超过 100 km（缺项时逐位相同）。"""
        tau_end = 0.05
        with_sun = self._eppr_inertial_final(spice_manager, earth_moon_system, tau_end)
        without_sun = self._eppr_inertial_final(
            spice_manager, earth_moon_system, tau_end, third_bodies=()
        )
        separation_km = np.linalg.norm(with_sun[:3] - without_sun[:3])
        assert separation_km > 100.0


@pytest.mark.spice
@requires_spice
def test_third_body_roles_rejected(spice_manager, earth_moon_system):
    """两主星、重复与大小写重复的第三体配置都被拒绝。"""
    for name in ("EARTH", "MOON"):
        with pytest.raises(ValueError):
            EPPRFrameModel(spice_manager, MU, third_bodies=(name,))
    with pytest.raises(ValueError):
        EPPRFrameModel(spice_manager, MU, third_bodies=("SUN", "sun"))
    with pytest.raises(TypeError):
        EPPRFrameModel(spice_manager, MU, third_bodies="SUN")
    with pytest.raises(ValueError):
        EPPRSystem(earth_moon_system, spice_manager, third_bodies=("Earth",))


def _documented_acceleration(
    spice_manager, system: EPPRSystem, tau: float, state: np.ndarray
) -> np.ndarray:
    """按模块文档的运动方程从帧量快照重新组装加速度，GM 取 ``get_gm`` 的取值。

    期望值不经被测的运动方程：帧量取公开的 ``EPPRFrameState`` 快照，地球、月球与
    第三体的 GM 各自查询 ``get_gm``，再按文档公式逐项相加。
    """
    t_c = system.characteristic_time
    lstar = system.characteristic_length
    frame_state = system.frame_model.frame_state(system.et0 + tau * t_c)
    scale = t_c**2 / lstar**3
    v_scale = -2.0 * (t_c * frame_state.distance_rate) / frame_state.distance
    r_scale = -(t_c**2 * frame_state.distance_accel) / frame_state.distance
    omega = t_c * frame_state.angular_velocity
    omega_dot = t_c**2 * frame_state.angular_acceleration
    barycenter_accel = -(frame_state.rotation.T @ frame_state.barycenter_accel) * (
        t_c**2 / frame_state.distance
    )

    position, velocity = state[:3], state[3:]
    mu = float(system.mu)
    to_primary = position - np.array([-mu, 0.0, 0.0])
    to_secondary = position - np.array([1.0 - mu, 0.0, 0.0])
    gravity = (
        -spice_manager.get_gm("EARTH") * scale * to_primary / np.linalg.norm(to_primary) ** 3
        - spice_manager.get_gm("MOON") * scale * to_secondary / np.linalg.norm(to_secondary) ** 3
    )
    for third_body in frame_state.third_bodies:
        offset = position - third_body.position / frame_state.distance
        gm = spice_manager.get_gm(third_body.name)
        gravity -= gm * scale * offset / np.linalg.norm(offset) ** 3
    return (
        (frame_state.distance / lstar) ** -3.0 * gravity
        + np.cross(omega, -2.0 * velocity + v_scale * position + np.cross(position, omega))
        + np.cross(position, omega_dot)
        + barycenter_accel
        + r_scale * position
        + v_scale * velocity
    )


class TestEPPRPrimariesGmSynthetic:
    """不带 SPICE 的合成帧量模型没有星历 GM，两主星退回 CR3BP 约定。"""

    def test_synthetic_frame_has_no_ephemeris_gm(self, earth_moon_system):
        """合成帧量快照的两项为 None，星历基准的 GM 对也取不到。"""
        model = SyntheticEPPRFrameModel(mu=MU, distance=LSTAR, time_unit=TIME_UNIT)
        frame_state = model.frame_state(0.3)
        assert frame_state.primary_gm is None
        assert frame_state.secondary_gm is None
        assert frame_state.ephemeris_primaries_gm() is None
        assert model.primaries_gm() is None

    def test_partial_primaries_gm_counts_as_missing(self, earth_moon_system):
        """两项一有一无的快照同样取不到星历基准的 GM 对，两主星一起退回 CR3BP 约定。"""
        model = SyntheticEPPRFrameModel(mu=MU, distance=LSTAR, time_unit=TIME_UNIT)
        partial = replace(model.frame_state(0.3), primary_gm=398600.4415)
        assert partial.ephemeris_primaries_gm() is None

    def test_gravitational_parameter_falls_back_without_spice(self, earth_moon_system):
        """合成帧量模型下返回 CR3BP 约定的 1 - mu 与 mu。"""
        model = SyntheticEPPRFrameModel(mu=MU, distance=LSTAR, time_unit=TIME_UNIT)
        system = EPPRSystem(earth_moon_system, et0=0.0, frame_model=model)
        assert system.gravitational_parameter("primary") == pytest.approx(1.0 - MU)
        assert system.gravitational_parameter("secondary") == pytest.approx(MU)


@pytest.mark.spice
@requires_spice
class TestEPPRPrimariesGm:
    """带 SPICE 时两主星的 GM 跟随已加载星历内核，与位置和第三体 GM 所用星历相同（#934）。

    默认内核 de440s 的星历基准是 DE440。CR3BP 约定给两主星 ``1 - mu`` 与 ``mu``，隐含的
    GM 总量是 DE421 的地月之和，与 DE440 相对差 -1.6e-8。
    """

    ET0 = (2459000.0 - 2451545.0) * SECONDS_PER_DAY
    #: 近月点的采样状态，月球引力项大，GM 取值的差别在这里最明显。
    STATE = np.array([1.0 - MU + 0.02, 0.01, -0.03, 0.1, -0.2, 0.05])

    def _system(self, spice_manager, earth_moon_system) -> EPPRSystem:
        return EPPRSystem(earth_moon_system, spice_manager, et0=self.ET0)

    def test_frame_state_carries_kernel_primaries_gm(self, spice_manager, earth_moon_system):
        """带 SPICE 的帧量快照给出与 get_gm 取值相同的地球与月球 GM，即 DE440 基准值。"""
        model = self._system(spice_manager, earth_moon_system).frame_model
        frame_state = model.frame_state(self.ET0)
        assert frame_state.primary_gm == spice_manager.get_gm("EARTH") == Datum.DE440.earth_gm
        assert frame_state.secondary_gm == spice_manager.get_gm("MOON") == Datum.DE440.moon_gm
        assert model.primaries_gm() == (
            spice_manager.get_gm("EARTH"),
            spice_manager.get_gm("MOON"),
        )
        assert frame_state.ephemeris_primaries_gm() == model.primaries_gm()

    def test_eom_uses_kernel_primaries_gm(self, spice_manager, earth_moon_system):
        """运动方程的加速度等于按 get_gm 取值独立组装的文档方程，相对容差 1e-12。"""
        system = self._system(spice_manager, earth_moon_system)
        tau = 0.4
        expected = _documented_acceleration(spice_manager, system, tau, self.STATE)
        derivative = EPPRDynamics(system).equations_of_motion(tau, self.STATE)
        assert_allclose(
            derivative, np.concatenate([self.STATE[3:], expected]), rtol=1e-12, atol=1e-12
        )

    def test_gravitational_parameter_matches_eom(self, spice_manager, earth_moon_system):
        """gravitational_parameter 返回 get_gm 取值的无量纲 GM，其余 body 名报错。"""
        system = self._system(spice_manager, earth_moon_system)
        scale = TIME_UNIT**2 / LSTAR**3
        assert_allclose(
            system.gravitational_parameter("primary"),
            spice_manager.get_gm("EARTH") * scale,
            rtol=1e-15,
        )
        assert_allclose(
            system.gravitational_parameter("secondary"),
            spice_manager.get_gm("MOON") * scale,
            rtol=1e-15,
        )
        with pytest.raises(ValueError):
            system.gravitational_parameter("EARTH")

    @requires_de421
    def test_de421_kernel_matches_cr3bp_convention(self, earth_moon_system):
        """加载 de421 时两主星的无量纲 GM 与 CR3BP 约定一致，数值行为不变。"""
        spice = SPICEManager()
        loaded = load_design_kernels(spice, SPICE_KERNEL_DIR, datum="DE421")
        try:
            system = EPPRSystem(earth_moon_system, spice, et0=self.ET0)
            primary = system.gravitational_parameter("primary")
            secondary = system.gravitational_parameter("secondary")
        finally:
            for path in reversed(loaded):
                spice.unload_kernel(path)
        assert primary == pytest.approx(1.0 - MU, rel=1e-12)
        assert secondary == pytest.approx(MU, rel=1e-12)
