"""六参数表征与相位匹配正反变换的回归（#993）。

研究包 ``param/dm_pc_physical``、``dm_pc_fromz``、``dm_pc_toz``、``dm_pc_state2param``、
``dm_pc_param2state``、``dm_pc_matched`` 与 ``dm_pc_matched_inv`` 按 Python 重写。±140 年
长弧不在默认 pytest 里，标定与变换在解析构造的 B 与环面上核对，期望值由构造式给出。
参考状态的月心旋转坐标要月球星历，所以用 DE430 内核，缺内核时相关用例跳过。
完整流程由 ``scripts/research/six_parameter.py`` 的 ``--run`` 入口单独运行。
"""

from __future__ import annotations

import hashlib
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.ephem_dro_kernel import (  # noqa: E402
    DAY_S,
    EXTERNAL_MU,
    LU,
    MU_EARTH,
    TU,
    BatchIntegrator,
    De430Ephemeris,
    PointMassForceModel,
)
from scripts.research.ephem_dro_reference import YEAR_DAYS, rotating_axes  # noqa: E402
from scripts.research.ephem_dro_torus import (  # noqa: E402
    QpfitResult,
    TorusRepresentation,
    TorusWindow,
    evaluate_torus,
)
from scripts.research.long_term_b import LongTermB  # noqa: E402
from scripts.research.six_parameter import (  # noqa: E402
    PhysicalScales,
    _parameter_error,
    _propagated_b,
    compute_physical_scales,
    from_z,
    to_z,
)

#: 解析标定：c_theta 2 rad、s_a 3 km/rad、s_r 4 km、k_p 5 km、k_v 6 km。
_SCALES = PhysicalScales(
    c_theta=2.0,
    c_theta_rel_resid_median=0.0,
    c_theta_rel_resid_max=0.0,
    s_a=3.0,
    s_r=4.0,
    tangent_mean_radial=0.0,
    k_p=5.0,
    k_v=6.0,
    kappa=-0.5,
    omega_d=3.5,
)


@pytest.mark.theory
def test_to_z_puts_the_shear_pair_first_and_the_modes_as_action_angle_pairs() -> None:
    """z 按 B 的列序 (q1, p1, q2, p2, q3, p3) 排列，模态分量为 sqrt(2I) cos 与 sqrt(2I) sin。"""
    z = to_z(q1=0.25, p1=-0.5, ip=2.0, thp=0.0, iv=8.0, thv=np.pi / 2)

    assert z == pytest.approx([0.25, -0.5, 2.0, 0.0, 0.0, 4.0], rel=0, abs=1e-15)


@pytest.mark.theory
def test_from_z_reads_the_six_parameters_in_physical_units() -> None:
    """dTheta = c_theta q1、dS = s_a dTheta、dR = s_r p1、A = k sqrt(2I)，角度取 [0, 2 pi)。"""
    z = np.array([1.0, 2.0, 4.0, 0.0, 0.0, 0.0])

    params = from_z(z, _SCALES)

    assert params.q1 == 1.0
    assert params.p1 == 2.0
    assert params.ip == 8.0
    assert params.thp == 0.0
    assert params.iv == 0.0
    assert params.thv == 0.0
    assert params.d_theta == pytest.approx(2.0, rel=0, abs=1e-15)
    assert params.d_s == pytest.approx(6.0, rel=0, abs=1e-15)
    assert params.d_r == pytest.approx(8.0, rel=0, abs=1e-15)
    assert params.a_p == pytest.approx(20.0, rel=0, abs=1e-15)
    assert params.a_v == 0.0


@pytest.mark.theory
def test_from_z_maps_angles_into_one_turn() -> None:
    """角度按 atan2(p, q) 取值并折到 [0, 2 pi)，负角换成正角。"""
    z = np.array([0.0, 0.0, 1.0, -1.0, -1.0, 0.0])

    params = from_z(z, _SCALES)

    assert params.thp == pytest.approx(7.0 * np.pi / 4.0, rel=0, abs=1e-15)
    assert params.thv == pytest.approx(np.pi, rel=0, abs=1e-15)


@pytest.mark.theory
def test_to_z_and_from_z_are_inverse_for_the_actions_and_angles() -> None:
    """作用量-角往返不改变六个参数。"""
    params = from_z(to_z(q1=0.1, p1=-0.2, ip=3.0, thp=1.1, iv=0.5, thv=4.2), _SCALES)

    assert params.q1 == pytest.approx(0.1, rel=0, abs=1e-15)
    assert params.p1 == pytest.approx(-0.2, rel=0, abs=1e-15)
    assert params.ip == pytest.approx(3.0, rel=0, abs=1e-15)
    assert params.thp == pytest.approx(1.1, rel=0, abs=1e-15)
    assert params.iv == pytest.approx(0.5, rel=0, abs=1e-15)
    assert params.thv == pytest.approx(4.2, rel=0, abs=1e-15)


@pytest.mark.theory
def test_parameter_error_wraps_angles_and_uses_absolute_floors() -> None:
    """角度按 2 pi 取环差，接近零的线性分量按 1 km 的绝对下限折算。"""
    target = from_z(to_z(q1=1e-12, p1=0.0, ip=1.0, thp=0.0, iv=1.0, thv=0.0), _SCALES)
    wrapped = replace(target, thp=2.0 * np.pi - 1e-12, thv=2.0 * np.pi - 1e-12)

    assert _parameter_error(target, wrapped) < 1e-10

    zero = from_z(to_z(q1=0.0, p1=0.0, ip=0.0, thp=0.0, iv=0.0, thv=0.0), _SCALES)
    near_zero = replace(zero, d_s=1e-12, d_r=-1e-12, a_p=1e-12, a_v=-1e-12)
    recovered = replace(near_zero, d_s=2e-11, d_r=-2e-11, a_p=2e-11, a_v=-2e-11)

    assert _parameter_error(near_zero, recovered) < 1e-10

    wrong_branch = replace(target, d_s=1.0)

    assert _parameter_error(target, wrong_branch) > 1e-10


# ---------------------------------------------------------------------------
# 物理标定：解析构造的 B 与环面
# ---------------------------------------------------------------------------

#: 合成环面的面内振幅，LU。dK/dtheta 的位置部分模长恒为它。
_AMPLITUDE = 0.11
#: 合成环面的主线频率，rad/TU。
_W_D = 3.5
#: 合成环面的窗口中心与半宽，TU。
_TC = 0.0
_TM = 100.0
#: 合成环面的常数项，LU。参考轨道取在环面内相位为零处，径向坐标为两者之和。
_TORUS_C0 = 0.0
#: 合成 B 的切向列系数：b1 = c_theta dK/dtheta。
_C_THETA = 5.0
#: 合成 B 的尺寸列径向分量与两个模态列的位置分量，LU。
_S_R = 0.003
_B3 = np.array([0.011, 0.0, 0.0])
_B4 = np.array([0.0, 0.013, 0.0])
_B5 = np.array([0.017, 0.0, 0.0])
_B6 = np.array([0.0, 0.0, 0.019])
#: 合成参考轨道的月心旋转坐标，LU 与 LU/TU。取在环面内相位为零处，rhat 恒为 (1, 0, 0)。
_RHO = _TORUS_C0 + _AMPLITUDE
_REFERENCE_ROTATING = np.array([_RHO, 0.0, 0.0, 0.0, _AMPLITUDE * _W_D, 0.0])
#: 合成 B 的采样历元，s：ET -10 天到 +10 天，步长 0.5 天。
_SAMPLE_ET = np.arange(-10.0, 10.0 + 0.25, 0.5) * DAY_S


def _empty_fit(columns: int) -> QpfitResult:
    """没有任何线的拟合结果，值恒为常数项。"""
    return QpfitResult(
        m=np.zeros(0),
        k=np.zeros((0, 4)),
        omega=np.zeros(0),
        order=np.zeros(0),
        w_d=_W_D,
        a_phase=np.zeros(0),
        tm=_TM,
        pois_deg=0,
        we=np.zeros(4),
        beta_e=np.zeros(4),
        tc=_TC,
        c0=np.zeros(columns),
        cos_coef=np.zeros((0, columns)),
        sin_coef=np.zeros((0, columns)),
        poisson=np.zeros((0, columns)),
        history=np.zeros((0, 3)),
        rms=np.zeros(columns),
        sig=np.zeros(columns),
        ray=1e-3,
        n_skip=0,
    )


def _single_line_fit() -> QpfitResult:
    """一条 m=1、k=0 的线：x = a cos(theta)、y = a sin(theta)，速度取位置对时间的导数。"""
    fit = _empty_fit(4)
    return QpfitResult(
        **{
            **fit.__dict__,
            "m": np.array([1.0]),
            "k": np.zeros((1, 4)),
            "omega": np.array([_W_D]),
            "order": np.array([1.0]),
            "c0": np.array([_TORUS_C0, 0.0, 0.0, 0.0]),
            "cos_coef": np.array([[_AMPLITUDE, 0.0, 0.0, _AMPLITUDE * _W_D]]),
            "sin_coef": np.array([[0.0, _AMPLITUDE, -_AMPLITUDE * _W_D, 0.0]]),
        }
    )


def _torus() -> TorusRepresentation:
    """两个 ±60 年窗口的合成环面，位置与对内相位的导数都有解析式。

    窗口的个数与合并覆盖范围和 #997 一致，示例时刻落在第一个窗口内。
    """

    def window(center_years: float, year_start: float, year_end: float) -> TorusWindow:
        return TorusWindow(
            tc=_TC + center_years * YEAR_DAYS * DAY_S / TU,
            center_years=center_years,
            in_plane=_single_line_fit(),
            vertical=_empty_fit(2),
            sample_count=int(_SAMPLE_ET.size),
            year_start=year_start,
            year_end=year_end,
            rms_km=0.0,
            max_km=0.0,
            max_km_inner=0.0,
            rms_km_z=0.0,
        )

    return TorusRepresentation(
        tag="synthetic",
        we=np.zeros(4),
        lu=LU,
        tu=TU,
        half_years=60.0,
        omega_d=_W_D,
        windows=(window(0.0, -60.0, 60.0), window(80.0, 20.0, 140.0)),
    )


def _reference_states(kernel_path: str, *, on_torus: bool = False) -> np.ndarray:
    """月心旋转坐标取 ``_REFERENCE_ROTATING`` 的参考状态，地心 J2000。

    ``on_torus`` 为假时旋转坐标恒定，径向单位向量恒为 (1, 0, 0)，标定测试用它取解析值。
    为真时旋转坐标跟随环面内相位为零的点，与合成 B 的 ``Psi(t)`` 同步，变换测试用它
    得到有代表性的标定值。月球状态与旋转系由内核独立给出，这里只做平移与旋转。
    """
    ephemeris = De430Ephemeris.from_file(kernel_path)
    node_et = (2.0 * np.floor((_SAMPLE_ET / DAY_S + 0.5) / 2.0) - 0.5) * DAY_S
    moon = ephemeris.evaluate_split(node_et, _SAMPLE_ET - node_et)
    axes = rotating_axes(moon.positions[:, 0], moon.velocities[:, 0])
    offset = np.empty((_SAMPLE_ET.size, 6))
    for index, t in enumerate(_SAMPLE_ET / TU):
        offset[index] = _rotation(t) @ _REFERENCE_ROTATING if on_torus else _REFERENCE_ROTATING
    rotated = np.einsum("nij,nj->ni", axes, offset[:, :3])
    rotated_velocity = np.einsum("nij,nj->ni", axes, offset[:, 3:])
    return np.concatenate(
        [moon.positions[:, 0] + rotated, moon.velocities[:, 0] + rotated_velocity], axis=1
    )


def _propagated_states(kernel_path: str) -> np.ndarray:
    """从 ET 0 的状态出发积分到各采样，得到同一条轨迹上的 LU 状态。"""
    ephemeris = De430Ephemeris.from_file(kernel_path)
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    base = _reference_states(kernel_path)[_SAMPLE_ET.size // 2]
    states = np.empty((_SAMPLE_ET.size, 6))
    for index, target in enumerate(_SAMPLE_ET / TU):
        if target == 0.0:
            states[index] = base
            continue
        state, _ = integrator.integrate(base, 0.0, float(target), with_stm=True)
        states[index] = state[0]
    return states


def _synthetic_b(sample_states: np.ndarray) -> LongTermB:
    """按解析式填出各列的 B：b1 = c dK/dtheta，b2 沿径向，模态列取常向量。"""
    t = _SAMPLE_ET / TU
    theta = _W_D * (t - _TC)
    b = np.zeros((_SAMPLE_ET.size, 6, 6))
    b[:, 0, 0] = -_C_THETA * _AMPLITUDE * np.sin(theta)
    b[:, 1, 0] = _C_THETA * _AMPLITUDE * np.cos(theta)
    b[:, 3, 0] = -_C_THETA * _AMPLITUDE * _W_D * np.cos(theta)
    b[:, 4, 0] = -_C_THETA * _AMPLITUDE * _W_D * np.sin(theta)
    b[:, 0, 1] = _S_R
    b[:, :3, 2] = _B3
    b[:, :3, 3] = _B4
    b[:, :3, 4] = _B5
    b[:, :3, 5] = _B6
    return LongTermB(
        b0=np.eye(6),
        d=np.zeros((6, 6)),
        kappa=-0.5,
        nu_p=1.0,
        nu_v=1.0,
        theta=np.zeros(24),
        ratio=1.0,
        lambda0=1.0,
        stride=1,
        select_window=(
            float(_SAMPLE_ET[0] / DAY_S / YEAR_DAYS),
            float(_SAMPLE_ET[-1] / DAY_S / YEAR_DAYS),
        ),
        node_et=_SAMPLE_ET[::4],
        sample_et=_SAMPLE_ET,
        node_b=b[::4],
        sample_b=b,
        sample_states=sample_states,
        anchor_index=0,
        continuity=np.zeros(_SAMPLE_ET[::4].size - 1),
        symplectic=np.zeros(_SAMPLE_ET.size),
        normalized_defect=np.zeros(_SAMPLE_ET.size),
        node_defect=0.0,
        sample_defect=0.0,
        cost0=0.0,
        cost_stage1=0.0,
        cost1=0.0,
        lm_evaluations=(0,),
        lm_status=(1,),
        stm_defect_before=0.0,
        stm_defect_after=0.0,
    )


@pytest.mark.theory
def test_scales_match_the_analytic_construction(kernel_path: str) -> None:
    """c_theta、s_a、s_r、k_p、k_v 在解析构造的 B 与环面上取到构造值。"""
    b = _synthetic_b(_reference_states(kernel_path))

    scales = compute_physical_scales(b, _torus(), kernel_path=kernel_path)

    assert scales.c_theta == pytest.approx(_C_THETA, rel=1e-14)
    assert scales.c_theta_rel_resid_median < 1e-12
    assert scales.c_theta_rel_resid_max < 1e-12
    assert scales.s_a == pytest.approx(_AMPLITUDE * LU, rel=1e-14)
    assert scales.s_r == pytest.approx(_S_R * LU, rel=1e-12)
    assert scales.k_p == pytest.approx(
        np.sqrt((np.sum(_B3**2) + np.sum(_B4**2)) / 2.0) * LU, rel=1e-14
    )
    assert scales.k_v == pytest.approx(
        np.sqrt((np.sum(_B5**2) + np.sum(_B6**2)) / 2.0) * LU, rel=1e-14
    )


@pytest.mark.theory
def test_tangent_mean_radial_is_the_time_average_of_the_tangent_column(kernel_path: str) -> None:
    """rhat . b1 的时间平均按定义取在每第四个采样上，径向单位向量恒为 (1, 0, 0)。"""
    b = _synthetic_b(_reference_states(kernel_path))

    scales = compute_physical_scales(b, _torus(), kernel_path=kernel_path)

    theta = _W_D * (_SAMPLE_ET[::4] / TU - _TC)
    expected = float(np.mean(-_C_THETA * _AMPLITUDE * np.sin(theta)) * LU)
    # 切向列的径向投影正负相消，解析值接近零，分辨率按切向列位置部分的量级给。
    magnitude = _C_THETA * _AMPLITUDE * LU
    assert scales.tangent_mean_radial == pytest.approx(expected, rel=0, abs=1e-14 * magnitude)


@pytest.mark.theory
def test_scales_reject_a_b_outside_the_phase_window(kernel_path: str) -> None:
    """相位窗口内没有采样时明确报错，不给出无意义的系数。"""
    b = _synthetic_b(_reference_states(kernel_path))
    shifted = b.__class__(**{**b.__dict__, "sample_et": b.sample_et + 400.0 * YEAR_DAYS * DAY_S})

    with pytest.raises(ValueError, match="相位窗口"):
        compute_physical_scales(shifted, _torus(), kernel_path=kernel_path)


# ---------------------------------------------------------------------------
# 同步与匹配两种模式的正反变换
# ---------------------------------------------------------------------------

from scipy.linalg import expm  # noqa: E402

from scripts.research.ephem_dro_reference import SYMPLECTIC_J  # noqa: E402
from scripts.research.floquet_start import J_S, symplectic_gram_schmidt  # noqa: E402
from scripts.research.long_term_b import evaluate_b  # noqa: E402
from scripts.research.six_parameter import params_to_state, state_to_params  # noqa: E402

#: 2x2 辛形式。
_J2 = np.array([[0.0, 1.0], [-1.0, 0.0]])
#: 满足 ``_PERM^T J _PERM = J_s`` 的置换，把 (q1, q2, q3, p1, p2, p3) 换到 B 的列序。
_PERM = np.zeros((6, 6))
_PERM[[0, 3, 1, 4, 2, 5], range(6)] = 1.0
#: 合成辛 B 的剪切系数与两个椭圆频率，rad/TU。
_KAPPA = -0.4
_NU_P = 0.9
_NU_V = 0.7
#: 起点基的种子列：切向列取内相位为零处的 dK/dtheta，尺寸列沿径向，两对模态列取一般向量。
_SEED = np.zeros((6, 6))
_SEED[:, 0] = _C_THETA * np.array([0.0, _AMPLITUDE, 0.0, -_AMPLITUDE * _W_D, 0.0, 0.0])
_SEED[:, 1] = np.array([_S_R, 0.0, 0.0, 0.0, 0.0, 0.0])
#: 模态列的种子取到 k_p 约 5.0e5 km、k_v 约 1.7e5 km，与 S46m 的标定值同量级。
_SEED[:, 2] = np.array([1.474, -1.8638, -0.1801, 0.0966, 1.1018, -0.161])
_SEED[:, 3] = np.array([0.0463, 0.2263, 0.0378, -0.4395, -0.8731, -0.368])
_SEED[:, 4] = np.array([2.1753, -0.351, -0.6416, -0.1358, -0.1974, 1.0352])
_SEED[:, 5] = np.array([-1.4885, 0.7658, 0.0246, -2.2865, -0.9359, -1.9222])
#: 无量纲状态到 km 与 km/s 的换算。
_TO_PHYSICAL = np.array([LU] * 3 + [LU / TU] * 3)
#: 示例时刻：ET 0，落在 0.5 天采样网格上。
_T_EXAMPLE = 0.0


def _rotation(t: float) -> np.ndarray:
    """把内相位为零处的列转到时刻 ``t`` 的 ``blkdiag(R_z, R_z)``，对 J 辛。"""
    theta = _W_D * (t - _TC)
    r = np.array(
        [
            [np.cos(theta), -np.sin(theta), 0.0],
            [np.sin(theta), np.cos(theta), 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    return np.block([[r, np.zeros((3, 3))], [np.zeros((3, 3)), r]])


def _symplectic_b(sample_states: np.ndarray) -> LongTermB:
    """B(t) = Psi(t) B0 exp(-D t)，B0 由种子列辛 Gram-Schmidt 得到。

    ``Psi(t)`` 把切向列转到环面切向上，``exp(-D t)`` 相对 ``J_s`` 辛，两者都保持
    ``B^T J B = J_s``。
    """
    d = np.zeros((6, 6))
    d[0, 1] = _KAPPA
    d[2:4, 2:4] = -_NU_P * _J2
    d[4:6, 4:6] = -_NU_V * _J2
    b0 = symplectic_gram_schmidt(_SEED)
    b = np.stack([_rotation(t) @ b0 @ expm(-d * t) for t in _SAMPLE_ET / TU])
    base = _synthetic_b(sample_states)
    return base.__class__(**{**base.__dict__, "d": d, "b0": b0, "sample_b": b, "node_b": b[::4]})


@pytest.fixture(scope="module")
def analytic_b(kernel_path: str) -> LongTermB:
    """解析构造的合成辛 B，采样 B 与节点 B 都按解析式给出。"""
    return _symplectic_b(_reference_states(kernel_path, on_torus=True))


@pytest.fixture(scope="module")
def scales(analytic_b: LongTermB, kernel_path: str) -> PhysicalScales:
    """合成辛 B 与合成环面上的物理换算系数。"""
    return compute_physical_scales(analytic_b, _torus(), kernel_path=kernel_path)


@pytest.fixture(scope="module")
def symplectic_b(analytic_b: LongTermB) -> LongTermB:
    """合成辛 B。"""
    return analytic_b


@pytest.fixture(scope="module")
def consistent_b(kernel_path: str) -> LongTermB:
    """同一条轨迹上 ±4 天的节点 B 经真实 STM 传到各采样，使两条传递路径一致。"""
    base = _symplectic_b(_propagated_states(kernel_path))
    middle = _SAMPLE_ET.size // 2
    samples = slice(middle - 8, middle + 9)
    nodes = slice(samples.start // 4, (samples.stop - 1) // 4)
    segment = replace(
        base,
        sample_et=base.sample_et[samples],
        sample_b=base.sample_b[samples],
        sample_states=base.sample_states[samples],
        node_et=base.node_et[nodes],
        node_b=base.node_b[nodes],
        continuity=base.continuity[nodes.start : nodes.stop - 1],
        symplectic=base.symplectic[samples],
        normalized_defect=base.normalized_defect[samples],
    )
    sample_b = np.stack(
        [_propagated_b(segment, float(t), kernel_path) for t in segment.sample_et / TU]
    )
    return replace(segment, sample_b=sample_b)


@pytest.mark.theory
def test_the_synthetic_basis_is_symplectic_with_the_b_column_order(
    analytic_b: LongTermB,
) -> None:
    """合成 B 在每个采样上满足 B^T J B = J_s，切向列与环面切向成比例。"""
    defect = np.einsum("nji,jk,nkl->nil", analytic_b.sample_b, SYMPLECTIC_J, analytic_b.sample_b)
    assert np.max(np.abs(defect - J_S)) < 1e-12

    tangent = analytic_b.sample_b[:, :, 0]
    _, derivative = evaluate_torus(_torus(), _SAMPLE_ET / TU, 0.0)
    assert tangent == pytest.approx(_C_THETA * derivative, rel=1e-12, abs=1e-15)


@pytest.mark.orchestration
def test_sync_parameters_survive_a_trip_through_the_state(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """参数到状态再到参数，z 的六个分量与导出的物理量都不变。"""
    z = to_z(q1=0.01, p1=-0.02, ip=1e-6, thp=0.3, iv=2e-6, thv=1.1)

    state = params_to_state(
        symplectic_b, _torus(), scales, _T_EXAMPLE, z, "sync", kernel_path=kernel_path
    )
    params = state_to_params(
        symplectic_b, _torus(), scales, _T_EXAMPLE, state, "sync", kernel_path=kernel_path
    )

    assert params.mode == "sync"
    assert params.z == pytest.approx(z, rel=1e-12, abs=1e-15)
    assert params.a_p == pytest.approx(scales.k_p * np.sqrt(2e-6), rel=1e-12)
    assert params.d_r == pytest.approx(scales.s_r * -0.02, rel=1e-12)


@pytest.mark.orchestration
def test_sync_state_survives_a_trip_through_the_parameters(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """状态到参数再到状态，位置误差不超过 1e-10 km。"""
    reference = evaluate_b(symplectic_b, _T_EXAMPLE, kernel_path=kernel_path)
    deviation = np.array([1e-4, -2e-4, 3e-5, 1e-6, -1e-6, 2e-6])
    state = (reference.inertial[0] + deviation) * _TO_PHYSICAL

    params = state_to_params(
        symplectic_b, _torus(), scales, _T_EXAMPLE, state, "sync", kernel_path=kernel_path
    )
    back = params_to_state(
        symplectic_b, _torus(), scales, _T_EXAMPLE, params, "sync", kernel_path=kernel_path
    )

    assert np.linalg.norm(back[:3] - state[:3]) <= 1e-10


@pytest.mark.orchestration
def test_matched_round_trip_recovers_the_phase_and_the_remaining_coordinates(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """匹配模式往返后内相位偏移与其余五个坐标不变，q1 残差不超过 1e-10。"""
    d_theta = 0.4
    z = to_z(q1=d_theta / scales.c_theta, p1=0.01, ip=1e-6, thp=0.3, iv=2e-6, thv=1.1)

    state = params_to_state(
        symplectic_b, _torus(), scales, _T_EXAMPLE, z, "matched", kernel_path=kernel_path
    )
    params = state_to_params(
        symplectic_b, _torus(), scales, _T_EXAMPLE, state, "matched", kernel_path=kernel_path
    )

    assert params.mode == "matched"
    assert params.q1_residual <= 1e-10
    assert params.d_theta == pytest.approx(d_theta, rel=0, abs=1e-12)
    assert params.d_s == pytest.approx(scales.s_a * d_theta, rel=1e-12)
    assert params.z[1:] == pytest.approx(z[1:], rel=1e-12, abs=1e-15)


@pytest.mark.orchestration
def test_matched_state_survives_a_trip_through_the_parameters(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """匹配模式状态到参数再到状态，位置误差不超过 1e-10 km。"""
    d_theta = -0.25
    z = to_z(q1=d_theta / scales.c_theta, p1=0.01, ip=1e-6, thp=0.3, iv=2e-6, thv=1.1)
    state = params_to_state(
        symplectic_b, _torus(), scales, _T_EXAMPLE, z, "matched", kernel_path=kernel_path
    )

    params = state_to_params(
        symplectic_b, _torus(), scales, _T_EXAMPLE, state, "matched", kernel_path=kernel_path
    )
    back = params_to_state(
        symplectic_b, _torus(), scales, _T_EXAMPLE, params, "matched", kernel_path=kernel_path
    )

    assert np.linalg.norm(back[:3] - state[:3]) <= 1e-10


@pytest.mark.orchestration
def test_sync_reports_the_applicability_limit_from_the_along_track_offset(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """同步模式按 |dS| 是否小于 50 km 给出适用范围标记。"""
    inside = to_z(q1=10.0 / (scales.s_a * scales.c_theta), p1=0.0, ip=0.0, thp=0.0, iv=0.0, thv=0.0)
    outside = to_z(
        q1=100.0 / (scales.s_a * scales.c_theta), p1=0.0, ip=0.0, thp=0.0, iv=0.0, thv=0.0
    )

    for z, applicable in ((inside, True), (outside, False)):
        state = params_to_state(
            symplectic_b, _torus(), scales, _T_EXAMPLE, z, "sync", kernel_path=kernel_path
        )
        params = state_to_params(
            symplectic_b, _torus(), scales, _T_EXAMPLE, state, "sync", kernel_path=kernel_path
        )
        assert params.d_s == pytest.approx(10.0 if applicable else 100.0, rel=1e-9)
        assert params.sync_applicable is applicable


@pytest.mark.interface
def test_transforms_reject_unknown_modes_and_malformed_states(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """未知模式与形状不对的状态明确报错。"""
    state = np.zeros(6)

    with pytest.raises(ValueError, match="模式"):
        state_to_params(
            symplectic_b, _torus(), scales, _T_EXAMPLE, state, "other", kernel_path=kernel_path
        )
    with pytest.raises(ValueError, match="形状"):
        state_to_params(
            symplectic_b, _torus(), scales, _T_EXAMPLE, np.zeros(5), "sync", kernel_path=kernel_path
        )
    with pytest.raises(ValueError, match="模式"):
        params_to_state(
            symplectic_b,
            _torus(),
            scales,
            _T_EXAMPLE,
            np.zeros(6),
            "other",
            kernel_path=kernel_path,
        )


@pytest.mark.interface
def test_transforms_reject_times_outside_the_b_coverage(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """时刻超出 B 的覆盖时明确报错。"""
    outside = float(_SAMPLE_ET[-1] / TU + 1.0)

    with pytest.raises(ValueError, match="覆盖"):
        state_to_params(
            symplectic_b, _torus(), scales, outside, np.zeros(6), "sync", kernel_path=kernel_path
        )


@pytest.mark.interface
def test_matched_rejects_phase_offsets_near_the_branch_cut(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """匹配模式在 ±pi 附近明确报错，不把另一支的 dTheta、dS 与 dR 当成读数。"""
    d_theta = MATCHED_PHASE_LIMIT + 1e-3
    z = to_z(q1=d_theta / scales.c_theta, p1=0.01, ip=1e-6, thp=0.3, iv=2e-6, thv=1.1)

    for value in (z, -z):
        with pytest.raises(ValueError, match="分支"):
            params_to_state(
                symplectic_b,
                _torus(),
                scales,
                _T_EXAMPLE,
                value,
                "matched",
                kernel_path=kernel_path,
            )

    torus = _torus()
    reference = evaluate_b(symplectic_b, _T_EXAMPLE, kernel_path=kernel_path)
    tau = d_theta / torus.windows[0].in_plane.w_d
    basis = evaluate_b(symplectic_b, _T_EXAMPLE + tau, kernel_path=kernel_path).b[0]
    point, _ = evaluate_torus(torus, _T_EXAMPLE, d_theta)
    shifted = z.copy()
    shifted[0] = 0.0
    qp = point[0] + basis @ shifted
    deviation = qp - reference.rotating[0]
    axes = reference.axes[0]
    rotated = np.concatenate([axes @ deviation[:3], axes @ deviation[3:]])
    state = (reference.inertial[0] + rotated) * _TO_PHYSICAL

    with pytest.raises(ValueError, match="分支"):
        state_to_params(
            symplectic_b,
            torus,
            scales,
            _T_EXAMPLE,
            state,
            "matched",
            kernel_path=kernel_path,
        )


# ---------------------------------------------------------------------------
# 示例、验收判定、产物与命令行
# ---------------------------------------------------------------------------

from scripts.research.six_parameter import (  # noqa: E402
    MATCHED_PHASE_LIMIT,
    S46M_EXPECT,
    evaluate_acceptance,
    format_report,
    load_products,
    main,
    run_example,
    write_products,
)

#: 示例的六个参数：dS 5 km、dR 10 km、A_p 5 km、A_v 2 km、theta_p 0.3、theta_v 1.1。
_EXAMPLE = dict(d_s_km=5.0, d_r_km=10.0, a_p_km=5.0, a_v_km=2.0, thp=0.3, thv=1.1)
#: 验收阈值。
_PARAMS_TOLERANCE = 1e-10
_STATE_TOLERANCE_KM = 1e-10
_Q1_TOLERANCE = 1e-10


def _example_z(scales: PhysicalScales, **changes: float) -> np.ndarray:
    """由六个物理量组成 z。"""
    values = {**_EXAMPLE, **changes}
    return to_z(
        q1=values["d_s_km"] / (scales.s_a * scales.c_theta),
        p1=values["d_r_km"] / scales.s_r,
        ip=(values["a_p_km"] / scales.k_p) ** 2 / 2.0,
        thp=values["thp"],
        iv=(values["a_v_km"] / scales.k_v) ** 2 / 2.0,
        thv=values["thv"],
    )


@pytest.mark.interface
def test_matched_forward_wraps_the_phase_before_the_limit(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """反变换先把相位折到 (-pi, pi]，4.0 rad 与折环后的值给出同一状态。"""
    raw = 4.0
    wrapped = float(np.mod(raw + np.pi, 2.0 * np.pi) - np.pi)
    z_raw = to_z(q1=raw / scales.c_theta, p1=0.01, ip=1e-6, thp=0.3, iv=2e-6, thv=1.1)
    z_wrapped = z_raw.copy()
    z_wrapped[0] = wrapped / scales.c_theta

    state_raw = params_to_state(
        symplectic_b, _torus(), scales, _T_EXAMPLE, z_raw, "matched", kernel_path=kernel_path
    )
    state_wrapped = params_to_state(
        symplectic_b, _torus(), scales, _T_EXAMPLE, z_wrapped, "matched", kernel_path=kernel_path
    )

    assert np.array_equal(state_raw, state_wrapped)

    params = state_to_params(
        symplectic_b, _torus(), scales, _T_EXAMPLE, state_raw, "matched", kernel_path=kernel_path
    )

    assert params.d_theta == pytest.approx(wrapped, rel=0, abs=1e-12)


@pytest.mark.orchestration
def test_example_reports_the_six_parameters_and_the_round_trip_errors(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """示例覆盖两种模式，输出六个参数与两个方向的往返误差。"""
    for mode in ("sync", "matched"):
        result = run_example(
            symplectic_b,
            _torus(),
            scales,
            _T_EXAMPLE,
            _example_z(scales),
            mode,
            kernel_path=kernel_path,
        )

        assert result.mode == mode
        assert result.recovered.d_s == pytest.approx(5.0, rel=1e-9)
        assert result.recovered.d_r == pytest.approx(10.0, rel=1e-9)
        assert result.recovered.a_p == pytest.approx(5.0, rel=1e-9)
        assert result.recovered.a_v == pytest.approx(2.0, rel=1e-9)
        assert result.recovered.thp == pytest.approx(0.3, rel=1e-9)
        assert result.recovered.thv == pytest.approx(1.1, rel=1e-9)
        assert result.params_relative_error <= _PARAMS_TOLERANCE
        assert result.state_position_error_km <= _STATE_TOLERANCE_KM


@pytest.mark.orchestration
def test_example_handles_a_target_whose_other_parameters_are_zero(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """纯沿轨偏移的目标其余分量为零，往返误差按绝对差计，不除零。"""
    z = to_z(q1=5.0 / (scales.s_a * scales.c_theta), p1=0.0, ip=0.0, thp=0.0, iv=0.0, thv=0.0)

    for mode in ("sync", "matched"):
        result = run_example(
            symplectic_b, _torus(), scales, _T_EXAMPLE, z, mode, kernel_path=kernel_path
        )

        assert result.recovered.d_s == pytest.approx(5.0, rel=1e-9)
        assert result.recovered.d_r == pytest.approx(0.0, abs=1e-9)
        assert result.recovered.a_p == pytest.approx(0.0, abs=1e-9)
        assert result.recovered.a_v == pytest.approx(0.0, abs=1e-9)
        assert result.params_relative_error <= _PARAMS_TOLERANCE
        assert result.state_position_error_km <= _STATE_TOLERANCE_KM


@pytest.mark.orchestration
@pytest.mark.parametrize(("thp", "thv"), [(0.0, 0.0), (1e-8, 1e-8), (2.0 * np.pi, 2.0 * np.pi)])
def test_example_round_trips_small_angles_and_near_zero_components(
    symplectic_b: LongTermB,
    scales: PhysicalScales,
    kernel_path: str,
    thp: float,
    thv: float,
) -> None:
    """小角度与近零分量不再因为相对误差的分母过小而假失败。"""
    z = to_z(q1=1e-12, p1=1e-12, ip=1e-16, thp=thp, iv=1e-16, thv=thv)

    for mode in ("sync", "matched"):
        result = run_example(
            symplectic_b, _torus(), scales, _T_EXAMPLE, z, mode, kernel_path=kernel_path
        )

        assert result.params_relative_error <= _PARAMS_TOLERANCE
        assert result.state_position_error_km <= _STATE_TOLERANCE_KM


@pytest.mark.orchestration
def test_example_flags_a_sync_reading_beyond_the_applicability_limit(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """沿轨偏移 200 km 的目标在同步模式下给出超出适用范围的标记。"""
    result = run_example(
        symplectic_b,
        _torus(),
        scales,
        _T_EXAMPLE,
        _example_z(scales, d_s_km=200.0),
        "sync",
        kernel_path=kernel_path,
    )

    assert result.recovered.d_s == pytest.approx(200.0, rel=1e-9)
    assert result.recovered.sync_applicable is False

    report = format_report(scales, (result,), ())
    assert "适用范围" in report
    assert "改用匹配模式" in report


@pytest.mark.orchestration
def test_acceptance_passes_for_the_synthetic_example(
    symplectic_b: LongTermB,
    scales: PhysicalScales,
    kernel_path: str,
    consistent_b: LongTermB,
) -> None:
    """两条示例都满足验收标准时全部判定通过。"""
    examples = tuple(
        run_example(
            symplectic_b,
            _torus(),
            scales,
            _T_EXAMPLE,
            _example_z(scales),
            mode,
            kernel_path=kernel_path,
        )
        for mode in ("sync", "matched")
    )

    checks = evaluate_acceptance(consistent_b, _torus(), examples, kernel_path=kernel_path)

    assert all(check.passed for check in checks)
    assert {check.name for check in checks} >= {
        "params_round_trip",
        "state_round_trip",
        "matched_example",
        "matched_q1_residual",
        "sync_example",
        "torus_window_count",
        "torus_window_width",
        "torus_coverage_gap",
        "torus_coverage_start",
        "torus_coverage_end",
        "sync_applicability",
        "example_in_b_coverage",
        "example_in_torus_coverage",
        "b_on_grid",
        "b_between_samples",
    }


@pytest.mark.orchestration
def test_acceptance_reports_the_worst_off_grid_difference(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str, monkeypatch
) -> None:
    """离网格判定在覆盖范围内多个时刻取样，含两端，并报告最坏值。"""
    import scripts.research.six_parameter as six_parameter

    times = six_parameter._off_grid_times(symplectic_b)
    step = symplectic_b.sample_et[1] - symplectic_b.sample_et[0]
    assert times.size >= 9
    assert times[0] >= symplectic_b.sample_et[0] / TU
    assert times[0] < symplectic_b.sample_et[0] / TU + step / TU
    assert times[-1] > symplectic_b.sample_et[-2] / TU

    def perturbed(long_term_b: LongTermB, t: float, kernel_path=None) -> np.ndarray:
        value = six_parameter.evaluate_b(long_term_b, t, kernel_path=kernel_path).b[0]
        return value * (1.0 + (1e-6 if t == times[-1] else 0.0))

    monkeypatch.setattr(six_parameter, "_propagated_b", perturbed)
    examples = tuple(
        run_example(
            symplectic_b,
            _torus(),
            scales,
            _T_EXAMPLE,
            _example_z(scales),
            mode,
            kernel_path=kernel_path,
        )
        for mode in ("sync", "matched")
    )

    checks = evaluate_acceptance(symplectic_b, _torus(), examples, kernel_path=kernel_path)
    check = next(item for item in checks if item.name == "b_between_samples")

    assert not check.passed
    assert check.value == pytest.approx(1e-6, abs=1e-10)


@pytest.mark.orchestration
def test_acceptance_fails_when_a_round_trip_error_exceeds_the_tolerance(
    symplectic_b: LongTermB,
    scales: PhysicalScales,
    kernel_path: str,
    consistent_b: LongTermB,
) -> None:
    """往返误差超限时对应判定失败。"""
    good = run_example(
        symplectic_b,
        _torus(),
        scales,
        _T_EXAMPLE,
        _example_z(scales),
        "sync",
        kernel_path=kernel_path,
    )
    matched = run_example(
        symplectic_b,
        _torus(),
        scales,
        _T_EXAMPLE,
        _example_z(scales),
        "matched",
        kernel_path=kernel_path,
    )
    broken = good.__class__(**{**good.__dict__, "params_relative_error": 1e-6})

    checks = evaluate_acceptance(consistent_b, _torus(), (broken, matched), kernel_path=kernel_path)

    failed = {check.name for check in checks if not check.passed}
    assert failed == {"params_round_trip"}


@pytest.mark.orchestration
def test_acceptance_fails_when_the_node_basis_disagrees_with_the_samples(
    symplectic_b: LongTermB,
    consistent_b: LongTermB,
    scales: PhysicalScales,
    kernel_path: str,
) -> None:
    """节点 B 与采样 B 不一致时采样点之间的判定失败。

    这条用例把采样点之间那条判定的独立性固定下来：两条传递路径若退回同源，
    扰动节点 B 不会再让判定失败。
    """
    examples = tuple(
        run_example(
            symplectic_b,
            _torus(),
            scales,
            _T_EXAMPLE,
            _example_z(scales),
            mode,
            kernel_path=kernel_path,
        )
        for mode in ("sync", "matched")
    )
    inconsistent = consistent_b.__class__(
        **{**consistent_b.__dict__, "node_b": consistent_b.node_b * 1.01}
    )

    checks = evaluate_acceptance(inconsistent, _torus(), examples, kernel_path=kernel_path)

    failed = {check.name for check in checks if not check.passed}
    assert failed == {"b_between_samples"}


@pytest.mark.orchestration
def test_acceptance_fails_when_the_torus_windows_leave_a_gap(
    symplectic_b: LongTermB,
    scales: PhysicalScales,
    kernel_path: str,
    consistent_b: LongTermB,
) -> None:
    """窗口之间留有空隙时覆盖判定失败，即使起止范围仍然够宽。"""
    examples = tuple(
        run_example(
            symplectic_b,
            _torus(),
            scales,
            _T_EXAMPLE,
            _example_z(scales),
            mode,
            kernel_path=kernel_path,
        )
        for mode in ("sync", "matched")
    )
    base = _torus()
    gapped = base.__class__(
        **{
            **base.__dict__,
            "windows": (
                base.windows[0],
                base.windows[1].__class__(
                    **{**base.windows[1].__dict__, "year_start": 80.0, "year_end": 200.0}
                ),
            ),
        }
    )

    checks = evaluate_acceptance(consistent_b, gapped, examples, kernel_path=kernel_path)

    failed = {check.name for check in checks if not check.passed}
    assert failed == {"torus_coverage_gap"}


@pytest.mark.orchestration
def test_acceptance_fails_when_a_torus_window_is_narrower_than_two_half_widths(
    symplectic_b: LongTermB,
    scales: PhysicalScales,
    kernel_path: str,
    consistent_b: LongTermB,
) -> None:
    """窗口宽度不足两倍半宽时判定失败，即使起止范围与相接都满足。"""
    examples = tuple(
        run_example(
            symplectic_b,
            _torus(),
            scales,
            _T_EXAMPLE,
            _example_z(scales),
            mode,
            kernel_path=kernel_path,
        )
        for mode in ("sync", "matched")
    )
    base = _torus()
    narrow = base.__class__(
        **{
            **base.__dict__,
            "windows": (
                base.windows[0],
                base.windows[1].__class__(**{**base.windows[1].__dict__, "year_start": 40.0}),
            ),
        }
    )

    checks = evaluate_acceptance(consistent_b, narrow, examples, kernel_path=kernel_path)

    failed = {check.name for check in checks if not check.passed}
    assert failed == {"torus_window_width"}


@pytest.mark.orchestration
def test_acceptance_fails_without_a_sync_example(
    symplectic_b: LongTermB,
    scales: PhysicalScales,
    kernel_path: str,
    consistent_b: LongTermB,
) -> None:
    """没有同步模式的示例时适用范围无从判定，对应判定失败。"""
    matched = run_example(
        symplectic_b,
        _torus(),
        scales,
        _T_EXAMPLE,
        _example_z(scales),
        "matched",
        kernel_path=kernel_path,
    )

    checks = evaluate_acceptance(consistent_b, _torus(), (matched,), kernel_path=kernel_path)

    failed = {check.name for check in checks if not check.passed}
    assert failed == {"sync_example"}


@pytest.mark.orchestration
def test_acceptance_fails_without_a_matched_example(
    symplectic_b: LongTermB,
    scales: PhysicalScales,
    kernel_path: str,
    consistent_b: LongTermB,
) -> None:
    """没有匹配模式的示例时 q1 残差无从判定，对应判定失败。"""
    sync = run_example(
        symplectic_b,
        _torus(),
        scales,
        _T_EXAMPLE,
        _example_z(scales),
        "sync",
        kernel_path=kernel_path,
    )

    checks = evaluate_acceptance(consistent_b, _torus(), (sync,), kernel_path=kernel_path)

    failed = {check.name for check in checks if not check.passed}
    assert failed == {"matched_example"}


@pytest.mark.aux
def test_products_round_trip_with_manifest(
    tmp_path: Path, symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """产物写成 npz 加 manifest，读回后与原结果一致，manifest 记窗口、标定、对照与校验和。"""
    examples = tuple(
        run_example(
            symplectic_b,
            _torus(),
            scales,
            _T_EXAMPLE,
            _example_z(scales),
            mode,
            kernel_path=kernel_path,
        )
        for mode in ("sync", "matched")
    )
    checks = evaluate_acceptance(symplectic_b, _torus(), examples, kernel_path=kernel_path)

    manifest_path = write_products(
        scales, examples, checks, tmp_path, long_term_b=symplectic_b, torus=_torus()
    )
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    loaded_scales, loaded_examples = load_products(manifest_path)

    assert manifest["schema"] == "e2m2e.six_parameter/1"
    assert (
        manifest["files"][0]["sha256"]
        == hashlib.sha256((tmp_path / "six_parameter.npz").read_bytes()).hexdigest()
    )
    assert manifest["expected"]["c_theta"] == 18.565
    assert manifest["comparison"]["window_years"]
    assert manifest["comparison"]["gauge_scale"] == pytest.approx(
        np.sqrt(scales.kappa / S46M_EXPECT.kappa)
    )
    assert set(manifest["comparison"]["invariants"]) == {
        "c_theta_s_r",
        "c_theta_kappa_over_s_r",
        "kappa_over_s_r_squared",
        "rms_b1_rms_b2",
    }
    assert loaded_scales == scales
    assert [example.mode for example in loaded_examples] == [example.mode for example in examples]
    for loaded, original in zip(loaded_examples, examples, strict=True):
        assert loaded.t == original.t
        assert loaded.params_relative_error == original.params_relative_error
        assert loaded.state_position_error_km == original.state_position_error_km
        assert np.array_equal(loaded.state, original.state)
        assert np.array_equal(loaded.recovered.z, original.recovered.z)
        assert np.array_equal(loaded.target.z, original.target.z)


@pytest.mark.aux
def test_report_lists_the_scales_and_the_documented_comparison(
    symplectic_b: LongTermB, scales: PhysicalScales, kernel_path: str
) -> None:
    """报告给出五个标定值、文档值与逐条判定。"""
    examples = tuple(
        run_example(
            symplectic_b,
            _torus(),
            scales,
            _T_EXAMPLE,
            _example_z(scales),
            mode,
            kernel_path=kernel_path,
        )
        for mode in ("sync", "matched")
    )
    checks = evaluate_acceptance(symplectic_b, _torus(), examples, kernel_path=kernel_path)

    report = format_report(scales, examples, checks)

    assert "c_theta" in report
    assert "18.565" in report
    assert "146803" in report or "146,803" in report
    assert "rms" in report
    assert "规范尺度" in report
    assert "规范不变量" in report
    for check in checks:
        assert check.description in report


@pytest.mark.interface
def test_cli_requires_run_and_valid_arguments() -> None:
    """没有 --run 或缺输入路径时命令行报错退出。"""
    with pytest.raises(SystemExit):
        main([])
    with pytest.raises(SystemExit):
        main(["--run"])
