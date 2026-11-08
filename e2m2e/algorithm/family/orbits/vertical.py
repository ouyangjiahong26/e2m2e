"""Vertical 族：垂直 Lyapunov 三维周期轨道。

以面外速度 ``vz0`` 为族参数，从平动点邻域的线性法向模态出发延拓
（x 轴对称，初始状态在 x 轴上：``(x0, 0, 0, 0, y_dot0, vz0)``）。
族成员在每周期两次穿过 z=0 面时近乎竖直（面内速度只有二阶量级），
振幅 = 一个周期内 ``|z|`` 的最大值（km）。
"""

from __future__ import annotations

import numpy as np

from ....data.templates.seed import _VERTICAL_SEED_VZ0
from ....data.types.orbit import Orbit, OrbitFamily
from ....status import ConvergenceState, FailureCause
from ...dynamics import CR3BP_Dynamics
from ...results import FamilyGenerationResult
from ...solver.differential_correction import DifferentialCorrection
from ..strategies import vertical_fixed_vz0
from ..vertical_initial_guess import compute_vertical_initial_guess
from .walk import (
    Cr3bpOrbitError,
    _correct_or_raise,
    _walk_family,
    _z_amplitude_max,
    earth_moon_system,
)


def _correct_vertical(
    dynamics: CR3BP_Dynamics,
    vz0: float,
    libration_point: int,
    guess: Orbit | None,
) -> Orbit:
    """在面外速度 ``vz0``（带符号，无量纲）处修正 Vertical 轨道。

    Vertical 轨道初始状态为 (x0, 0, 0, 0, y_dot0, vz0)，x 轴对称，
    半周期处回到 x 轴（y=0, z=0, x_dot=0）。
    """
    if guess is None:
        state0, period = compute_vertical_initial_guess(
            dynamics,
            collinear_point=libration_point,
            vz0=vz0,
        )
        state = state0
    else:
        state = guess.states[0].copy()
        state[2] = 0.0  # z0 = 0（x 轴上）
        state[5] = vz0
        assert guess.period is not None
        period = guess.period
    corrector = DifferentialCorrection(dynamics)
    corrector.configure(vertical_fixed_vz0(vz0=vz0, libration_point=libration_point))
    seed = Orbit(states=state.reshape(1, -1), times=np.array([0.0]), system=dynamics.system)
    seed.period = period
    label = f"Vertical(L{libration_point}, vz0={vz0:.6f})"
    orbit = _correct_or_raise(corrector, seed, label)
    assert orbit.period is not None
    if guess is not None and orbit.period > 1.2 * period:
        raise Cr3bpOrbitError(
            f"{label} 修正跳到长周期伪解（T={orbit.period:.3f}，初猜 {period:.3f}）"
        )
    orbit.family_type = "vertical"
    return orbit


def design_vertical(
    collinear_point: int,
    amplitude_km: float,
    *,
    dynamics: CR3BP_Dynamics | None = None,
) -> Orbit:
    """生成指定面外振幅的 Vertical 周期轨道（垂直 Lyapunov 族）。

    ``amplitude_km`` 带符号：正为上族、负为下族。振幅 = 一个周期内
    ``|z|`` 的最大值（km）。以面外速度 ``vz0`` 为族参数，从线性法向
    模态的小振幅种子出发逼近目标。
    """
    if collinear_point not in (1, 2):
        raise ValueError(f"collinear_point 必须为 1 或 2，当前为 {collinear_point}")
    if amplitude_km == 0.0:
        raise ValueError("amplitude_km 不能为 0")
    if dynamics is None:
        dynamics = CR3BP_Dynamics(earth_moon_system())
    du = dynamics.system.characteristic_length
    assert du is not None
    z_target = abs(amplitude_km) / du
    sign = 1.0 if amplitude_km >= 0 else -1.0
    p_seed = float(np.copysign(_VERTICAL_SEED_VZ0, sign))
    seed_orbit = _correct_vertical(dynamics, p_seed, collinear_point, None)
    seed_amplitude_km = _z_amplitude_max(dynamics, seed_orbit) * du
    if abs(amplitude_km) < seed_amplitude_km:
        raise Cr3bpOrbitError(
            f"Vertical(L{collinear_point}) 起链振幅 {seed_amplitude_km:.0f} km 高于目标 "
            f"{abs(amplitude_km):.0f} km：本族从线性法向模态向上延拓，不向线性极限回走"
        )

    return _walk_family(
        correct_at=lambda vz0, guess: _correct_vertical(dynamics, vz0, collinear_point, guess),
        measure=lambda orbit: _z_amplitude_max(dynamics, orbit),
        target=z_target,
        p_seed=p_seed,
        dp_init=float(np.copysign(0.01, sign)),
        max_step=0.02,
        tol=1e-6,
        seed_orbit=seed_orbit,
    )


def design_vertical_family(
    libration_point: int,
    max_amplitude_km: float,
    *,
    n_orbits: int = 50,
    continuation_direction: str = "increase-amplitude",
    dynamics: CR3BP_Dynamics | None = None,
) -> FamilyGenerationResult:
    """生成 Vertical 族（垂直 Lyapunov 族）成员。

    以面外速度 ``vz0`` 为族参数，从线性法向模态的小振幅种子出发定步
    延拓（失败时步长减半），收集 ``|z|`` 振幅不超过
    ``|max_amplitude_km|`` 的成员，至多 ``n_orbits`` 条。
    ``max_amplitude_km`` 带符号：正为上族、负为下族。

    Args:
        libration_point: 平动点编号（1=L1, 2=L2）。
        max_amplitude_km: 族振幅上限（km），带符号区分上/下族。
        n_orbits: 族成员数量上限。
        continuation_direction: 延拓方向，本族固定为
            ``"increase-amplitude"``（面外振幅随 ``|vz0|`` 单调增）。
        dynamics: CR3BP 动力学；缺省构造标准地月系统。

    Returns:
        :class:`FamilyGenerationResult`；``family`` 是 Vertical 成员组成
        的 ``OrbitFamily``（``family_type="vertical"``）。
    """
    if libration_point not in (1, 2):
        raise ValueError(f"libration_point 必须为 1 或 2，当前为 {libration_point}")
    if n_orbits < 1:
        raise ValueError(f"n_orbits 必须大于 0，当前为 {n_orbits}")
    if max_amplitude_km == 0.0 or not np.isfinite(max_amplitude_km):
        raise ValueError("max_amplitude_km 必须为有限非零数")
    if continuation_direction != "increase-amplitude":
        raise ValueError("Vertical continuation_direction 仅支持 'increase-amplitude'")
    if dynamics is None:
        dynamics = CR3BP_Dynamics(earth_moon_system())
    du = dynamics.system.characteristic_length
    assert du is not None
    sign = 1.0 if max_amplitude_km > 0 else -1.0

    def _result(
        status: ConvergenceState,
        cause: FailureCause,
        message: str,
        members: list[Orbit],
    ) -> FamilyGenerationResult:
        family = OrbitFamily(orbits=members, family_type="vertical", system=dynamics.system)
        family.metadata.update(
            {
                "periodicity": "periodic",
                "max_amplitude_km": max_amplitude_km,
                "continuation_direction": "increase-amplitude",
                "backend": "python",
            }
        )
        return FamilyGenerationResult(
            status=status,
            cause=cause,
            message=message,
            family=family,
            requested_members=n_orbits,
            generated_members=len(members),
        )

    def _sample_member(raw: Orbit, amplitude_km: float) -> Orbit:
        """修正器已给出整周期轨迹，复制为族成员并补族参数。"""
        assert raw.period is not None
        member = Orbit(
            states=np.array(raw.states, copy=True),
            times=np.array(raw.times, copy=True),
            system=dynamics.system,
        )
        member.period = raw.period
        member.family_type = "vertical"
        member.is_periodic = True
        member.closure_error = raw.closure_error
        member.parameters = {
            "libration_point": libration_point,
            "amplitude_z_km": amplitude_km,
        }
        return member

    members: list[Orbit] = []
    vz0 = sign * _VERTICAL_SEED_VZ0
    step = sign * 0.01
    try:
        raw = _correct_vertical(dynamics, vz0, libration_point, None)
    except Cr3bpOrbitError as exc:
        return _result(
            ConvergenceState.INFEASIBLE,
            FailureCause.CONSTRAINT_VIOLATION,
            f"Vertical(L{libration_point}) 起链种子修正失败：{exc}",
            members,
        )
    amplitude = _z_amplitude_max(dynamics, raw) * du
    if amplitude > abs(max_amplitude_km):
        return _result(
            ConvergenceState.INFEASIBLE,
            FailureCause.CONSTRAINT_VIOLATION,
            f"Vertical(L{libration_point}) 起链振幅 {amplitude:.0f} km "
            f"已超过上限 {abs(max_amplitude_km):.0f} km",
            members,
        )
    members.append(_sample_member(raw, amplitude))

    while len(members) < n_orbits:
        try:
            raw_next = _correct_vertical(dynamics, vz0 + step, libration_point, raw)
            amplitude = _z_amplitude_max(dynamics, raw_next) * du
        except Cr3bpOrbitError:
            step *= 0.5
            if abs(step) < 1e-4:
                return _result(
                    ConvergenceState.STAGNATED,
                    FailureCause.STAGNATION_DETECTED,
                    "Vertical 固定 vz0 行走步长已降至下限",
                    members,
                )
            continue
        if amplitude > abs(max_amplitude_km):
            break
        vz0 += step
        raw = raw_next
        members.append(_sample_member(raw, amplitude))
        step = sign * min(abs(step) * 1.5, 0.02)

    return _result(
        ConvergenceState.CONVERGED,
        FailureCause.NONE,
        f"Vertical(L{libration_point}) 生成 {len(members)} 条成员",
        members,
    )
