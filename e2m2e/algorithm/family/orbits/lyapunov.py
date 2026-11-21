"""Lyapunov 族：共线点邻域的平面周期轨道。

以 ``max|y|``（km）为振幅定义。小振幅区用固定 ``x_0`` 和独立线性
模态种子匹配。L1/L2 越过种子振幅后改用固定半周期自然延拓，避免同一
``x_0`` 上的 Lyapunov/DRO 多解跳支。L3 没有近月 DRO 支竞争，但固定
半周期修正会收敛到平动点平凡解，因此全程沿用固定 ``x_0`` 延拓。
``design_lyapunov`` 是单轨入口，``design_lyapunov_family`` 是面向
Facade 的窗口收集入口（Rust 单次延拓）。
"""

from __future__ import annotations

import numpy as np

from ....data.types.orbit import Orbit
from ....integrators import collinear_center_modes_py
from ...dynamics import CR3BPDynamics
from ...results import FamilyGenerationResult
from ..axial_initial_guess import (
    _correct_lyapunov_fixed_t,
    _correct_lyapunov_fixed_x0,
)
from .walk import (
    CR3BPOrbitError,
    _generate_rust_family,
    _validate_amplitude_range,
    _walk_family,
    _y_amplitude_max,
    earth_moon_system,
)

_LYAPUNOV_SEED_DX = 0.01

#: L3 固定 x_0 延拓与 L1/L2 固定半周期段共用的 Jacobi 跳支阈值。
_LYAPUNOV_JACOBI_JUMP = 0.02


def design_lyapunov(
    collinear_point: int,
    amplitude_km: float,
    *,
    dynamics: CR3BPDynamics | None = None,
    tol_km: float = 20.0,
) -> Orbit:
    """生成指定共线点和面内振幅的平面 Lyapunov 周期轨道。

    振幅定义为一个周期内 ``max|y|``（km）。支持 L1/L2/L3。小振幅区用固定
    ``x_0`` 和独立线性模态种子匹配。L1/L2 越过种子振幅后改用固定半周期自然
    延拓，避免同一 ``x_0`` 上的 Lyapunov/DRO 多解跳支。L3 没有近月 DRO 支
    竞争，但固定半周期修正会收敛到平动点平凡解，因此全程沿用固定 ``x_0``
    延拓。
    """
    if dynamics is None:
        dynamics = CR3BPDynamics(earth_moon_system())
    system = dynamics.system
    du = system.characteristic_length
    assert du is not None
    target_du = amplitude_km / du

    x_l, omega_xy, _, y_ratio = collinear_center_modes_py(float(system.mu), collinear_point)
    t_lin = 2.0 * np.pi / omega_xy
    vy_factor = -omega_xy * y_ratio
    seed_x0 = x_l - _LYAPUNOV_SEED_DX
    seed = _correct_lyapunov_fixed_x0(
        dynamics,
        seed_x0,
        None,
        x_L=x_l,
        x_factor=1.0,
        vy_factor=vy_factor,
        T_lin=t_lin,
    )
    if seed is None:
        raise CR3BPOrbitError(f"L{collinear_point} Lyapunov 种子修正失败 (x0={seed_x0:.4f})")
    amp_seed = _y_amplitude_max(dynamics, seed)

    # L3 的固定半周期修正会收敛到平动点平凡解，且没有近月 DRO 支竞争，
    # 因此全程用固定 x_0 延拓。L1/L2 保持小振幅固定 x_0、越界后固定半周期。
    use_fixed_x0 = collinear_point == 3 or target_du <= amp_seed
    if use_fixed_x0:

        def correct_at_x0(x0: float, guess: Orbit | None) -> Orbit:
            orbit = _correct_lyapunov_fixed_x0(
                dynamics,
                x0,
                guess if collinear_point == 3 else None,
                x_L=x_l,
                x_factor=1.0,
                vy_factor=vy_factor,
                T_lin=t_lin,
            )
            if orbit is None:
                raise CR3BPOrbitError(f"Lyapunov(L{collinear_point}, x0={x0:.6f}) 修正未收敛")
            if collinear_point == 3 and abs(float(orbit.states[0, 4])) < 1e-9:
                raise CR3BPOrbitError(
                    f"Lyapunov(L{collinear_point}, x0={x0:.6f}) 收敛到平动点平凡解"
                )
            if collinear_point == 3 and guess is not None:
                jacobi_jump = abs(
                    float(system.get_jacobi_constant(orbit.states[0]))
                    - float(system.get_jacobi_constant(guess.states[0]))
                )
                if jacobi_jump > _LYAPUNOV_JACOBI_JUMP:
                    raise CR3BPOrbitError(f"Lyapunov(L{collinear_point}, x0={x0:.6f}) 修正跳支")
            return orbit

        # L3 的族参数步长必须小步跟随，否则修正器会落到同 x_0 的另一条解或
        # 平凡解。L1/L2 的小振幅段用 0.002/0.004 步长。
        dp_init = 0.0005 if collinear_point == 3 else 0.002
        max_step = 0.001 if collinear_point == 3 else 0.004
        max_iter = 200 if collinear_point == 3 else 60
        return _walk_family(
            correct_at=correct_at_x0,
            measure=lambda orbit: _y_amplitude_max(dynamics, orbit),
            target=target_du,
            p_seed=seed_x0,
            dp_init=dp_init,
            max_step=max_step,
            tol=tol_km / du,
            seed_orbit=seed,
            max_iter=max_iter,
        )

    assert seed.period is not None

    def correct_at_period(period: float, guess: Orbit | None) -> Orbit:
        assert guess is not None
        orbit = _correct_lyapunov_fixed_t(dynamics, period / 2.0, guess)
        if orbit is None:
            raise CR3BPOrbitError(f"Lyapunov(L{collinear_point}, T={period:.6f}) 修正未收敛")
        if abs(float(orbit.states[0, 4])) < 1e-9:
            raise CR3BPOrbitError(
                f"Lyapunov(L{collinear_point}, T={period:.6f}) 收敛到平动点平凡解"
            )
        jacobi_jump = abs(
            float(system.get_jacobi_constant(orbit.states[0]))
            - float(system.get_jacobi_constant(guess.states[0]))
        )
        if jacobi_jump > _LYAPUNOV_JACOBI_JUMP:
            raise CR3BPOrbitError(f"Lyapunov(L{collinear_point}, T={period:.6f}) 修正跳支")
        return orbit

    return _walk_family(
        correct_at=correct_at_period,
        measure=lambda orbit: _y_amplitude_max(dynamics, orbit),
        target=target_du,
        p_seed=float(seed.period),
        dp_init=0.005,
        max_step=0.005,
        tol=tol_km / du,
        seed_orbit=seed,
        max_iter=200,
    )


def design_lyapunov_family(
    libration_point: int,
    min_amplitude_km: float,
    max_amplitude_km: float,
    *,
    n_orbits: int = 50,
    continuation_direction: str = "increase-amplitude",
    dynamics: CR3BPDynamics | None = None,
) -> FamilyGenerationResult:
    """生成 Lyapunov 族中振幅落入请求窗口的成员。

    振幅定义同 ``design_lyapunov``（一个周期内 ``max|y|``，km）。族在
    Rust 统一族生成模块内单次延拓：小振幅段固定 ``x0``，L1/L2 越过种子
    振幅后改用固定半周期，L3 继续用固定 ``x0`` 小步延拓。成员按振幅升序，
    至多 ``n_orbits`` 条。L1、L2 与 L3 都可用，纯 CR3BP，不做星历修正。

    Args:
        libration_point: 平动点编号（1=L1, 2=L2, 3=L3）。
        min_amplitude_km: 族振幅下限（km）。
        max_amplitude_km: 族振幅上限（km）。
        n_orbits: 族成员数量上限。
        continuation_direction: 从窗口哪一端开始收集，
            ``increase-amplitude`` 或 ``decrease-amplitude``；成员集合
            与方向无关。
        dynamics: CR3BP 动力学；缺省构造标准地月系统。

    Returns:
        :class:`FamilyGenerationResult`；``family`` 是 Lyapunov 成员组成的
        ``OrbitFamily``（``family_type="lyapunov"``），软失败时保留部分成员。
    """
    if libration_point not in (1, 2, 3):
        raise ValueError(f"libration_point 必须为 1、2 或 3，当前为 {libration_point}")
    if n_orbits < 1:
        raise ValueError(f"n_orbits 必须大于 0，当前为 {n_orbits}")
    _validate_amplitude_range(min_amplitude_km, max_amplitude_km)
    if continuation_direction not in ("increase-amplitude", "decrease-amplitude"):
        raise ValueError(
            "Lyapunov continuation_direction 必须为 increase-amplitude 或 "
            f"decrease-amplitude，当前为 {continuation_direction!r}"
        )
    return _generate_rust_family(
        "lyapunov",
        libration_point,
        n_orbits,
        dynamics,
        min_amplitude_km=min_amplitude_km,
        max_amplitude_km=max_amplitude_km,
        continuation_direction=continuation_direction,
    )
