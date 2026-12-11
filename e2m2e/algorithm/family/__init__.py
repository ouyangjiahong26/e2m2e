"""轨道族生成：种子/初猜/族行走/注册表。

回答一条轨道/一族轨道怎么收敛出来（ADR 0011 迁移，源：
``dfh/cr3bp_orbits.py`` 六类初猜 + ``algorithms/halo_family.py`` +
``algorithms/halo_initial_guess.py`` + ``algorithms/lissajous_initial_guess.py`` +
``algorithms/triangular_initial_guess.py`` + ``algorithms/strategies/``）。

轨道族注册表 = 函数形态（``registry: dict[str, Callable]``），注册表值 =
设计函数 ``design_xxx(params) -> Orbit``。``algorithm/design`` 的
``design_orbit`` 查注册表按族分发（新族 = 写一个设计函数 + 注册）。

``orbits/`` 子包（六类初猜）依赖 ``algorithm/solver``。solver 已不再依赖
本包（#748 消除分层倒置）。初猜函数经 PEP 562 ``__getattr__`` 惰性导出，
保持包初始化轻量。

``design_*_family`` 是面向 Facade 的多成员生成入口，返回带状态三元组的
``FamilyGenerationResult``。成功结果中的 ``family`` 是 ``OrbitFamily``。
单轨注册表与多成员生成入口保持两套明确约定。
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

from ...data.types import Orbit

# 惰性导出 orbits/ 子包（依赖 solver），包初始化保持轻量。
from .axial_initial_guess import compute_axial_initial_guess
from .halo_family import (
    generate_halo_family,
    generate_halo_seed_orbit,
    halo_pseudo_arclength_continuation,
)
from .halo_initial_guess import (
    compute_halo_coefficients,
    compute_halo_initial_guess,
    halo_third_order_approximation,
)
from .lissajous_initial_guess import compute_lissajous_initial_guess
from .planar_continuation import generate_planar_periodic_family
from .strategies import (
    CorrectionConfig,
    axial_fixed_vz0,
    halo_fixed_x0,
    halo_fixed_z0,
    long_period_orbit_fixed_x0,
    short_period_orbit_fixed_x0,
    symmetric_2d_fixed_t,
    symmetric_2d_fixed_x0,
    symmetric_2d_fixed_y0,
    symmetric_3d_fixed_x0,
    symmetric_xz_fixed_x0,
    symmetric_xz_fixed_z0,
)
from .triangular_initial_guess import compute_triangular_initial_guess
from .vertical_initial_guess import compute_vertical_initial_guess

__all__ = [
    "design_axial",
    "design_axial_family",
    "design_direct_prograde_orbit",
    "design_direct_prograde_orbit_family",
    "design_dro",
    "design_dro_family",
    "design_halo",
    "design_halo_family",
    "design_horseshoe",
    "design_horseshoe_family",
    "design_long_period_orbit",
    "design_long_period_orbit_family",
    "design_low_lunar_family",
    "design_lyapunov",
    "design_lyapunov_family",
    "design_nrho",
    "design_nrho_family",
    "design_figure_eight_family",
    "design_ring_family",
    "design_resonant_orbit",
    "design_resonant_orbit_family",
    "design_lissajous",
    "design_lissajous_family",
    "design_vertical",
    "design_vertical_family",
    "design_short_period_orbit",
    "design_short_period_orbit_family",
    "design_triangular",
    "earth_moon_system",
    "CR3BPOrbitError",
    "compute_axial_initial_guess",
    "compute_vertical_initial_guess",
    "compute_halo_initial_guess",
    "compute_halo_coefficients",
    "halo_third_order_approximation",
    "compute_lissajous_initial_guess",
    "compute_triangular_initial_guess",
    "generate_halo_seed_orbit",
    "generate_halo_family",
    "halo_pseudo_arclength_continuation",
    "generate_planar_periodic_family",
    "CorrectionConfig",
    "symmetric_2d_fixed_x0",
    "symmetric_2d_fixed_t",
    "symmetric_2d_fixed_y0",
    "symmetric_3d_fixed_x0",
    "symmetric_xz_fixed_x0",
    "symmetric_xz_fixed_z0",
    "halo_fixed_z0",
    "halo_fixed_x0",
    "axial_fixed_vz0",
    "long_period_orbit_fixed_x0",
    "short_period_orbit_fixed_x0",
    "registry",
]

#: 惰性导出：orbits/ 子包（六类初猜 + earth_moon_system + CR3BPOrbitError）
#: 依赖 ``algorithm/solver``，经 PEP 562 在首次访问时加载。
_LAZY_EXPORTS = {
    "design_axial": "design_axial",
    "design_axial_family": "design_axial_family",
    "design_direct_prograde_orbit": "design_direct_prograde_orbit",
    "design_direct_prograde_orbit_family": "design_direct_prograde_orbit_family",
    "design_dro": "design_dro",
    "design_dro_family": "design_dro_family",
    "design_halo": "design_halo",
    "design_halo_family": "design_halo_family",
    "design_horseshoe": "design_horseshoe",
    "design_horseshoe_family": "design_horseshoe_family",
    "design_long_period_orbit": "design_long_period_orbit",
    "design_long_period_orbit_family": "design_long_period_orbit_family",
    "design_low_lunar_family": "design_low_lunar_family",
    "design_lyapunov": "design_lyapunov",
    "design_lyapunov_family": "design_lyapunov_family",
    "design_nrho": "design_nrho",
    "design_nrho_family": "design_nrho_family",
    "design_figure_eight_family": "design_figure_eight_family",
    "design_ring_family": "design_ring_family",
    "design_resonant_orbit": "design_resonant_orbit",
    "design_resonant_orbit_family": "design_resonant_orbit_family",
    "design_lissajous": "design_lissajous",
    "design_lissajous_family": "design_lissajous_family",
    "design_vertical": "design_vertical",
    "design_vertical_family": "design_vertical_family",
    "design_short_period_orbit": "design_short_period_orbit",
    "design_short_period_orbit_family": "design_short_period_orbit_family",
    "design_triangular": "design_triangular",
    "earth_moon_system": "earth_moon_system",
    "CR3BPOrbitError": "CR3BPOrbitError",
}


def __getattr__(name: str):  # PEP 562
    if name in _LAZY_EXPORTS:
        from importlib import import_module

        module = import_module(f"{__name__}.orbits")
        value = getattr(module, _LAZY_EXPORTS[name])
        globals()[name] = value
        return value
    if name == "registry":
        value = _build_registry()
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def _design_resonant_orbit(
    resonance_p: int,
    resonance_q: int,
    amplitude: float | None = None,
    direction: str = "prograde",
    **kwargs: Any,
) -> Orbit:
    """注册表适配：把共振比参数交给 ``design_resonant_orbit``。"""
    from .orbits import design_resonant_orbit

    return design_resonant_orbit(
        int(resonance_p), int(resonance_q), amplitude, direction=direction, **kwargs
    )


def _build_registry() -> dict[str, Callable[..., Orbit]]:
    """构建轨道族注册表（函数形态）：orbit_type 对应 design_xxx(params) -> Orbit。"""
    from .orbits import (
        design_axial,
        design_direct_prograde_orbit,
        design_dro,
        design_halo,
        design_horseshoe,
        design_lissajous,
        design_long_period_orbit,
        design_lyapunov,
        design_nrho,
        design_short_period_orbit,
        design_triangular,
        design_vertical,
    )

    return {
        "dro": design_dro,
        "direct_prograde_orbit": design_direct_prograde_orbit,
        "halo": design_halo,
        "lyapunov": design_lyapunov,
        "nrho": design_nrho,
        "resonant_orbit": _design_resonant_orbit,
        "lissajous": design_lissajous,
        "axial": design_axial,
        "vertical": design_vertical,
        "l4": lambda amplitude_in, amplitude_out, phase_in=0.0, phase_out=0.0, **kw: (
            design_triangular(4, amplitude_in, amplitude_out, phase_in, phase_out, **kw)
        ),
        "l5": lambda amplitude_in, amplitude_out, phase_in=0.0, phase_out=0.0, **kw: (
            design_triangular(5, amplitude_in, amplitude_out, phase_in, phase_out, **kw)
        ),
        "l4_short_period_orbit": lambda amplitude, **kw: design_short_period_orbit(
            4, amplitude, **kw
        ),
        "l5_short_period_orbit": lambda amplitude, **kw: design_short_period_orbit(
            5, amplitude, **kw
        ),
        "l4_long_period_orbit": lambda amplitude, **kw: design_long_period_orbit(
            4, amplitude, **kw
        ),
        "l5_long_period_orbit": lambda amplitude, **kw: design_long_period_orbit(
            5, amplitude, **kw
        ),
        "l4_horseshoe": lambda amplitude=100000.0, **kw: design_horseshoe(4, amplitude, **kw),
        "l5_horseshoe": lambda amplitude=100000.0, **kw: design_horseshoe(5, amplitude, **kw),
    }
