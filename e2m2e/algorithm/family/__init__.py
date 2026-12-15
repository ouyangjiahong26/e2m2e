"""轨道族生成：种子/初猜/族行走与多成员生成。

回答一条轨道/一族轨道怎么收敛出来（ADR 0011 迁移，源：
``dfh/cr3bp_orbits.py`` 六类初猜 + ``algorithms/halo_family.py`` +
``algorithms/halo_initial_guess.py`` + ``algorithms/lissajous_initial_guess.py`` +
``algorithms/triangular_initial_guess.py`` + ``algorithms/strategies/``）。

``orbits/`` 子包（六类初猜）依赖 ``algorithm/solver``。solver 已不再依赖
本包（#748 消除分层倒置）。初猜函数经 PEP 562 ``__getattr__`` 惰性导出，
保持包初始化轻量。

``design_*_family`` 是面向 Facade 的多成员生成入口，返回带状态三元组的
``FamilyGenerationResult``。成功结果中的 ``family`` 是 ``OrbitFamily``。
"""

from __future__ import annotations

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
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
