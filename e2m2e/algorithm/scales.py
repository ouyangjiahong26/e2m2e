"""算法层通用地月空间尺度函数。

本模块放置主仓库多处共享的解析尺度，当前只有月球 Laplace–Tisserand
球形影响球代理半径，供 patched-conic 交接点可行域判定等调用方使用。
"""

from __future__ import annotations

from ..data.constants import PRIMER_DEFAULTS, PrimerConstants

__all__ = ["soi_laplace_moon"]


def soi_laplace_moon(constants: PrimerConstants = PRIMER_DEFAULTS) -> float:
    """月球 Laplace–Tisserand 球形 SOI 代理 rho_SOI（论文式 116），km。

    复算值 66010 km = 37.99 R_moon。角依赖活动面（式 115）在方照 psi=pi/2 处
    取该最大值。
    """
    c = constants
    return c.moon_a_km * (c.moon_gm / c.earth_gm) ** 0.4
