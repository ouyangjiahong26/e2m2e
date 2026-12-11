"""坐标转换算法：IAU2006 与 J2000、synodic 与 J2000、EPPR 与 J2000、GCRS 与 EBCRS
之间的相互换算。

转换算法归这个包（ADR 0011 迁移，源：``core/coordinate/``），
``data/frames/`` 只留数据（EOP/闰秒/历表句柄，ADR 0015）。强化现有
Axes/Origin/CoordinateSystem 抽象（不新增 Frame 抽象）：所有坐标系表达
为 Axes + Origin + CoordinateSystem，时空间联合转换作为 CoordinateSystem
扩展方法。转换算法最终留在 Python，移入 Rust 层是后续的性能优化。
"""

from __future__ import annotations

from typing import Any

import numpy as np

from ...data.constants import SECONDS_PER_DAY
from ...data.templates import EARTH_MOON_MU
from ...status import ConvergenceState, FailureCause
from .axes import Axes
from .coordinate_system import CoordinateSystem
from .dynamic_axes import DynamicAxes
from .eppr_axes import EPPRAxes
from .eppr_frame import EPPRFrameModel, EPPRFrameState, EPPRThirdBody
from .eppr_j2000 import EPPRJ2000System
from .gcrs_ebcrs import GCRSEBCRSSystem
from .gmat_itrf import GmatItrfReduction
from .gmat_time import TimeSystemConverter
from .iau_2006 import iau2000eq_matrix, precession_angles
from .origin import Origin
from .rho_bridge import eci_to_rho, rho_to_eci
from .standard_axes import (
    GMATITRFAxes,
    IAU2000EqAxes,
    ICRSAxes,
    ITRFApproxAxes,
    ITRFAxes,
    ITRFSpiceAxes,
    standard_icrf,
    standard_itrf,
)
from .standard_dynamic_axes import (
    LVLHAxes,
    VNBAxes,
    lvlh_basis,
    reference_body_position,
)
from .standard_origins import CelestialBodyOrigin, InertialOrigin
from .synodic_axes import SynodicAxes
from .synodic_j2000 import SynodicJ2000System
from .xys import ErfaXysProvider, XysProvider

__all__ = [
    "Axes",
    "Origin",
    "CoordinateSystem",
    "DynamicAxes",
    "ICRSAxes",
    "IAU2000EqAxes",
    "ITRFSpiceAxes",
    "ITRFAxes",
    "GMATITRFAxes",
    "ITRFApproxAxes",
    "standard_icrf",
    "standard_itrf",
    "LVLHAxes",
    "VNBAxes",
    "lvlh_basis",
    "reference_body_position",
    "CelestialBodyOrigin",
    "InertialOrigin",
    "SynodicAxes",
    "SynodicJ2000System",
    "EPPRAxes",
    "EPPRFrameModel",
    "EPPRFrameState",
    "EPPRThirdBody",
    "EPPRJ2000System",
    "GCRSEBCRSSystem",
    "GmatItrfReduction",
    "TimeSystemConverter",
    "ErfaXysProvider",
    "XysProvider",
    "iau2000eq_matrix",
    "precession_angles",
    "rho_to_eci",
    "eci_to_rho",
    "spacetime_convert",
]

#: 由 SPICE ET 秒换算为 JD_TDB 的基准
_JD_TDB_AT_ET0 = 2451545.0


def spacetime_convert(
    transform_type: str,
    state: Any,
    epoch: float,
    **kwargs: Any,
) -> dict[str, Any]:
    """时空坐标转换统一入口。

    按 transform_type 分发到 SynodicJ2000System / EPPRJ2000System 或
    GCRSEBCRSSystem。不缓存转换器实例（每次调用新建）。

    Args:
        transform_type: ``synodic_to_j2000`` / ``j2000_to_synodic`` /
            ``j2000_to_eppr`` / ``eppr_to_j2000`` / ``gcrs_to_ebcrs`` /
            ``ebcrs_to_gcrs``。
        state: 单条状态向量。
        epoch: 时间值（JD_TDB，synodic/EPPR 转换时为无量纲时间 t_nd）。
        kwargs: 额外参数（``et0_jd`` 是参考历元 JD_TDB，``ephemeris_path``
            在 GCRS 与 EBCRS 相互换算时必需）。

    Returns:
        ``{"state": ndarray, "time": float, "transform_type": str, "details": dict}``
    """
    state_arr = np.asarray(state, dtype=float)
    if state_arr.ndim != 1:
        raise ValueError(f"state 应为一维数组，实际形状 {state_arr.shape}")

    et0_jd = float(kwargs.get("et0_jd", _JD_TDB_AT_ET0))
    et0 = (et0_jd - _JD_TDB_AT_ET0) * SECONDS_PER_DAY

    if transform_type in (
        "synodic_to_j2000",
        "j2000_to_synodic",
        "j2000_to_eppr",
        "eppr_to_j2000",
    ):
        from ...data.kernels.manager import SPICEManager
        from ..design.design_orbit import load_design_kernels
        from ..dynamics.cr3bp_system import CR3BPSystem

        conv: Any
        spice = SPICEManager()
        load_design_kernels(spice, kwargs.get("kernel_dir"))

        cr3bp_system = CR3BPSystem(
            mu=EARTH_MOON_MU, primary="Earth", secondary="Moon"
        )._with_default_scales()
        if transform_type in ("synodic_to_j2000", "j2000_to_synodic"):
            conv = SynodicJ2000System(cr3bp_system=cr3bp_system, spice=spice)
        else:
            conv = EPPRJ2000System(cr3bp_system=cr3bp_system, spice=spice)
    elif transform_type in ("gcrs_to_ebcrs", "ebcrs_to_gcrs"):
        ephemeris_path = kwargs.get("ephemeris_path")
        if not ephemeris_path:
            raise ValueError(
                "GCRS 与 EBCRS 之间的相互换算需要 ephemeris_path（含时间星历的历表路径）"
            )
        conv = GCRSEBCRSSystem(ephemeris_path)
    else:
        raise ValueError(f"未知 transform_type: {transform_type!r}")

    if transform_type == "synodic_to_j2000":
        t_syn = float(epoch)
        result = conv.synodic_to_j2000(state_arr, t_syn, et0)
        out_time = et0_jd + t_syn * conv._get_time_unit() / SECONDS_PER_DAY
    elif transform_type == "j2000_to_synodic":
        t_syn = float(epoch)
        result = conv.j2000_to_synodic(state_arr, t_syn, et0)
        out_time = et0_jd + t_syn * conv._get_time_unit() / SECONDS_PER_DAY
    elif transform_type == "j2000_to_eppr":
        t_nd = float(epoch)
        result = conv.j2000_to_eppr(state_arr, t_nd, et0)
        out_time = et0_jd + t_nd * conv._get_time_unit() / SECONDS_PER_DAY
    elif transform_type == "eppr_to_j2000":
        t_nd = float(epoch)
        result = conv.eppr_to_j2000(state_arr, t_nd, et0)
        out_time = et0_jd + t_nd * conv._get_time_unit() / SECONDS_PER_DAY
    elif transform_type == "gcrs_to_ebcrs":
        if state_arr.shape[0] != 3:
            raise ValueError(
                f"由 GCRS 换算为 EBCRS 时输入应为 3 维位置，实际 {state_arr.shape[0]} 维"
            )
        out_time, result = conv.gcrs_to_ebcrs(float(epoch), state_arr[:3])
    elif transform_type == "ebcrs_to_gcrs":
        if state_arr.shape[0] != 3:
            raise ValueError(
                f"由 EBCRS 换算为 GCRS 时输入应为 3 维位置，实际 {state_arr.shape[0]} 维"
            )
        out_time, result = conv.ebcrs_to_gcrs(float(epoch), state_arr[:3])
    else:
        raise ValueError(f"未知 transform_type: {transform_type!r}")

    return {
        "state": np.asarray(result, dtype=float),
        "time": float(out_time),
        "transform_type": transform_type,
        "details": {"epoch_in": float(epoch), "et0_jd": et0_jd},
        "status": ConvergenceState.CONVERGED,
        "cause": FailureCause.NONE,
        "message": "任务完成",
    }
