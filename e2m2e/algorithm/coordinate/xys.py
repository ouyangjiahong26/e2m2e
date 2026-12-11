"""IAU X, Y, s 参数提供器实现。"""

from __future__ import annotations

import abc
import math

import erfa

from ...data.frames.eop import JD_MJD_OFFSET, CoordinateDataError


class XysProvider(abc.ABC):
    """为 ITRF native reduction 提供 IAU CIP/CIO ``X,Y,s``。

    保留为 ABC，不合并成唯一的实现 ``ErfaXysProvider``：ADR 0003 明确记录了
    日后用 GMAT 表格支撑的 ``GMATXysProvider`` 替换 pyerfa 来源，以满足与 GMAT
    的 XYS 插值精确一致的要求。erfa 可替换性是真实的设计意图，不是为未必出现的
    情况预留、实际用不到的灵活性。
    """

    @abc.abstractmethod
    def xys(self, tt_mjd: float) -> tuple[float, float, float]:
        """返回 TT MJD 对应的 ``X,Y,s`` （弧度）。"""
        raise NotImplementedError


class ErfaXysProvider(XysProvider):
    """基于 pyerfa/SOFA 的 IAU 2006/2000A ``X,Y,s`` 提供器。"""

    def xys(self, tt_mjd: float) -> tuple[float, float, float]:
        if not math.isfinite(tt_mjd):
            raise CoordinateDataError(f"Invalid TT MJD for XYS provider: {tt_mjd!r}")
        jd_tt = tt_mjd + JD_MJD_OFFSET
        x, y, s = erfa.xys06a(jd_tt, 0.0)
        return float(x), float(y), float(s)
