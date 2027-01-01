"""时空系统（TimeFrameSystem）请求与响应模型。"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Annotated

from pydantic import Field, model_validator

from e2m2e._core.models.shared import ResultResponse, _ApiModel

__all__ = [
    "SynodicToJ2000Request",
    "SynodicToJ2000Response",
    "J2000ToSynodicRequest",
    "J2000ToSynodicResponse",
    "J2000ToEPPRRequest",
    "J2000ToEPPRResponse",
    "EPPRToJ2000Request",
    "EPPRToJ2000Response",
    "GCRSToEBCRSRequest",
    "GCRSToEBCRSResponse",
    "EBCRSToGCRSRequest",
    "EBCRSToGCRSResponse",
]

_STATE6 = Annotated[list[float], Field(min_length=6, max_length=6)]
_POSITION3 = Annotated[list[float], Field(min_length=3, max_length=3)]

_SYNODIC_STATE_DESCRIPTION = (
    "质心原点会合系无量纲状态列表，每项 [x, y, z, vx, vy, vz]，长度单位取当刻地月距离"
)
_EPPR_STATE_DESCRIPTION = (
    "质心原点 EPPR 无量纲状态列表，每项 [x, y, z, vx, vy, vz]，长度单位取当刻地月距离"
)
_J2000_STATE_DESCRIPTION = "地心 J2000 状态列表，每项 [x, y, z, vx, vy, vz]，单位 km 与 km/s"
_SYNODIC_TIME_DESCRIPTION = "每个状态相对 et0_jd 的无量纲时间（0 为 et0_jd 参考历元）"
_EPPR_TIME_DESCRIPTION = (
    "每个状态相对 et0_jd 的无量纲时间（0 为 et0_jd 参考历元，时间单位取特征时间）"
)
_ET0_DESCRIPTION = "参考历元 JD_TDB"


def _check_lengths(
    left: Sequence[object],
    right: Sequence[object],
    *,
    left_name: str,
    right_name: str,
) -> None:
    if len(left) != len(right):
        raise ValueError(f"{left_name} 与 {right_name} 长度必须一致")


class SynodicToJ2000Request(_ApiModel):
    """会合系无量纲状态转换为地心 J2000 状态。"""

    states: list[_STATE6] = Field(min_length=1, description=_SYNODIC_STATE_DESCRIPTION)
    times: list[float] = Field(min_length=1, description=_SYNODIC_TIME_DESCRIPTION)
    et0_jd: float = Field(description=_ET0_DESCRIPTION)

    @model_validator(mode="after")
    def _validate_lengths(self) -> SynodicToJ2000Request:
        _check_lengths(self.states, self.times, left_name="states", right_name="times")
        return self


class J2000ToSynodicRequest(_ApiModel):
    """地心 J2000 状态转换为质心原点会合系无量纲状态。"""

    states: list[_STATE6] = Field(min_length=1, description=_J2000_STATE_DESCRIPTION)
    times: list[float] = Field(min_length=1, description=_SYNODIC_TIME_DESCRIPTION)
    et0_jd: float = Field(description=_ET0_DESCRIPTION)

    @model_validator(mode="after")
    def _validate_lengths(self) -> J2000ToSynodicRequest:
        _check_lengths(self.states, self.times, left_name="states", right_name="times")
        return self


class J2000ToEPPRRequest(_ApiModel):
    """地心 J2000 状态转换为质心原点 EPPR 无量纲状态。"""

    states: list[_STATE6] = Field(min_length=1, description=_J2000_STATE_DESCRIPTION)
    times: list[float] = Field(min_length=1, description=_EPPR_TIME_DESCRIPTION)
    et0_jd: float = Field(description=_ET0_DESCRIPTION)

    @model_validator(mode="after")
    def _validate_lengths(self) -> J2000ToEPPRRequest:
        _check_lengths(self.states, self.times, left_name="states", right_name="times")
        return self


class EPPRToJ2000Request(_ApiModel):
    """质心原点 EPPR 无量纲状态转换为地心 J2000 状态。"""

    states: list[_STATE6] = Field(min_length=1, description=_EPPR_STATE_DESCRIPTION)
    times: list[float] = Field(min_length=1, description=_EPPR_TIME_DESCRIPTION)
    et0_jd: float = Field(description=_ET0_DESCRIPTION)

    @model_validator(mode="after")
    def _validate_lengths(self) -> EPPRToJ2000Request:
        _check_lengths(self.states, self.times, left_name="states", right_name="times")
        return self


class GCRSToEBCRSRequest(_ApiModel):
    """地心 GCRS 三维位置与 JD_TT 转换为 EBCRS 三维位置与 JD_TDB。"""

    positions: list[_POSITION3] = Field(
        min_length=1,
        description="地心 GCRS 三维位置列表，每项 [x, y, z]，单位 km",
    )
    times_jd_tt: list[float] = Field(min_length=1, description="每个位置对应的 JD_TT")
    ephemeris_path: str = Field(
        min_length=1,
        description="含 TT-TDB 时间星历的历表路径，如 de440t.bsp",
    )

    @model_validator(mode="after")
    def _validate_lengths(self) -> GCRSToEBCRSRequest:
        _check_lengths(
            self.positions,
            self.times_jd_tt,
            left_name="positions",
            right_name="times_jd_tt",
        )
        return self


class EBCRSToGCRSRequest(_ApiModel):
    """EBCRS 三维位置与 JD_TDB 转换为地心 GCRS 三维位置与 JD_TT。"""

    positions: list[_POSITION3] = Field(
        min_length=1,
        description="EBCRS 三维位置列表，每项 [x, y, z]，单位 km",
    )
    times_jd_tdb: list[float] = Field(min_length=1, description="每个位置对应的 JD_TDB")
    ephemeris_path: str = Field(
        min_length=1,
        description="含 TT-TDB 时间星历的历表路径，如 de440t.bsp",
    )

    @model_validator(mode="after")
    def _validate_lengths(self) -> EBCRSToGCRSRequest:
        _check_lengths(
            self.positions,
            self.times_jd_tdb,
            left_name="positions",
            right_name="times_jd_tdb",
        )
        return self


class SynodicToJ2000Response(ResultResponse):
    """会合系到地心 J2000 的转换结果。"""

    states: list[list[float]] = Field(description="地心 J2000 六维状态列表，单位 km 与 km/s")
    times_jd_tdb: list[float] = Field(description="每个输出状态对应的 JD_TDB")


class J2000ToSynodicResponse(ResultResponse):
    """地心 J2000 到会合系的转换结果。"""

    states: list[list[float]] = Field(
        description="质心原点会合系无量纲状态列表，长度单位取当刻地月距离"
    )
    times_jd_tdb: list[float] = Field(description="每个输出状态对应的 JD_TDB")


class J2000ToEPPRResponse(ResultResponse):
    """地心 J2000 到 EPPR 的转换结果。"""

    states: list[list[float]] = Field(
        description="质心原点 EPPR 无量纲状态列表，长度单位取当刻地月距离"
    )
    times_jd_tdb: list[float] = Field(description="每个输出状态对应的 JD_TDB")


class EPPRToJ2000Response(ResultResponse):
    """EPPR 到地心 J2000 的转换结果。"""

    states: list[list[float]] = Field(description="地心 J2000 六维状态列表，单位 km 与 km/s")
    times_jd_tdb: list[float] = Field(description="每个输出状态对应的 JD_TDB")


class GCRSToEBCRSResponse(ResultResponse):
    """GCRS 到 EBCRS 的转换结果。"""

    positions: list[list[float]] = Field(description="EBCRS 三维位置列表，每项 [x, y, z]，单位 km")
    times_jd_tdb: list[float] = Field(description="每个输出位置对应的 JD_TDB")


class EBCRSToGCRSResponse(ResultResponse):
    """EBCRS 到地心 GCRS 的转换结果。"""

    positions: list[list[float]] = Field(
        description="地心 GCRS 三维位置列表，每项 [x, y, z]，单位 km"
    )
    times_jd_tt: list[float] = Field(description="每个输出位置对应的 JD_TT")
