"""时间与参考系转换的公开数据模型（Pydantic，全手写）子包。

统一错误模型、响应基类来自内部包 ``e2m2e._core``。
"""

from e2m2e._core.models.shared import OrbitError, ResultResponse, propagation_failure_details

from .time_frame import (
    EBCRSToGCRSRequest,
    EBCRSToGCRSResponse,
    EPPRToJ2000Request,
    EPPRToJ2000Response,
    GCRSToEBCRSRequest,
    GCRSToEBCRSResponse,
    J2000ToEPPRRequest,
    J2000ToEPPRResponse,
    J2000ToSynodicRequest,
    J2000ToSynodicResponse,
    SynodicToJ2000Request,
    SynodicToJ2000Response,
)

__all__ = [
    "EBCRSToGCRSRequest",
    "EBCRSToGCRSResponse",
    "EPPRToJ2000Request",
    "EPPRToJ2000Response",
    "GCRSToEBCRSRequest",
    "GCRSToEBCRSResponse",
    "J2000ToEPPRRequest",
    "J2000ToEPPRResponse",
    "J2000ToSynodicRequest",
    "J2000ToSynodicResponse",
    "SynodicToJ2000Request",
    "SynodicToJ2000Response",
    "OrbitError",
    "ResultResponse",
    "propagation_failure_details",
]
