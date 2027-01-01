"""轨道库的公开数据模型（Pydantic，全手写）子包。

统一错误模型、响应基类来自内部包 ``e2m2e._core``。
"""

from e2m2e._core.models.shared import OrbitError, ResultResponse, propagation_failure_details

from .catalog import (
    CatalogDeleteRequest,
    CatalogDeleteResponse,
    CatalogExportRequest,
    CatalogExportResponse,
    CatalogGetRequest,
    CatalogQueryRequest,
    CatalogQueryResponse,
    CatalogRecordResponse,
    CatalogRecordSummary,
    CatalogTagRequest,
    CatalogTagResponse,
    CatalogTerminologyResponse,
)

__all__ = [
    "CatalogDeleteRequest",
    "CatalogDeleteResponse",
    "CatalogExportRequest",
    "CatalogExportResponse",
    "CatalogGetRequest",
    "CatalogQueryRequest",
    "CatalogQueryResponse",
    "CatalogRecordResponse",
    "CatalogRecordSummary",
    "CatalogTagRequest",
    "CatalogTagResponse",
    "CatalogTerminologyResponse",
    "OrbitError",
    "ResultResponse",
    "propagation_failure_details",
]
