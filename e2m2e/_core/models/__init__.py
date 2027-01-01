"""内部共享模型基础设施：统一错误模型、失败详情与响应基类。"""

from .shared import OrbitError, ResultResponse, propagation_failure_details

__all__ = [
    "OrbitError",
    "ResultResponse",
    "propagation_failure_details",
]
