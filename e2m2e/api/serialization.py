"""api 层共享的异常状态翻译与 JSON 兼容序列化（#746）。

原先以私有名散落在 facade.py（``_exception_triplet``/``_serialize_value``）与
catalog_ingest.py（``finite_or_none``），被多个 api 模块跨模块导入。现集中为
公开名。只依赖 numpy、e2m2e.status 的 ``ConvergenceState`` 与
``FailureCause``、api/models 的 ``OrbitError``（#892 统一改写与参数错误助手）。
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from e2m2e.status import ConvergenceState, FailureCause

from .models import OrbitError

__all__ = [
    "exception_details",
    "exception_triplet",
    "finite_or_none",
    "invalid_params_orbit_error",
    "serialize_value",
    "tool_failure_orbit_error",
]


def exception_triplet(exc: Exception) -> tuple[ConvergenceState, FailureCause, str]:
    """读取算法异常携带的最终状态三元组。

    异常自身携带三元组时原样返回。否则按算法层普通失败处理（保留原始
    诊断信息），不让调用方吞掉 message 或误报为接口约定错误。
    """
    status = getattr(exc, "status", None)
    cause = getattr(exc, "cause", None)
    message = getattr(exc, "message", None)
    if status is not None and cause is not None:
        return status, cause, message or str(exc)
    return (
        ConvergenceState.FAILED,
        FailureCause.UNKNOWN,
        str(exc),
    )


def exception_details(exc: Exception, extra: dict[str, Any] | None = None) -> dict[str, Any]:
    """统一改写异常时的 details 载荷（#892）。

    异常自带的 details 原样保留，``extra`` 的键随后并入，最后必补异常类型名：
    调用方按 ``details.exception`` 机读，不解析随措辞变化的 message。
    """
    details = dict(getattr(exc, "details", None) or {})
    if extra:
        details.update(extra)
    details["exception"] = type(exc).__name__
    return details


def tool_failure_orbit_error(
    exc: Exception, code: str, *, details: dict[str, Any] | None = None
) -> OrbitError:
    """把其余异常统一改写为工具级 ``OrbitError``（#892）。

    错误码与状态三元组照 ``exception_triplet`` 取，工具级错误码保持不变。
    details 经 ``exception_details`` 构造，被改写异常自带的 details 不丢。
    """
    status, cause, message = exception_triplet(exc)
    return OrbitError(
        code, message, status=status, cause=cause, details=exception_details(exc, details)
    )


def invalid_params_orbit_error(message: str) -> OrbitError:
    """请求参数问题的统一 ``OrbitError``（#892：api 层请求一致性检查与
    进程内直调时的模型再校验失败都用它，不再经由裸 ``ValueError``）。"""
    return OrbitError(
        "INVALID_PARAMS",
        message,
        status=ConvergenceState.FAILED,
        cause=FailureCause.INVALID_INPUT,
    )


def serialize_value(value: Any) -> Any:
    """递归序列化 numpy 值为 JSON 兼容类型。"""
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (list, tuple)):
        return [serialize_value(v) for v in value]
    if isinstance(value, dict):
        return {k: serialize_value(v) for k, v in value.items()}
    return value


def finite_or_none(value: Any) -> float | None:
    """有限 float 或 None。None/NaN/Inf 一律折为 None（JSON 无非有限数记号）。"""
    if value is None:
        return None
    value = float(value)
    return value if math.isfinite(value) else None
