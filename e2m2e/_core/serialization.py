"""接口层共享的异常状态翻译、结果转换与 JSON 兼容序列化。

只依赖 dataclasses、numpy、e2m2e.status 的 ``ConvergenceState`` 与
``FailureCause``、``e2m2e._core.models`` 的 ``OrbitError``。
"""

from __future__ import annotations

import dataclasses
import math
from typing import Any

import numpy as np

from e2m2e.status import ConvergenceState, FailureCause

from .models import OrbitError

__all__ = [
    "details_to_dict",
    "ephemeris_to_dict",
    "exception_details",
    "exception_triplet",
    "finite_or_none",
    "invalid_params_orbit_error",
    "result_triplet",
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
    """请求参数问题的统一 ``OrbitError``（#892：接口层请求一致性检查与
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


def result_triplet(result: Any) -> tuple[ConvergenceState, FailureCause, str]:
    """读取算法任务结果的最终状态三元组。"""
    try:
        if isinstance(result, dict):
            triplet = result["status"], result["cause"], result["message"]
        else:
            triplet = result.status, result.cause, result.message
    except (AttributeError, KeyError) as exc:
        raise OrbitError(
            "RESULT_CONTRACT_FAILED",
            "算法任务结果缺少 status/cause/message 约定",
            status=ConvergenceState.FAILED,
            cause=FailureCause.BACKEND_FAILURE,
        ) from exc
    return triplet


def details_to_dict(details: Any) -> dict[str, Any]:
    """把 details dataclass 转为 JSON 兼容 dict（ndarray 转 list）。"""
    if details is None:
        return {}
    if isinstance(details, dict):
        return {key: serialize_value(value) for key, value in details.items()}
    if dataclasses.is_dataclass(details) and not isinstance(details, type):
        return {
            field.name: serialize_value(getattr(details, field.name))
            for field in dataclasses.fields(details)
        }
    return {"value": serialize_value(details)}


def ephemeris_to_dict(ephemeris: Any) -> dict[str, Any] | None:
    """把 ``EphemerisTable`` 序列化为 JSON 兼容 dict。

    迭代 dataclass 字段，跳过 ``raw_text``（程序生成的星历为空串，读入时为
    大字符串，下游重建容器不需要）。``None`` 输入返回 ``None``。
    """
    if ephemeris is None:
        return None
    return {
        field.name: serialize_value(getattr(ephemeris, field.name))
        for field in dataclasses.fields(ephemeris)
        if field.name != "raw_text"
    }
