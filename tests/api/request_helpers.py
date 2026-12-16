"""对象化任务请求的测试构造器。"""

from __future__ import annotations

from typing import Any

from pydantic import ValidationError

from e2m2e.api.models import DesignOrbitRequest
from e2m2e.api.serialization import invalid_params_orbit_error


def single_orbit_request(**params: Any) -> DesignOrbitRequest:
    return DesignOrbitRequest.model_validate({"kind": "orbit_design", **params})


def orbit_family_request(**params: Any) -> DesignOrbitRequest:
    return DesignOrbitRequest.model_validate({"kind": "orbit_family", **params})


def orbit_sweep_request(**params: Any) -> DesignOrbitRequest:
    return DesignOrbitRequest.model_validate({"kind": "orbit_sweep", **params})


def transfer_request(**params: Any) -> DesignOrbitRequest:
    return DesignOrbitRequest.model_validate({"kind": "transfer_design", **params})


def transfer_design(facade: Any, *, progress_callback: Any = None, **params: Any) -> Any:
    """测试辅助：经统一 design_orbit 入口提交转移设计任务。"""
    try:
        request = transfer_request(**params)
    except ValidationError as exc:
        raise invalid_params_orbit_error(str(exc)) from exc
    return facade.design_orbit(request, progress_callback=progress_callback)
