"""对象化任务请求的测试构造器与独立任务函数调用辅助。"""

from __future__ import annotations

from typing import Any

from pydantic import ValidationError

from e2m2e._core.config import Config
from e2m2e._core.serialization import invalid_params_orbit_error
from e2m2e.catalog.catalog import Catalog
from e2m2e.orbit import control_orbit, design_orbit, orbit_propagation
from e2m2e.orbit.models import ControlOrbitRequest, DesignOrbitRequest, PropagationRequest


def single_orbit_request(**params: Any) -> DesignOrbitRequest:
    return DesignOrbitRequest.model_validate({"kind": "orbit_design", **params})


def orbit_family_request(**params: Any) -> DesignOrbitRequest:
    return DesignOrbitRequest.model_validate({"kind": "orbit_family", **params})


def orbit_sweep_request(**params: Any) -> DesignOrbitRequest:
    return DesignOrbitRequest.model_validate({"kind": "orbit_sweep", **params})


def transfer_request(**params: Any) -> DesignOrbitRequest:
    return DesignOrbitRequest.model_validate({"kind": "transfer_design", **params})


def transfer_design(
    *,
    config: Config | None = None,
    catalog: Catalog | None = None,
    progress_callback: Any = None,
    **params: Any,
) -> Any:
    """测试辅助：经统一 design_orbit 入口提交转移设计任务。"""
    try:
        request = transfer_request(**params)
    except ValidationError as exc:
        raise invalid_params_orbit_error(str(exc)) from exc
    return design_orbit(
        request,
        config=config,
        catalog=catalog,
        progress_callback=progress_callback,
    )


def control_orbit_call(
    *,
    config: Config | None = None,
    catalog: Catalog | None = None,
    **params: Any,
) -> Any:
    """测试辅助：构造控制请求并调用顶层 control_orbit。"""
    try:
        request = ControlOrbitRequest(**params)
    except ValidationError as exc:
        raise invalid_params_orbit_error(str(exc)) from exc
    return control_orbit(request, config=config, catalog=catalog)


def orbit_propagation_call(
    *,
    config: Config | None = None,
    **params: Any,
) -> Any:
    """测试辅助：构造传播请求并调用顶层 orbit_propagation。"""
    try:
        request = PropagationRequest(**params)
    except ValidationError as exc:
        raise invalid_params_orbit_error(str(exc)) from exc
    return orbit_propagation(request, config=config)
