"""对象化任务请求的测试构造器。"""

from __future__ import annotations

from typing import Any

from e2m2e.api.models import (
    DesignOrbitRequest,
)


def single_orbit_request(**params: Any) -> DesignOrbitRequest:
    return DesignOrbitRequest.model_validate({"kind": "orbit_design", **params})


def orbit_family_request(**params: Any) -> DesignOrbitRequest:
    return DesignOrbitRequest.model_validate({"kind": "orbit_family", **params})


def orbit_sweep_request(**params: Any) -> DesignOrbitRequest:
    return DesignOrbitRequest.model_validate({"kind": "orbit_sweep", **params})
