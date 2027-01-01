"""请求字段描述的架构约定测试（#904）。

AGENTS.md 规定请求模型的字段描述是调用方理解参数的唯一说明：描述为空时
调用方只看到类型与数值范围。本文件按三个能力命名空间的模型包导出的请求
模型遍历字段，固定每条字段都有非空描述。
"""

from __future__ import annotations

import importlib
import inspect

import pytest
from pydantic import BaseModel

pytestmark = pytest.mark.aux

_MODEL_PACKAGES = (
    "e2m2e.orbit.models",
    "e2m2e.coordinate.models",
    "e2m2e.catalog.models",
)


def _request_models() -> list[type[BaseModel]]:
    """三个命名空间的模型包导出的请求模型，名字以 Request 结尾。"""
    models: list[type[BaseModel]] = []
    for package in _MODEL_PACKAGES:
        module = importlib.import_module(package)
        models.extend(
            value
            for name, value in vars(module).items()
            if name.endswith("Request") and inspect.isclass(value) and issubclass(value, BaseModel)
        )
    return models


def test_every_request_field_has_description():
    """每个请求模型的每个字段都有非空 description。"""
    missing: list[str] = []
    request_models = _request_models()
    assert request_models, "命名空间的模型包没有导出请求模型"
    for model in request_models:
        for name, field in model.model_fields.items():
            if not (field.description or "").strip():
                missing.append(f"{model.__name__}.{name}")
    assert not missing, "请求字段缺少 description：\n" + "\n".join(missing)
