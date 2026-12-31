"""请求字段描述的架构约定测试（#904）。

AGENTS.md 规定请求模型的字段描述是调用方理解参数的唯一说明：描述为空时
调用方只看到类型与数值范围。本文件按 ``e2m2e.api.models`` 导出的请求模型
遍历字段，固定每条字段都有非空描述。
"""

from __future__ import annotations

import inspect

import pytest
from pydantic import BaseModel

import e2m2e.api.models as models

pytestmark = pytest.mark.aux


def _request_models() -> list[type[BaseModel]]:
    """``e2m2e.api.models`` 导出的请求模型，名字以 Request 结尾。"""
    return [
        value
        for name, value in vars(models).items()
        if name.endswith("Request") and inspect.isclass(value) and issubclass(value, BaseModel)
    ]


def test_every_request_field_has_description():
    """每个请求模型的每个字段都有非空 description。"""
    missing: list[str] = []
    request_models = _request_models()
    assert request_models, "e2m2e.api.models 没有导出请求模型"
    for model in request_models:
        for name, field in model.model_fields.items():
            if not (field.description or "").strip():
                missing.append(f"{model.__name__}.{name}")
    assert not missing, "请求字段缺少 description：\n" + "\n".join(missing)
