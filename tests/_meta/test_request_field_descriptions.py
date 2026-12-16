"""请求字段描述的架构约定测试（#904）。

AGENTS.md 规定请求模型的字段描述是 CLI ``--help`` 与 MCP schema 的权威
来源：描述为空时调用方只看到类型与数值范围。本文件按工具面派生的请求
模型遍历字段，固定每条字段都有非空描述。
"""

from __future__ import annotations

import pytest

from e2m2e.api import default_tool_providers
from e2m2e.api.tooling import tool_inventory

pytestmark = pytest.mark.aux


def test_every_request_field_has_description():
    """工具面每个请求模型的每个字段都有非空 description。"""
    missing: list[str] = []
    models = 0
    for tool in tool_inventory(default_tool_providers()):
        request_model = tool.request_model
        if request_model is None:
            continue
        models += 1
        for name, field in request_model.model_fields.items():
            if not (field.description or "").strip():
                missing.append(f"{tool.name}.{request_model.__name__}.{name}")
    assert models > 0, "工具面没有可检查的请求模型"
    assert not missing, "请求字段缺少 description：\n" + "\n".join(missing)
