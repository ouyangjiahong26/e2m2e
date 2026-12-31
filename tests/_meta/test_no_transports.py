"""传输层已移除的架构门禁（#917）。

CLI、MCP、sidecar 与只读轨道数据服务删除后，包里不再有对应模块，包元数据
也不再声明 ``e2m2e`` 命令与 ``mcp`` 可选依赖。本文件把这条约定固定下来，
防止删除后被重新引入。
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest
import tomllib

pytestmark = pytest.mark.aux

_REPO = Path(__file__).resolve().parents[2]

_REMOVED_MODULES = (
    "e2m2e.api.cli",
    "e2m2e.api.mcp",
    "e2m2e.api.sidecar",
    "e2m2e.api.execution",
    "e2m2e.api.frames",
    "e2m2e.api.toolset",
    "e2m2e.api.tooling",
    "e2m2e.api.catalog_service",
    "e2m2e.api.catalog_release",
)


@pytest.mark.parametrize("module", _REMOVED_MODULES)
def test_transport_modules_are_gone(module: str) -> None:
    """传输层及其专用模块不再可导入。"""
    assert importlib.util.find_spec(module) is None


def test_metadata_declares_no_console_script_or_mcp_extra() -> None:
    """包元数据不再声明 e2m2e 命令与 mcp 可选依赖。"""
    project = tomllib.loads((_REPO / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    assert "e2m2e" not in project.get("scripts", {})
    assert "mcp" not in project.get("optional-dependencies", {})
