"""传输层已移除的架构门禁（#917）。

CLI、MCP、sidecar 与只读轨道数据服务删除后，包里不再有对应模块，包元数据
也不再声明 ``e2m2e`` 命令与 ``mcp`` 可选依赖。接口层重组为三个命名空间后，
本文件按新命名空间逐个检查这些模块没有被重新引入。
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest
import tomllib

pytestmark = pytest.mark.aux

_REPO = Path(__file__).resolve().parents[2]

_NAMESPACES = ("e2m2e.orbit", "e2m2e.coordinate", "e2m2e.catalog")

_REMOVED_MODULE_NAMES = (
    "cli",
    "mcp",
    "sidecar",
    "execution",
    "frames",
    "toolset",
    "tooling",
    "catalog_service",
    "catalog_release",
)

_REMOVED_MODULES = tuple(
    f"{namespace}.{name}" for namespace in _NAMESPACES for name in _REMOVED_MODULE_NAMES
)


@pytest.mark.parametrize("module", _REMOVED_MODULES)
def test_transport_modules_are_gone(module: str) -> None:
    """传输层及其专用模块在三个命名空间下都不再可导入。"""
    assert importlib.util.find_spec(module) is None


def test_metadata_declares_no_console_script_or_mcp_extra() -> None:
    """包元数据不再声明 e2m2e 命令与 mcp 可选依赖。"""
    project = tomllib.loads((_REPO / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    assert "e2m2e" not in project.get("scripts", {})
    assert "mcp" not in project.get("optional-dependencies", {})
