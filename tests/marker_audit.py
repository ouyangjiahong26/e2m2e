"""主功能类标记守恒的收集面审计（pytest 插件）。

每个已收集用例必须恰好携带一个主功能类标记（theory / integrator / force /
data / orchestration / interface / aux），``spice`` 与 ``low_thrust`` 是正交
标记，不计入主类。规则没有守门员就会漏，本模块在收集阶段校验，违例时列出
全部 nodeid 并中止本次运行（ADR 0021）。

判据用钩子收到的 items 而不是 ``session.items``：``-m`` 与 ``-k`` 会把未
选中的用例移出会话，只有过滤前的收集面才反映整批用例的标记纪律。钩子因此
标 ``tryfirst``，比其他 ``pytest_collection_modifyitems`` 实现先拿到全集。
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any

import pytest

#: 封闭的主功能类集合（按功能分类约定）。
PRIMARY_MARKERS = (
    "theory",
    "integrator",
    "force",
    "data",
    "orchestration",
    "interface",
    "aux",
)


def audit_markers(items: Iterable[Any]) -> list[str]:
    """返回主标记违例清单，每项形如 ``nodeid  主标记=<列表>``。"""
    violations: list[str] = []
    for item in items:
        present = [name for name in PRIMARY_MARKERS if item.get_closest_marker(name) is not None]
        if len(present) != 1:
            detail = "、".join(present) if present else "（无）"
            violations.append(f"{item.nodeid}  主标记={detail}")
    return violations


@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(config, items):
    """收集阶段校验主标记守恒，违例即中止整次运行。"""
    violations = audit_markers(items)
    if violations:
        raise pytest.UsageError(
            f"{len(violations)} 个用例违反主标记守恒（ADR 0021：每测试恰好 1 主类，"
            "spice 与 low_thrust 为正交标记，不算主类）：\n" + "\n".join(violations)
        )
