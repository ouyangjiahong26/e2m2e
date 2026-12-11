"""levelset 值函数的 Python 侧工具（ADR 0032 决策 4）。

当前仅含值函数网格的高阶查询接口。结果文件的读写与 catalog 入库属求解端，
实现后归入本包。

已实现但未接入：尚未经 Facade/MCP/CLI 暴露（#747）。
"""

from e2m2e.algorithm.levelset.value_function import (
    ValueFunctionQueryError,
    value_function_gradient,
)

__all__ = [
    "ValueFunctionQueryError",
    "value_function_gradient",
]
