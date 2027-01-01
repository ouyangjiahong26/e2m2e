"""数值范围基础设施：design 与 family 共用的区间类型与构造器。"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

__all__ = ["NumericRange"]


@dataclass(frozen=True)
class NumericRange:
    """数值参数的上下界、开闭区间及离散排除值。"""

    minimum: float | None = None
    maximum: float | None = None
    minimum_inclusive: bool = True
    maximum_inclusive: bool = True
    excluded_values: tuple[float, ...] = ()

    def contains(self, value: float) -> bool:
        """判断值是否落在此区间内且不属于排除值。"""
        if value in self.excluded_values:
            return False
        if self.minimum is not None and (
            value < self.minimum or (value == self.minimum and not self.minimum_inclusive)
        ):
            return False
        return not (
            self.maximum is not None
            and (value > self.maximum or (value == self.maximum and not self.maximum_inclusive))
        )

    def format_interval(self) -> str:
        """返回用于校验错误的紧凑区间表示。"""
        left = "[" if self.minimum_inclusive else "("
        right = "]" if self.maximum_inclusive else ")"
        return f"{left}{self.minimum}, {self.maximum}{right}"


def _range_map(**ranges: NumericRange) -> Mapping[str, NumericRange]:
    """构造不可变的按字段索引范围表。"""
    return MappingProxyType(ranges)


_GLOBAL_AMPLITUDE_OUT_RANGE = NumericRange(0.0, 76000.0, minimum_inclusive=False)


def _with_global_amplitude_out(
    ranges: Mapping[str, NumericRange],
) -> Mapping[str, NumericRange]:
    """为各类型范围补上共享字段 amplitude_out 的 API 上限。"""
    return MappingProxyType({"amplitude_out": _GLOBAL_AMPLITUDE_OUT_RANGE, **ranges})
