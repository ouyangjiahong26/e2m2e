"""研究模型的错误类型（#1003）。

共享包对外的失败都从这里出发。算法层的参数错误仍用 ``ValueError``，错误类型只覆盖
产物文件的读取、版本与校验和这三类。
"""

from __future__ import annotations

__all__ = [
    "ChecksumMismatchError",
    "DroModelError",
    "ProductFileError",
    "SchemaVersionError",
]


class DroModelError(ValueError):
    """共享模型包的基类错误。

    继承 ``ValueError``，调用方原有的 ``except ValueError`` 仍能捕获 manifest 与产物
    文件的读取失败。
    """


class SchemaVersionError(DroModelError):
    """manifest 的 schema 不是本版本接受的取值。"""


class ChecksumMismatchError(DroModelError):
    """产物文件缺失或校验和与 manifest 不符。"""


class ProductFileError(DroModelError):
    """产物文件缺少必需字段，或字段形状与约定不符。"""
