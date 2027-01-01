"""
e2m2e - Earth to Moon, Moon to Earth: cislunar toolset

[English]

A cislunar toolset that hosts the algorithms needed for tasks in cislunar
space, focused on orbit dynamics in the Circular Restricted Three-Body
Problem (CR3BP). Layered architecture: data/ (data layer), crates/
(numerical layer), algorithm/ (algorithm layer), the orbit/, coordinate/
and catalog/ namespaces (in-process interface), tools/ (tools layer).

Key capabilities: mission orbit design, station keeping, transfer design,
orbit prediction, spacetime coordinate conversion.

[简体中文]

一个地月空间工具集，承载地月空间各类任务所需的算法，专注于圆型限制性三体问题
（CR3BP）中的轨道动力学。分层架构：data/（数据层）、crates/（数值层）、
algorithm/（算法层）、orbit/、coordinate/ 与 catalog/ 三个能力命名空间
（进程内接口）、tools/（工具层）。

主要能力：任务轨道设计、轨道保持、转移轨道设计、轨道预报、时空坐标转换。

沿一条任务轨道逐层阅读仓库的说明见 docs/guide/concepts.md 的仓库导读一节。

作者: 天疆说
"""

import sys as _sys
from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("e2m2e")
except PackageNotFoundError:
    try:
        from pathlib import Path

        import tomllib

        _pyproject = Path(__file__).resolve().parent.parent / "pyproject.toml"
        if _pyproject.exists():
            with open(_pyproject, "rb") as _f:
                __version__ = tomllib.load(_f)["project"]["version"]
        else:
            __version__ = "0.0.0"
    except Exception:
        __version__ = "0.0.0"

__author__ = "天疆说"
__email__ = "ouyangjiahong22@nudt.edu.cn"

# 导入子包（各层 + 三个能力命名空间 + integrators 数值层门面）。内部包
# _core 不由包根导出。
from . import algorithm, catalog, coordinate, data, integrators, orbit, tools

__all__ = [
    "data",
    "algorithm",
    "orbit",
    "coordinate",
    "catalog",
    "tools",
    "integrators",
]


# ---- Import-time Rust ABI 校验 / Import-time Rust ABI check ----
# 若 Rust 扩展已在进程内加载（如用户直引 e2m2e._integrators），立即校验版本，
# 避免过期二进制静默产生错误结果。扩展未加载时静默跳过（惰性，首次 Rust 使用
# 时改由 spice_ext._check_rust_abi() 负责）。
# (If the Rust extension is already loaded in-process, e.g. via direct import of
# e2m2e._integrators, verify its version immediately so stale binaries cannot
# silently produce wrong results. If not loaded, skip quietly. Lazy checking is
# then handled by spice_ext._check_rust_abi() at first Rust use.)
if "e2m2e._integrators" in _sys.modules:
    from .spice_ext import _check_rust_abi as _check_abi

    _check_abi()
