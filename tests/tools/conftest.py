"""tests/tools 下研究脚本回归共用的夹具。"""

from __future__ import annotations

import pytest
from kernel_helpers import de430_kernel_file


@pytest.fixture(scope="module")
def kernel_path() -> str:
    """DE430 内核路径，缺失时依赖内核的用例跳过。"""
    path = de430_kernel_file()
    if path is None:
        pytest.skip("DE430 kernel (de430.bsp) not available")
    return path
