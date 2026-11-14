"""Normal-form 切片测试的共享 fixture。

提供与 qiao Global_File 约定一致的地月 CR3BP 系统，供 ``test_context``、
``test_units`` 等模块复用。质量比取 ``systems.earth_moon_qiao``
的单一来源，特征尺度按 qiao 的地月距与周期设置。
"""

from __future__ import annotations

import pytest
from systems import earth_moon_qiao

from e2m2e.algorithm.dynamics import CR3BPSystem


@pytest.fixture
def earth_moon_system() -> CR3BPSystem:
    """qiao 口径的地月 CR3BP 系统（函数级新建，测试可随意修改）。"""
    system = earth_moon_qiao()
    system.set_characteristic_scales(
        distance=384405.0,
        period=27.32 * 86400.0,
    )
    return system
