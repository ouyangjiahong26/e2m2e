"""测试用的地月 CR3BP 系统工厂与共享夹具。

测试里只承认两套质量比取值，各由一个工厂函数提供：

- ``earth_moon_de421()``：``Datum.DE421.mu``，仓库的默认基准，也是根
  conftest 的 ``earth_moon_system`` 夹具。
- ``earth_moon_qiao()`` 与下面的 ``earth_moon_system`` 夹具：qiao 文献参数，
  design 与 normal_form 两个工作项从各自的 conftest 导入使用。

两个工厂都带 ``_with_default_scales`` 的特征尺度（DE421 的 384400 km 与
2 pi·375190.26 s）。需要 qiao 文献尺度（384405 km、27.32 d）的用例在取用后
自行调用 ``set_characteristic_scales``，不再各自写 mu 字面量。
"""

from __future__ import annotations

import pytest

from e2m2e.algorithm.dynamics import CR3BPSystem
from e2m2e.data.constants import Datum

#: qiao 文献采用的地月质量比（design 与 normal_form 两个工作项的取值）。
QIAO_MU = 0.01215058560962404


def earth_moon_de421() -> CR3BPSystem:
    """DE421 取值的地月 CR3BP 系统（带默认特征尺度）。"""
    return CR3BPSystem(mu=Datum.DE421.mu, primary="Earth", secondary="Moon")._with_default_scales()


def earth_moon_qiao() -> CR3BPSystem:
    """qiao 文献取值的地月 CR3BP 系统（带默认特征尺度）。"""
    return CR3BPSystem(mu=QIAO_MU, primary="Earth", secondary="Moon")._with_default_scales()


@pytest.fixture
def earth_moon_system() -> CR3BPSystem:
    """qiao 文献取值的地月 CR3BP 系统（函数级新建，测试可安全修改）。

    design 与 normal_form 两个工作项的同名夹具都由各自 conftest 从这里导入，
    免去每个目录各写一份 qiao 文献取值。需要 qiao 文献特征尺度的用例自行调用
    ``set_characteristic_scales``。
    """
    return earth_moon_qiao()
