"""Normal-form 切片测试的共享 fixture。

地月 CR3BP 系统取 ``systems.earth_moon_system`` 的同一份定义，质量比为
qiao 文献口径、特征尺度为工厂默认值。需要 qiao 地月距与周期作为特征尺度的
用例自行调用 ``set_characteristic_scales``。
"""

from __future__ import annotations

from systems import earth_moon_system  # noqa: F401
