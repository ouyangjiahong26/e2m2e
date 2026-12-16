"""运行配置：内核路径与轨道库开关。

只管运行环境。物理常量归 data/templates/。构造注入任务入口与独立能力
（如 ``Catalog(config=Config(...))``、
``TimeFrameSystem(config=Config(...))``），内部默认从环境变量读。SPICEManager 全局句柄、
r2s2 进程单例作为已知限制用 Config 显式管理。

字段集是对外接口：to_payload/from_payload 跨进程往返（#601），增删字段即协议变更。
"""

from __future__ import annotations

import dataclasses
import os
from dataclasses import dataclass, field
from typing import Any

__all__ = ["Config"]


# 载荷字段的期望类型（#898）。新字段加入 Config 而未同步此表时，
# from_payload 的往返用例会以 KeyError 失败，漂移不可能静默发生。
_PAYLOAD_FIELD_TYPES: dict[str, tuple[type, ...]] = {
    "kernel_dir": (str,),
    "catalog_dir": (str, type(None)),
    "catalog_enabled": (bool,),
}


@dataclass
class Config:
    """e2m2e 运行配置。

    Attributes:
        kernel_dir: SPICE 内核目录（默认 $SPICE_KERNEL_DIR 或仓库 kernels/）。
        catalog_dir: 轨道库目录。默认 $E2M2E_CATALOG_DIR，未设为 None，
            此时库操作报 CATALOG_NOT_CONFIGURED，不建目录。
        catalog_enabled: 生成结果数据的方法成功后是否自动入库。默认 $E2M2E_CATALOG_ENABLED
            或关（入库是调用方的显式决定）。
    """

    kernel_dir: str = field(default_factory=lambda: os.environ.get("SPICE_KERNEL_DIR", "kernels"))
    catalog_dir: str | None = field(default_factory=lambda: os.environ.get("E2M2E_CATALOG_DIR"))
    catalog_enabled: bool = field(
        default_factory=lambda: (
            os.environ.get("E2M2E_CATALOG_ENABLED", "0").lower() in ("1", "true", "yes")
        )
    )

    def to_payload(self) -> dict[str, Any]:
        """序列化为可跨进程传递的字典（worker 子进程请求的 config 字段）。

        字段集合自此是对外接口（#601）：增删字段是协议变更，须同步
        :meth:`from_payload` 并记录该变更。
        """
        return dataclasses.asdict(self)

    @classmethod
    def from_payload(cls, data: Any) -> Config:
        """从 :meth:`to_payload` 的字典还原。

        非字典、未知字段、缺失字段、类型不符均抛 ``ValueError``，跨进程
        配置不静默降级：调用方看到的配置必须是它给的那份，不由 worker
        环境补值（#601、#898）。
        """
        if not isinstance(data, dict):
            raise ValueError(f"config 载荷必须是对象，得到 {type(data).__name__}")
        known = {f.name for f in dataclasses.fields(cls)}
        unknown = set(data) - known
        if unknown:
            raise ValueError(f"未知配置字段：{sorted(unknown)}")
        missing = known - set(data)
        if missing:
            raise ValueError(f"配置载荷缺少字段：{sorted(missing)}")
        for name, value in data.items():
            expected = _PAYLOAD_FIELD_TYPES[name]
            if not isinstance(value, expected):
                expected_names = " 或 ".join(t.__name__ for t in expected)
                raise ValueError(
                    f"配置字段 {name} 类型错误：期望 {expected_names}，得到 {type(value).__name__}"
                )
        return cls(**data)
