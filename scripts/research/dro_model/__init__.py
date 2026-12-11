"""DRO 星历模型的共享包（#1003）。

模块划分：

- :mod:`scripts.research.dro_model.naff`：NAFF 频率提取，唯一实现。
- :mod:`scripts.research.dro_model.lattice`：受迫格点分类，唯一实现。
- :mod:`scripts.research.dro_model.products`：ReferenceOrbit、LongTermB、Torus 与
  SixParameter 数据类及 npz 读写。
- :mod:`scripts.research.dro_model.manifest`：统一 manifest schema、校验和与版本核对。
- :mod:`scripts.research.dro_model.errors`：结果文件读取的错误类型。

模型包说明见同目录的 ``README.md``。本包只被 ``scripts/`` 下的研究入口与对应回归
测试使用，不属于包内实现。
"""

from __future__ import annotations

__all__: list[str] = []
