三维不变环面示例（main_torus_3d.py）
====================================

在标准 2:1 DRO 邻域构造频闪截面上的二维不变曲面，双振幅钉扎，做三项定义级
诊断，并沿振幅平面内 (1, 1) 方向延拓两个相邻成员。

前置：``make dev`` 完成。纯 CR3BP 计算，不读 SPICE 内核。

.. code-block:: bash

   uv run --no-sync python examples/main_torus_3d.py --save

.. literalinclude:: ../../examples/main_torus_3d.py
   :language: python

产出与解读
----------

- 图：``examples/main_torus_3d.png``，会合系 3D，蓝色为种子 DRO，散点为各
  成员频闪截面曲面的采样状态。
- ``InvariantTorus3D.rotation_numbers`` 是面内与法向两个旋转数，
  ``second_periods`` 是对应的两个第二周期。
- ``mean_amplitudes`` 是实测平均振幅对，``max_deviations`` 是最大偏离诊断
  值。目标振幅按平均振幅钉扎，两者不是同一个量。
- ``invariance_residual`` 与 ``conjugacy_residual`` 分别是曲面的不变性与共轭
  性残差，``torus3d_long_time_distance`` 报告多周期传播后到曲面的最大距离。
- 延拓成员的振幅增量比跟随给定方向，两个分量的比例在族内保持不变。

可选参数 ``--members`` 是族成员上限，含种子，缺省 3。网格缺省 9 乘 9。稠密
网格的构造耗时随点数迅速上升，网格与振幅的匹配关系见 ADR 0069 的标定记录。

对照：入口与参数口径见 :doc:`/api/algorithm`。
