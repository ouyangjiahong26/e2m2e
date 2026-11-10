一维不变环面示例（main_torus.py）
=================================

在标准 2:1 DRO 邻域构造频闪映射的不变闭曲线，做不变性、共轭性与长时到
环面距离三项定义级诊断，再沿族做伪弧长延拓，把截面闭曲线与种子轨道画在
会合系。

前置：``make dev`` 完成。纯 CR3BP 计算，不读 SPICE 内核。

.. code-block:: bash

   uv run --no-sync python examples/main_torus.py --save

.. literalinclude:: ../../examples/main_torus.py
   :language: python

产出与解读
----------

- 图：``examples/main_torus.png``，会合系 3D，蓝色为种子 DRO，其余曲线为
  族内各成员的频闪截面闭曲线，振幅越大曲线越外扩。
- ``InvariantTorus.status`` 是收敛状态，``newton_iterations`` 是牛顿迭代次数。
  ``rotation_number`` 是频闪映射每次推进的辐角，``second_period_days``
  由它换算成物理时间。
- ``InvariantTorus.amplitude`` 是实测最大法向偏离，与目标振幅同量级说明振幅
  钉扎命中。
- ``invariance_residual`` 度量频闪像落回旋转后曲线的偏离，
  ``conjugacy_residual`` 度量落点相位与旋转数的偏离，两者是 ADR 0063 的
  定义级验收量。
- ``torus_long_time_distance`` 从截面一点出发传播多个频闪周期，报告到环面
  的最大六维距离，用来区分环面不变性误差与种子轨道双曲放大。
- 族延拓逐成员打印振幅、旋转数与两项残差，成员振幅随延拓单调增长。

可选参数 ``--n-points`` 是截面网格点数，须为不小于 9 的奇数，缺省 17。
``--members`` 是族成员上限，含种子，缺省 5。振幅超出网格频带时构造会如实返回不收敛，
网格与振幅的匹配关系见 ADR 0063 的标定记录。

对照：入口与参数口径见 :doc:`/api/algorithm`。
