邻域相对运动与编队设计示例（main_formation.py）
=================================================

在标准 2:1 DRO 邻域生成一维环面族，用族的不同成员承载三颗星，设计插入
脉冲并按长时窗口验收星对距离包络，画出各星参考轨迹与承载环面。

前置：``make dev`` 完成。纯 CR3BP 计算，不读 SPICE 内核。

.. code-block:: bash

   uv run --no-sync python examples/main_formation.py --save

.. literalinclude:: ../../examples/main_formation.py
   :language: python

产出与解读
----------

- 图：``examples/main_formation.png``，会合系 3D，实线为各星承载环面的频闪
  截面曲线，虚线为该星在长时窗口内的参考轨迹。
- ``BoundedFormationDesign.scale_length`` 是远距离判据的尺度 L，取种子 DRO
  的月心距。``target_distance`` 是调用方给的目标相对距离量级，
  ``achieved_span`` 是实际选中的成员振幅跨度。
- 逐星字段：``amplitude`` 与 ``phase`` 是承载成员与截面相位（构型参数），
  ``insertion_dv`` 是插入总脉冲，``tube_radius`` 是相对种子轨道的最大位置
  偏离，``torus_distance`` 是频闪落点到承载环面的最大距离，
  ``linear_residual`` 与 ``correction_residual`` 是线性解与 Encke 修正后的
  节点残差。
- 星对字段：``min_distance`` 与 ``max_distance`` 是名义参考轨迹上的相对距离
  包络，``analytic_bound`` 是解析界（两星到种子轨道最大偏离之和），
  ``ratio_to_bound`` 是实测包络与解析界之比，``distance_ratio`` 与 ``tier``
  给出 d/L 与距离档位。
- ``correction_budget`` 是线性解长时偏差折算的修正脉冲占插入总脉冲的比例。

可选参数 ``--members`` 是环面族成员上限，缺省 5。``--satellites`` 是编队
星数，缺省 3。目标距离取族振幅跨度的六成，星数增加时成员自动重选。

对照：入口按功能分组见 :doc:`/api/algorithm`，术语见术语表的邻域相对运动与
远距离有界编队两节。
