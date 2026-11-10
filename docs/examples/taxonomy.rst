轨道分类学示例（main_taxonomy.py）
==================================

对两条已收敛的周期轨道调用分类器，读出规范标签、标签图例字段与诊断量，并
把两条轨道画在会合系。一条是 L2 Halo，一条是月心 DRO，分别落在平动点族与
月心族两类。

前置：``make dev`` 完成。纯 CR3BP 计算，不读 SPICE 内核。

.. code-block:: bash

   uv run --no-sync python examples/main_taxonomy.py --save

.. literalinclude:: ../../examples/main_taxonomy.py
   :language: python

产出与解读
----------

- 图：``examples/main_taxonomy.png``，会合系 3D，两条轨迹按分类对象配色。
- ``TaxonomyResult.canonical_labels`` 是规范标签元组，如 ``halo_l2_northern``
  与 ``distant_retrograde``，可直接作为字典键索引 ``TAXONOMY_BY_CANONICAL``。
- ``labels`` 是结构化标签，逐字段给出 family、libration_point、hemisphere、
  resonance。``primary`` 是主标签。
- ``label_legend()`` 给出全部 43 个规范标签的类别与判别字段，示例按规范标签
  打印对应条目。
- ``diagnostics`` 是判据用到中间量，含周期比、绕月与绕地卷绕数、最大月心
  距离、月球影响球半径、穿越计数，用于复核判定过程。
- ``orbit_class`` 只在 GCRS 口径的输入上给出，会合系轨迹通常为空。
  ``unclassified_reason`` 非空表示未归类，未归类是合法输出而不是错误。

判据与映射表的权威记录是 ADR 0042，43 标签表自 ADR 0044 起是数据层静态参考
数据。入口与参数口径见 :doc:`/api/algorithm`。
