研究级能力
==========

目标
----

使用三块不在工具面里的能力：不变环面、邻域相对运动与编队设计、轨道分类。三者
只能经 ``e2m2e.algorithm`` 进程内 import，需要调用方自备种子轨道，并在拿到结果
后自己判断收敛与残差。

前置
----

- ``make dev`` 或 ``make dev-release`` 完成。三块能力都是纯 CR3BP 计算，不读
  SPICE 内核。
- 一块种子：不变环面与编队要一条已收敛的周期轨道，分类要一条轨迹加周期。
  本页用标准 2:1 DRO 作种子，分类另用一条 L2 Halo。
- 三块能力都在 ``tool_inventory(Facade())`` 之外，MCP、CLI 与 sidecar 里没有
  对应工具，不走 worker 子进程，也不做进度回调。

代码
----

不变环面：构造频闪截面上的不变闭曲线，做三项定义级诊断，再沿族延拓：

.. code-block:: python

   from e2m2e.algorithm.dynamics import CR3BPDynamics
   from e2m2e.algorithm.family import design_dro
   from e2m2e.algorithm.family.orbits.walk import earth_moon_system
   from e2m2e.algorithm.torus import (
       conjugacy_residual,
       construct_invariant_torus,
       continue_invariant_torus,
       invariance_residual,
       torus_long_time_distance,
   )

   dynamics = CR3BPDynamics(earth_moon_system())
   orbit = design_dro(90800.0, dynamics=dynamics)

   torus = construct_invariant_torus(orbit, 1e-4, n_points=17, dynamics=dynamics)
   print(torus.status, torus.newton_iterations, torus.rotation_number)
   print(torus.second_period_days, torus.amplitude)

   print(invariance_residual(torus.curve_states, torus.rotation_number, torus.strobe_period, dynamics))
   print(conjugacy_residual(torus.curve_states, torus.rotation_number, torus.strobe_period, dynamics))
   print(torus_long_time_distance(torus.curve_states, torus.strobe_period, dynamics, n_periods=20))

   family = continue_invariant_torus(torus, orbit, max_members=3, dynamics=dynamics)
   print(family.status, [member.amplitude for member in family.members])

邻域相对运动与编队：以环面族的不同成员承载三颗星，设计插入脉冲并按长时窗口
验收星对距离：

.. code-block:: python

   from e2m2e.algorithm.dynamics import CR3BPDynamics
   from e2m2e.algorithm.family import design_dro
   from e2m2e.algorithm.family.orbits.walk import earth_moon_system
   from e2m2e.algorithm.proximity import design_bounded_formation, relative_distance_tier
   from e2m2e.algorithm.torus import construct_invariant_torus, continue_invariant_torus

   dynamics = CR3BPDynamics(earth_moon_system())
   orbit = design_dro(90800.0, dynamics=dynamics)
   seed = construct_invariant_torus(orbit, 1e-4, n_points=17, dynamics=dynamics)
   family = continue_invariant_torus(seed, orbit, max_members=3, dynamics=dynamics)

   span = float(family.members[-1].amplitude) - float(family.members[0].amplitude)
   design = design_bounded_formation(
       family, orbit, n_satellites=3, target_distance=0.6 * span, dynamics=dynamics
   )
   print(design.status, design.scale_length, design.achieved_span)
   for pair in design.pairs:
       print(pair.first, pair.second, pair.min_distance, pair.max_distance,
             pair.ratio_to_bound, pair.tier, relative_distance_tier(float(pair.distance_ratio)))

轨道分类：对两条已收敛的周期轨道推断族标签：

.. code-block:: python

   from e2m2e.algorithm.dynamics import CR3BPDynamics
   from e2m2e.algorithm.family import design_dro, design_halo
   from e2m2e.algorithm.family.orbits.walk import earth_moon_system
   from e2m2e.algorithm.orbit_taxonomy import classify_orbit, label_legend

   dynamics = CR3BPDynamics(earth_moon_system())
   legend = label_legend()

   halo = design_halo(2, 3000.0, dynamics=dynamics)
   dro = design_dro(30000.0, dynamics=dynamics)
   for orbit in (halo, dro):
       result = classify_orbit(orbit.states, period=float(orbit.period), mu=dynamics.system.mu)
       print(result.status, result.canonical_labels, result.unclassified_reason)
       for canonical in result.canonical_labels:
           print(canonical, legend[canonical])

输出判读
--------

不变环面
~~~~~~~~

- ``status`` 是收敛状态，``newton_iterations`` 是牛顿迭代次数。``rotation_number``
  是频闪映射每次推进的辐角，``second_period_days`` 由它换算成物理时间。
- ``amplitude`` 是实测最大法向偏离，与目标振幅同量级说明振幅钉扎命中。
- 三项定义级诊断：``invariance_residual`` 度量频闪像落回旋转后曲线的偏离，
  ``conjugacy_residual`` 度量落点相位与旋转数的偏离，
  ``torus_long_time_distance`` 从截面一点出发传播多个频闪周期，报告到环面的
  最大六维距离。前两项是构造的验收量，第三项区分环面不变性误差与种子轨道的
  双曲放大。
- 族延拓逐成员给振幅、旋转数、两项残差，成员振幅随延拓单调增长。

邻域相对运动与编队
~~~~~~~~~~~~~~~~~~

- ``scale_length`` 是远距离判据的尺度 L，取种子 DRO 的月心距。
  ``achieved_span`` 是实际选中的成员振幅跨度，``target_distance`` 是调用方给的
  目标相对距离量级。
- 逐星字段给承载成员振幅、相位、插入脉冲 ``insertion_dv``、管半径
  ``tube_radius``、到环面距离 ``torus_distance``，以及线性解与 Encke 修正后的
  节点残差。
- 星对字段给名义参考轨迹上的距离包络 ``min_distance`` 与 ``max_distance``、
  解析界 ``analytic_bound``、实测与解析界之比 ``ratio_to_bound``，以及 d/L 与
  距离档位。``relative_distance_tier`` 按相对距离与尺度之比返回 near、mid、far。

轨道分类
~~~~~~~~

- ``canonical_labels`` 是规范标签元组，可直接作为 ``TAXONOMY_BY_CANONICAL`` 的
  键。``labels`` 是结构化标签，逐字段给出 family、libration_point、hemisphere
  与 resonance，``primary`` 是主标签。
- ``legend`` 来自 ``label_legend()``，43 个规范标签的类别与判别字段。
  ``diagnostics`` 是判据用到的中间量，含周期比、绕月与绕地卷绕数、最大月心
  距离与影响球半径，用于复核判定过程。
- ``orbit_class`` 只在 GCRS 口径的输入上给出，会合系轨迹通常为空。
  ``unclassified_reason`` 非空表示未归类，未归类是合法输出而不是错误。
  分类结果落在哪一族取决于轨迹本身：同样以 DRO 为种子，振幅 30000 km 归为
  ``distant_retrograde``，90800 km 的 2:1 DRO 被判为 ``lyapunov_l1``。

失败处理
--------

- 确定性输入错误抛 ``TorusError``：振幅非正、网格点数不是不小于 9 的奇数、
  生长方向取值不合、种子缺周期都会直接报错。
- 构造不收敛时返回状态三元组，``message`` 给结局。振幅超出网格频带时构造停在
  残差地板并如实返回不收敛，此时换更大的奇数网格或降低振幅。
- 三维构造的时间随网格点数迅速上升，33 乘 33 网格的单次构造以小时计，默认
  示例用 9 乘 9。本页只演示一维构造。
- ``design_bounded_formation`` 要求环面族已收敛，族不可用时返回失败状态而不是
  异常。长度与速度按 CR3BP 无量纲单位。
- 分类的最小形态要求周期成立：单点输入必须给 ``period``，多点输入在缺 ``times``
  时同样必须给 ``period``。非法输入与最小形态传播失败返回 ``FAILED`` 状态。

延伸
----

- 一维与三维构造的示例脚本：``examples/main_torus.py`` 与
  ``examples/main_torus_3d.py``，编队与分类见 ``examples/main_formation.py``、
  ``examples/main_taxonomy.py``。
- 三块能力的入口分组与签名：:doc:`/reference/algorithm`。
- 术语：:doc:`/glossary` 的邻域相对运动与远距离有界编队两节。
