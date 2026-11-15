轨道库与分区
============

目标
----

用 ``Catalog`` 的八类工具管理设计产物，用 ``Spatiography`` 的六类工具做地月空间
分区分析，用 ``spacetime_transform`` 在惯性系与会合系之间转状态。库解决产物存在
哪、怎么找，分区解决一条状态落在哪个区域，坐标转换是两者与转移搜索之间的桥。

前置
----

- 装好 e2m2e。族生成与分区分析是纯 CR3BP 与解析计算，不需要 SPICE 内核。
  坐标转换按参考历元读星历，需要内核。
- 轨道库默认关闭，必须给 ``Config`` 配 ``catalog_dir``，否则库操作报
  ``CATALOG_NOT_CONFIGURED``。``catalog_enabled=True`` 才会把任务产物自动入库。

代码
----

轨道库的八类工具，从族生成到查询、标注、导出、扫描、术语、删除：

.. code-block:: python

   import tempfile
   from pathlib import Path

   from e2m2e.api import Facade
   from e2m2e.api.config import Config

   catalog_dir = Path(tempfile.mkdtemp(prefix="e2m2e-catalog-"))
   facade = Facade(Config(catalog_dir=str(catalog_dir), catalog_enabled=True))

   family = facade.catalog.orbit_family_generation(
       orbit_type="dro", min_amplitude_km=2000.0, max_amplitude_km=8000.0, n_orbits=3
   )
   print(family.status, family.generated_members, family.family_id)

   summary = facade.catalog.catalog_query(orbit_family="dro")
   print(len(summary.records))
   record = facade.catalog.catalog_get(record_id=summary.records[0].record_id)
   print(sorted(k for k in record.arrays if k.startswith("cr3bp/")))

   tagged = facade.catalog.catalog_tag(record_id=record.record_id, tags=["tutorial"])
   print(tagged.record.tags)

   exported = facade.catalog.catalog_export(orbit_family="dro", dest=str(catalog_dir / "dro.zip"))
   print(exported.exported_count, exported.dest)

   sweep = facade.catalog.catalog_sweep(
       orbit_types=["halo"], libration_points=[2], max_amplitudes_km=[3000.0], n_orbits=1
   )
   print(sweep.succeeded, sweep.failed)

   terminology = facade.catalog.catalog_terminology()
   print(len(terminology.taxonomy_labels), len(terminology.orbit_families))

   deleted = facade.catalog.catalog_delete(record_id=record.record_id)
   print(deleted.deleted)

分区的六类工具，从解析尺度到宿命图：

.. code-block:: python

   from e2m2e.api import Facade

   spatiography = Facade().spatiography

   scales = spatiography.spatiography_scales(elements=["hill_radius_moon_km", "soi_laplace_moon_km"])
   print(scales.scales)

   zones = spatiography.spatiography_classify(
       states=[[80000.0, 0.0, 0.0, 0.0, 0.0, 0.0]], frame="synodic_barycentric_km"
   )
   print(zones.zone_ids, [zones.legend[str(z)] for z in zones.zone_ids[0]])

   interval = spatiography.spatiography_interval_classify(
       state=[80000.0, 0.0, 0.0, 0.0, 0.0, 0.0],
       half_widths=[1000.0, 1000.0, 1000.0, 0.0, 0.0, 0.0],
       frame="synodic_barycentric_km",
   )
   print(interval.zone_ids_possible, interval.zone_ids_certain)

   boundaries = spatiography.spatiography_boundaries(kind="synodic_planar", resolution=360)
   print(boundaries.state_frame, len(boundaries.elements))

   atlas = spatiography.spatiography_resonance_atlas(products=["vzlk_portrait"])
   print(sorted(atlas.vzlk))

   chart = spatiography.spatiography_dynamical_map(zone="secular_cislunar", n_a=2, n_e=2, span_years=1.0)
   print(chart.span_years, len(chart.fate_legend), len(chart.fate_ids))

坐标转换，把惯性状态转成会合系无量纲状态：

.. code-block:: python

   from e2m2e.api import Facade

   result = Facade().spacetime_transform(
       states=[[384400.0, 0.0, 0.0, 0.0, 1.02, 0.0]],
       times=[0.0],
       transform_type="j2000_to_synodic",
       et0_jd=2461620.5,
   )
   print(result.status, result.transform_type)
   print(result.states)
   print(result.times)

输出判读
--------

轨道库
~~~~~~

- 族生成逐成员入库，一轨一记录，返回批次标识 ``family_id``，可以
  ``catalog_query(family_id=...)`` 整族取回。``generated_members`` 与
  ``requested_members`` 报实际与申请成员数。
- ``catalog_query`` 全字段可选、逻辑与，返回摘要列表，不含数组段与请求快照。
  ``catalog_get`` 取完整记录，``arrays`` 里 ``cr3bp/`` 前缀是 CR3BP 参考轨道，
  另有 ``to_ephemeris_table()`` 与 ``to_orbit()`` 两个便捷方法。
- ``catalog_tag`` 的标签整体替换，``note`` 传 ``None`` 表示保留原值。记录里的
  ``orbit_class`` 是可空实测类别，旧记录与 CR3BP 周期族记录读作 ``None``。
- ``catalog_export`` 把查询子集打成 zip，包内带标注，可直接作为库打开。
  ``catalog_sweep`` 在参数空间上批量生成并入库，网格是族、平动点与主参数维度的
  组合，主参数维度在振幅或近月点高度、能量窗口与 lissajous 二维振幅之间三选一。
  部分点失败时已产出的记录保留，``succeeded`` 与 ``failed`` 计数。
- ``catalog_terminology`` 无参数，返回 43 条分类标签、19 个轨道族与 5 种转移
  类型的闭值集，包版本即术语版本，升级后重新取一次。

分区分析
~~~~~~~~

- ``spatiography_scales`` 给 Hill 半径、Laplace 半径、影响球、Battin 边界等
  解析尺度（km），同时给 L1 至 L5 位置、临界 Jacobi 值 C1 至 C5 与共振名义
  中心阶梯。``elements`` 空表表示全部。
- ``spatiography_classify`` 逐状态给区域 id，重叠带多值且升序，``legend`` 是 id
  到名称的映射，``frame`` 必须声明，物理 km 与无量纲两种口径。
- ``spatiography_interval_classify`` 对标称状态加对角盒做区间分类，返回
  ``zone_ids_possible`` 与 ``zone_ids_certain`` 双标签，半宽全零时与
  ``spatiography_classify`` 逐位一致。
- ``spatiography_boundaries`` 输出可绘制的边界元素，``state_frame`` 标注数据系。
- ``spatiography_resonance_atlas`` 给共振产品：Gallardo 半宽包络、拱线驻定 loci
  与 vZLK 相图。``vzlk`` 带临界倾角与 vZLK 时间尺度。
- ``spatiography_dynamical_map`` 按六域在 (a/a☾, e) 网格上传播点质量模型，输出
  MEGNO 场与八类宿命场。本例取最小网格，全量制图走 ``scripts/``。

坐标转换
~~~~~~~~

``states`` 与输入逐行对应。``j2000_to_synodic`` 与 ``j2000_to_eppr`` 输出质心
原点、以当刻地月距离为长度单位的无量纲状态，反向转换输出地心 J2000 的 km 与
km/s。
输入 ``times`` 的语义按 ``transform_type`` 区分：会合系与 EPPR 转换用相对
``et0_jd`` 的无量纲时间，``gcrs_to_ebcrs`` 用 JD_TT，``ebcrs_to_gcrs`` 用 JD_TDB。
输出 ``times`` 对会合系、EPPR 与 ``gcrs_to_ebcrs`` 是绝对 JD_TDB，对
``ebcrs_to_gcrs`` 是 JD_TT，本例输入 0 时刻，回传就是 ``et0_jd`` 本身。``details``
给出 ``n_states`` 与请求的 ``et0_jd``。``Facade.valid_ranges`` 无参数，给出各族的
字段区间与离散选项，是构造请求前查约束的权威入口。

失败处理
--------

- 库目录未配置报 ``CATALOG_NOT_CONFIGURED``，记录不存在报 ``RECORD_NOT_FOUND``。
- ``catalog_delete`` 不可撤销，删除前先导出或备份。
- 族生成对不支持的族与字段组合在请求校验阶段拒绝，错误码 ``INVALID_PARAMS``，
  ``message`` 说明不支持的组合与允许的取值。
- ``catalog_sweep`` 的失败点不中断整批，逐点结局可查，``failed`` 非零时按
  ``points`` 里的状态与 ``message`` 定位。
- 分区分析的 ``frame`` 缺省值不存在，必须显式声明。区间分类的半宽为负时请求
  校验拒绝。
- 坐标转换需要内核，内核缺失时报错列出缺少的文件与查找目录。

延伸
----

- 库的族生成与设计链路的衔接见 :doc:`orbit-workflow`。
- 状态三元组与单位口径见 :doc:`concepts`。
- 字段与签名：:doc:`/reference/index`。
