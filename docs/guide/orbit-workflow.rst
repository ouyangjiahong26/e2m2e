任务轨道全流程
==============

目标
----

把设计、预报、保持三步串成一条链：``design_orbit`` 产出标称轨道并入库，
``orbit_propagation`` 在独立力模型下外推任务弧段，``control_orbit`` 用库里那条
记录做保持仿真。设计到保持用 ``input_record_id`` 交接，预报吃设计响应的初值，
状态与配置不靠手工搬。

前置
----

装好 e2m2e 与 SPICE 内核，见 :doc:`getting-started` 前两步。本页要把产物存进
轨道库，需要显式给库目录：

- ``E2M2E_CATALOG_DIR``：库目录，未设置时库操作报 ``CATALOG_NOT_CONFIGURED``。
- ``E2M2E_CATALOG_ENABLED``：任务产物是否自动入库，取 ``1``、``true`` 或
  ``yes`` 打开，缺省关闭。

从源码开发时这一步由 ``make dev`` 完成，内核落在仓库根 ``kernels/``。

代码
----

下面的脚本用临时目录建库，设计、预报、保持三步一次跑完，跑完即弃：

.. code-block:: python

   import tempfile
   from pathlib import Path

   from e2m2e.api import Facade
   from e2m2e.api.config import Config

   catalog_dir = Path(tempfile.mkdtemp(prefix="e2m2e-workflow-"))
   facade = Facade(Config(catalog_dir=str(catalog_dir), catalog_enabled=True))

   nominal = facade.design_orbit(
       orbit_type="halo",
       collinear_point=2,
       amplitude=30000.0,
       epoch=(2024, 1, 1, 0, 0, 0.0),
       duration=36.0 * 86400.0,
       output_step=3600.0,
   )
   print(nominal.status, nominal.record_id)

   propagated = facade.orbit_propagation(
       initial_state=nominal.initial_state,
       epoch="2024-01-01T00:00:00",
       duration=24.0 * 3600.0,
       output_step=600.0,
   )
   print(propagated.status, propagated.n_points, propagated.final_state)

   control = facade.control_orbit(
       input_record_id=nominal.record_id,
       control_mode=1,
       control_interval=5.0,
       feedback_arc=5.0,
       num_controls=6,
       num_monte_carlo=5,
       output_step=3600.0,
       mu=nominal.mu,
   )
   print(control.status, control.cause, control.num_failed)
   print(control.sk_statistic["rows"])
   print(control.record_id)

输出判读
--------

设计
~~~~

``nominal.record_id`` 是入库记录 id，形如
``20261114T234304.761601Z_e1324f03``。开库时设计产物逐条入库，``catalog.db``
只是派生索引，``records/*.json`` 与 ``*.npz`` 才是事实来源。

预报
~~~~

``propagated`` 是 ``PropagationResponse``：

- ``n_points`` 是输出点个数，``final_state`` 是末态 ``[x, y, z, vx, vy, vz]``，
  单位 km 与 km/s。
- ``time_sec`` 与 ``times_jd_tdb`` 是双份时刻，``position_km`` 与
  ``velocity_km_s`` 是 (n, 3) 轨迹，画图、插值与下游交接都用它们。
- 缺省力模型是地球点质量引力加月球与太阳第三体引力。要加球谐、光压与大气，
  传 ``{"version": 1, "forces": [...]}`` 结构的 ``force_config``，或直接复用设计
  响应里的 ``force_config``，示例脚本走的是后者。

保持
~~~~

``control`` 是 ``ControlOrbitResponse``：

- ``input_record_id`` 取设计记录的星历段作标称轨道，站保产物记录自动以
  ``source_record_id`` 指回设计记录，谱系跨进程不断。``control.record_id`` 是
  站保记录 id。
- ``num_failed`` 是蒙特卡洛失败样本数。``sk_statistic["rows"]`` 每行一个样本，
  前两列是总 Δv 与最大单次 Δv，单位 m/s。
- ``maneuvers`` 是逐次机动的时刻与脉冲，键为 ``mjd_tdb`` 与 ``delta_v_mps``。
- ``controlled_ephemeris`` 是受控真实星历，全部样本失败时为 ``None``。

本页参数只用于演示链路：5 个样本、6 个控制点、间隔 5 天，反馈弧段与间隔同长。
工程评估把 ``num_monte_carlo`` 提到 100，把 ``control_interval`` 与 ``num_controls``
按任务弧长放大。控制模式 1 至 6 分别对应目标点宽松与严格、特征点，以及各自的
角动量管理组合。

``feedback_arc`` 缺省 28 天，是目标点模式下预测落点用的反馈弧长，必须落在标称
轨道可传播的范围内。控制间隔短于缺省值时把它压到同一量级，否则单次反馈传播会
因弧段过长失败。

L4/L5 三频李萨如
----------------

L4 与 L5 在纯 CR3BP 下是椭圆型平衡点（地月 μ=0.01215 小于 Routh 临界值 0.0385），
邻域运动是三个不可约频率的叠加：面内短周期 ω_s≈0.9545、面内长周期 ω_l≈0.2982、
垂直 ω_v=1.0，单位 rad/TU，对应周期 28.59、91.50、27.28 天。三频不可约，轨道是
拟周期而不是周期（ADR 0071）。

设计走 ``design_orbit``，与共线点族同一入口：

.. code-block:: python

   from e2m2e.api import Facade

   facade = Facade()
   orbit = facade.design_orbit(
       orbit_type="l4",
       amplitude_in=20000.0,
       amplitude_out=6000.0,
       phase_in=0.0,
       phase_out=0.0,
       duration=180.0 * 86400.0,
       output_step=3600.0,
   )
   print(orbit.status, orbit.correction_iterations, orbit.cr3bp_jacobi)

``amplitude_in`` 是距三角点的面内振幅，按约定各 50% 给短周期与长周期两个模态，
``phase_in`` 同时作用于两者。``amplitude_out`` 是垂直模态振幅，``phase_out`` 只
作用于它。均分是约定，不开放独立模态振幅参数。三频不可约没有闭合周期目标，链路
不做 CR3BP 微分修正，一阶初猜直接作星历固定时刻多重打靶的 patch points，扫描表
上的修正迭代数在 4 到 5 次（ADR 0071）。

设计结果是有限弧长的星历修正，不是长期有界保证。20000 km 面内振幅、6000 km
面外振幅的轨迹相对 L4/L5 的最大偏离随弧长增长：L4 首月约 18000 km，90 天约
41000 km，180 天约 64000 km，730 天约 250000 km，L5 的 180 天弧已达约
132000 km。偏离值按固定平均特征长度换算，星历的会合系位置按逐点瞬时地月距离
归一，换算值与真实距离相比偏低约 5% 到偏高约 8%，只作量级判读。长期驻留要靠
``control_orbit`` 做保持，不能拿长时间自由传播的轨迹当任务轨道。

族生成走 ``orbit_family_generation``，L4/L5 的 lissajous 分支固定面外振幅、扫描
面内振幅：

.. code-block:: python

   family = facade.catalog.orbit_family_generation(
       orbit_type="lissajous",
       libration_point=4,
       amplitude_in_km=20000.0,
       amplitude_out_km=6000.0,
       phase_in=0.0,
       phase_out=0.0,
       n_orbits=6,
   )
   print(family.status, family.generated_members, family.family_id)
   print(family.metadata["mode_frequencies_rad_per_tu"])
   print(family.metadata["boundedness"])

``amplitude_in_km`` 是面内振幅扫描上限，成员从 1/n 线性扫到该值，面内振幅按均分
约定拆给两个面内模态。``amplitude_out_km`` 是全体成员固定的面外振幅。成员由三模态
线性初猜直接作非线性 CR3BP 传播，相对 L4/L5 的最大位置偏离不超过 1.5 倍线性振幅和
才收录，否则以 ``infeasible`` 加 ``constraint_violation`` 软失败并保留已收录成员
（ADR 0074）。族元数据带三个线性频率与有界性口径。

随仓库附带的基线数据 ``baseline-lissajous-l4`` 与 ``baseline-lissajous-l5`` 各
100 名成员，从 data-baseline 分发包解压后显式导入，随后按族与平动点查询：

.. code-block:: python

   from pathlib import Path

   from e2m2e.data.catalog import CatalogStore, import_baseline

   baseline_dir = Path("datasets/catalog_baseline")  # 仓库内基线资产目录，即束目录形态
   print(import_baseline(CatalogStore(catalog_dir), baseline_dir))
   records = facade.catalog.catalog_query(orbit_family="lissajous", libration_point=4)
   print(len(records.records))

振幅包络与收敛域
~~~~~~~~~~~~~~~~

``DesignOrbitRequest.valid_ranges`` 对 ``l4`` 与 ``l5`` 分开声明面内振幅包络，
``l4`` 为 (0, 100000] km，``l5`` 为 (0, 95000] km。``l5`` 的上界是硬性拒绝边界，
超出即 ``INVALID_PARAMS``。边界来自按请求缺省一年时长的修正收敛域粗网格扫描：
``l5`` 在 100000 km 修正收敛后长期传播步长塌缩（``INTEGRATION_FAILED``），
98000 km 仍收敛，上界取 95000 km 的保守圆整值。``amplitude_out`` 沿用全局
(0, 76000] km。族生成的 L4/L5 李萨如包络是 ``l4`` 与 ``l5`` 共用的 (0, 40000] km，
面内与面外都受此约束。

频率谱诊断
~~~~~~~~~~

``examples/main_triangular_lissajous.py`` 对 L4 与 L5 各跑一遍。上半张图是
``design_orbit`` 的 180 天星历修正结果，会合系三维轨迹加三个坐标投影。下半张图
是同一三模态初猜在纯 CR3BP 下传播 730 天的会合系频率谱，面内看 x 分量、面外看
z 分量，并打印三个模态频率的实测值与偏差。

频率结构属于三模态线性叠加本身，用纯 CR3BP 长弧是因为星历修正后的轨迹会随弧长
漂移（上一节），长弧相对瞬时 L4 的漂移会把谱峰淹没。三频不可约在谱上表现为三条
不落在有理倍频关系上的谱线，没有周期闭合也就没有倍频梳。

近 1:1 共振（ω_v 比 ω_s 高 4.77%）是动力学风险，收窄 KAM 收敛域（ADR 0075），
与谱分辨无关：面内两模态都在 x 分量上按频率区分，垂直模态在 z 分量上量测，三者
不在同一张谱上比较。

弧长决定频率分辨率，也决定窗泄漏对峰位的影响。面内长周期峰 ω_l≈0.2982 与零频
只隔约两个频点，弧长不足时窗泄漏把峰位抬偏。实测 L4 的偏差依次为 180 天 +0.17%、
365 天 +0.07%、730 天 +0.02%，L5 为 +0.06%、+0.09%、+0.02%，对应分辨率 0.15、
0.075、0.037 rad/TU。诊断弧缺省 730 天正是为此，脚本对 `--spectrum-days` 设
180 天下限，短于此值面内长周期峰与零频分不开。

三频对象与三维不变环面构造能否统一，结论记在 ADR 0075：可以，以三角点短周期族
为种子在频闪截面上解两个旋转数。该构造留在研究级，不进工具面，也不改变族生成与
设计的包络，详见 :doc:`research-capabilities`。

失败处理
--------

- ``l4`` 与 ``l5`` 的 ``amplitude_in`` 超出各自包络时请求校验直接拒绝，报
  ``INVALID_PARAMS``，``message`` 指出字段与区间。``l5`` 的 95000 km 以上没有
  长期有界证据，不要绕过包络扩大振幅。
- 族生成的面内振幅或面外振幅超出 (0, 40000] km 时同样在请求校验处拒绝，
  ``message`` 指出字段与区间。成员有界性不通过是软失败：状态 ``INFEASIBLE``，
  原因 ``CONSTRAINT_VIOLATION``，已收录成员照常返回。
- 库未配置：任何库操作报 ``CATALOG_NOT_CONFIGURED``。把 ``E2M2E_CATALOG_DIR``
  指向可写目录，或在 ``Config`` 里给 ``catalog_dir``。
- 记录不存在：``record_id`` 拼错或记录被删时 ``catalog_get`` 与 ``control_orbit``
  报 ``RECORD_NOT_FOUND``，先 ``catalog_query`` 查一遍。
- 传播在算法层遇到步长塌缩等确定性失败时抛 ``PropagationFailure``，
  ``Facade`` 边界把它改写成 ``OrbitError``，错误码 ``PROPAGATION_FAILED``，
  ``details`` 带传播诊断字段。
- 保持不可行时返回状态三元组，``INFEASIBLE`` 或 ``FAILED`` 配原因码与
  ``message``，``num_failed`` 统计失败样本数。反馈弧段超出可传播范围时抛
  ``CONTROL_FAILED``，``message`` 带失败样本的状态与弧长，按上一节把
  ``feedback_arc`` 收到控制间隔同量级。
- 三个工具都是同步调用。经 MCP、CLI 或 sidecar 调用时，长任务走 worker 子进程，
  取消是 kill 子进程，不占调用方进程。

延伸
----

- 路径设计示例：``examples/main_design.py``、``examples/main_propagate.py``、
  ``examples/main_control.py``。
- L4/L5 三频李萨如的三维轨迹、投影与频率谱诊断：
  ``examples/main_triangular_lissajous.py``。
- 库的八类工具与分区分析：:doc:`catalog-and-spatiography`。
- 字段与签名：:doc:`/reference/index`。
