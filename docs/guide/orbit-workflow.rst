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

失败处理
--------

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
- 库的八类工具与分区分析：:doc:`catalog-and-spatiography`。
- 字段与签名：:doc:`/reference/index`。
