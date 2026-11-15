转移设计
========

目标
----

完成三类转移任务：``transfer_design`` 的脉冲、借力与参数化转移，
``mission_architecture_search`` 的多段架构搜索，``low_thrust_preliminary`` 的低推力
预设计。三种工具各答一个问题，选哪个由任务处在哪个阶段决定。

前置
----

装好 e2m2e 与 SPICE 内核。``hohmann`` 是地心惯性系的两体几何，不需要内核。
``lunar_gravity_assist`` 与 ``weak_stability_boundary`` 需要会合系目标星历，多段
架构搜索的 GM 与天体状态取自内核。低推力预设计的 ``conic`` 档不需要内核。

代码
----

``transfer_design`` 按 ``transfer_type`` 分五种。``hohmann`` 与 ``low_thrust``
接收地心惯性状态，``lunar_gravity_assist`` 与 ``weak_stability_boundary`` 要求
会合系目标星历，``patched_conic`` 用月心 B 平面或双曲渐近线参数化目标。

.. list-table::
   :header-rows: 1
   :widths: 22 36 42

   * - 类型
     - 额外输入
     - 适用
   * - ``hohmann``
     - ``target_orbit_radius_km`` 与 ``tof_range``
     - 两体直接转移，用于快速估量
   * - ``lunar_gravity_assist``
     - 会合系 ``target_ephemeris`` 与 ``lga_search_params``
     - 借月球引力改变到达几何
   * - ``weak_stability_boundary``
     - 会合系 ``target_ephemeris`` 与 ``wsb_search_params``
     - 弱稳定边界低能捕获
   * - ``low_thrust``
     - ``engine_config`` 与 ``initial_mass``
     - 连续小推力，Q-law 分段
   * - ``patched_conic``
     - ``bplane_target`` 或 ``departure_asymptote``，配 ``tof_range``
     - 月心 B 平面或双曲渐近线参数化目标

``lunar_gravity_assist`` 与 ``weak_stability_boundary`` 的 ``target_ephemeris`` 要
会合系物理单位状态（km、km/s），编排器随后再除以单位做无量纲化。设计响应里的
``states`` 是无量纲会合系状态，按固定长度单位 384400 km 与速度单位 1.0245 km/s
换算后即可传入。坐标转换的 ``j2000_to_synodic`` 输出同样无量纲，但它的长度单位是
当刻地月距离，速度单位是该长度与特征时间之比，两者都随历元变化，不是固定的
384400 km 与 1.0245 km/s。构造目标星历时用设计响应的 ``states``，两套无量纲口径
不要混用。

脉冲转移，以霍曼最小调用入门：

.. code-block:: python

   from e2m2e.api import Facade

   facade = Facade()
   result = facade.transfer_design(
       transfer_type="hohmann",
       tli_epoch="2027-08-02T00:00:00",
       target_orbit_radius_km=384400.0,
       tof_range=[4.0, 6.0],
   )
   print(result.status, result.cause, result.message)
   print(result.transfer_type, result.delta_v)
   for event in result.maneuver_events:
       print(event.kind, round(event.t_sec / 86400.0, 2), round(event.dv_km_s, 4))

多段借力架构搜索，在给定天体序列上做网格 Lambert：

.. code-block:: python

   from e2m2e.api import Facade

   result = Facade().mission_architecture_search(
       body_sequence=["EARTH", "VENUS"],
       launch_window=[2470541.5, 2470543.5],
       launch_window_step_days=1.0,
       leg_tof_ranges=[[100.0, 110.0]],
       leg_tof_step_days=5.0,
       min_flyby_pericenter_km=[],
       top_n=3,
   )
   print(result.status, result.cause, len(result.candidates))
   for candidate in result.candidates:
       print(candidate.launch_epoch_jd_tdb, candidate.total_delta_v_km_s)

低推力预设计，二体档加 Edelbaum 初猜：

.. code-block:: python

   import math

   from e2m2e.api import Facade
   from e2m2e.data.constants import AU_KM, Datum

   mu_sun = Datum.DE440.sun_gm
   r1, r2 = AU_KM, 1.5 * AU_KM
   v1, v2 = math.sqrt(mu_sun / r1), math.sqrt(mu_sun / r2)
   tof = math.pi * math.sqrt(((r1 + r2) / 2.0) ** 3 / mu_sun)

   result = Facade().low_thrust_preliminary(
       backend="conic",
       departure_state=[r1, 0.0, 0.0, 0.0, v1, 0.0],
       nodes=[{"kind": "rendezvous", "state": [-r2, 0.0, 0.0, 0.0, -v2, 0.0]}],
       leg_tofs_s=[tof],
       mu_km3_s2=mu_sun,
       initial_mass_kg=1000.0,
       propulsion={"isp_s": 3000.0, "t_max_n": 5.0},
       n_segments=6,
       guess="edelbaum",
   )
   print(result.status, result.delta_v_total_km_s, result.fuel_kg, result.n_iter)

输出判读
--------

``transfer_design`` 的返回按转移类型给不同字段，共有的几项固定：

- ``delta_v`` 是总特征速度，单位 km/s。``maneuver_events`` 是结构化机动事件，
  按 ``t_sec`` 升序，``kind`` 是事件类型，``dv_km_s`` 是该次脉冲。
- ``trajectory`` 与 ``trajectory_times`` 是转移轨迹，会合旋转系、质心原点、
  物理 km 与 km/s。``trajectory_gcrs_km`` 是并行的惯性几何段，共享时刻序列。
  ``state_frame`` 标注轨迹所在系。
- ``top_n`` 打开 top-N 候选契约后，``candidates`` 按上报 Δv 升序列出。

``mission_architecture_search`` 的 ``candidates`` 每项是 ``MgaChainCandidate``：
``launch_epoch_jd_tdb`` 是出发历元，``leg_tofs_days`` 是逐段时间，
``departure_v_inf_km_s`` 与 ``arrival_v_inf_km_s`` 是首末段双曲余速，
``total_delta_v_km_s`` 是整条链的脉冲总量。``flybys`` 给出各借力点的双曲余速、
转角、近心点半径、借力前后的日心 Tisserand 参数。

多段链在上面的调用上叠加维度：``body_sequence`` 每多一个天体，``leg_tof_ranges``
多一段，``min_flyby_pericenter_km`` 给中间天体各一项。相邻两段在该天体的双曲余速
按 ``v_inf_match_tol_km_s`` 匹配，窗口内没有可闭合的链时返回 ``INFEASIBLE``，
候选为空。借力约束在搜索阶段按容差剔除格点，不回填判定结果。

``low_thrust_preliminary`` 的返回是按段的结果：``delta_v_total_km_s`` 是总脉冲，
``fuel_kg`` 与 ``final_mass_kg`` 是质量预算，``legs`` 给 ``impulses_km_s``、
``impulse_times_s``、``node_times_s``、``matchpoint_residual``，``n_iter`` 是
SLSQP 迭代次数。``n_segments`` 是每段的等分中冲量段数，段数越多离散误差越小，
NLP 也越难收敛。

失败处理
--------

- 搜索类类型不可行时不抛异常，返回 ``INFEASIBLE`` 等状态，用三元组判断。
- 序列长度与区间长度对不上时请求校验直接拒绝，返回 ``INVALID_PARAMS``。``body_sequence``
  比 ``leg_tof_ranges`` 多一，``min_flyby_pericenter_km`` 比天体序列少二。
- 会合系目标按代码一节的单位口径构造，直接用坐标转换的无量纲输出会让目标态几何
  不对。``target_ephemeris`` 收 ``ndarray``（n, 6）、``NominalOrbit`` 或
  ``EphemerisTable``，后两者按其中的数值原样取用，不做系转换，传二维 list 会报
  ``TRANSFER_FAILED``。
- 低推力不收敛或约束冲突返回状态三元组，``message`` 说明结局，不抛异常。
- 标记为长任务的工具以 ``tool_inventory(Facade())`` 的 ``long_running`` 字段为准。
  经 MCP、CLI 或 sidecar 调用时它们跑在 worker 子进程里，取消即 kill 子进程，
  进度回调形状为 ``cb(fraction, message)``。

延伸
----

- 二体 Lambert 底层入口 ``e2m2e.algorithm.transfer.solve_lambert`` 见
  ``examples/main_transfer.py``。
- 完整转移示例脚本：``examples/main_transfer.py``。
- 字段与签名：:doc:`/reference/index`。
