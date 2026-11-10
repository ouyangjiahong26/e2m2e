多借力架构搜索与低推力预设计
============================

目标
----

用 ``Facade.mission_architecture_search`` 在给定天体序列上做多段 Lambert 网格
搜索，返回前 N 条候选链。用 ``Facade.low_thrust_preliminary`` 对一条多段低推力
转移做 Sims-Flanagan 中冲量直接法预设计，拿到逐段脉冲、末端精度与质量预算。

前置
----

- 装好 e2m2e。
- 多借力搜索需要 SPICE 内核，行星 GM 与天体状态都取自星历。发射窗口可给两个
  JD_TDB 数或两个 ISO 日期字符串，两者都要求内核目录可用。
- 低推力预设计用 ``backend="conic"`` 二体档时不需要内核。``ephemeris`` 档需要。

多借力架构搜索
--------------

.. code-block:: python

   from e2m2e.api import Facade

   facade = Facade()

   result = facade.mission_architecture_search(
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

``body_sequence`` 的长度比 ``leg_tof_ranges`` 多一，前者是天体链，后者是逐段
转移时间窗口。``min_flyby_pericenter_km`` 的长度是天体序列长度减二，两体链给空表，三体链
给一项，长度不符会被请求校验拒绝。
``launch_window`` 接受两个 JD_TDB 数或两个 ISO 日期字符串。

``result.candidates`` 每项是 ``MgaChainCandidate``：``launch_epoch_jd_tdb`` 是
出发历元，``leg_tofs_days`` 是逐段时间，``departure_v_inf_km_s`` 与
``arrival_v_inf_km_s`` 是首末段双曲余速，``total_delta_v_km_s`` 是链的总
脉冲量。``flybys`` 给出各借力点的双曲余速、转角、近心点半径，以及借力前后
的日心 Tisserand 参数，约束在搜索阶段按容差剔除格点，不回填判定结果。

低推力预设计
------------

下面是一条 1 AU 到 1.5 AU 的会合转移，二体档，Edelbaum 初猜加热启动：

.. code-block:: python

   import math

   from e2m2e.api import Facade
   from e2m2e.data.constants import AU_KM, Datum

   mu_sun = Datum.DE440.sun_gm
   au = AU_KM
   r1, r2 = au, 1.5 * au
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

   print(result.status, result.delta_v_total_km_s, result.fuel_kg)

``departure_state`` 与各 ``nodes`` 的状态在地心或日心惯性系下给出，单位 km、
km/s，位置与速度按同一原点。``n_segments`` 是每段的等分中冲量段数，段数越多
离散误差越小，NLP 也越难收敛。同一算例在缺省 20 段时不收敛或不可行，6 段时
收敛，示例取 6 段并给 Edelbaum 初猜。

``result`` 是 ``LowThrustPreliminaryResponse``：``delta_v_total_km_s`` 是总
脉冲，``fuel_kg`` 与 ``final_mass_kg`` 是质量预算，``objective_value`` 与
``cost`` 是所选成本函数的值与名称，``n_iter`` 是 SLSQP 迭代次数。逐段结果在
``legs``，给出 ``impulses_km_s`` 与 ``impulse_times_s``、节点时刻
``node_times_s``、前向与后向传播状态以及 ``matchpoint_residual``。

不可行与不收敛以状态三元组返回，``message`` 说明约束冲突或迭代结局，不抛
异常。

延伸
----

- CLI：``e2m2e mission-architecture-search --help`` 与
  ``e2m2e low-thrust-preliminary --help``。MCP 工具名同接口方法名。
- 多段目标转移的脉冲类方法见 :doc:`transfer-design`。
