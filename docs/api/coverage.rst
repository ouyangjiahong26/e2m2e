文档覆盖面与收录范围
====================

本页是文档站的覆盖审计：说明自动 API 参考收录什么，再逐个列出
``tool_inventory(Facade())`` 的工具与 ``e2m2e.algorithm`` 下的公开包，标明
各项属于对外文档、内部能力还是既有页面覆盖，以及对应页面在哪。

收录范围
--------

自动 API 参考由 sphinx-autoapi 静态解析源码生成，收录接口层、数值门面、
契约模块与日志工具：``e2m2e.api``、``e2m2e.integrators``、``e2m2e.status``、
``e2m2e.exceptions``、``e2m2e.spice_ext``、``e2m2e.tools``。

以下路径不收录：

- ``e2m2e/algorithm/*`` 与 ``e2m2e/data/*``。跨模块重导出让 autoapi 的纯
  rst 渲染产生数百条结构告警与对象重复注册（#651）。算法层改用手写参考页
  :doc:`algorithm`，签名与字段表述仍以源码 docstring 为准。
- ``e2m2e/mbse/*``。独立的系统工程模型子系统，不在调用链上。它的受管产物提交在
  ``docs/reference/mbse/generated``，由 ``make mbse`` 生成，不作为站点页面。
- ``e2m2e/_rust_abi.py``。由 ``build.rs`` 按 ``abi-version.txt`` 生成并入库的
  常量模块，随 wheel 分发。
- ``docs/adr/``、``docs/agents/``、``docs/plans/``。决策快照与内部流程说明，
  不作为站点页面。

构建门禁
--------

master 推送的 ``pages`` 作业构建后部署到 Jihulab Pages。合并请求里同样执行
一次零告警构建（``sphinx -W --keep-going``），页面破损在合并前暴露，本地
等价命令是 ``make docs``。

三项相关决策记在这里。其一，算法层与数据层维持不自动收录，改用手写参考页
补足入口说明，避免为消除声明偏差而引入 #651 的告警与重复注册。其二，对外
承诺的算法能力限定为不变环面、邻域相对运动与编队设计、轨道分类三块，其余
算法包按既有页面覆盖或内部能力处理，归类见下表。其三，文档构建进入合并
请求门禁，代价是每个合并请求多一次文档依赖安装与构建。

工具面覆盖
----------

工具名与参数模型以 ``tool_inventory(Facade())`` 为准，共 22 个，分属
``Facade``、``Catalog``、``Spatiography`` 三个暴露类。

.. list-table:: 工具面文档覆盖
   :header-rows: 1
   :widths: 26 14 60

   * - 工具
     - 暴露类
     - 文档去处
   * - ``design_orbit``
     - ``Facade``
     - 教程 :doc:`/tutorials/orbit-design`，示例 :doc:`/examples/design`
   * - ``orbit_propagation``
     - ``Facade``
     - 教程 :doc:`/tutorials/orbit-propagation`，示例 :doc:`/examples/propagate`
   * - ``control_orbit``
     - ``Facade``
     - 教程 :doc:`/tutorials/station-keeping`，示例 :doc:`/examples/control`
   * - ``transfer_design``
     - ``Facade``
     - 教程 :doc:`/tutorials/transfer-design`，示例 :doc:`/examples/transfer`
   * - ``mission_architecture_search``
     - ``Facade``
     - 教程 :doc:`/tutorials/mga-low-thrust`
   * - ``low_thrust_preliminary``
     - ``Facade``
     - 教程 :doc:`/tutorials/mga-low-thrust`
   * - ``spacetime_transform``
     - ``Facade``
     - 教程 :doc:`/tutorials/spacetime-transform`
   * - ``valid_ranges``
     - ``Facade``
     - 教程 :doc:`/tutorials/orbit-design` 的参数约束段
   * - ``orbit_family_generation``
     - ``Catalog``
     - 教程 :doc:`/tutorials/orbit-catalog`
   * - ``catalog_query``
     - ``Catalog``
     - 教程 :doc:`/tutorials/orbit-catalog`
   * - ``catalog_get``
     - ``Catalog``
     - 教程 :doc:`/tutorials/orbit-catalog`
   * - ``catalog_tag``
     - ``Catalog``
     - 教程 :doc:`/tutorials/orbit-catalog`
   * - ``catalog_export``
     - ``Catalog``
     - 教程 :doc:`/tutorials/orbit-catalog`
   * - ``catalog_delete``
     - ``Catalog``
     - 教程 :doc:`/tutorials/orbit-catalog`
   * - ``catalog_sweep``
     - ``Catalog``
     - 教程 :doc:`/tutorials/orbit-catalog`
   * - ``catalog_terminology``
     - ``Catalog``
     - 教程 :doc:`/tutorials/orbit-catalog`
   * - ``spatiography_scales``
     - ``Spatiography``
     - 教程 :doc:`/tutorials/spatiography`
   * - ``spatiography_classify``
     - ``Spatiography``
     - 教程 :doc:`/tutorials/spatiography`
   * - ``spatiography_interval_classify``
     - ``Spatiography``
     - 教程 :doc:`/tutorials/spatiography`
   * - ``spatiography_boundaries``
     - ``Spatiography``
     - 教程 :doc:`/tutorials/spatiography`
   * - ``spatiography_resonance_atlas``
     - ``Spatiography``
     - 教程 :doc:`/tutorials/spatiography`
   * - ``spatiography_dynamical_map``
     - ``Spatiography``
     - 教程 :doc:`/tutorials/spatiography`

算法层覆盖
----------

列出 ``e2m2e.algorithm`` 下带公开 ``__all__`` 的包，以及有公开定义的独立
模块。符号数取 ``__all__`` 的条目数，没有 ``__all__`` 的模块取公开定义数，
随版本变化，只用来说明规模。

归类回答的是文档承诺，不是导入可见性。标为内部能力的包仍可 import，只是
不承诺接口稳定，也不为它写使用文档。既有页面覆盖指该能力在对应教程或示例
里有调用方文档，不要求页面出现包名。

.. list-table:: 算法层文档覆盖
   :header-rows: 1
   :widths: 30 12 16 42

   * - 包或模块
     - 符号数
     - 归类
     - 去处
   * - ``torus``
     - 18
     - 对外文档
     - :doc:`algorithm`，示例 :doc:`/examples/torus`、:doc:`/examples/torus-3d`、
       :doc:`/examples/formation`
   * - ``proximity``
     - 36
     - 对外文档
     - :doc:`algorithm`，示例 :doc:`/examples/formation`
   * - ``orbit_taxonomy``
     - 11
     - 对外文档
     - :doc:`algorithm`，示例 :doc:`/examples/taxonomy`
   * - ``normal_form``
     - 2
     - 内部能力
     - 术语表“标准形”，不写使用文档
   * - ``normal_form.coord_trans``
     - 15
     - 内部能力
     - 术语表“标准形”，不写使用文档
   * - ``levelset``
     - 2
     - 内部能力
     - 术语表“水平集值函数”，不写使用文档
   * - ``manifold``
     - 6
     - 内部能力
     - 术语表“不变流形”，不写使用文档
   * - ``stability``
     - 13
     - 内部能力
     - 术语表“稳定性指数”，不写使用文档
   * - ``coordinate``
     - 34
     - 既有页面覆盖
     - 教程 :doc:`/tutorials/spacetime-transform`
   * - ``design``
     - 6
     - 既有页面覆盖
     - 教程 :doc:`/tutorials/orbit-design`，示例 :doc:`/examples/design`
   * - ``dynamics``
     - 13
     - 既有页面覆盖
     - 示例 :doc:`/examples/torus`、:doc:`/examples/formation` 以
       ``CR3BPDynamics`` 参数形式使用
   * - ``family``
     - 54
     - 既有页面覆盖
     - 教程 :doc:`/tutorials/orbit-catalog`，示例 :doc:`/examples/design`
   * - ``family.orbits``
     - 30
     - 既有页面覆盖
     - 教程 :doc:`/tutorials/orbit-design`
   * - ``family.strategies``
     - 13
     - 内部能力
     - 族行走策略，由族生成入口内部使用
   * - ``forces``
     - 23
     - 既有页面覆盖
     - 教程 :doc:`/tutorials/orbit-propagation` 的 ``force_config`` 说明
   * - ``solver``
     - 8
     - 内部能力
     - 打靶与微分修正内核，由设计入口内部使用
   * - ``spatiography``
     - 89
     - 既有页面覆盖
     - 教程 :doc:`/tutorials/spatiography`
   * - ``station_keeping``
     - 24
     - 既有页面覆盖
     - 教程 :doc:`/tutorials/station-keeping`，示例 :doc:`/examples/control`
   * - ``transfer``
     - 129
     - 既有页面覆盖
     - 教程 :doc:`/tutorials/transfer-design`，示例 :doc:`/examples/transfer`
   * - ``transfer.multisegment``
     - 13
     - 内部能力
     - 多段装配内核，经 ``transfer`` 层公共名转出，对外入口是 ``transfer_design``
   * - ``propagation``
     - 3
     - 既有页面覆盖
     - 教程 :doc:`/tutorials/orbit-propagation`
   * - ``elements``
     - 2
     - 内部能力
     - 设计侧的椭圆冻结轨道与分类学类别分支共用，由 ``design`` 与
       ``orbit_taxonomy`` 内部使用
   * - ``catalog_sweep``
     - 3
     - 既有页面覆盖
     - 教程 :doc:`/tutorials/orbit-catalog`
   * - ``results``
     - 8 个公开定义
     - 内部能力
     - 结果容器类型，随各入口的返回对象说明
