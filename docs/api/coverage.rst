文档覆盖面与收录范围
====================

本页是文档站的覆盖审计：说明自动 API 参考收录什么，再逐个列出
``tool_inventory(Facade())`` 的工具与 ``e2m2e.algorithm`` 下的公开包，标明
各项属于对外文档、内部能力还是既有页面覆盖，以及对应页面在哪。

本页留在仓库、不作为站点页面（ADR 0073 决策 1），读者是维护者。文中路径
相对仓库根，下文表格里 ``docs/`` 下的路径都在站上，``examples/`` 下的是仓库
脚本。

收录范围
--------

自动 API 参考由 sphinx-autoapi 静态解析源码生成，收录 ``e2m2e`` 下除下列
路径以外的模块，含接口层、数值门面、契约模块、日志工具与算法层。algorithm
层入站是 ADR 0073 决策 4 的结果：``autoapi_options`` 关闭 imported-members
后，包级重导出不再与定义模块各注册一份，重复对象描述与歧义交叉引用也随之
消除。

以下路径不收录：

- ``e2m2e/data/*`` 与 ``e2m2e/data/kernels/*``。前者是常数、内核、帧与轨道
  库的数据层，后者是无 ``__init__.py`` 的隐式命名空间子包，autoapi 的模块名
  推导在其下截断出错。
- ``e2m2e/mbse/*``。独立的系统工程模型子系统，不在调用链上。它的受管产物提交在
  ``docs/reference/mbse/generated``，由 ``make mbse`` 生成，不作为站点页面。
- ``e2m2e/_rust_abi.py``。由 ``build.rs`` 按 ``abi-version.txt`` 生成并入库的
  常量模块，随 wheel 分发。

模型字段的单位、取值与缺省值由 ``docs/_ext/e2m2e_docs.py`` 在构建期静态
解析 ``e2m2e/api/models`` 的 AST 后注入生成页，构建机不导入模型。字段描述
同时是参考层、CLI ``--help`` 与 MCP schema 的来源，非空由
``tests/_meta/test_request_field_descriptions.py`` 守护。

手写页面中经 ``exclude_patterns`` 移出站点的有 ``docs/release.rst``、
``docs/contrib.rst`` 与本页，目录有 ``docs/adr/``、``docs/agents/`` 与
``docs/plans/``。文件都留在仓库，只是不生成页面。

构建门禁
--------

master 推送的 ``pages`` 作业构建后部署到 Jihulab Pages。合并请求里同样执行
一次零告警构建（``sphinx -W --keep-going``），页面破损在合并前暴露，本地
等价命令是 ``make docs``。docutils 告警按路径收口：``e2m2e_docs`` 扩展只
丢弃 ``docs/autoapi/`` 下生成页的告警，手写页面的缺陷照常报告。

两项相关决策记在这里。其一，对外承诺的算法能力限定为不变环面、邻域相对
运动与编队设计、轨道分类三块，其余算法包按既有页面覆盖或内部能力处理，
归类见下表。其二，文档构建进入合并请求门禁，代价是每个合并请求多一次文档
依赖安装与构建。

工具面覆盖
----------

工具名与参数模型以 ``tool_inventory(Facade())`` 为准，共 22 个，分属
``Facade``、``Catalog``、``Spatiography`` 三个暴露类。

.. list-table:: 工具面文档覆盖
   :header-rows: 1
   :widths: 24 12 64

   * - 工具
     - 暴露类
     - 文档去处
   * - ``design_orbit``
     - ``Facade``
     - ``docs/guide/orbit-workflow.rst``，``docs/reference/facade.rst``，
       ``examples/main_design.py``
   * - ``orbit_propagation``
     - ``Facade``
     - ``docs/guide/orbit-workflow.rst``，``docs/reference/facade.rst``，
       ``examples/main_propagate.py``
   * - ``control_orbit``
     - ``Facade``
     - ``docs/guide/orbit-workflow.rst``，``docs/reference/facade.rst``，
       ``examples/main_control.py``
   * - ``transfer_design``
     - ``Facade``
     - ``docs/guide/transfer-design.rst``，``docs/reference/facade.rst``，
       ``examples/main_transfer.py``
   * - ``mission_architecture_search``
     - ``Facade``
     - ``docs/guide/transfer-design.rst``，``docs/reference/facade.rst``
   * - ``low_thrust_preliminary``
     - ``Facade``
     - ``docs/guide/transfer-design.rst``，``docs/reference/facade.rst``
   * - ``spacetime_transform``
     - ``Facade``
     - ``docs/guide/catalog-and-spatiography.rst``，``docs/reference/facade.rst``
   * - ``valid_ranges``
     - ``Facade``
     - ``docs/guide/orbit-workflow.rst`` 的振幅包络与收敛域节、
       ``docs/guide/catalog-and-spatiography.rst`` 的族包络说明，
       ``docs/reference/facade.rst``
   * - ``orbit_family_generation``
     - ``Catalog``
     - ``docs/guide/catalog-and-spatiography.rst``，``docs/reference/catalog.rst``
   * - ``catalog_query``
     - ``Catalog``
     - ``docs/guide/catalog-and-spatiography.rst``，``docs/reference/catalog.rst``
   * - ``catalog_get``
     - ``Catalog``
     - ``docs/guide/catalog-and-spatiography.rst``，``docs/reference/catalog.rst``
   * - ``catalog_tag``
     - ``Catalog``
     - ``docs/guide/catalog-and-spatiography.rst``，``docs/reference/catalog.rst``
   * - ``catalog_export``
     - ``Catalog``
     - ``docs/guide/catalog-and-spatiography.rst``，``docs/reference/catalog.rst``
   * - ``catalog_delete``
     - ``Catalog``
     - ``docs/guide/catalog-and-spatiography.rst``，``docs/reference/catalog.rst``
   * - ``catalog_sweep``
     - ``Catalog``
     - ``docs/guide/catalog-and-spatiography.rst``，``docs/reference/catalog.rst``
   * - ``catalog_terminology``
     - ``Catalog``
     - ``docs/guide/catalog-and-spatiography.rst``，``docs/reference/catalog.rst``
   * - ``spatiography_scales``
     - ``Spatiography``
     - ``docs/guide/catalog-and-spatiography.rst``，
       ``docs/reference/spatiography.rst``
   * - ``spatiography_classify``
     - ``Spatiography``
     - ``docs/guide/catalog-and-spatiography.rst``，
       ``docs/reference/spatiography.rst``
   * - ``spatiography_interval_classify``
     - ``Spatiography``
     - ``docs/guide/catalog-and-spatiography.rst``，
       ``docs/reference/spatiography.rst``
   * - ``spatiography_boundaries``
     - ``Spatiography``
     - ``docs/guide/catalog-and-spatiography.rst``，
       ``docs/reference/spatiography.rst``
   * - ``spatiography_resonance_atlas``
     - ``Spatiography``
     - ``docs/guide/catalog-and-spatiography.rst``，
       ``docs/reference/spatiography.rst``
   * - ``spatiography_dynamical_map``
     - ``Spatiography``
     - ``docs/guide/catalog-and-spatiography.rst``，
       ``docs/reference/spatiography.rst``

算法层覆盖
----------

列出 ``e2m2e.algorithm`` 下带公开 ``__all__`` 的包，以及有公开定义的独立
模块。符号数取 ``__all__`` 的条目数，没有 ``__all__`` 的模块取公开定义数，
随版本变化，只用来说明规模。

归类回答的是文档承诺，不是导入可见性。标为内部能力的包仍可 import，只是
不承诺接口稳定，也不为它写使用文档。既有页面覆盖指该能力在指南层页面或
示例脚本里有调用方文档，不要求页面出现包名。

.. list-table:: 算法层文档覆盖
   :header-rows: 1
   :widths: 28 12 16 44

   * - 包或模块
     - 符号数
     - 归类
     - 去处
   * - ``torus``
     - 18
     - 对外文档
     - ``docs/reference/algorithm.rst`` 与 ``docs/guide/research-capabilities.rst``，
       示例 ``examples/main_torus.py``、``examples/main_torus_3d.py``、
       ``examples/main_formation.py``
   * - ``proximity``
     - 36
     - 对外文档
     - ``docs/reference/algorithm.rst`` 与 ``docs/guide/research-capabilities.rst``，
       示例 ``examples/main_formation.py``
   * - ``orbit_taxonomy``
     - 11
     - 对外文档
     - ``docs/reference/algorithm.rst`` 与 ``docs/guide/research-capabilities.rst``，
       示例 ``examples/main_taxonomy.py``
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
     - ``docs/guide/catalog-and-spatiography.rst`` 的坐标转换节
   * - ``design``
     - 6
     - 既有页面覆盖
     - ``docs/guide/orbit-workflow.rst``，示例 ``examples/main_design.py``
   * - ``dynamics``
     - 13
     - 既有页面覆盖
     - ``docs/guide/research-capabilities.rst``，示例 ``examples/main_torus.py``、
       ``examples/main_formation.py`` 以 ``CR3BPDynamics`` 参数形式使用
   * - ``family``
     - 54
     - 既有页面覆盖
     - ``docs/guide/catalog-and-spatiography.rst``，示例 ``examples/main_design.py``
   * - ``family.orbits``
     - 30
     - 既有页面覆盖
     - ``docs/guide/orbit-workflow.rst``
   * - ``family.strategies``
     - 13
     - 内部能力
     - 族行走策略，由族生成入口内部使用
   * - ``forces``
     - 23
     - 既有页面覆盖
     - ``docs/guide/orbit-workflow.rst`` 的 ``force_config`` 说明
   * - ``solver``
     - 8
     - 内部能力
     - 打靶与微分修正内核，由设计入口内部使用
   * - ``spatiography``
     - 89
     - 既有页面覆盖
     - ``docs/guide/catalog-and-spatiography.rst``
   * - ``station_keeping``
     - 24
     - 既有页面覆盖
     - ``docs/guide/orbit-workflow.rst``，示例 ``examples/main_control.py``
   * - ``transfer``
     - 129
     - 既有页面覆盖
     - ``docs/guide/transfer-design.rst``，示例 ``examples/main_transfer.py``
   * - ``transfer.multisegment``
     - 13
     - 内部能力
     - 多段装配内核，经 ``transfer`` 层公共名转出，对外入口是 ``transfer_design``
   * - ``propagation``
     - 3
     - 既有页面覆盖
     - ``docs/guide/orbit-workflow.rst``
   * - ``elements``
     - 2
     - 内部能力
     - 设计侧的椭圆冻结轨道与分类学类别分支共用，由 ``design`` 与
       ``orbit_taxonomy`` 内部使用
   * - ``catalog_sweep``
     - 3
     - 既有页面覆盖
     - ``docs/guide/catalog-and-spatiography.rst``
   * - ``results``
     - 8 个公开定义
     - 内部能力
     - 结果容器类型，随各入口的返回对象说明
