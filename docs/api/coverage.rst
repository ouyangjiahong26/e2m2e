文档覆盖面与收录范围
====================

本页记录文档站的覆盖范围，读者是维护者。站点源码在 ``docs/``，构建配置在
``docs/.vuepress/``，参考层生成脚本是 ``scripts/gen_docs.py``。文中路径相对
仓库根。

站点结构
--------

手写页面在 ``docs/guide/``，按任务组织：

- 安装、快速开始、概念与约定。
- 轨道设计、星历传播、轨道保持、转移设计。
- 轨道库、空间分区、坐标转换。
- 调用方式、研究级能力、排错。

首页是 ``docs/index.md``，参考入口是 ``docs/reference/index.md``。术语表由
``GLOSSARY.md`` 在构建前生成到 ``docs/glossary.md``，仓库根的术语表是唯一
来源。

参考层收录范围
--------------

``scripts/gen_docs.py`` 用 AST 静态解析 ``e2m2e/``，每个模块生成一个
Markdown 页面，写入 ``docs/reference/api/``。页面渲染真实签名、类与函数
docstring，以及 Pydantic 字段的名称、类型、缺省值与
``Field(description=...)`` 文本。构建机不导入项目本体。

以下路径不收录：

- ``e2m2e/data/*`` 与 ``e2m2e/data/kernels/*``：常数、内核、帧与轨道库的
  数据层，参考层不面向调用方。
- ``e2m2e/mbse/*``：独立的系统工程模型子系统，不在调用链上。受管生成文件在
  ``docs/reference/mbse/generated``，由 ``make mbse`` 生成，不作为站点页面。
- ``e2m2e/_rust_abi.py``：由 ``build.rs`` 生成的常量模块。

字段描述同时是参考层、CLI ``--help`` 与 MCP schema 的来源，非空由
``tests/_meta/test_request_field_descriptions.py`` 守护，静态可解析由
``tests/_meta/test_gen_docs.py`` 守护。

不进站点的维护者文档是 ``docs/release.rst``、``docs/contrib.rst``、本页，
目录有 ``docs/adr/``、``docs/agents/`` 与 ``docs/plans/``。它们在
``docs/.vuepress/config.ts`` 的 ``pagePatterns`` 里排除。

构建门禁
--------

master 推送的 ``build-docs`` 作业生成 ``public/`` 站点文件，再由 ``deploy-docs``
同步到内部站点。实例未启用 GitLab Pages，不再有 Pages 站点。合并请求里
``docs-check`` 执行同一套命令，页面破损在合并前暴露。本地等价命令是
``make docs``。

构建分三步：``scripts/gen_docs.py`` 生成参考层与术语表，``npm ci`` 按
``docs/package-lock.json`` 安装依赖，``npm run build`` 输出到 ``public/``。
文档构建不安装项目本体、Rust 或 SPICE。

工具面覆盖
----------

工具名与参数模型以 ``tool_inventory(Facade())`` 为准，共 22 个，分属
``Facade``、``Catalog`` 与 ``Spatiography``。

.. list-table:: 工具面文档覆盖
   :header-rows: 1
   :widths: 34 16 50

   * - 工具
     - 暴露类
     - 指南页
   * - ``design_orbit``
     - ``Facade``
     - ``docs/guide/orbit-design.md``
   * - ``control_orbit``
     - ``Facade``
     - ``docs/guide/station-keeping.md``
   * - ``transfer_design``
     - ``Facade``
     - ``docs/guide/transfer.md``
   * - ``mission_architecture_search``
     - ``Facade``
     - ``docs/guide/transfer.md``
   * - ``low_thrust_preliminary``
     - ``Facade``
     - ``docs/guide/transfer.md``
   * - ``orbit_propagation``
     - ``Facade``
     - ``docs/guide/propagation.md``
   * - ``spacetime_transform``
     - ``Facade``
     - ``docs/guide/coordinates.md``
   * - ``valid_ranges``
     - ``Facade``
     - ``docs/guide/concepts.md``
   * - ``orbit_family_generation``
     - ``Catalog``
     - ``docs/guide/orbit-design.md``、``docs/guide/catalog.md``
   * - ``catalog_query``
     - ``Catalog``
     - ``docs/guide/catalog.md``
   * - ``catalog_get``
     - ``Catalog``
     - ``docs/guide/catalog.md``
   * - ``catalog_delete``
     - ``Catalog``
     - ``docs/guide/catalog.md``
   * - ``catalog_tag``
     - ``Catalog``
     - ``docs/guide/catalog.md``
   * - ``catalog_export``
     - ``Catalog``
     - ``docs/guide/catalog.md``
   * - ``catalog_terminology``
     - ``Catalog``
     - ``docs/guide/catalog.md``
   * - ``catalog_sweep``
     - ``Catalog``
     - ``docs/guide/catalog.md``
   * - ``spatiography_scales``
     - ``Spatiography``
     - ``docs/guide/spatiography.md``
   * - ``spatiography_classify``
     - ``Spatiography``
     - ``docs/guide/spatiography.md``
   * - ``spatiography_interval_classify``
     - ``Spatiography``
     - ``docs/guide/spatiography.md``
   * - ``spatiography_boundaries``
     - ``Spatiography``
     - ``docs/guide/spatiography.md``
   * - ``spatiography_resonance_atlas``
     - ``Spatiography``
     - ``docs/guide/spatiography.md``
   * - ``spatiography_dynamical_map``
     - ``Spatiography``
     - ``docs/guide/spatiography.md``

算法层三块对外能力在 ``docs/guide/research.md``，签名与内部结构在生成页
``docs/reference/api/e2m2e/algorithm/`` 下。
