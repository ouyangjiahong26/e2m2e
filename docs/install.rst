安装
====

从内部包仓库安装
----------------

e2m2e 不向 PyPI 公开发布（ADR 0065）。wheel 托管在私有项目
``cislunarspace/e2m2e`` 的 Python 包仓库，安装需要 Jihulab 访问令牌
（个人访问令牌或部署令牌均可，用户名任意）。仓库里没有的依赖（numpy、scipy
等）由该实例转发到公开 PyPI，不需要另配索引。

.. code-block:: bash

   export JIHULAB_TOKEN=<令牌>
   export UV_INDEX_URL="https://token:${JIHULAB_TOKEN}@jihulab.com/api/v4/projects/cislunarspace%2Fe2m2e/packages/pypi/simple"
   uv pip install e2m2e

``UV_INDEX_URL`` 对同一个 shell 里后续的安装命令都生效。CLI 随主包安装，MCP
服务端依赖在可选依赖组 ``mcp`` 里：

.. code-block:: bash

   uv pip install "e2m2e[mcp]"

发版流程、平台矩阵与手工补发见 :doc:`release`。

从源码开发
----------

.. code-block:: bash

   git clone https://jihulab.com/cislunarspace/e2m2e.git
   cd e2m2e
   make dev

``make dev`` 是唯一开发入口，一次完成：同步 Python 依赖、拉取 CSPICE 编译包与
SPICE 内核（幂等）、用 maturin 以 debug 模式构建并安装 Rust 扩展
``e2m2e._integrators``。

构建前置（``make dev`` 自动处理，也可单独执行）：

- CSPICE 编译包：``make cspice`` 运行 ``scripts/download_cspice.py`` 下载预编译包
  （不要从 NAIF 官网手动下载）。
- ``LIBCLANG_PATH``：Rust 绑定生成（bindgen）需要 libclang，Makefile 自动探测导出。
- SPICE 内核：``make kernels`` 单独拉取，或 ``make setup`` 一次完成 CSPICE + 内核。

性能基准或长期预报场景用 ``make dev-release`` 以 ``--release`` 构建扩展。

Windows
-------

Windows 默认没有 ``make``，可用
`Scoop <https://scoop.sh/>`_ 安装：

.. code-block:: powershell

   Set-ExecutionPolicy RemoteSigned -Scope CurrentUser
   irm get.scoop.sh | iex
   scoop install make

其余注意点：

- ``make PYTHON=python`` 覆盖解释器（Windows 官方 Python 只装 ``python.exe``）。
- mypy / pytest 一律经 ``python -m`` 调用，避免 uv 垫片路径问题。

SPICE 内核
----------

SPICE 星历内核不随包分发。默认内核在公开资产项目 ``cislunarspace/e2m2e-assets`` 的
``kernels/v1`` 包中。匿名下载走 API 路径
``https://jihulab.com/api/v4/projects/cislunarspace%2Fe2m2e-assets/packages/generic/kernels/v1/<文件名>``，
包仓库的网页入口 ``/-/packages`` 须登录。从源码开发时，``make dev`` 会自动下载到仓库根
``kernels/``。
装发行版后，从该包仓库下载所需内核文件到任意目录，再用 ``SPICE_KERNEL_DIR``
指向该目录。纯 CR3BP 的族生成与分区分析不需要内核，涉及星历的设计、传播与坐标
转换需要。

运行配置环境变量
----------------

``Facade`` 的运行配置由 ``e2m2e.api.config.Config`` 承载，构造时注入
（``Facade(config=Config(...))``），缺省从环境变量读取：

===========================  ====================================================
环境变量                      含义
===========================  ====================================================
``SPICE_KERNEL_DIR``          SPICE 内核目录，默认仓库根 ``kernels/``
``E2M2E_CATALOG_DIR``         轨道库目录。未设置时库操作报
                              ``CATALOG_NOT_CONFIGURED``，不建目录
``E2M2E_CATALOG_ENABLED``     产物成功后是否自动入库（``1``/``true``/``yes``），
                              默认关闭，入库是调用方的显式决定
===========================  ====================================================

另有 7 个开关不进 ``Config``，由运行环境直接控制：

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - 环境变量
     - 含义与默认值
   * - ``E2M2E_WSB_PARALLEL``
     - 弱稳定边界搜索是否走多线程。未设置时并行，置 ``0`` 强制串行
   * - ``E2M2E_LOW_ENERGY_PARALLEL``
     - 低能转移搜索是否走多线程。未设置时并行，置 ``0`` 强制串行
   * - ``E2M2E_SEARCH_PARALLEL``
     - 转移网格搜索是否走多线程。只对底层 ``grid_search_rust`` 生效，未设置时
       并行，置 ``0`` 强制串行。``TransferSearch`` 的网格搜索总显式传
       ``parallel=True``，不读该变量
   * - ``E2M2E_PORKCHOP_PARALLEL``
     - porkchop 图搜索是否走多线程。未设置时并行，置 ``0`` 强制串行
   * - ``E2M2E_MS_PARALLEL``
     - 多重打靶与分段打靶是否走多线程。未设置时并行，置 ``0`` 强制串行
   * - ``E2M2E_MANIFOLD_PARALLEL``
     - 流形批量传播是否走多线程。只对底层 ``manifold_propagate_py`` 生效，
       未设置时串行。``ManifoldTube`` 的批量传播由 ``n_workers`` 决定，不读该
       变量
   * - ``E2M2E_TQDM_MULTILINE``
     - 并行搜索是否按 worker 分行显示进度条。取 ``0``、``false``、``no``、
       ``off`` 关闭，取 ``1``、``true``、``yes``、``on`` 开启，未设置时
       worker 数超过 32 关闭，否则随标准错误是否为终端

``RAYON_NUM_THREADS`` 控制 rayon 线程数，与上述开关正交：开关决定是否走多线程
路径，线程数由 rayon 决定。
