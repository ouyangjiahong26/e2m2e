快速开始
========

目标
----

三步拿到第一条 ``CONVERGED`` 的地月 L2 Halo 轨道，并知道四条调用链各自适合什么
场景。本页从空环境讲起，不要求先读其他页面。

前置
----

一台能访问 Jihulab 的机器，一个可用的 Jihulab 访问令牌（个人访问令牌或部署
令牌均可），Python 3.10 及以上。

代码
----

第 1 步，装包。仓库不发 sdist，wheel 在项目级 PyPI 包仓库，匿名不可读，索引
地址里带令牌：

.. code-block:: bash

   export JIHULAB_TOKEN=<令牌>
   export UV_INDEX_URL="https://token:${JIHULAB_TOKEN}@jihulab.com/api/v4/projects/cislunarspace%2Fe2m2e/packages/pypi/simple"
   uv pip install e2m2e

依赖里的 numpy、scipy 由该实例转发到公开 PyPI，不需要另配索引。MCP 服务端依赖
在可选组里，要用 MCP 时追加：

.. code-block:: bash

   uv pip install "e2m2e[mcp]"

第 2 步，准备 SPICE 内核。内核不随包分发，默认内核在公开资产项目的
``kernels/v1`` 包中，匿名可下载。装 wheel 时把文件下到任意目录，再用
``SPICE_KERNEL_DIR`` 指向它：

.. code-block:: bash

   export SPICE_KERNEL_DIR="$HOME/e2m2e-kernels"
   export ASSETS="https://jihulab.com/api/v4/projects/cislunarspace%2Fe2m2e-assets/packages/generic/kernels/v1"
   mkdir -p "$SPICE_KERNEL_DIR"
   for f in de440s.bsp pck00010.tpc naif0012.tls earth_latest_high_prec.bpc \
            SPICEEarthPredictedKernel.bpc SPICELunaCurrentKernel.bpc \
            SPICELunaFrameKernel.tf; do
     curl -fL "$ASSETS/$f" -o "$SPICE_KERNEL_DIR/$f"
   done

从源码开发时这一步由 ``make dev`` 完成，内核落在仓库根 ``kernels/``，不需要
设置变量。

第 3 步，跑第一条轨道。下面的脚本设计一条 L2 Halo 并打印状态三元组：

.. code-block:: python

   from e2m2e.api import Facade

   facade = Facade()
   result = facade.design_orbit(
       orbit_type="halo",
       collinear_point=2,
       amplitude=30000.0,
       epoch=(2024, 1, 1, 0, 0, 0.0),
       duration=7.0 * 86400.0,
       output_step=3600.0,
   )
   print(result.status, result.cause)
   print(result.cr3bp_jacobi, result.correction_iterations)
   print(result.initial_state)

四条调用链
~~~~~~~~~~

同一份工具面有四个入口，全部派生自 ``tool_inventory(Facade())``，没有第二份
清单。进程内 import 直接拿响应对象：

.. code-block:: python

   from e2m2e.api import Facade

   result = Facade().orbit_propagation(
       initial_state=[7000.0, 0.0, 0.0, 0.0, 7.5, 0.0],
       epoch="2027-08-02T00:00:00",
       duration=3600.0,
   )
   print(result.status, result.n_points)

CLI 每个工具一个子命令，下划线转连字符，字段名转 ``--kebab-case``，JSON 数组
按 JSON 传入：

.. code-block:: bash

   e2m2e design-orbit --orbit-type halo --collinear-point 2 --amplitude 30000.0 \
     --epoch '[2024,1,1,0,0,0.0]' --duration 604800 --output-step 3600
   e2m2e valid-ranges

MCP 在客户端里注册服务器，用自然语言或工具名驱动：

.. code-block:: bash

   uv pip install "e2m2e[mcp]"
   e2m2e mcp-serve

.. code-block:: json

   {
     "mcpServers": {
       "e2m2e": {
         "command": "/path/to/venv/bin/e2m2e",
         "args": ["mcp-serve"],
         "cwd": "/path/to/e2m2e"
       }
     }
   }

GUI sidecar 按 stdio JSON 行与二进制帧协议接入：

.. code-block:: bash

   e2m2e serve-stdio

怎么选：

.. list-table::
   :header-rows: 1
   :widths: 18 34 48

   * - 方式
     - 适用
     - 说明
   * - 进程内 import
     - Python 项目、批处理
     - 直接拿 Pydantic 响应对象，无信封开销
   * - CLI
     - 脚本管道、定时任务
     - 信封 JSON 进 stdout，进度与用法错误进 stderr
   * - MCP
     - LLM Agent、交互式会话
     - 工具 schema 从请求模型生成
   * - sidecar
     - GUI 应用
     - 大数组走二进制帧，唯一实现在 ``e2m2e/api/frames.py``

输出判读
--------

``design_orbit`` 返回 ``DesignOrbitResponse``，按三类信息读。

- 状态三元组：``CONVERGED`` 表示星历修正收敛。未收敛时 ``cause`` 给原因码，
  例如 ``MAX_ITERATIONS_REACHED``，``message`` 是人读说明。
- 轨道几何：``initial_state`` 是历元处 GCRS 惯性系的修正后状态（km、km/s），
  ``states`` 与 ``times`` 是无量纲会合系参考轨道，``cr3bp_jacobi`` 是 CR3BP
  Jacobi 常数，``correction_iterations`` 与 ``correction_method`` 记录修正过程
  （Halo 未显式指定方法时分派为 ``segmented`` 分段打靶）。
- 标称星历：``ephemeris`` 是带摄动的标称星历，可直接画图或作为下一步的输入。

CLI 的返回是信封，判读读 ``data`` 里的同一组字段，``status`` 为 ``"ok"`` 表示
调用本身成功，轨道是否收敛看 ``data.status``。

失败处理
--------

- 参数不合法时请求校验直接拒绝。进程内抛 ``ValidationError`` 或带错误码的
  异常，CLI 与 MCP 返回 ``INVALID_PARAMS``。
- 内核目录不可用或内核缺失时，需要星历的调用在构造处报错，报错列出缺少的内核
  文件与查找目录。从资产包补齐后重试，纯 CR3BP 的工具不受影响。
- Rust 扩展缺失或 ABI 不符抛 ``RustExtensionUnavailableError``，按提示执行
  ``make dev`` 或重装同版本 wheel，不存在静默降级。
- 工具在算法阶段失败时，CLI 退出码非零，信封里的 ``error.code`` 是工具级错误
  码，``details`` 带异常类型名。

延伸
----

- 下一步：:doc:`orbit-workflow` 把设计、预报、保持串成一条链。
- 字段与签名：:doc:`/reference/index`。
- 入口清单：``tool_inventory(Facade())``。
