概念与约定
==========

目标
----

理解使用 e2m2e 之前必须知道的四项约定：CR3BP 与地月会合系、任务结果的状态
三元组、传输层的统一信封、单位口径。读完这几节就能判读任何工具的返回，不必先读
其他页面。

前置
----

装好 e2m2e 与 SPICE 内核，见 :doc:`getting-started` 的前两步。本节代码只调用
``Facade.design_orbit``，需要内核。

代码
----

.. code-block:: python

   from e2m2e.api import Facade, tool_inventory

   facade = Facade()
   tools = tool_inventory(facade)
   print(f"工具数：{len(tools)}")
   for tool in tools[:5]:
       print(tool.name, tool.request_model.__name__)

   result = facade.design_orbit(
       orbit_type="halo",
       collinear_point=2,
       amplitude=30000.0,
       epoch=(2024, 1, 1, 0, 0, 0.0),
       duration=7.0 * 86400.0,
       output_step=3600.0,
   )
   print(result.status, result.cause, result.message)

输出判读
--------

CR3BP 与会合系
~~~~~~~~~~~~~~

圆型限制性三体问题（CR3BP）里，地球与月球绕公共质心做圆周运动，航天器质量不
影响两者。会合系以质心为原点、随两天体连心线旋转，L1 至 L5 五个平动点在其中
静止。Halo、NRHO 等周期族围绕共线点存在，DRO 是绕月球逆行的月心族。

会合系的长度单位是地月距离（384400 km，记作 DU），时间单位由引力常数换算，
1 TU 约 4.342 天（375190 秒）。状态向量顺序为 ``[x, y, z, vx, vy, vz]``。
会合系状态无量纲，星历态用 km 与 km/s，两者的区别在字段名与所属响应上写死，
不靠调用方记忆。

工具返回里的状态三元组是判读成败的唯一依据。

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - ``ConvergenceState``
     - 含义
   * - ``CONVERGED``
     - 收敛成功
   * - ``ITERATING``
     - 迭代中，仅出现在中间态
   * - ``DIVERGED``
     - 发散
   * - ``STAGNATED``
     - 迭代停滞
   * - ``MAX_ITERATIONS``
     - 达到迭代上限
   * - ``INFEASIBLE``
     - 问题不可行，如无交点或约束违反
   * - ``COLLISION``
     - 撞击天体
   * - ``FAILED``
     - 其他失败，如积分失败、雅可比奇异

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - ``FailureCause``
     - 含义
   * - ``NONE``
     - 无失败，成功路径
   * - ``INTEGRATION_FAILED``
     - 积分失败
   * - ``SINGULAR_JACOBIAN``
     - 雅可比奇异
   * - ``INVALID_PERIOD``
     - 周期不合法
   * - ``MAX_ITERATIONS_REACHED``
     - 迭代上限
   * - ``STAGNATION_DETECTED``
     - 检测到停滞
   * - ``DIVERGENCE_DETECTED``
     - 检测到发散
   * - ``NO_INTERSECTION``
     - 无交点
   * - ``CONSTRAINT_VIOLATION``
     - 约束违反
   * - ``BODY_COLLISION``
     - 撞击天体
   * - ``LEVEL1_CORRECTION_FAILED``
     - 一级修正失败
   * - ``BACKEND_FAILURE``
     - 数值后端失败
   * - ``INVALID_INPUT``
     - 输入不合法
   * - ``UNKNOWN``
     - 未归类失败

``cause`` 与 ``status`` 由库内的固定对照表约束，每个原因码只对应一个状态码，
例如 ``NONE`` 只对应 ``CONVERGED``。``message`` 是给人读的说明，不参与程序
判断。

统一信封
~~~~~~~~

MCP、CLI 与 sidecar 的每次调用都返回同一个信封
``{status, data, error, meta}``。成功时 ``status`` 为 ``"ok"``，``data`` 是
响应模型的 JSON。失败时 ``status`` 为 ``"error"``，``error`` 带 ``code``、
``message`` 与 ``details``。

错误码分三层。信封层是传输与边界错误：``INVALID_PARAMS`` 表示请求字段没过校验，
``TOOL_NOT_FOUND`` 表示工具名不在清单里，``E2M2E_ERROR`` 表示领域异常，
``WORKER_CRASHED`` 表示长任务子进程异常退出，``INTERNAL_ERROR`` 表示未预期的
内部错误。API 层是工具级错误：请求校验失败与领域失败都带 ``OrbitError`` 的
错误码，例如 ``CATALOG_NOT_CONFIGURED``、``RECORD_NOT_FOUND`` 与
``PROPAGATION_FAILED``。``details`` 不是每个错误码都有内容，
``PROPAGATION_FAILED`` 带传播诊断字段与异常类型名，前两个是空表。算法层直接抛
``E2M2EError`` 层次，进程内调用不做信封包装。

进程内调用不套信封，直接拿到 Pydantic 响应对象，判读用同样的状态三元组。

失败处理
--------

- 确定性失败抛异常。进程内经 ``Facade`` 调用拿到的是 ``OrbitError``，带错误码、
  ``message`` 与诊断字段。直接调算法层时抛 ``E2M2EError`` 层次。
- 请求字段越界在边界处被校验拒绝，报 ``INVALID_PARAMS``，不进入计算。
- 搜索类与迭代类问题不可行时不抛异常，返回 ``INFEASIBLE`` 等状态，由调用方按
  ``status`` 与 ``cause`` 判断。
- Rust 扩展缺失或 ABI 不符时抛 ``RustExtensionUnavailableError``，提示
  ``make dev``，不会静默退回 Python 数值实现。
- 星历内核缺失时，需要内核的调用在构造或计算处报错，纯 CR3BP 的族生成与分区
  分析不受影响。

延伸
----

- 工具面的权威清单是 ``tool_inventory(Facade())``，MCP、CLI 与 sidecar 都由它
  派生。
- 下一步：:doc:`getting-started` 跑第一条收敛轨道。
