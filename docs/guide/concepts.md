# 概念与约定

## 产品定位

e2m2e 是一个地月空间工具集，承载地月空间各类任务所需的算法。只要任务发生在地月空间，所需算法和能力都可以在 e2m2e 中找到并按任务组合，并以稳定、高保真的方式实现。

地月空间分区分析、HJB 与水平集工具链、行星际借力与低推力预设计分别由独立仓库 `e2m2e-spatiography`、`e2m2e-hjb` 与 `e2m2e-interplanetary` 维护。

## 返回约定

工具的返回遵守四条约定。状态三元组说明结果是否成立与失败的原因，单位约定说明长度与时间的单位，统一信封是 MCP、CLI 与 sidecar 共用的返回格式，请求值域是每个请求字段允许的取值范围。

## 状态三元组

每个任务响应都带 `status`、`cause` 与 `message`。成功与失败都用同一组字段表达，不要用有没有抛异常来判断结果。

进程内返回的是枚举成员，示例打印 `.name` 得到大写的成员名。CLI 与 MCP 信封里序列化为小写取值，例如 `converged` 与 `none`。

`status` 取值：

| 状态 | 含义 |
| --- | --- |
| `CONVERGED` | 收敛成功 |
| `ITERATING` | 迭代中，只出现在中间态 |
| `DIVERGED` | 发散 |
| `STAGNATED` | 迭代停滞 |
| `MAX_ITERATIONS` | 达到迭代上限 |
| `INFEASIBLE` | 问题不可行，如无交点或约束违反 |
| `COLLISION` | 撞击天体 |
| `FAILED` | 其他失败，如积分失败、雅可比奇异 |

`cause` 取值：

| 原因 | 含义 |
| --- | --- |
| `NONE` | 无失败，成功路径 |
| `INTEGRATION_FAILED` | 积分失败 |
| `SINGULAR_JACOBIAN` | 雅可比奇异 |
| `INVALID_PERIOD` | 周期不合法 |
| `MAX_ITERATIONS_REACHED` | 迭代上限 |
| `STAGNATION_DETECTED` | 检测到停滞 |
| `DIVERGENCE_DETECTED` | 检测到发散 |
| `NO_INTERSECTION` | 无交点 |
| `CONSTRAINT_VIOLATION` | 约束违反 |
| `BODY_COLLISION` | 撞击天体 |
| `LEVEL1_CORRECTION_FAILED` | 一级修正失败 |
| `BACKEND_FAILURE` | 数值后端失败 |
| `INVALID_INPUT` | 输入不合法 |
| `UNKNOWN` | 未归类失败 |

`status` 与 `cause` 由库内固定对照表约束，一个原因只对应一个状态，例如 `NONE` 只对应 `CONVERGED`。`message` 给人读，不参与程序判断。

::: tip 判读顺序
先看 `status` 是否 `CONVERGED`。不是的话按 `status` 与 `cause` 分工处理：`status` 为 `INFEASIBLE` 时换任务条件，`cause` 为 `MAX_ITERATIONS_REACHED` 时调参数，`cause` 为 `BACKEND_FAILURE` 时检查库与内核。
:::

## 单位约定

| 场景 | 长度 | 时间 | 状态顺序 |
| --- | --- | --- | --- |
| CR3BP 会合系 | 无量纲，1 DU 为地月距离 384400 km | 无量纲，1 TU 约 4.342 天 | `[x, y, z, vx, vy, vz]` |
| 星历态 | km | km/s | 同上 |
| 请求里带 `_km`、`_km_s` 后缀的字段 | 按后缀 | 按后缀 | 同上 |

会合系是随两天体连心线旋转的坐标系，原点在地月质心。L1 到 L5 五个平动点在其中静止。

::: warning 两套无量纲不要混用
设计响应的 `states` 按固定单位 384400 km 与 1.0245 km/s 无量纲化。坐标转换的 `j2000_to_synodic` 输出也无量纲，但长度单位是当刻地月距离，速度单位随历元变化。构造转移目标星历时用设计响应的 `states`。
:::

## 统一信封

MCP、CLI 与 sidecar 的每次调用都返回：

```json
{
  "status": "ok",
  "data": {},
  "error": null,
  "meta": {}
}
```

成功时 `status` 为 `"ok"`，`data` 是响应模型。失败时 `status` 为 `"error"`，`error` 带 `code`、`message` 与 `details`。

信封层错误码：

| 错误码 | 含义 |
| --- | --- |
| `INVALID_PARAMS` | 请求字段未通过校验 |
| `TOOL_NOT_FOUND` | 工具名不在清单里 |
| `E2M2E_ERROR` | 领域异常 |
| `WORKER_CRASHED` | 长任务子进程异常退出 |
| `INTERNAL_ERROR` | 未预期的内部错误 |

工具级错误码由 `OrbitError` 携带，常见的有 `CATALOG_NOT_CONFIGURED`、`RECORD_NOT_FOUND`、`PROPAGATION_FAILED`、`CONTROL_FAILED`、`TRANSFER_FAILED`、`DESIGN_FAILED`、`TRANSFORM_FAILED`。

进程内调用不套用信封，直接得到 Pydantic 响应对象。失败时抛 `OrbitError`，带错误码、`message` 与诊断字段。

## 请求值域

每个请求模型声明自己的条件值域。构造请求前先查一次，比看文档抄区间可靠：

```python
from e2m2e.api import valid_ranges

ranges = valid_ranges()
print(ranges.design_orbit["l4"]["amplitude_in"])
print(ranges.orbit_family_ranges["lissajous_L4"]["amplitude_in_km"])
```

区间带字段单位。包版本即值域版本，升级后重新取一次。

## 失败处理

- 确定性失败抛异常。进程内经任务函数或接口类调用得到 `OrbitError`。直接调算法层抛 `E2M2EError` 层次。
- 字段越界在边界处被拒绝，报 `INVALID_PARAMS`，不进入计算。
- 搜索与迭代问题不可行时不抛异常，返回 `INFEASIBLE` 等状态。
- Rust 扩展缺失或 ABI 不符时抛 `RustExtensionUnavailableError`，不会静默退回 Python 数值实现。
- 内核缺失时，相关调用在构造或计算处报错并列出缺失文件。内核按需加载，不在导入模块或构造 `TimeFrameSystem`、`Catalog` 时预加载。

## 仓库导读

这一节按一次 `design_orbit` 调用说明请求依次经过的模块，供读源码时定位文件。各层职责与依赖方向见 [AGENTS.md](https://github.com/ouyangjiahong26/e2m2e/blob/master/AGENTS.md) 的 Architecture & Data Flow 一节。

`design_orbit` 位于 `e2m2e/api/design_orbit.py`，先用 `DesignOrbitRequest` 按 `kind` 选择独立任务模型，再由 `e2m2e/api/models/design.py`、`family.py` 与 `transfer.py` 的形状模型校验本族或本转移类型字段。单轨任务进入 `e2m2e/algorithm/design/design_orbit.py` 按 `orbit_type` 分派，族延拓在轨道路由层逐成员调用同一星历修正入口，转移与相对运动任务分别进入 `e2m2e.algorithm.transfer` 与 `e2m2e.algorithm.proximity`。以 CR3BP 族为例，`e2m2e/algorithm/family/orbits` 选族并给出初猜，`e2m2e/algorithm/dynamics` 构造会合系动力学与平动点，`e2m2e/algorithm/coordinate/synodic_j2000.py` 把打靶节点转到 J2000，`e2m2e/algorithm/forces` 按摄动开关组装力模型。Halo、NRHO 等不稳定族走分段打靶，DRO 等稳定轨道走多重打靶，修正方法由请求模型按族规范化。

打靶与积分经 `e2m2e/integrators.py` 进入 Rust 扩展，实现位于 `crates/e2m2e-integrators`，力模型与状态转移矩阵在 `crates/e2m2e-forces`。常数来自 `e2m2e/data/constants/constants.toml`，星历来自 `e2m2e/data/kernels` 加载的 SPICE 内核，打靶期间使用预采样缓存表。结果回到接口层组装为 `DesignOrbitResult`，所有任务共享状态三元组、成员列表与任务摘要。开启轨道库时，`e2m2e/api/catalog_ingest.py` 的 `build_design_record` 构造记录，`design_orbit` 经 `Catalog.auto_ingest` 入库，记录写入 `catalog_dir`（`Config` 或 `E2M2E_CATALOG_DIR`）指定的目录，未配置时报 `CATALOG_NOT_CONFIGURED`。

下一步：[轨道设计](/guide/orbit-design.html)。
