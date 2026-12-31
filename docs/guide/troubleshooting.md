# 排错

先判断失败发生在哪一层：请求校验、领域计算、数值后端。三层对应不同的错误码与处理方式。

## 先看三个字段

```python
print(result.status.name, result.cause.name, result.message)
```

- `status` 不是 `CONVERGED`：计算已经结束但没有成功，按 `cause` 决定下一步。
- 抛 `OrbitError`：确定性失败，看 `error.code`、`message` 与 `details`。
- 抛 `RustExtensionUnavailableError` 或内核错误：环境问题，先修环境。

## 错误码速查

| 错误码 | 出现位置 | 处理 |
| --- | --- | --- |
| `INVALID_PARAMS` | 请求校验 | 按 `message` 改字段，先用 `valid_ranges` 查区间 |
| `CATALOG_NOT_CONFIGURED` | 库操作 | 设 `E2M2E_CATALOG_DIR` 或 `Config(catalog_dir=...)` |
| `RECORD_NOT_FOUND` | 库操作 | 记录 id 无效，先 `catalog_query` |
| `DESIGN_FAILED` | 轨道设计 | 看 `details` 里的异常类型与诊断字段 |
| `PROPAGATION_FAILED` | 星历传播 | `details` 带传播诊断字段 |
| `CONTROL_FAILED` | 轨道保持 | 检查 `feedback_arc` 与标称星历弧长 |
| `TRANSFER_FAILED` | 转移设计 | 检查目标星历类型与单位约定 |
| `TRANSFORM_FAILED` | 坐标转换 | 检查 `states` 与 `times` 长度、内核 |
| `INTERNAL_ERROR` | 未预期异常 | 记录请求与 `details`，开 issue |

## 常见场景

### 返回 `MAX_ITERATIONS`

先降振幅、缩短 `duration`、换 `correction_method`。`message` 里有迭代上限与实际方法。

### 返回 `INFEASIBLE`

问题本身不可行，不是参数写法错误。例如借力链在窗口内没有可闭合解、族生成成员不满足有界性。看 `cause`：`CONSTRAINT_VIOLATION` 是约束，`NO_INTERSECTION` 是无交点。

### 内核缺失

报错会列出缺失文件与查找目录。按[安装](/guide/install.html)补齐安装指南列出的内核文件，或把 `SPICE_KERNEL_DIR` 指到已有目录。

### Rust 扩展缺失或 ABI 不符

抛 `RustExtensionUnavailableError`，提示 `make dev`。不存在静默降级到 Python 数值实现。

### 库目录没配

`CATALOG_NOT_CONFIGURED`。库目录不会自动创建，必须显式给。

### 长任务耗时较长

`design_orbit` 的 `orbit_family`、`orbit_sweep` 与 `transfer_design` 三种任务耗时较长，进程内调用是同步的。可以传 `progress_callback` 接收进度，形状为 `cb(fraction, message)`，回调失败不得中断计算。

## 自己缩小问题

1. 用 `valid_ranges` 核对字段区间。
2. 把请求减到最小必填字段，确认能运行成功。
3. 先运行最小星历调用，确认内核与扩展都正常。
4. 需要诊断细节时查看 `details`，里面带异常类型名与工具自己的诊断字段。

## 报 issue 要带什么

- e2m2e 版本与安装方式（wheel 还是源码）。
- 完整请求参数，去掉令牌与路径里的个人信息。
- 返回的状态三元组、错误码与 `details`。
- 运行环境：操作系统、Python 版本、内核目录文件列表。

仓库 issue 地址：<https://github.com/ouyangjiahong26/e2m2e/issues>。
