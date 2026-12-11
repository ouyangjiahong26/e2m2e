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
| `TOOL_NOT_FOUND` | 传输层 | 工具名不在 `tool_inventory()` 里 |
| `CATALOG_NOT_CONFIGURED` | 库操作 | 设 `E2M2E_CATALOG_DIR` 或 `Config(catalog_dir=...)` |
| `RECORD_NOT_FOUND` | 库操作 | 记录 id 无效，先 `catalog_query` |
| `DESIGN_FAILED` | 轨道设计 | 看 `details` 里的异常类型与诊断字段 |
| `PROPAGATION_FAILED` | 星历传播 | `details` 带传播诊断字段 |
| `CONTROL_FAILED` | 轨道保持 | 检查 `feedback_arc` 与标称星历弧长 |
| `TRANSFER_FAILED` | 转移设计 | 检查目标星历类型与单位约定 |
| `TRANSFORM_FAILED` | 坐标转换 | 检查 `states` 与 `times` 长度、内核 |
| `WORKER_CRASHED` | 长任务 | 子进程异常退出，重试或缩规模 |
| `INTERNAL_ERROR` | 未预期异常 | 记录请求与 `details`，开 issue |

## 常见场景

### 返回 `MAX_ITERATIONS`

先降振幅、缩短 `duration`、换 `correction_method`。`message` 里有迭代上限与实际方法。

### 返回 `INFEASIBLE`

问题本身不可行，不是参数写法错误。例如借力链在窗口内没有可闭合解、族生成成员不满足有界性。看 `cause`：`CONSTRAINT_VIOLATION` 是约束，`NO_INTERSECTION` 是无交点。

### 内核缺失

报错会列出缺失文件与查找目录。按[安装](/guide/install.html)补齐 7 个默认内核，或把 `SPICE_KERNEL_DIR` 指到已有目录。

### Rust 扩展缺失或 ABI 不符

抛 `RustExtensionUnavailableError`，提示 `make dev`。不存在静默降级到 Python 数值实现。

### 库目录没配

`CATALOG_NOT_CONFIGURED`。库目录不会自动创建，必须显式给。

### 长任务卡住或要取消

MCP、CLI 与 sidecar 把长任务交给 worker 子进程。取消是 kill 子进程，不在线程里强行终止 Rust 计算。

## CLI 与 MCP 的失败

信封形态：

```json
{
  "status": "error",
  "data": null,
  "error": {
    "code": "INVALID_PARAMS",
    "message": "amplitude: Input should be less than or equal to 76000",
    "details": {"exception": "ValidationError"}
  },
  "meta": {}
}
```

- 信封 `status` 为 `"ok"` 只表示调用本身成功，工具是否收敛看 `data.status`。
- 算法阶段抛出的裸 `ValueError` 与 `TypeError` 不映射为 `INVALID_PARAMS`，按工具级失败码报出。

## 自己缩小问题

1. 用 `valid_ranges` 核对字段区间。
2. 把请求减到最小必填字段，确认能运行成功。
3. 先运行纯 CR3BP 的调用，确认不依赖内核的路径正常。
4. 用 `tool_inventory(Facade())` 确认工具名与 `long_running` 标记。
5. 需要诊断细节时查看 `details`，里面带异常类型名与工具自己的诊断字段。

## 报 issue 要带什么

- e2m2e 版本与安装方式（wheel 还是源码）。
- 完整请求参数，去掉令牌与路径里的个人信息。
- 返回的状态三元组、错误码与 `details`。
- 运行环境：操作系统、Python 版本、内核目录文件列表。

仓库 issue 地址：<https://gitlab.cislunarspace.cn/cislunarspace/e2m2e/-/issues>。
