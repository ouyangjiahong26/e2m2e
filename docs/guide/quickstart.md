# 五分钟设计出第一条轨道

e2m2e 是一个地月空间工具集，承载地月空间各类任务所需的算法。

目标：设计一条地月 L2 Halo 轨道，读懂返回值，并知道同一个工具怎么从 Python、CLI、MCP 和 sidecar 调用。

## 前置

按[安装](/guide/install.html)装好包并下载必需的 SPICE 内核。所有示例与公开工具都要求准备好内核环境。

## 一条命令完成设计

新建 `first_orbit.py`：

```python
from e2m2e.api import DesignOrbitRequest, design_orbit

response = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "orbit_design",
            "shape": {
                "orbit_type": "halo",
                "collinear_point": 2,
                "amplitude": 30000.0,      # 面外振幅，km
            },
            "window": {
                "epoch": [2024, 1, 1, 0, 0, 0.0],
                "duration": 7.0 * 86400.0, # 输出弧长，秒
                "output_step": 3600.0,     # 星历采样间隔，秒
            }
        }
    )
)
result = response.members[0].orbit
print(result.status.name, result.cause.name)
print(result.correction_method, result.correction_iterations)
print(result.cr3bp_jacobi, result.initial_state)
print(result.ephemeris["position_km"][-1])
```

预期看到第一行是 `CONVERGED NONE`。其余字段这样读：

- `correction_method`：Halo 未显式指定方法时按 `segmented` 分段打靶修正。
- `correction_iterations`：修正迭代次数，用来判断收敛难度。
- `cr3bp_jacobi`：CR3BP Jacobi 常数。
- `initial_state`：历元处 GCRS 惯性系的修正后状态，单位 km 与 km/s。
- `ephemeris`：带摄动的标称星历，含 UTC、GCRS 与会合系两套坐标。

::: tip 先看状态三元组
`status` 与 `cause` 是判读成败的唯一依据。`status` 为 `CONVERGED` 时 `cause` 必为 `NONE`。未收敛时看 `cause` 与 `message`，不要只看有没有抛异常。
:::

## 参数从哪来

| 参数 | 怎么取 |
| --- | --- |
| `shape.orbit_type` | 要什么族就填什么，取值见[轨道设计](/guide/orbit-design.html) |
| `shape.collinear_point` | Halo、NRHO、Lyapunov 等共线点族取 1、2、3 |
| `shape.amplitude` | 面外振幅，km。先用 10000 到 50000 的量级试 |
| `window.epoch` | UTC，`[年,月,日,时,分,秒]` 或 ISO 字符串 |
| `window.duration` | 要输出多长的弧段，秒。设计本身不受它限制，它决定星历采样范围 |
| `window.output_step` | 星历采样间隔，秒。画图用 600 到 3600 |

字段的完整定义与取值区间在[参考层](/reference/)，也可以直接取：

```python
from e2m2e.api import valid_ranges

ranges = valid_ranges()
print(ranges.design_orbit["halo"])
```

## 同一个工具的四种调法

四种入口共用同一份工具面，清单由 `tool_inventory(default_tool_providers())` 派生，没有第二份手写清单。

```python
from e2m2e.api import default_tool_providers, tool_inventory

tools = tool_inventory(default_tool_providers())
print(len(tools))
for tool in tools:
    print(tool.name, tool.request_model.__name__ if tool.request_model else "-")
```

### CLI

```bash
e2m2e design-orbit --request-json '{"kind":"orbit_design","shape":{"orbit_type":"halo","collinear_point":2,"amplitude":30000.0},"window":{"epoch":[2024,1,1,0,0,0.0],"duration":604800,"output_step":3600}}'
```

子命令名是工具名的下划线转连字符，普通请求模型按字段生成参数并转 `--kebab-case`，`design-orbit` 接受带 `kind` 的 `--request-json` 对象。返回是信封 JSON，外层固定有 `status`、`data`、`error` 与 `meta` 四个字段，成功时 `status` 为 `"ok"`，轨道是否收敛看 `data.status`。

### MCP

```bash
uv pip install "e2m2e[mcp]"
e2m2e mcp-serve
```

客户端配置示例：

```json
{
  "mcpServers": {
    "e2m2e": {
      "command": "/path/to/venv/bin/e2m2e",
      "args": ["mcp-serve"],
      "cwd": "/path/to/e2m2e"
    }
  }
}
```

### GUI sidecar

```bash
e2m2e serve-stdio
```

stdio 上按行收发 JSON 信封，大数组以二进制帧传输。二进制帧只有一份实现，在 `e2m2e/api/frames.py`。

## 下一步

- 要把设计、预报、保持连成一条完整流程：[任务轨道全流程](/guide/orbit-design.html) 后接 [星历传播](/guide/propagation.html) 与 [轨道保持](/guide/station-keeping.html)。
- 要查返回字段与错误码：[概念与约定](/guide/concepts.html)。
- 要查签名与字段：[参考层](/reference/)。

## 跑不通时

| 现象 | 先查 |
| --- | --- |
| 报错说缺内核 | `SPICE_KERNEL_DIR` 是否指向含安装指南所列内核文件的目录 |
| 报 `RustExtensionUnavailableError` | 源码环境是否执行过 `make dev` |
| 返回 `INVALID_PARAMS` | 请求字段越界，`message` 里有字段与区间 |
| 返回 `MAX_ITERATIONS` | 迭代上限，先降振幅或换修正方法 |

更完整的错误码与处理见[排错](/guide/troubleshooting.html)。
