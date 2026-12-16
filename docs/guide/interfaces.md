# 调用方式

e2m2e 是一个地月空间工具集，承载地月空间各类任务所需的算法。工具面由独立任务函数与接口类的暴露成员派生，同一份工具面有四个入口：进程内 Python、CLI、MCP 服务端与 GUI sidecar。清单、请求模型与描述都从 `tool_inventory()` 派生，没有第二份手写清单。

## 清单是唯一来源

```python
from e2m2e.api import default_tool_providers, tool_inventory

tools = tool_inventory(default_tool_providers())
for tool in tools:
    print(tool.name, tool.request_model.__name__ if tool.request_model else "-", tool.long_running)
```

`long_running` 为真的工具在传输层交给 worker 子进程执行。业务逻辑不在任何传输适配器里复制。

## 进程内 Python

直接得到 Pydantic 响应对象，没有信封开销：

```python
from e2m2e.api import DesignOrbitRequest, design_orbit

response = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "orbit_design",
            "shape": {
                "orbit_type": "halo",
                "collinear_point": 2,
                "amplitude": 30000.0,
            },
            "window": {"duration": 7.0 * 86400.0},
        }
    )
)
result = response.members[0].orbit
print(result.status.name, result.cause.name)
```

这是批处理与脚本的首选。失败时抛 `OrbitError`，不会返回信封。

## CLI

子命令名是工具名的下划线转连字符，普通请求模型按字段生成参数并转 `--kebab-case`，`design-orbit` 接受带 `kind` 的 `--request-json` 对象：

```bash
e2m2e design-orbit --request-json '{"kind":"orbit_design","shape":{"orbit_type":"halo","collinear_point":2,"amplitude":30000.0},"window":{"epoch":[2024,1,1,0,0,0.0],"duration":604800,"output_step":3600}}'
e2m2e valid-ranges
```

stdout 是信封 JSON，进度与用法错误进 stderr。调用成功看信封 `status` 为 `"ok"`，工具是否收敛看 `data.status`。CLI 退出码在工具失败时非零。

## MCP 服务端

```bash
uv pip install "e2m2e[mcp]"
e2m2e mcp-serve
```

客户端配置：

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

工具 schema 由请求模型生成，字段描述即 schema 描述。长任务由 `e2m2e.api.mcp.worker` 子进程执行，取消是 kill 子进程，不在线程里强行终止 Rust 计算。

## GUI sidecar

```bash
e2m2e serve-stdio
```

stdio 上按行收发 JSON 信封，大数组以二进制帧传输。二进制帧只有一份实现，在 `e2m2e/api/frames.py`，支持 `f32` 与 `f64`。不要在 GUI 侧另写一份编码。

## 统一信封

```json
{
  "status": "ok",
  "data": {},
  "error": null,
  "meta": {}
}
```

失败时 `status` 为 `"error"`，`error` 带 `code`、`message` 与 `details`。错误码分层见[概念与约定](/guide/concepts.html)。

## 长任务与进度

`design_orbit` 是清单中唯一的长任务工具。其 `orbit_family`、`orbit_sweep` 与 `transfer_design` 三种任务在传输层交给 worker 子进程，单轨 `orbit_design` 与 `relative_motion_design` 仍在进程内执行。路由以 `tool_inventory()` 与 `e2m2e.api.execution.requires_worker` 为准，不在调用方复制清单。进程内调用可以传进度回调：

```python
from e2m2e.api import DesignOrbitRequest, design_orbit

def on_progress(fraction: float, message: str) -> None:
    print(f"{fraction:.0%} {message}")

result = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "transfer_design",
            "shape": {
                "transfer_type": "hohmann",
                "target_orbit_radius_km": 384400.0,
                "tof_range": [4.0, 6.0],
            },
            "window": {"tli_epoch": "2027-08-02T00:00:00"},
        }
    ),
    progress_callback=on_progress,
)
```

回调失败不得中断计算。经 MCP、CLI 与 sidecar 调用时进度由传输层处理，调用方不用自己起线程。

## 选哪个

| 场景 | 选 |
| --- | --- |
| Python 项目、批处理 | 进程内 import |
| 脚本管道、定时任务 | CLI |
| LLM Agent、交互式会话 | MCP |
| GUI 应用 | sidecar |

下一步：[研究级能力](/guide/research.html)。
