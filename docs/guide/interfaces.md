# 调用方式

e2m2e 是一个地月空间工具集，承载地月空间各类任务所需的算法。公开入口是进程内 Python 接口，按能力域分成三个命名空间：任务入口是 `e2m2e.orbit` 下的顶层函数，需要构造的能力是独立接口类 `TimeFrameSystem`（`e2m2e.coordinate`）与 `Catalog`（`e2m2e.catalog`）。

## 进程内 Python

直接得到 Pydantic 响应对象：

```python
from e2m2e.orbit import DesignOrbitRequest, design_orbit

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

这是批处理与脚本的首选。成功与失败由状态三元组判断，确定性失败时抛 `OrbitError`。

## 长任务与进度

`design_orbit` 的 `orbit_family`、`orbit_sweep` 与 `transfer_design` 三种任务耗时较长。进程内调用是同步的，可以传进度回调，形状为 `cb(fraction, message)`：

```python
from e2m2e.orbit import DesignOrbitRequest, design_orbit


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

回调失败不得中断计算。

下一步：[研究级能力](/guide/research.html)。
