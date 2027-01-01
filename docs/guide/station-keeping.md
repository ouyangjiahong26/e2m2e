# 轨道保持

`control_orbit` 做蒙特卡洛轨道保持仿真：用一条标称星历，按控制策略与误差模型生成逐次机动，统计总 Delta v 与各样本结局。

## 两种输入

输入源二选一：

- `input_record_id`：引用轨道库里的记录，取其星历段作标称轨道。轨道保持的结果记录会自动带 `source_record_id` 指回该记录，谱系跨进程不断。
- `input_ephemeris`：直接给星历路径或 `EphemerisTable`。

推荐先设计并入库，再用记录 id 接保持，状态与配置不用手工传递：

```python
import tempfile
from pathlib import Path

from e2m2e._core.config import Config
from e2m2e.catalog import Catalog
from e2m2e.orbit import ControlOrbitRequest, DesignOrbitRequest, control_orbit, design_orbit

catalog_dir = Path(tempfile.mkdtemp(prefix="e2m2e-sk-"))
config = Config(catalog_dir=str(catalog_dir), catalog_enabled=True)
catalog = Catalog(config)

nominal = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "orbit_design",
            "shape": {
                "orbit_type": "halo",
                "collinear_point": 2,
                "amplitude": 30000.0,
            },
            "window": {
                "epoch": [2024, 1, 1, 0, 0, 0.0],
                "duration": 36.0 * 86400.0,
                "output_step": 3600.0,
            },
        }
    ),
    config=config,
    catalog=catalog,
).members[0].orbit

control = control_orbit(
    ControlOrbitRequest(
        input_record_id=nominal.record_id,
        control_mode=1,
        control_interval=5.0,
        feedback_arc=5.0,
        num_controls=6,
        num_monte_carlo=5,
        output_step=3600.0,
        mu=nominal.mu,
    ),
    config=config,
    catalog=catalog,
)
print(control.status.name, control.cause.name, control.num_failed)
print(control.sk_statistic["rows"])
print(control.record_id)
```

## 控制模式与参数

| 参数 | 作用 |
| --- | --- |
| `control_mode` | 1 目标点宽松、2 目标点严格、3 特征点、4 到 6 为对应模式加角动量管理 |
| `control_interval` | 控制间隔，天 |
| `feedback_arc` | 目标点模式的反馈弧长，天，缺省 28 |
| `special_mode` | 特征点模式：1 李萨如（x_dot=0），2 Halo/NRHO（x_dot=0 且 z_dot=0） |
| `special_crossings` | 特征点目标穿越 x-z 平面次数 |
| `num_controls` | 控制次数，总时长等于 (N-1) 乘间隔 |
| `num_monte_carlo` | 蒙特卡洛样本数，惯例 100，本页用 5 演示 |
| `is_nrho` | 目标是否 NRHO |

误差模型字段都有缺省值，工程评估时按任务改：

| 参数 | 含义 |
| --- | --- |
| `position_accuracy` | 测定轨位置 1-sigma，米 |
| `velocity_accuracy` | 测定轨速度 1-sigma，m/s |
| `thrust_angle_err` | 推力方向角 1-sigma，度 |
| `thrust_mean` | 推力中点值，m/s |
| `thrust_rel_err`、`thrust_abs_err`、`thrust_min`、`thrust_max`、`thrust_total` | 推力分段误差与上下限 |
| `srp_error_level` | 光压弧段随机误差量级 |

标称力模型与真实力模型分开给：`perturbation`、`dyb`、`earth_degree`、`moon_degree`，真实侧对应 `real_perturbation`、`real_dyb`、`real_earth_degree`、`real_moon_degree`，真实侧阶数缺省 10。

模式 4 到 6 需要 `engine_layout`（角动量管理布局），并可用 `momentum_interval`、`spacecraft_mass` 配置卸载与光压参数。`srp_offset_m` 当前不受支持，只给该字段而不给 `srp_torque` 时请求失败，压心偏移对应的常值力矩请用 `srp_torque` 直接给出。

::: tip feedback_arc 要落在可传播范围
`feedback_arc` 缺省 28 天。控制间隔短于缺省值时把它压到同一量级，否则单次反馈传播会因弧段过长失败。
:::

## 输出判读

- `num_failed`：蒙特卡洛失败样本数。
- `sk_statistic["rows"]`：每行一个样本，前两列是总 Delta v 与最大单次 Delta v，单位 m/s。
- `maneuvers`：逐次机动的时刻与脉冲，键为 `mjd_tdb` 与 `delta_v_mps`。
- `controlled_ephemeris`：受控真实星历。全部样本失败时为 `None`。
- `record_id`：轨道保持结果入库后的 id。

## 规模怎么定

本页参数只用于演示计算流程：5 个样本、6 个控制点、间隔 5 天。工程评估把 `num_monte_carlo` 提到 100，把 `control_interval` 与 `num_controls` 按任务弧长放大。

控制模式 1 到 6 的差别在目标点宽松与严格、特征点，以及是否叠加角动量管理。先确认模式 1 能运行成功，再按任务要求收紧。

## 失败处理

- 记录不存在：`RECORD_NOT_FOUND`，先 `catalog_query` 查一遍。
- 库未配置：`CATALOG_NOT_CONFIGURED`，设 `E2M2E_CATALOG_DIR` 或在 `Config` 里给 `catalog_dir`。
- 反馈弧段超出可传播范围：抛 `CONTROL_FAILED`，`message` 带失败样本的状态与弧长。
- 保持不可行：返回状态三元组，`INFEASIBLE` 或 `FAILED` 配原因码与 `message`，`num_failed` 统计失败样本。
- 角动量管理模式缺 `engine_layout`：算法层报 `ValueError`，`control_orbit` 边界改写为 `CONTROL_FAILED`，`message` 指明模式与缺失的布局参数。

下一步：[转移设计](/guide/transfer.html)。
