# 转移设计

e2m2e 是一个地月空间工具集，承载地月空间各类任务所需的算法。`Facade.design_orbit` 的 `transfer_design` 任务设计一段地月或地心转移，覆盖脉冲、借力、低能与连续小推力路径。行星际多借力链搜索与多段低推力预设计已迁至独立仓库 [e2m2e-interplanetary](https://github.com/ouyangjiahong26/e2m2e-interplanetary)。

## 支持的转移类型

转移形状按 `shape.transfer_type` 分五种，每种模型只接受本类型字段，TLI 历元与停泊轨道设置放在 `window`：

| 类型 | 额外输入 | 适用 |
| --- | --- | --- |
| `hohmann` | `target_orbit_radius_km`、`tof_range` | 两体直接转移，快速估量 |
| `lunar_gravity_assist` | 会合系 `target_ephemeris`、`lga_search_params` | 借月球引力改变到达几何 |
| `weak_stability_boundary` | 会合系 `target_ephemeris`、`wsb_search_params` | 弱稳定边界低能捕获 |
| `low_thrust` | `engine_config`、`initial_mass` | 连续小推力，Q-law 分段 |
| `patched_conic` | `bplane_target` 或 `departure_asymptote`，配 `tof_range` | 月心 B 平面或双曲渐近线参数化目标 |

## 霍曼转移

```python
from e2m2e.api import DesignOrbitRequest, Facade

result = Facade().design_orbit(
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
    )
)
print(result.status.name, result.cause.name, result.message)
print(result.transfer_type, result.delta_v)
print(result.members[0].orbit.frame)
for event in result.maneuver_events:
    print(event.kind, round(event.t_sec / 86400.0, 2), round(event.dv_km_s, 4))
```

`hohmann` 是地心惯性系的两体几何。使用前须按安装指南准备 SPICE 内核环境。

## 会合系目标星历的单位

`lunar_gravity_assist` 与 `weak_stability_boundary` 的 `target_ephemeris` 要会合系物理单位状态（km、km/s），编排器随后再除以单位做无量纲化。

设计响应的 `states` 是无量纲会合系状态，按固定长度单位 384400 km 与速度单位 1.0245 km/s 换算后即可传入。坐标转换的 `j2000_to_synodic` 输出同样无量纲，但长度单位是当刻地月距离，速度单位随历元变化。构造目标星历时用设计响应的 `states`，两套无量纲单位不要混用。

`target_ephemeris` 接受 `ndarray`（n, 6）、`NominalOrbit` 或 `EphemerisTable`，后两者按其中的数值原样取用，不做系转换。传二维 list 会报 `TRANSFER_FAILED`。

## 输出判读

转移任务沿用统一任务框架，响应同时提供转移摘要与成员列表：

- `delta_v`：总特征速度，km/s。
- `maneuver_events`：结构化机动事件，按 `t_sec` 升序，`kind` 是事件类型，`dv_km_s` 是该次脉冲。
- `trajectory` 与 `trajectory_times`：会合旋转系、质心原点、物理 km 与 km/s。
- `trajectory_gcrs_km`：并行的惯性几何段，共享时刻序列。
- `state_frame`：轨迹所在系。
- `members`：唯一成员携带 `status`、`cause`、`message` 与 `orbit` 轨迹快照，形状与其他 `design_orbit` 任务一致。

## 长任务

`transfer_design` 是 `design_orbit` 的长任务种类之一。经 MCP、CLI 或 sidecar 调用时在 worker 子进程里执行，取消即 kill 子进程。进程内调用是同步的，可以用 `progress_callback` 接收进度，形状为 `cb(fraction, message)`。

## 失败处理

- 搜索类不可行：返回 `INFEASIBLE` 等状态，不抛异常。
- 请求校验拒绝：报 `INVALID_PARAMS`。
- 低推力不收敛或约束冲突：返回状态三元组，`message` 说明结局。
- 目标星历类型不对：报 `TRANSFER_FAILED`。
- 缺内核：需要星历的转移类型会报错并列出缺失文件。

下一步：[轨道库](/guide/catalog.html)。
