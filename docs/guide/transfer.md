# 转移设计

三个工具回答三个问题：`transfer_design` 设计一段转移，`mission_architecture_search` 在多段借力链上做网格搜索，`low_thrust_preliminary` 做低推力预设计。先看任务处在哪个阶段，再选工具。

## 选哪个工具

| 你的问题 | 用 |
| --- | --- |
| 一段地月或地心转移，给脉冲或借力方案 | `transfer_design` |
| 多段天体序列上有没有可行的借力链 | `mission_architecture_search` |
| 连续小推力，先要质量预算与中冲量剖面 | `low_thrust_preliminary` |

`transfer_design` 按 `transfer_type` 分五种：

| 类型 | 额外输入 | 适用 |
| --- | --- | --- |
| `hohmann` | `target_orbit_radius_km`、`tof_range` | 两体直接转移，快速估量 |
| `lunar_gravity_assist` | 会合系 `target_ephemeris`、`lga_search_params` | 借月球引力改变到达几何 |
| `weak_stability_boundary` | 会合系 `target_ephemeris`、`wsb_search_params` | 弱稳定边界低能捕获 |
| `low_thrust` | `engine_config`、`initial_mass` | 连续小推力，Q-law 分段 |
| `patched_conic` | `bplane_target` 或 `departure_asymptote`，配 `tof_range` | 月心 B 平面或双曲渐近线参数化目标 |

## 霍曼转移

```python
from e2m2e.api import Facade

result = Facade().transfer_design(
    transfer_type="hohmann",
    tli_epoch="2027-08-02T00:00:00",
    target_orbit_radius_km=384400.0,
    tof_range=[4.0, 6.0],
)
print(result.status.name, result.cause.name, result.message)
print(result.transfer_type, result.delta_v)
for event in result.maneuver_events:
    print(event.kind, round(event.t_sec / 86400.0, 2), round(event.dv_km_s, 4))
```

`hohmann` 是地心惯性系的两体几何，不需要 SPICE 内核。

## 多段借力架构搜索

```python
result = Facade().mission_architecture_search(
    body_sequence=["EARTH", "VENUS"],
    launch_window=[2470541.5, 2470543.5],
    launch_window_step_days=1.0,
    leg_tof_ranges=[[100.0, 110.0]],
    leg_tof_step_days=5.0,
    min_flyby_pericenter_km=[],
    top_n=3,
)
print(result.status.name, result.cause.name, len(result.candidates))
for candidate in result.candidates:
    print(candidate.launch_epoch_jd_tdb, candidate.total_delta_v_km_s)
```

维度关系：`body_sequence` 每多一个天体，`leg_tof_ranges` 多一段，`min_flyby_pericenter_km` 给中间天体各一项，所以它比天体序列少二。相邻两段在该天体的双曲余速按 `v_inf_match_tol_km_s` 匹配。窗口内没有可闭合的链时返回 `INFEASIBLE`，候选为空。

## 低推力预设计

`conic` 档是二体初猜，仅作快速筛选，使用前仍须按安装指南准备 SPICE 内核环境：

```python
import math

from e2m2e.api import Facade
from e2m2e.data.constants import AU_KM, Datum

mu_sun = Datum.DE440.sun_gm
r1, r2 = AU_KM, 1.5 * AU_KM
v1, v2 = math.sqrt(mu_sun / r1), math.sqrt(mu_sun / r2)
tof = math.pi * math.sqrt(((r1 + r2) / 2.0) ** 3 / mu_sun)

result = Facade().low_thrust_preliminary(
    backend="conic",
    departure_state=[r1, 0.0, 0.0, 0.0, v1, 0.0],
    nodes=[{"kind": "rendezvous", "state": [-r2, 0.0, 0.0, 0.0, -v2, 0.0]}],
    leg_tofs_s=[tof],
    mu_km3_s2=mu_sun,
    initial_mass_kg=1000.0,
    propulsion={"isp_s": 3000.0, "t_max_n": 5.0},
    n_segments=6,
    guess="edelbaum",
)
print(result.status.name, result.delta_v_total_km_s, result.fuel_kg, result.n_iter)
```

`n_segments` 是每段的等分中冲量段数。段数越多离散误差越小，非线性规划也越难收敛。

## 会合系目标星历的单位

`lunar_gravity_assist` 与 `weak_stability_boundary` 的 `target_ephemeris` 要会合系物理单位状态（km、km/s），编排器随后再除以单位做无量纲化。

设计响应的 `states` 是无量纲会合系状态，按固定长度单位 384400 km 与速度单位 1.0245 km/s 换算后即可传入。坐标转换的 `j2000_to_synodic` 输出同样无量纲，但长度单位是当刻地月距离，速度单位随历元变化。构造目标星历时用设计响应的 `states`，两套无量纲单位不要混用。

`target_ephemeris` 接受 `ndarray`（n, 6）、`NominalOrbit` 或 `EphemerisTable`，后两者按其中的数值原样取用，不做系转换。传二维 list 会报 `TRANSFER_FAILED`。

## 输出判读

`transfer_design` 的共有字段：

- `delta_v`：总特征速度，km/s。
- `maneuver_events`：结构化机动事件，按 `t_sec` 升序，`kind` 是事件类型，`dv_km_s` 是该次脉冲。
- `trajectory` 与 `trajectory_times`：会合旋转系、质心原点、物理 km 与 km/s。
- `trajectory_gcrs_km`：并行的惯性几何段，共享时刻序列。
- `state_frame`：轨迹所在系。

`mission_architecture_search` 的 `candidates` 每项是 `MgaChainCandidate`：`launch_epoch_jd_tdb`、`leg_tofs_days`、首末段双曲余速、`total_delta_v_km_s`，`flybys` 给各借力点的双曲余速、转角、近心点半径与借力前后的日心 Tisserand 参数。

`low_thrust_preliminary` 的返回按段给：`delta_v_total_km_s`、`fuel_kg`、`final_mass_kg`、`legs`（`impulses_km_s`、`impulse_times_s`、`node_times_s`、`matchpoint_residual`）与 `n_iter`。

## 长任务

`transfer_design`、`mission_architecture_search` 与 `low_thrust_preliminary` 标记为长任务。经 MCP、CLI 或 sidecar 调用时在 worker 子进程里执行，取消即 kill 子进程。进程内调用是同步的，可以用 `progress_callback` 接收进度，形状为 `cb(fraction, message)`。

## 失败处理

- 搜索类不可行：返回 `INFEASIBLE` 等状态，不抛异常。
- 序列长度与区间长度不一致：请求校验拒绝，报 `INVALID_PARAMS`。
- 低推力不收敛或约束冲突：返回状态三元组，`message` 说明结局。
- 目标星历类型不对：报 `TRANSFER_FAILED`。
- 缺内核：`lunar_gravity_assist`、`weak_stability_boundary` 与 MGA 的 GM 与天体状态需要内核，报错会列出缺失文件。

下一步：[轨道库](/guide/catalog.html)。
