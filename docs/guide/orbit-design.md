# 轨道设计

`design_orbit` 一个入口覆盖驻留单轨设计、驻留轨道族延拓、参数扫描、拟 DRO 单条设计与分支延拓、转移轨道设计与相对运动轨道设计。请求用 `kind` 判别任务，轨道形状参数放在按族判别的 `shape` 或 `family` 中，公共时间窗口放在 `window`，摄动与修正设置放在 `advanced`。

## 先选族

| 你想要 | `orbit_type` | 必填形状参数 | 备注 |
| --- | --- | --- | --- |
| 地月 L1/L2 Halo | `halo` | `collinear_point`、`amplitude` | 振幅是参考状态 z 坐标，正为北族 |
| 近直线 Halo | `nrho` | `collinear_point`、`perilune_height` | 近月点高度 100 到 40000 km |
| 远距逆行轨道 | `dro` | `amplitude` | 振幅是一个周期内月心距最小与最大的均值 |
| 共线点平面 Lyapunov | `lyapunov` | `collinear_point`、`amplitude` | 振幅是 `max|y|`，支持 L1、L2、L3 |
| 共线点李萨如 | `lissajous` | `collinear_point`、`amplitude_in`、`amplitude_out` | L1 到 L3 |
| L4/L5 三频李萨如 | `l4` 或 `l5` | `amplitude_in`、`amplitude_out` | 三模态一阶初猜加星历固定时刻打靶 |
| 轴向或垂直族 | `axial`、`vertical` | `collinear_point`、`amplitude` | 振幅带符号区分上族与下族 |
| 三角点周期族 | `l4_short_period_orbit` 等 | `amplitude` | 短周期、长周期与马蹄三类 |
| 椭圆冻结轨道 | `elliptical_lunar_frozen_orbit` | `semi_major_axis`、`inclination` | 近月点幅角缺省 270 |
| 近地三类 | `low_earth_orbit` 等 | `semi_major_axis`、`eccentricity`、`inclination` | 有缺省根数，可直接运行 |

单轨任务的形状模型是 `shape` 中按 `orbit_type` 判别的独立模型，只接受本族字段。每条请求的合法区间用 `valid_ranges` 查，不靠背表。

## 设计一条 Halo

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
            "window": {
                "epoch": [2024, 1, 1, 0, 0, 0.0],
                "duration": 7.0 * 86400.0,
                "output_step": 3600.0,
            },
        }
    )
)
result = response.members[0].orbit
if result.status.name != "CONVERGED":
    raise SystemExit(f"{result.status.name} / {result.cause.name}: {result.message}")
```

`amplitude` 是参考状态 z 坐标，正为北族、负为南族。`collinear_point` 取 1 或 2。

## 设计一条 NRHO

```python
request = DesignOrbitRequest.model_validate(
    {
        "kind": "orbit_design",
        "shape": {
            "orbit_type": "nrho",
            "collinear_point": 2,
            "perilune_height": 1000.0,
            "north_south": 2,
        },
        "window": {"duration": 27.0 * 86400.0},
    }
)
result = design_orbit(request).members[0].orbit
```

NRHO 的近月点高度下限 100 km，上限 40000 km。`north_south` 决定面外参考状态的 z 符号，缺省南族。

## 设计一条 DRO

```python
request = DesignOrbitRequest.model_validate(
    {
        "kind": "orbit_design",
        "shape": {"orbit_type": "dro", "amplitude": 30000.0},
        "window": {"duration": 30.0 * 86400.0},
    }
)
result = design_orbit(request).members[0].orbit
```

DRO 的可设计振幅从 1737 km 到 200000 km。150000 km 到 170000 km 属逃逸带，长期传播可能给出 `DIVERGED` 或有界性告警。要做长期任务先用 `orbit_propagation` 验一遍。

## 设计 L4/L5 三频李萨如

L4 与 L5 在地月 mu 下是椭圆型平衡点，邻域是三个不可约频率的叠加，轨道是拟周期而不是周期。设计与共线点族用同一入口：

```python
request = DesignOrbitRequest.model_validate(
    {
        "kind": "orbit_design",
        "shape": {
            "orbit_type": "l4",
            "amplitude_in": 20000.0,
            "amplitude_out": 6000.0,
            "phase_in": 0.0,
            "phase_out": 0.0,
        },
        "window": {"duration": 180.0 * 86400.0, "output_step": 3600.0},
    }
)
orbit = design_orbit(request).members[0].orbit
print(orbit.status.name, orbit.correction_iterations, orbit.cr3bp_jacobi)
```

`amplitude_in` 按约定均分给面内短周期与长周期两个模态，`phase_in` 同时作用于两者。可设计包络：`l4` 面内振幅到 100000 km，`l5` 到 95000 km。`l5` 的 95000 km 以上没有长期有界证据，超出直接在请求校验处拒绝。

::: warning 有限弧长不是长期有界保证
20000 km 面内振幅、6000 km 面外振幅的轨迹相对 L4/L5 的最大偏离随弧长增长：L4 首月约 18000 km，180 天约 64000 km，730 天约 250000 km。长期驻留要靠[轨道保持](/guide/station-keeping.html)，不能把长时间自由传播的轨迹当作任务轨道。
:::

## 设计三角点周期族

短周期、长周期与马蹄轨道用全周期延拓，入口仍是 `design_orbit`，`orbit_type` 取具体族名：

```python
request = DesignOrbitRequest.model_validate(
    {
        "kind": "orbit_design",
        "shape": {"orbit_type": "l4_short_period_orbit", "amplitude": 20000.0},
        "window": {"duration": 30.0 * 86400.0},
    }
)
spo = design_orbit(request).members[0].orbit
```

`l4_short_period_orbit`、`l4_long_period_orbit`、`l4_horseshoe` 及其 L5 对应族的振幅是距 L4/L5 径向距离最小与最大的均值。

## 生成一整族

族延拓也使用 `design_orbit`，以 `kind="orbit_family"` 区分任务。族形状放在 `family` 中，所有成员的星历修正共用 `window` 与 `advanced`，起点由 `start` 指定为内置初猜、已设计轨道结果或轨道库记录。给定显式起点时，族从该起点继续延拓，起点保留为首个成员，总数仍受 `n_orbits` 限制。每个生成成员同时包含 CR3BP 参考轨道与星历修正后的任务轨道，成功成员逐成员入库，一轨一记录，记录同时保存 CR3BP 与星历数组段。

```python
family = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "orbit_family",
            "family": {
                "orbit_type": "halo",
                "libration_point": 2,
                "max_amplitude_km": 40000.0,
            },
            "n_orbits": 5,
            "window": {"duration": 7.0 * 86400.0, "output_step": 3600.0},
        }
    )
)
print(
    family.status.name,
    family.generated_members,
    family.succeeded_members,
    family.failed_members,
    family.stop_reason.value,
    family.family_id,
)
```

成员星历修正失败时，该成员保留 CR3BP 参考轨道并携带失败状态三元组，其他成功成员继续返回。`generated_members` 是生成的 CR3BP 成员数，`succeeded_members` 是完成星历修正的成员数，`failed_members` 是修正失败的成员数。`stop_reason` 区分 `member_limit`、`family_fold`、`continuation_failed` 与 `ephemeris_correction_failed`。

按族适用的字段不同：

| 族 | 族生成参数 |
| --- | --- |
| `halo`、`axial`、`vertical` | `max_amplitude_km`，带符号区分北南或上下 |
| `lyapunov` | 振幅上下限与 `continuation_direction` |
| `nrho` | `north_south`、`perilune_height_max_km`、`continuation_direction` |
| `lissajous` | `amplitude_in_km`、`amplitude_out_km`、`phase_in`、`phase_out` |
| `dro`、`direct_prograde_orbit`、`low_lunar_orbit` | 振幅上下限，低月轨另给 `direction` |
| 三角点三族 | 振幅上下限、延拓方向与 `match_tolerance_km` |

L4/L5 李萨如族的成员按面内振幅线性扫描，面外振幅全体固定。成员由三模态谱线性初猜直接作非线性 CR3BP 传播，相对 L4/L5 的最大位置偏离不超过 1.5 倍线性振幅和才收录，否则以 `INFEASIBLE` 加 `CONSTRAINT_VIOLATION` 软失败并保留已收录成员。

族生成的 Field 与取值见[参考层的族模型](/reference/api/e2m2e/api/models/family.html)。

## 设计拟 DRO

拟 DRO 单条设计使用 `kind="quasi_dro_design"`，单分支延拓使用 `kind="quasi_dro_continuation"`。种子由 `seed` 给出，支持内置平面 DRO、已设计轨道结果与轨道库记录。`w_xy` 是面内切片平均振幅，`w_z` 是法向切片平均振幅，`w_z=0` 为二维平面分支，`w_xy=0` 为二维法向分支，两者均正为三维混合分支。单条设计的频闪周期必须等于种子 DRO 的周期。

```python
quasi = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "quasi_dro_design",
            "seed": {"source": "builtin_dro", "amplitude_km": 46000.0},
            "w_xy": 1e-3,
            "w_z": 0.0,
            "n_xy": 17,
            "n_z": 1,
            "sample_periods": 1,
            "samples_per_period": 100,
        }
    )
)
torus = quasi.members[0].orbit
print(torus.branch.value, torus.mean_amplitudes, torus.max_deviations)
```

成员返回状态三元组、环面截面或采样轨迹、不变性残差、共轭性残差、旋转数、两个第二周期、平均振幅、最大偏离与月心距范围。分支延拓固定频闪周期，沿 `direction` 给出的平均振幅方向生成成员，保留已收敛成员并返回结构化 `stop_reason`。拟 DRO 任务不写入轨道库。字段与取值范围见 `valid_ranges()` 按任务与分支给出的 `quasi_dro_ranges` 与 `quasi_dro_options`。

## 设计转移轨道

转移设计同样是 `design_orbit` 的任务，以 `kind="transfer_design"` 区分。转移形状放在 `shape` 中，按 `transfer_type` 建模，TLI 历元与停泊轨道设置放在 `window`。

```python
transfer = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "transfer_design",
            "shape": {
                "transfer_type": "hohmann",
                "target_orbit_radius_km": 384400.0,
                "tof_range": [4.0, 6.0],
            },
            "window": {"tli_epoch": "2027-08-02T00:00:00", "parking_alt_km": 200.0},
        }
    )
)
print(transfer.status.name, transfer.delta_v, transfer.members[0].orbit.frame)
```

转移设计已并入统一的 `design_orbit` 任务入口，`transfer_type` 及其条件字段不再放在顶层。`hohmann`、`lunar_gravity_assist`、`weak_stability_boundary`、`low_thrust` 与 `patched_conic` 各有独立形状模型，跨类型字段在模型边界拒绝。

## 设计相对运动轨道

相对运动轨道设计使用 `kind="relative_motion_design"`。名义轨道可以来自轨道库记录，也可以直接携带已设计轨道结果中的 CR3BP 状态序列。相对位置节点可以直接给出，也可以由名义轨道 LVLH 系内的空间圆生成。

```python
relative = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "relative_motion_design",
            "nominal_orbit": {"source": "catalog_record", "record_id": "..."},
            "times": [0.0, 0.1, 0.2],
            "circular": {"normal": [0.0, 0.0, 1.0], "radius": 0.001},
            "samples_per_segment": 20,
        }
    )
)
print(relative.status.name, relative.total_dv, relative.members[0].orbit.states)
```

响应沿用状态三元组与成员列表，`total_dv` 与 `maneuvers` 给出总脉冲与逐节点脉冲，求解失败且没有有限总脉冲时 `total_dv` 为 `None`。更细的接近分析与编队算法继续保留在 `e2m2e.algorithm.proximity`。

## 修正方法与时长

单轨与族延拓的 `correction_method` 放在 `advanced` 中，缺省按族分派：

| 族 | 缺省方法 |
| --- | --- |
| `halo`、`nrho`、`direct_prograde_orbit`、`lyapunov`、顺行低月轨 | `segmented` 分段打靶 |
| 逆行低月轨与其他 CR3BP 族 | `two_level` 两级修正 |

显式传入与族冲突的方法时，库会告警并改写为按族分派的值。

`window.duration` 只决定星历采样弧段，不影响设计本身。单轨缺省按时长规则填：近地三类 86400 秒，冻结轨道 60 天，Lyapunov L3 约一个周期，L1/L2 缺省一年。族延拓未给 `window.duration` 时按各成员的一个参考周期修正。要画图就把它设成 3 到 7 天，采样间隔 600 到 3600 秒。

## 返回判读

- 状态三元组：响应和每个成员都有 `status`、`cause` 与 `message`。`CONVERGED` 表示任务成功。
- `members`：所有设计任务共有的成员列表。单轨设计只有一个成员，族延拓为每个生成成员提供一个成员。
- `members[i].orbit`：成功成员是 `OrbitDesignDetails`，同时含 CR3BP 参考轨道（`states`、`times`）和星历修正后的 `ephemeris`。修正失败的成员保留 `OrbitDesignTrajectory` 形状的 CR3BP 参考轨道。
- `initial_state`：历元处 GCRS 惯性系修正后状态，km 与 km/s。
- `cr3bp_jacobi`：CR3BP Jacobi 常数。
- `correction_method` 与 `correction_iterations`：实际执行的修正方法与迭代次数。
- `ephemeris`：带摄动的标称星历，含 UTC、GCRS 与会合系两套坐标。可直接作为[轨道保持](/guide/station-keeping.html)的输入，或画图检查。
- 成员中的 `record_id` 是配置了轨道库时自动入库的记录 id。族成员记录同时保存 `cr3bp/` 与 `eph/` 数组段。

## 失败处理

- 振幅或参数越界：请求校验拒绝，报 `INVALID_PARAMS`，`message` 指出字段与区间。
- 迭代到上限：返回 `MAX_ITERATIONS` 加 `MAX_ITERATIONS_REACHED`。降振幅、改 `correction_method` 或缩小 `duration`。
- 单轨星历修正不收敛并抛 `DesignNotConvergedError`：`design_orbit` 边界改写为 `OrbitError`，错误码 `DESIGN_FAILED`。
- 族成员星历修正失败：成员返回失败状态三元组，其他成员保留，族响应给出成功与失败计数并设置 `stop_reason`。
- 内核缺失：设计和族生成要求内核环境齐备，缺失时在构造处报错并列出缺失文件。
- 扩展缺失：抛 `RustExtensionUnavailableError`，按提示执行 `make dev`。

下一步：[星历传播](/guide/propagation.html)。
