# 概念与约定

## 产品定位

e2m2e 是一个地月空间工具集，承载地月空间各类任务所需的算法。只要任务发生在地月空间，所需算法和能力都可以在 e2m2e 中找到并按任务组合，并以稳定、高保真的方式实现。

地月空间分区分析、HJB 与水平集工具链、行星际借力与低推力预设计分别由独立仓库 `e2m2e-spatiography`、`e2m2e-hjb` 与 `e2m2e-interplanetary` 维护。

## 返回约定

工具的返回遵守三条约定。状态三元组说明结果是否成立与失败的原因，单位约定说明长度与时间的单位，请求值域是每个请求字段允许的取值范围。

## 状态三元组

每个任务响应都带 `status`、`cause` 与 `message`。成功与失败都用同一组字段表达，不要用有没有抛异常来判断结果。

进程内返回的是枚举成员，示例打印 `.name` 得到大写的成员名。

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

## 请求值域

每个请求模型声明自己的条件值域，构造请求时按下面的区间校验。越界的请求在构造时被拒绝。走条件值域校验的字段，报错信息给出字段与区间，写法与下表的区间列一致。先被字段约束拦下的越界，报错信息由校验库给出，不带区间写法。方括号表示闭区间，圆括号表示开区间，无下界与无上界表示该侧不设限。单位列为空表示无量纲或计数值。

上下文列写轨道类型或族名，绑定平动点的再接 `_L` 与平动点编号，例如 `halo_L1`。单轨设计的 `lyapunov` 覆盖 L1 与 L2，`lyapunov_L3` 单独一档。族生成里不绑定平动点的族只写族名。

### 单轨设计的条件值域

| 上下文 | 字段 | 区间 | 单位 | 排除值 |
| --- | --- | --- | --- | --- |
| dro | amplitude_out | (0.0, 76000.0] | km |  |
| dro | amplitude | [1737.0, 200000.0] | km |  |
| direct_prograde_orbit | amplitude_out | (0.0, 76000.0] | km |  |
| direct_prograde_orbit | amplitude | [1737.0, 27000.0] | km |  |
| low_lunar_orbit | amplitude_out | (0.0, 76000.0] | km |  |
| low_lunar_orbit | amplitude | [5500.0, 11400.0] | km |  |
| nrho | amplitude_out | (0.0, 76000.0] | km |  |
| nrho | perilune_height | [100.0, 40000.0] | km |  |
| resonant_orbit | amplitude_out | (0.0, 76000.0] | km |  |
| resonant_orbit | amplitude | [145000.0, 700000.0] | km |  |
| resonant_orbit | resonance_p | [1, 4] |  |  |
| resonant_orbit | resonance_q | [1, 3] |  |  |
| l4 | amplitude_out | (0.0, 76000.0] | km |  |
| l4 | amplitude_in | (0.0, 100000.0] | km |  |
| l5 | amplitude_out | (0.0, 76000.0] | km |  |
| l5 | amplitude_in | (0.0, 95000.0] | km |  |
| axial | amplitude_out | (0.0, 76000.0] | km |  |
| axial | amplitude | [-60000.0, 60000.0] | km |  |
| vertical | amplitude_out | (0.0, 76000.0] | km |  |
| vertical | amplitude | [-60000.0, 60000.0] | km | 0.0 |
| lyapunov | amplitude_out | (0.0, 76000.0] | km |  |
| lyapunov | amplitude | [5000.0, 60000.0] | km |  |
| l4_short_period_orbit | amplitude_out | (0.0, 76000.0] | km |  |
| l4_short_period_orbit | amplitude | [1737.0, 200000.0] | km |  |
| l5_short_period_orbit | amplitude_out | (0.0, 76000.0] | km |  |
| l5_short_period_orbit | amplitude | [1737.0, 200000.0] | km |  |
| l4_long_period_orbit | amplitude_out | (0.0, 76000.0] | km |  |
| l4_long_period_orbit | amplitude | [1000.0, 110000.0] | km |  |
| l5_long_period_orbit | amplitude_out | (0.0, 76000.0] | km |  |
| l5_long_period_orbit | amplitude | [1000.0, 110000.0] | km |  |
| l4_horseshoe | amplitude_out | (0.0, 76000.0] | km |  |
| l4_horseshoe | amplitude | [50000.0, 110000.0] | km |  |
| l5_horseshoe | amplitude_out | (0.0, 76000.0] | km |  |
| l5_horseshoe | amplitude | [50000.0, 110000.0] | km |  |
| elliptical_lunar_frozen_orbit | amplitude_out | (0.0, 76000.0] | km |  |
| low_earth_orbit | semi_major_axis | [6578.137, 8378.137] | km |  |
| low_earth_orbit | eccentricity | [0.0, 0.25) |  |  |
| low_earth_orbit | inclination | [0.0, 180.0] | deg |  |
| medium_earth_orbit | semi_major_axis | [7478.138, 50000.0] | km |  |
| medium_earth_orbit | eccentricity | [0.0, 0.25) |  |  |
| medium_earth_orbit | inclination | [0.0, 180.0] | deg |  |
| highly_elliptical_orbit | semi_major_axis | [8770.85, 50000.0] | km |  |
| highly_elliptical_orbit | eccentricity | [0.25, 0.85] |  |  |
| highly_elliptical_orbit | inclination | [0.0, 180.0] | deg |  |
| halo_L1 | amplitude_out | (0.0, 76000.0] | km |  |
| halo_L1 | amplitude | [-26908.0, 26908.0] | km |  |
| halo_L2 | amplitude_out | (0.0, 76000.0] | km |  |
| halo_L2 | amplitude | [-77000.0, 77000.0] | km |  |
| lissajous_L1 | amplitude_in | (0.0, 7600.0] | km |  |
| lissajous_L1 | amplitude_out | (0.0, 7600.0] | km |  |
| lissajous_L2 | amplitude_in | (0.0, 7600.0] | km |  |
| lissajous_L2 | amplitude_out | (0.0, 7600.0] | km |  |
| lissajous_L3 | amplitude_in | (0.0, 100000.0] | km |  |
| lissajous_L3 | amplitude_out | (0.0, 100000.0] | km |  |
| lyapunov_L3 | amplitude_out | (0.0, 76000.0] | km |  |
| lyapunov_L3 | amplitude | [5000.0, 95000.0] | km |  |

### 单轨设计的离散选项

| 上下文 | 字段 | 合法值 |
| --- | --- | --- |
| low_lunar_orbit | direction | prograde、retrograde |
| resonant_orbit | resonance_direction | prograde、retrograde |

`direction` 只适用于 `low_lunar_orbit`。`resonance_direction` 取 retrograde 时只支持 2:1 共振比，其余比值在请求校验时被拒绝。

### 族生成的条件值域

| 上下文 | 字段 | 区间 | 单位 | 排除值 |
| --- | --- | --- | --- | --- |
| halo_L1 | libration_point | [1, 2] |  |  |
| halo_L1 | max_amplitude_km | [-26908.000000000004, 26908.000000000004] | km | 0.0 |
| halo_L2 | libration_point | [1, 2] |  |  |
| halo_L2 | max_amplitude_km | [-57660.0, 57660.0] | km | 0.0 |
| nrho_L1 | libration_point | [1, 2] |  |  |
| nrho_L1 | north_south | [1, 2] |  |  |
| nrho_L1 | perilune_height_max_km | [1000.0, 40000.0] | km |  |
| nrho_L2 | libration_point | [1, 2] |  |  |
| nrho_L2 | north_south | [1, 2] |  |  |
| nrho_L2 | perilune_height_max_km | [1000.0, 40000.0] | km |  |
| axial_L1 | libration_point | [1, 2] |  |  |
| axial_L1 | max_amplitude_km | [-60000.0, 60000.0] | km | 0.0 |
| axial_L2 | libration_point | [1, 2] |  |  |
| axial_L2 | max_amplitude_km | [-60000.0, 60000.0] | km | 0.0 |
| lyapunov_L1 | libration_point | [1, 3] |  |  |
| lyapunov_L1 | min_amplitude_km | [5000.0, 200000.0] | km |  |
| lyapunov_L1 | max_amplitude_km | [5000.0, 200000.0] | km |  |
| lyapunov_L2 | libration_point | [1, 3] |  |  |
| lyapunov_L2 | min_amplitude_km | [5000.0, 210000.0] | km |  |
| lyapunov_L2 | max_amplitude_km | [5000.0, 210000.0] | km |  |
| lyapunov_L3 | libration_point | [1, 3] |  |  |
| lyapunov_L3 | min_amplitude_km | [5000.0, 200000.0] | km |  |
| lyapunov_L3 | max_amplitude_km | [5000.0, 200000.0] | km |  |
| vertical_L1 | libration_point | [1, 2] |  |  |
| vertical_L1 | max_amplitude_km | [-60000.0, 60000.0] | km | 0.0 |
| vertical_L2 | libration_point | [1, 2] |  |  |
| vertical_L2 | max_amplitude_km | [-60000.0, 60000.0] | km | 0.0 |
| lissajous_L1 | libration_point | [1, 5] |  |  |
| lissajous_L1 | amplitude_in_km | (0.0, 7600.0] | km |  |
| lissajous_L1 | amplitude_out_km | (0.0, 7600.0] | km |  |
| lissajous_L1 | phase_in | [0.0, 1.0] |  |  |
| lissajous_L1 | phase_out | [0.0, 1.0] |  |  |
| lissajous_L2 | libration_point | [1, 5] |  |  |
| lissajous_L2 | amplitude_in_km | (0.0, 7600.0] | km |  |
| lissajous_L2 | amplitude_out_km | (0.0, 7600.0] | km |  |
| lissajous_L2 | phase_in | [0.0, 1.0] |  |  |
| lissajous_L2 | phase_out | [0.0, 1.0] |  |  |
| lissajous_L3 | libration_point | [1, 5] |  |  |
| lissajous_L3 | amplitude_in_km | (0.0, 100000.0] | km |  |
| lissajous_L3 | amplitude_out_km | (0.0, 100000.0] | km |  |
| lissajous_L3 | phase_in | [0.0, 1.0] |  |  |
| lissajous_L3 | phase_out | [0.0, 1.0] |  |  |
| lissajous_L4 | libration_point | [1, 5] |  |  |
| lissajous_L4 | amplitude_in_km | (0.0, 40000.0] | km |  |
| lissajous_L4 | amplitude_out_km | (0.0, 40000.0] | km |  |
| lissajous_L4 | phase_in | [0.0, 1.0] |  |  |
| lissajous_L4 | phase_out | [0.0, 1.0] |  |  |
| lissajous_L5 | libration_point | [1, 5] |  |  |
| lissajous_L5 | amplitude_in_km | (0.0, 40000.0] | km |  |
| lissajous_L5 | amplitude_out_km | (0.0, 40000.0] | km |  |
| lissajous_L5 | phase_in | [0.0, 1.0] |  |  |
| lissajous_L5 | phase_out | [0.0, 1.0] |  |  |
| short_period_orbit_L4 | libration_point | [4, 5] |  |  |
| short_period_orbit_L4 | min_amplitude_km | [1737.0, 75000.0] | km |  |
| short_period_orbit_L4 | max_amplitude_km | [1737.0, 75000.0] | km |  |
| short_period_orbit_L4 | match_tolerance_km | (0.0, 5000.0] | km |  |
| short_period_orbit_L5 | libration_point | [4, 5] |  |  |
| short_period_orbit_L5 | min_amplitude_km | [1737.0, 75000.0] | km |  |
| short_period_orbit_L5 | max_amplitude_km | [1737.0, 75000.0] | km |  |
| short_period_orbit_L5 | match_tolerance_km | (0.0, 5000.0] | km |  |
| long_period_orbit_L4 | libration_point | [4, 5] |  |  |
| long_period_orbit_L4 | min_amplitude_km | [1000.0, 110000.0] | km |  |
| long_period_orbit_L4 | max_amplitude_km | [1000.0, 110000.0] | km |  |
| long_period_orbit_L4 | match_tolerance_km | (0.0, 5000.0] | km |  |
| long_period_orbit_L5 | libration_point | [4, 5] |  |  |
| long_period_orbit_L5 | min_amplitude_km | [1000.0, 110000.0] | km |  |
| long_period_orbit_L5 | max_amplitude_km | [1000.0, 110000.0] | km |  |
| long_period_orbit_L5 | match_tolerance_km | (0.0, 5000.0] | km |  |
| horseshoe_L4 | libration_point | [4, 5] |  |  |
| horseshoe_L4 | min_amplitude_km | [50000.0, 110000.0] | km |  |
| horseshoe_L4 | max_amplitude_km | [50000.0, 110000.0] | km |  |
| horseshoe_L4 | match_tolerance_km | (0.0, 5000.0] | km |  |
| horseshoe_L5 | libration_point | [4, 5] |  |  |
| horseshoe_L5 | min_amplitude_km | [50000.0, 110000.0] | km |  |
| horseshoe_L5 | max_amplitude_km | [50000.0, 110000.0] | km |  |
| horseshoe_L5 | match_tolerance_km | (0.0, 5000.0] | km |  |
| dro | min_amplitude_km | [1737.0, 480000.0] | km |  |
| dro | max_amplitude_km | [1737.0, 480000.0] | km |  |
| direct_prograde_orbit | min_amplitude_km | [1737.0, 27500.0] | km |  |
| direct_prograde_orbit | max_amplitude_km | [1737.0, 27500.0] | km |  |
| low_lunar_orbit | min_amplitude_km | [2100.0, 11400.0] | km |  |
| low_lunar_orbit | max_amplitude_km | [2100.0, 11400.0] | km |  |
| resonant_orbit | min_amplitude_km | [145000.0, 700000.0] | km |  |
| resonant_orbit | max_amplitude_km | [145000.0, 700000.0] | km |  |
| resonant_orbit | resonance_p | [1, 4] |  |  |
| resonant_orbit | resonance_q | [1, 3] |  |  |
| figure_eight_L2 | libration_point | [2, 2] |  |  |
| figure_eight_L2 | north_south | [1, 2] |  |  |
| figure_eight_L2 | min_x0_km | [388900.0, 411600.0] | km |  |
| figure_eight_L2 | max_x0_km | [388900.0, 411600.0] | km |  |
| ring_L2 | libration_point | [2, 2] |  |  |
| ring_L2 | north_south | [1, 2] |  |  |
| ring_L2 | min_x0_km | [426400.0, 453500.0] | km |  |
| ring_L2 | max_x0_km | [426400.0, 453500.0] | km |  |

### 族生成的离散选项

| 族 | 字段 | 合法值 |
| --- | --- | --- |
| halo | sampling_mode | natural-z0 |
| nrho | continuation_direction | toward-moon |
| nrho | sampling_mode | halo-segment |
| axial | continuation_direction | increase-amplitude |
| axial | sampling_mode | fixed-vz0 |
| lyapunov | continuation_direction | increase-amplitude、decrease-amplitude |
| lyapunov | sampling_mode | natural-amplitude |
| vertical | continuation_direction | increase-amplitude |
| vertical | sampling_mode | fixed-vz0 |
| lissajous | sampling_mode | linear-amplitudes |
| short_period_orbit | continuation_direction | decrease-x0、increase-x0 |
| short_period_orbit | sampling_mode | full-period-pal |
| long_period_orbit | continuation_direction | decrease-x0、increase-x0 |
| long_period_orbit | sampling_mode | full-period-pal |
| horseshoe | continuation_direction | decrease-x0、increase-x0 |
| horseshoe | sampling_mode | full-period-pal |
| dro | sampling_mode | natural-x0 |
| direct_prograde_orbit | continuation_direction | decrease-x0、increase-x0 |
| direct_prograde_orbit | sampling_mode | natural-x0 |
| low_lunar_orbit | direction | prograde、retrograde |
| low_lunar_orbit | sampling_mode | natural-x0 |
| resonant_orbit | resonance_direction | prograde、retrograde |
| resonant_orbit | sampling_mode | natural-x0 |
| figure_eight | continuation_direction | increase-x0、decrease-x0 |
| figure_eight | sampling_mode | bifurcation-pal |
| ring | continuation_direction | increase-x0、decrease-x0 |
| ring | sampling_mode | bifurcation-pal |

### 拟 DRO 单条设计的字段区间

| 字段 | 区间 | 单位 |
| --- | --- | --- |
| strobe_period | (0.0, 无上界) | TU |
| w_xy | [0.0, 无上界) | 月球距离单位 |
| w_z | [0.0, 无上界) | 月球距离单位 |
| n_xy | [1, 1001] |  |
| n_z | [1, 1001] |  |
| sample_periods | [0, 无上界) |  |
| samples_per_period | [1, 无上界) |  |
| tolerance | (0.0, 无上界) |  |
| max_iterations | [1, 无上界) |  |

单条设计的分支由 `w_xy` 与 `w_z` 决定。`w_z` 为 0 是平面分支，`w_xy` 为 0 是法向分支，两者都大于 0 是混合分支，两者不能同时为零。

相位网格按分支分活动方向与非活动方向。平面分支的活动方向是 `n_xy`，法向分支的活动方向是 `n_z`，混合分支的两个方向都活动。活动方向的网格点数须为不小于 9 的奇数，非活动方向只能省略或取 1。

`phase_xy` 与 `phase_z` 不设区间，只要求有限值，单位是 rad。

### 拟 DRO 分支延拓的字段区间

| 字段 | 区间 | 单位 |
| --- | --- | --- |
| max_members | [2, 无上界) |  |
| strobe_period | (0.0, 无上界) | TU |
| n_xy | [1, 1001] |  |
| n_z | [1, 1001] |  |
| tolerance | (0.0, 无上界) |  |
| max_iterations | [1, 无上界) |  |
| initial_step | (0.0, 无上界) | 月球距离单位 |
| min_step | (0.0, 无上界) | 月球距离单位 |
| max_step | (0.0, 无上界) | 月球距离单位 |

延拓任务的 `direction`、`start_amplitudes` 与 `target_amplitudes` 各为两个非负有限值，不能同时为零。步长须满足 0 < min_step <= initial_step <= max_step。网格规则与单条设计相同，分支由 `direction` 的两个分量是否为零决定。

### 内置 DRO 种子的字段区间

| 字段 | 区间 | 单位 |
| --- | --- | --- |
| amplitude_km | (0.0, 400000.0] | km |

### 拟 DRO 的离散选项

| 字段 | 合法值 |
| --- | --- |
| seed.source | builtin_dro、catalog_record、design_result |

## 失败处理

- 确定性失败抛异常。进程内经任务函数或接口类调用得到 `OrbitError`，带错误码、`message` 与诊断字段，常见错误码有 `CATALOG_NOT_CONFIGURED`、`RECORD_NOT_FOUND`、`PROPAGATION_FAILED`、`CONTROL_FAILED`、`TRANSFER_FAILED`、`DESIGN_FAILED`、`TRANSFORM_FAILED`。直接调算法层抛 `E2M2EError` 层次。
- 字段越界在边界处被拒绝，报 `INVALID_PARAMS`，不进入计算。
- 搜索与迭代问题不可行时不抛异常，返回 `INFEASIBLE` 等状态。
- Rust 扩展缺失或 ABI 不符时抛 `RustExtensionUnavailableError`，不会静默退回 Python 数值实现。
- 内核缺失时，相关调用在构造或计算处报错并列出缺失文件。内核按需加载，不在导入模块或构造 `TimeFrameSystem`、`Catalog` 时预加载。

## 仓库导读

这一节按一次 `design_orbit` 调用说明请求依次经过的模块，供读源码时定位文件。各层职责与依赖方向见 [AGENTS.md](https://github.com/ouyangjiahong26/e2m2e/blob/master/AGENTS.md) 的 Architecture & Data Flow 一节。

`design_orbit` 位于 `e2m2e/orbit/design_orbit.py`，先用 `DesignOrbitRequest` 按 `kind` 选择独立任务模型，再由 `e2m2e/orbit/models/design.py`、`family.py` 与 `transfer.py` 的形状模型校验本族或本转移类型字段。单轨任务进入 `e2m2e/algorithm/design/design_orbit.py` 按 `orbit_type` 分派，族延拓在轨道路由层逐成员调用同一星历修正入口，转移与相对运动任务分别进入 `e2m2e.algorithm.transfer` 与 `e2m2e.algorithm.proximity`。以 CR3BP 族为例，`e2m2e/algorithm/family/orbits` 选族并给出初猜，`e2m2e/algorithm/dynamics` 构造会合系动力学与平动点，`e2m2e/algorithm/coordinate/synodic_j2000.py` 把打靶节点转到 J2000，`e2m2e/algorithm/forces` 按摄动开关组装力模型。Halo、NRHO 等不稳定族走分段打靶，DRO 等稳定轨道走多重打靶，修正方法由请求模型按族规范化。

打靶与积分经 `e2m2e/integrators.py` 进入 Rust 扩展，实现位于 `crates/e2m2e-integrators`，力模型与状态转移矩阵在 `crates/e2m2e-forces`。常数来自 `e2m2e/data/constants/constants.toml`，星历来自 `e2m2e/data/kernels` 加载的 SPICE 内核，打靶期间使用预采样缓存表。结果回到接口层组装为 `DesignOrbitResult`，所有任务共享状态三元组、成员列表与任务摘要。开启轨道库时，`e2m2e/catalog/catalog_ingest.py` 的 `build_design_record` 构造记录，`design_orbit` 经 `Catalog.auto_ingest` 入库，记录写入 `catalog_dir`（`Config` 或 `E2M2E_CATALOG_DIR`）指定的目录，未配置时报 `CATALOG_NOT_CONFIGURED`。

下一步：[轨道设计](/guide/orbit-design.html)。
