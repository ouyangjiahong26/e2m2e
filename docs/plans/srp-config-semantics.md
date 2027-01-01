# 光压配置语义与默认值（#985）

`orbit_propagation` 的自由 `force_config` 是光压实验的完整入口，
面积、质量、反射系数、阴影、9 分量 DYB 与参考辐照度都能直接配置。
`design_orbit` 与 `control_orbit` 保持受限面，只接受摄动开关、DYB 与引力场
阶次。两个入口收到同一份部分 `perturbation` 字典时，都按各自的默认补齐，缺
`solar_radiation` 时得到炮弹光压模型，缺 `coupling` 时保持关闭。

本文记录 #974 的结论与 #985 的实现。力模型配置的 schema 见
`e2m2e/algorithm/forces/force_config.py`，映射逻辑见
`e2m2e/algorithm/forces/force_mapping.py`。

## 入口矩阵

| 入口 | 光压相关可配字段 | 光压参数来源 | 默认 |
| --- | --- | --- | --- |
| `design_orbit` | `perturbation`、`dyb` | `solar_radiation=1` 时 `area=dyb[0]`、`mass=1`、`cr=1`、`shadow=None`、`reference_irradiance_w_m2=None`。`solar_radiation=2` 时 9 分量 `dyb` 原样作为 ECOM 系数，`shadow=None`、`reference_irradiance_w_m2=None` | `perturbation=None` 与部分字典都补齐为 `DEFAULT_DESIGN_PERTURBATION`，即 `solar_radiation=1`、`coupling=0` |
| `control_orbit` | `perturbation`、`dyb`、`real_perturbation`、`real_dyb` | 与标称力模型和真实力模型分别对应，映射与 `design_orbit` 相同 | 控制侧与真实侧都从 `_DEFAULT_CTRL_PERTURBATION` 起步，即 `solar_radiation=1`、`coupling=0`。真实侧先继承控制侧，再由 `real_perturbation` 覆盖 |
| `orbit_propagation` | `force_config` | `SolarRadiationPressure` 的 `area`、`mass`、`cr`、`shadow`、`reference_irradiance_w_m2`。`EcomSolarRadiationPressure` 的 `dyb`、`shadow`、`reference_irradiance_w_m2` | 不做摄动开关映射。字段缺省取力模型类构造默认，`cr` 缺省 1.5，`shadow=None` 表示全光照，`reference_irradiance_w_m2=None` 表示用项目常量 |

`design_orbit` 与 `control_orbit` 不开放 `area`、`mass`、`cr`、`shadow` 与
`reference_irradiance_w_m2`。需要这些参数时用 `orbit_propagation` 的自由
`force_config`，或进程内直接用 `SolarRadiationPressure` 与
`EcomSolarRadiationPressure` 构造力模型。

## 摄动开关默认值

数据模板 `DEFAULT_PERTURBATION` 与两个入口的默认值不同。

| 字段 | `DEFAULT_PERTURBATION` | `DEFAULT_DESIGN_PERTURBATION` 与 `_DEFAULT_CTRL_PERTURBATION` |
| --- | --- | --- |
| `sun_body` | 1 | 1 |
| `planets` | 1 | 1 |
| `earth_nonspherical` | 1 | 1 |
| `moon_nonspherical` | 1 | 1 |
| `solar_radiation` | 2（ECOM） | 1（炮弹光压模型） |
| `atmosphere` | 0 | 0 |
| `relativity` | 0 | 0 |
| `tide` | 1 | 1 |
| `coupling` | 1 | 0 |

`perturbation=None` 时两个入口都取各自的默认。给出部分字典时，设计入口
先合并 `DEFAULT_DESIGN_PERTURBATION`，站保入口先合并
`_DEFAULT_CTRL_PERTURBATION`，显式键覆盖默认。合并都发生在调用
`perturbation_to_force_config` 之前，因此部分字典不会回落到模板的 ECOM 与
耦合项默认。`DEFAULT_PERTURBATION` 仍作为未知键和取值范围的校验基准。

## area_to_mass 语义

`area_to_mass` 是内部映射函数 `perturbation_to_force_config` 的显式参数，
不是公开请求字段。它只对炮弹光压与大气阻力生效。

- 炮弹光压模型 `solar_radiation=1`：给出 `area_to_mass` 时用它覆盖 `dyb[0]`，
  `SolarRadiationPressure` 取 `area=area_to_mass`、`mass=1`、`cr=1`。
  等效面质比已经把 Cr 折算进去，所以 Cr 固定为 1。
- 大气阻力 `atmosphere=1`：`area_to_mass` 未给时同样取 `dyb[0]`，
  `DragModel` 取 `area=等效面质比`、`mass=1`、`cd=2.2`。
- ECOM 模型 `solar_radiation=2`：忽略 `area_to_mass`，光压参数全部取自
  9 分量 `dyb`。`dyb[0]` 是 ECOM 的等效面质比项，其余分量是周期项系数。

两个受限入口都不暴露 `area_to_mass`。设计入口与站保入口要改
等效面质比时，改 `dyb[0]` 即可。

## DYB 长度与报错位置

`DesignOrbitRequest.dyb` 与 `ControlOrbitRequest.dyb`、`real_dyb` 都在模型层
约束长度为 9。非 9 分量在 Pydantic 请求校验阶段报 `ValidationError`，
经顶层任务入口或工具执行链翻译为 `INVALID_PARAMS`，不会进入算法层。
`perturbation_to_force_config` 仍保留长度检查，作为绕过请求模型的内部调用
的补充校验。

## 阴影与参考辐照度

`design_orbit` 与 `control_orbit` 的力模型固定 `shadow=None`，即全光照，
参考辐照度固定用项目常量。需要圆锥阴影或自定义参考辐照度时，用
`orbit_propagation` 的自由 `force_config`。阴影条目写成
`{"type": "ConicalShadowModel", "params": {"bodies": [...], "radii": {...}}}`，
`radii` 可省略。`reference_irradiance_w_m2` 必须为正的有限值。

## 验证入口

- `tests/numerical/forces/config/test_force_mapping.py`：炮弹光压模型的 `area_to_mass`
  覆盖、ECOM 模型忽略 `area_to_mass`、非 9 分量 DYB 的下游补充校验。
- `tests/interface/test_models.py`：设计请求与站保请求的 DYB 长度在模型层拒绝。
- `tests/algorithm/design/test_perturbation_defaults.py`：同一份部分字典在
  设计与站保两个入口得到同一份力模型配置。
- `tests/algorithm/design/test_design_orbit_smoke.py`：部分字典经真实
  `design_orbit` 调用后保持炮弹光压与关闭耦合。
