# ADR 0070: 缩写取舍与命名规则

**状态**：已采纳（已实现，#872）
**日期**：2026-11-09
**相关 issue**：#872、#882
**相关**：ADR 0011（五层架构与命名）、ADR 0042（42 标签分类学的规范字符串）、ADR 0044（术语清单，经本篇修订）、ADR 0054（transfer_type 五值快照，经本篇修订）、ADR 0068（低轨入口，决策 1 与 6 定下完整词方向）、#859（制图域缩写改长名的先例）、#876（catalog 与术语清单接入）、#878（低轨实现）

## 背景

记录侧闭值与算法、数据层公开符号里有一批缩写。记录族名 `RECORD_ORBIT_FAMILIES` 含 `dpo`、`dro`、`elfo`、`lpo`、`nrho`、`ro`、`spo`。转移类型 `TRANSFER_TYPES` 含 `HMN`、`LGA`、`WSB`、`PCN`。设计请求的 `orbit_type` 用大写代码 `DRO`、`DPO`、`L4_SPO`，与记录族名一一映射。`OrbitFamilyType` 枚举里还有与 `lissajous` 重复的 `lyo`。同一个概念在记录、请求与符号三处用了不同词形，清理时容易把不同概念合并，或把同一概念拆开。

ADR 0068 决策 1 与决策 6 已经定下方向。类别闭值与新增记录族名用完整词，既有缩写按 #872 统一清理。#878 明确不在它的实现范围内做全量改名，本单是唯一改名入口。

## 决策

### 1. 保留判据与保留清单

只有当缩写在文献里作为主名稳定使用，且展开式不是仓库里已经通行的写法时，才保留。保留值只用于术语与符号，不用来新造闭值。

保留 `CR3BP`、`DRO`、`NRHO`。`CR3BP` 是模型名。`DRO` 与 `NRHO` 是文献与下游工具里的族名，记录族名保持 `dro` 与 `nrho` 两个小写值。

`TLI` 与 `LOI` 在 GLOSSARY 与文档里改用完整词。请求与响应字段名 `tli_epoch`、`tli_epoch_min`、`tli_epoch_max` 不动，因为它们同时是 catalog 记录的标量键与 SQLite 索引列，改名要带 schema 迁移与索引重建。

### 2. 族名与设计类型

族名与 `orbit_type` 的对应值按下表展开。

| 旧值 | 新值 |
|---|---|
| `dpo` | `direct_prograde_orbit` |
| `elfo` | `elliptical_lunar_frozen_orbit` |
| `lpo` | `long_period_orbit` |
| `ro` | `resonant_orbit` |
| `spo` | `short_period_orbit` |
| `lyo` | 删除，统一用 `lissajous` |

`dro` 与 `nrho` 保留。`halo`、`lyapunov`、`lissajous`、`axial`、`vertical`、`figure_eight`、`ring`、`horseshoe` 已是完整词，不变。

### 3. 转移类型

`transfer_type` 的取值按下表展开。`low_thrust` 已是完整词，不变。

| 旧值 | 新值 |
|---|---|
| `HMN` | `hohmann` |
| `LGA` | `lunar_gravity_assist` |
| `WSB` | `weak_stability_boundary` |
| `PCN` | `patched_conic` |

### 4. orbit_type 的取值形式

`orbit_type` 是请求侧的设计类型，与记录族名 `orbit_family`、类别 `orbit_class`、分类标签 `taxonomy_labels` 是四个不同概念，不得互相替代。取值统一为小写 snake_case。旧的族代码按上表改为新值并转小写，`DRO` 与 `NRHO` 改为 `dro` 与 `nrho`。带平动点的取值保留 `l4`、`l5` 前缀，例如 `L4_SPO` 改为 `l4_short_period_orbit`，`L5_LPO` 改为 `l5_long_period_orbit`，`L4_HORSESHOE` 改为 `l4_horseshoe`。近地三类的 `LOW_EARTH_ORBIT`、`MEDIUM_EARTH_ORBIT`、`HIGHLY_ELLIPTICAL_ORBIT` 改为小写。

匹配按精确值，不再统一转成大写。旧的大写代码直接失败，响应原样回显请求值。

### 5. 公开符号

算法层公开符号与闭值同名。

| 旧符号 | 新符号 |
|---|---|
| `design_dpo` | `design_direct_prograde_orbit` |
| `design_spo` | `design_short_period_orbit` |
| `design_lpo` | `design_long_period_orbit` |
| `design_ro` | `design_resonant_orbit` |
| `lpo_fixed_x0` | `long_period_orbit_fixed_x0` |
| `spo_fixed_x0` | `short_period_orbit_fixed_x0` |

对应的 `*_family` 函数与 `OrbitFamilyType` 的成员和值同步展开。`OrbitFamilyType.LYO` 删除。`design_dro`、`design_nrho`、`design_lissajous` 不变。

### 6. transfer_type 的两个概念

请求侧 `transfer_type` 指设计后端，取值为第 3 节的新值。`TransferType` 枚举与 `TransferOptimizationResult.transfer_type` 指已生成轨迹的几何分类，是另一个概念。后者改名为 `TransferClassification` 与 `transfer_classification`，取值展开为 `direct`、`external`、`lunar_gravity_assist`、`unknown`。这次概念拆分单列子单，不混进缩写迁移的批次。

### 7. 迁移方式

原方案按闭值集分四批，每批一个 MR，顺序为记录族名与 ingest 映射、`transfer_type`、`orbit_type`、公开符号。实现时改为一个 MR 一次迁移。原因是批次 3 把 `orbit_type` 换成新值后，术语闭值测试立即要求批次 1 的记录族名同步，拆开会让中间批次停在测试失败状态。四批改动因此同属一次迁移（#872），在 CHANGELOG 一起写明破坏性变更与旧值到新值的迁移写法。

与 #876 的先后是显式约束。#876 改 `RECORD_ORBIT_FAMILIES` 与术语清单，与本迁移的记录族名换值重叠，两个 MR 不得并行。若 #876 先行合并，本迁移在合并后按合并后的代码重排。若本迁移先行合并，#876 基于迁移后的闭值集重排。

不保留旧值别名。旧值按既有的参数错误路径失败，API 层映射为 `INVALID_PARAMS`，与 #859 的做法一致。

### 8. 范围边界

本 ADR 覆盖上面各节的闭值、请求值与公开符号。下列内容不在范围。

- ADR 0042 与 ADR 0044 冻结的 43 条分类学规范字符串。`l2`、`l4`、`l5` 是拉格朗日点的标准写法。
- `state_frame` 的取值。
- 制图域六名。#859 已完成。
- Rust 扩展的符号。
- 请求与响应字段名，`tli_epoch` 是关键例外。物理量符号 `dv_km_s`、`tof_sec`、`rha_deg`、`dha_deg`、`c3_km2_s2` 保留。
- 公开符号里 CR3BP 的大小写写法，另见 #882。

## 考虑过的替代方案

- 闭值全部完整词，包括 `dro` 与 `nrho`。`DRO` 与 `NRHO` 在文献和下游工具里是稳定的主名，展开会增加调用方迁移量，收益低。否决。
- 保留 `HMN`、`LGA`、`WSB`、`PCN`。这些是设计方法名，展开后可以直接读出方法，且不承担轨道族的专名作用。否决。
- 只修 `LYO` 与两套 transfer 词表的不一致。这不能满足 ADR 0068 的清理要求，代码里仍会读到 `DPO` 与 `SPO`。否决。
- 一次性一个大 MR。跨层一致性好，但评审与回滚成本高，且 #876 的合并时机会让 diff 互相污染。原定否决，实现时因闭值测试的耦合改为单 MR，成本改由 CHANGELOG 的迁移表与整体回退控制，见第 7 节。
- 把分类学规范字符串也展开。会破坏全部下游标签匹配，`l2` 已经是标准写法。否决。
- 把 `tli_epoch` 一并展开。会触发 catalog 记录标量键与 SQLite 索引的 schema 迁移，代价与收益不成比例。否决。

## 后果

- 记录族名、`transfer_type`、`orbit_type` 与算法层公开符号在一次迁移里发生破坏性变更。调用方升级后要按 CHANGELOG 的映射刷新脚本、存档结果与外部调用。
- `catalog_terminology` 的载荷随记录族名与 `transfer_type` 换值一起变化。
- 旧值不保留别名，失败路径沿用既有参数校验。
- `TransferType` 的概念拆分另开子单，不与缩写迁移共用 MR。
- 公开符号的 CR3BP 大小写统一另见 #882。

## 修订

- 2026-11-09：公开符号里缩写的 PascalCase 写法统一为全大写缩写加驼峰词（#882）。`CR3BP_Dynamics`、`CR3BP_System`、`BCR4BP_Dynamics`、`EPPR_Dynamics` 分别改为 `CR3BPDynamics`、`CR3BPSystem`、`BCR4BPDynamics`、`EPPRDynamics`，`Cr3bpOrbitError` 改为 `CR3BPOrbitError`。采用 PEP 8 对 CapWords 中缩写的写法，与仓库多数含缩写的类名一致。公开导入路径不变，Python 导入不保留旧名别名。改名前的 v2 及以上格式 `.npz` 持久化文件里的旧系统类名在加载时按别名迁移，不需要重新计算。v1 格式仍按既有路径要求重新计算。第 8 节把 CR3BP 大小写留给 #882 的悬置项由此落定。

- 2026-11-13：`transfer_type` 旧值经算法层拒绝，错误码随 #892 的 `INVALID_PARAMS` 收窄从 `INVALID_PARAMS` 变为 `TRANSFER_FAILED`，见 ADR 0014 的 #892 修订。`orbit_type` 与记录族名旧值仍在请求模型校验层拒绝，保持 `INVALID_PARAMS`。
