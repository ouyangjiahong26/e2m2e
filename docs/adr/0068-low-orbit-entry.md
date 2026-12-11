# ADR 0068: 低轨设计、分类与相对运动接入约定

**状态**：已采纳（已实现，#878 的实现与 #873 至 #877）
**日期**：2026-11-08
**相关 issue**：#866、#872、#874、#877
**相关**：ADR 0041（分区）、ADR 0042（42 标签分类学，经本篇修订）、ADR 0043（接口类拆分）、ADR 0044（术语清单，经本篇修订）、ADR 0062（LVLH 参考体，决策 6 经本篇修订）、#348（ELFO 设计入口）

## 背景

近地与近月低轨在书里是独立类别，仓库只有零散能力。分类学顶层三类没有地球中心类别。ELFO 是 `design_orbit` 的既有入口，按月心经典根数加全摄动传播，不带 CR3BP 参考轨道，分类标签为空。近地轨道只能通过 `orbit_propagation` 传播，或在 `transfer_design` 里作停泊轨道。`proximity.TargetOrbit` 包装 CR3BP `Orbit`，没有声明帧，LVLH 参考体位置按 CR3BP 常数计算。

ADR 0042 的 42 标签按周期族分类，`classify_orbit` 要求会合系首末闭合。非共振近地轨道在会合系不闭合，进不了这套标签。ELFO 是椭圆冻结轨道，也不是周期族。术语表把“月心轨道”限定为周期轨道。ELFO 属于更宽的环月轨道，不属于“月心轨道”这个分类类别。

## 决策

### 1. 分类分两轴

新增 `orbit_class`，闭值为 `low_earth_orbit`、`medium_earth_orbit`、`highly_elliptical_orbit`、`elliptical_lunar_frozen_orbit`、`low_lunar_orbit`、`distant_lunar_orbit`。`taxonomy_labels` 继续承载周期族标签，集合为 ADR 0042 的 42 标签加 `low_retrograde`，共 43。记录在 `classification` 内写 `orbit_class` 与 `taxonomy_labels`，响应在顶层写 `orbit_class` 与 `taxonomy_labels`，与现有响应字段一致。`catalog_terminology` 暴露类别闭值与 43 标签。

类别闭值与新增记录族名用完整词，不新造缩写。既有缩写按 #872 统一清理。

### 2. 类别判据

`orbit_class` 的判定在 ADR 0042 的族判据级联之后执行。族级联命中时 `orbit_class` 留空。族级联返回 `unclassified` 时，包括 `non_periodic`、`quasi_periodic`、`moon_centered_indeterminate` 与 `no_matching_label`，再进入类别判定。周期闭合检查不再直接短路，只把输入交给类别分支。族级联继续使用会合系无量纲状态，类别分支使用 `gcrs_km` 状态与调用方提供的月球状态。类别判据用密切根数。近地类直接读地心状态。环月类的月心根数由调用方随状态一并提供的月球 `gcrs_km` 状态换算，分类器不引入星历依赖，缺少月球状态时报参数错误。

`low_earth_orbit` 的远地点高度不超过 2000 km。2000 km 是选定约定，来源是 Vallado 2013 与 IADC 空间碎片减缓指南，不是物理边界。`medium_earth_orbit` 从 2000 km 到 `highly_elliptical_orbit` 阈值，后者在实现单按远地点高度或偏心率标定。

`low_lunar_orbit` 取月心距不超过 0.031 DU，按仓库常数的地月特征长度 384 400 km 折算约 11 916 km，类别分支直接用公里值划分，`distant_lunar_orbit` 取更大月心距。`elliptical_lunar_frozen_orbit` 按月心平均根数与长期漂移判定，要素包括偏心率、倾角、近月点高度与近月点幅角的长期漂移率。阈值按设计侧生成的 ELFO 成员标定，先标判据级，后补基线级。设计侧来源只作冲突告警。

类别判定按固定优先序执行。族级联已命中的输入不进入类别判定，`orbit_class` 留空。其余输入先比较状态序列的最小月心距与最小地心距，月心距更小时进入环月类判据，否则进入近地类判据。环月类内部先判 `elliptical_lunar_frozen_orbit`，命中后不再按月心距划分，未命中再按月心距公里值分 `low_lunar_orbit` 与 `distant_lunar_orbit`。近地类内部先判 `highly_elliptical_orbit`，未命中再按远地点高度分 `low_earth_orbit` 与 `medium_earth_orbit`。

### 3. design_orbit 分两类入口

类别入口用经典根数加全摄动传播，覆盖 `elliptical_lunar_frozen_orbit` 与近地三类。输出星历、初值与漂移统计，`cr3bp_orbit` 为空，`taxonomy_labels` 为空。

族入口用 CR3BP 周期成员加星历修正，覆盖既有各周期族与新的低月轨族。输出 CR3BP 参考轨道、修正记录与族标签。

`orbit_family_generation` 只服务族入口。

### 4. 近地轨道

近地轨道以开普勒根数构造参考轨道，换成 GCRS 初值后用全摄动力模型传播，不设 CR3BP 族生成入口。非共振近地轨道在会合系不闭合，CR3BP 中绕地球闭合的轨道只有与月球公转通约的共振族，已由 `resonant` 覆盖。

### 5. 近月低轨

ELFO 保持类别入口，记录写 `orbit_class=elliptical_lunar_frozen_orbit`，不写族标签。新增低月轨 CR3BP 族，`design_orbit` 与 `orbit_family_generation` 都可进入，记录族名 `low_lunar_orbit`，族标签由分类器判出。

低月轨逆行新增 `low_retrograde` 标签。判据是月心逆行且 `rho_max <= 0.031` DU。现有 `distant_retrograde` 继续覆盖更大月心距的逆行轨道。

   *（修订注 2026-11-09，#874：低月轨族的振幅包络按入口分别标定，设计侧取 5500 到 11400 km，族生成侧取 2100 到 11400 km，两条都取顺行与逆行可达窗口的交集。设计侧上界取 11400 km，是因为逆行 DRO 基线在 11449.7 km 判 low_retrograde、12420.3 km 判 distant_retrograde，设计侧的计算流程不按月心距过滤，上界须落在逆行仍判低月轨的区间内，顺行 CR3BP 行走虽能到 11886 km 仍判低月轨，取交集后压到 11400 km。下界 5500 km 由逆行 DRO 星历修正在 10 天弧上 5450 km 起收敛决定。顺行分支复用 DPO 主族单圈低端延拓，逆行分支复用 DRO 低端延拓。）*

### 6. 记录与术语

`RECORD_ORBIT_FAMILIES` 增加 `low_earth_orbit`、`medium_earth_orbit`、`highly_elliptical_orbit`、`low_lunar_orbit`。`elfo` 已在闭值内，按 #872 改名。`distant_lunar_orbit` 没有设计入口，本轮不加记录族名，外部记录可以带 `orbit_class=distant_lunar_orbit` 但不建轨道记录。

`catalog_terminology` 增加 `orbit_class` 闭值集，标签图例更新为 43 条，记录族名闭值集同步。

### 7. 相对运动接入

`TargetOrbit` 增加帧字段，取 `synodic_barycentric_nd` 或 `gcrs_km`。`RelativeDynamics` 按帧解析参考体位置。帧字段只决定参考体位置的来源，参考体仍由 `LVLHReference` 选。会合系继续用 CR3BP 常数。`gcrs_km` 下 `PRIMARY` 取原点地球即零矢量，`SECONDARY` 取月球状态，`BARYCENTER` 取地球与月球状态加权的地月质心。近地相对运动用 `EphemerisDynamics` 加 `gcrs_km` 状态，近月继续用 CR3BP 会合系。现有 CR3BP 调用不变。

   *（修订注 2026-11-09，#877：`gcrs_km` 目标帧的法向用目标状态自身的惯性速度构造，不减去参考体速度。两种目标帧下参考体位置都参与径向与法向的相对位置，参考体速度不参与。）*

### 8. ADR 修订

ADR 0042 追加两轴、类别分支与 43 标签的修订注。ADR 0044 追加术语清单与四个新族名的修订注。ADR 0062 决策 6 追加修订注，说明 `gcrs_km` 帧的参考体位置改由星历系统给出。ADR 0062 决策 4 与决策 5 各追加一条 #877 修订注，记录 `gcrs_km` 帧的法向定义与 `to_lvlh` 输入帧的扩展，决策 2 中会合速度的措辞由决策 4 的修订注限定。

## 考虑过的替代方案

- 把类别并入 42 标签平表。`moon_centered` 会同时装周期族与非周期的 ELFO，类别语义混杂。否决。
- 近地轨道进 CR3BP 周期族。非共振近地轨道在会合系不闭合，族生成拿不到周期成员。否决。
- 把 ELFO 扩成族。得到的是全摄动轨道序列，不是 CR3BP 周期族，也进不了族标签。否决。
- 低月轨逆行继续归 `distant_retrograde`。语义与月心距不符。否决。
- 本轮加地球同步轨道专属类别，或给远月轨建设计入口。ADR 0041 明确不让判据落在地球同步轨道上，远月轨本轮只进类别闭值，不建设计入口。推迟。

## 后果

- 接口新增 `orbit_class`，`design_orbit` 新增类别类型，`orbit_family_generation` 新增低月轨族，`TargetOrbit` 新增帧字段。
- 记录侧新增四个族名，`catalog_terminology` 载荷变化。
- 分类器新增类别分支，周期族分支的判据与级联不变，月心逆行的低轨输出由 `distant_retrograde` 改为 `low_retrograde`。既有小 DRO 成员会按新判据重判，需同步更新 `tests/algorithm/orbit_taxonomy/test_classify.py` 的期望、`catalog_ingest._DESIGN_TAXONOMY_EXPECTATIONS["dro"]` 与基线标签。
- 现有记录不补 `orbit_class`，保持空值。新记录由设计入口或分类器写入。
- 需要标定的开放项是 `highly_elliptical_orbit` 阈值、ELFO 阈值、低月轨族振幅包络、近地类别入口的值域与默认值。
- 不在本 ADR 范围：`spatiography` 五区不变，近地不做族生成，不新增地球同步轨道专属类别。
