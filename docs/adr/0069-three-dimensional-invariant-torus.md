# ADR 0069: 三维不变环面的频闪构造（双振幅族，第一阶段）

**状态**：已采纳（已实现，#884）
**日期**：2026-11-09
**相关 issue**：#871、#884
**相关**：ADR 0013（按定义验收）、ADR 0055（验收 oracle 类别）、ADR 0063（二维不变环面，经本篇修订注记）、#868（一维曲线可行性核查）

## 背景

`e2m2e/algorithm/torus` 构造频闪映射的一维不变闭曲线加一个旋转数，流不变集是二维环面。平面 DRO 有两个中心乘子对。`#868` 核查表明固定种子下一维曲线的解族只有一维，面内振幅是从属量，同时固定两个振幅时残差停在平台。两个独立振幅对应三维不变环面，需要频闪截面上的二维不变曲面与两个旋转数。

杨驰航的博士论文 [1] 在 2:1-DRO 上直接构造了三维拟 DRO。论文固定映射周期 T0，用面内平均振幅 w_xy 与法向平均振幅 w_z 约束延拓，按振幅步长比生成分支 2 到 8，不变约束与振幅定义分别见该文的式(4-15) 与式(4-25)。Ming 等 2022 的 ISSFD 工作 [2]、Lujan 与 Scheeres 2023 [3]、Down 等 2026 [4] 也分别给出直接或间接支持。Wang 等 2024 [5] 计算了两个二维拟 DRO 族，没有构造双振幅三维环面。文献只计算三参数族的一维分支与二参数切片，没有算完整三参数族。

## 决策

1. 纳入为独立研究级能力。现有 `InvariantTorus`、`construct_invariant_torus`、`continue_invariant_torus` 不改。不开放 Facade、MCP、CLI 与 sidecar 工具面，不做拟周期星历数据的接口约定。

2. 表示取频闪截面上的二维不变曲面加两个旋转数。曲面用两个相角参数化，网格形状为 N1 乘 N2，两条角方向都取奇数，过采样与带限插值沿用现有 1D 的处理方式。频闪周期固定为种子轨道周期，首期不把 T0 作为未知量或延拓参数。

3. 未知量为二维曲面采样与两个旋转数。行包括二维不变性残差、两条平均振幅约束、两个相位参数化原点规范与一条曲面沿种子流平移的切片规范。延拓时两条振幅约束换成方向约束，并追加伪弧长行。

4. 结果类型为 `InvariantTorus3D`。字段为结果三元组、形状 N1 乘 N2 乘 6 的曲面采样、两条相位网格、两个旋转数、种子频闪周期、两个第二周期及其物理时间、两个平均振幅、两个最大偏离诊断值、两个中心乘子辐角、种子单值矩阵、不变性残差、共轭性残差、牛顿迭代次数与残差历史。不含 Floquet 字段，长时到曲面距离用独立函数。

5. 振幅的定义取平均振幅。面内振幅取曲面上面内周期分量的面内平均偏离，法向振幅取面外周期分量的法向平均偏离。最大偏离只作诊断量。零振幅极限按轴成立。面内振幅为 0 退化为二维法向拟 DRO，法向振幅为 0 退化为二维平面拟 DRO，两者都为 0 退化为周期 DRO。构造入口不以零振幅求解，极限用 1e-5 量级小正探针验证。

6. 延拓只做振幅平面内的一维方向行走。入口收方向向量 `(delta w_xy, delta w_z)`，内部归一化，固定 T0。不承诺完整三参数族扫描，也不承诺目标振幅可达。失败用现有状态三元组，不新增奇异点分类码。共振与非共振奇异点按部分族与消息如实报告。

7. 默认 pytest 用 9 乘 9 小网格与小振幅。构造与延拓用例标 `orchestration`，中心对与诊断用例标 `theory`。标定脚本 `scripts/calibrate_invariant_torus_3d.py` 用 9、17、33 三种网格规模，覆盖到 w_xy 约 0.033、w_z 约 0.017 的量级。默认用例单次构造软目标不超过 2 分钟。

8. 验收按 ADR 0013 与 ADR 0055。定义级不变性阈值与 ADR 0063 一致，取 1e-8。默认小振幅用例按实测可把测试断言收紧到 1e-9，但 ADR 规定的阈值以 1e-8 为准。两个平均振幅各命中目标 1% 内，共轭残差不超过 1e-4，40 周期长时距离有界并报告最大值，默认小振幅用例上限 1e-6。零振幅探针下旋转数与相应乘子辐角差不超过 1e-4。独立性检查固定法向振幅改面内振幅，两条解都收敛，法向投影变化不超过面内振幅增量的 20%。9 乘 9 配 0.033 振幅应如实返回不收敛。式(4-15)、式(4-25) 与中心乘子辐角属定义性内容，可按 ⑥ 类断言。论文的 0.033、0.017、7e-11 等算例数值属 ⑦ 类，只进 docstring。

## 考虑过的替代方案

- 扩展现有 `InvariantTorus` 的字段承载两个振幅。现有字段是一维曲线形状与单值旋转数、第二周期、振幅，扩成可选字段会让所有调用方处理两种形状。否决。
- 把 T0 作为首期未知量。会增加未知量维度与延拓设计，且论文在振幅分支上固定 T0。首期固定 T0，种子成员维后续单开。否决。
- 振幅沿用最大偏离。与论文的平均振幅延拓参数不一致，最大偏离对曲面形状变化敏感。新类型改用平均振幅，最大偏离作诊断。否决。
- 首期做完整三参数族扫描。文献只算一维分支与二参数切片，完整族尚未有人算完，代价与奇异点处理都不适合首期。否决。
- 开放工具面或拟周期星历接口约定。与 `.out-of-scope/invariant-torus-qpit.md` 的既有边界冲突，且首期是研究级能力。否决。

## 后果

- 新增 `e2m2e/algorithm/torus/three_dimensional.py`，公开 `InvariantTorus3D`、`construct_invariant_torus_3d`、`continue_invariant_torus_3d`、`TorusContinuation3DResult`，以及 `_3d` 诊断函数。
- `GLOSSARY.md` 的拟周期不变环面组新增“三维不变环面”“二维不变曲面”“旋转数对”“平均振幅”“第二周期对”，并明确“三维”指环面维数，不是空间轨道。
- ADR 0063 末尾追加修订注记，指向本 ADR。
- `.out-of-scope/torus-two-amplitude-1d-curve.md` 追加“路线更新”一节，保留一维曲线证据，说明双独立振幅请求由本 ADR 承接。`three-dimensional-dro.md` 不改。
- 实现单为 #884，验收引用本 ADR。

## 文献

[1] 杨驰航. 地月空间远距离逆行轨道相对运动与编队设计[D]. 北京: 中国科学院大学, 2022.

[2] Ming W, Yang C, Zhang H. Family of resonant quasi-periodic distant retrograde orbits in cislunar space[C]//Proceedings of the 28th International Symposium on Space Flight Dynamics (ISSFD). Beijing, 2022.

[3] Lujan D, Scheeres D J. Dynamics in the vicinity of the stable halo orbits[J]. The Journal of the Astronautical Sciences, 2023, 70(4): 20. DOI: 10.1007/s40295-023-00379-7.

[4] Down I M, Howell K C, Majji M, et al. The linear parametrization of two dimensional tori families in the restricted three body problem[J]. The Journal of the Astronautical Sciences, 2026, 73: 12.

[5] Wang M, Yang C, Sun Y, et al. Family of 2:1 resonant quasi-periodic distant retrograde orbits in cislunar space[J]. Frontiers in Astronomy and Space Sciences, 2024, 11: 1352489. DOI: 10.3389/fspas.2024.1352489.
