# 架构决策记录（ADR）

本目录记录 e2m2e 的架构决策。每篇 ADR 是决策快照：写下当时的背景、决策、理由与后果。决策日后变更时，不改写原文，而是在文末追加修订小节或新开 ADR 并在旧文中标注取代关系。

> 语言说明：ADR 0043 起以中文书写。0001–0042 为英文历史存档，不再翻译、不再维护，git 历史即全文。

## 状态词汇

- **已采纳**：决策生效。括号内可注明实现进度或部分修订，如已采纳（部分实现：…）、已采纳（决策 3 经 ADR 0024 修订）。
- **否决**：提案未获采纳。正文保留提案与否决理由。
- **被取代**：决策被后续 ADR 整体推翻，状态行注明后继（如被取代（见 ADR 0024））。原文保留，永不删除。

状态描述的是决策本身的宿命。决策对象是“否决某机制”的条目（如 ADR 0008 否决运行时冻结），状态仍是已采纳，括注被否决的对象。

后续 ADR 部分修订早前决策时，两篇互指：新 ADR 在“相关”与相应条款写明修订了哪些条款，旧 ADR 在被修订处加修订注。无指针的静默覆盖违反本目录的冲突标注惯例。

## 编号规则

- 编号四位、递增、永不复用，一般按时间顺序。
- 回填的历史决策占用其年代的空号，文首注明实际决策日期（见 ADR 0005）。

## 索引

| 编号 | 标题 | 状态 |
|---|---|---|
| 0001 | Withdraw Protocol seams | Adopted |
| 0002 | Rust integrator core, Python-controlled dynamics | Adopted (with multiple revisions; spice feature statements superseded by ADR 0076) |
| 0003 | Axes, ITRF93 defaults, GMAT-compatible Earth orientation | Adopted (decision 5's sanity check against SPICE `ITRF93` withdrawn 2026-11-26, #932; approximate-axes GMST82 argument corrected 2026-11-26, #944; `iau_2006` provenance, accuracy and frame bias documented 2026-11-26, #942) |
| 0004 | ForceModel config-driven | Adopted |
| 0005 | TwoLevelMultipleShooting as an independent algorithm | Adopted (revoked 2026-08-13: implementation deleted, see revision at end) |
| 0006 | Unified ephemeris-correction seam with registry dispatch | Adopted (revoked 2026-08-13: implementation deleted, see revision at end) |
| 0007 | Dynamic-axes state injection scheme | Adopted (decisions 5 and 6 revised by ADR 0062) |
| 0008 | Revoke runtime freezing of Axes / Origin / CoordinateSystem | Adopted (freezing mechanism rejected and reverted) |
| 0009 | Enable spice feature for release wheels | Adopted (implemented; feature made mandatory by ADR 0076) |
| 0010 | r2s2 integration and TDT+GCRS ↔ TDB+EBCRS spacetime conversion | Adopted (implemented; the two differential checks against other models withdrawn 2026-11-26, #932) |
| 0011 | Five-layer architecture and radical full renaming | Adopted (implemented; MBSE removed by ADR 0086) |
| 0012 | Dependency-direction rules with CI import checks | Adopted (implemented; dependency table and enforcement scope revised by ADR 0039) |
| 0013 | Verification strategy: complete tasks by definition | Adopted (test-tiering clause superseded by ADR 0021) |
| 0014 | Interface layer Facade/MCP/CLI | Adopted (implemented; decisions 2 and 5 revised by ADR 0043, decision 8 completed for catalog value sets by ADR 0044) |
| 0015 | NominalOrbit contract and coordinate-conversion abstraction | Adopted (decision 1 revised 2026-09-26 and 2026-10-31: fields stay injectable, producers in `proximity`) |
| 0016 | EphemCache ephemeris cache architecture | Adopted |
| 0017 | Transfer grid search: purely numerical kernel pushed down to Rayon | Adopted |
| 0018 | Jacobian interface extended with partial a/partial v; STM covers velocity dependence | Adopted |
| 0019 | Drag Rust port uses ITRF93 pxform frame rotation (replacing ITRFApproxAxes) | Adopted |
| 0020 | Failure policy: deterministic failures raise, infeasible searches return flags, no implicit degradation | Adopted (decision 3 revised by ADR 0024) |
| 0021 | Test suite organized by functional categories; speed tiering abolished | Adopted |
| 0022 | Independent physical constants management | Adopted |
| 0023 | SciPy propagation exception for explicit event inputs | Adopted |
| 0024 | Unified algorithm result status contract | Adopted |
| 0025 | Test suite convergence: external references removed, primary marker invariant, explicit backend selection | Adopted |
| 0026 | Test suite layer clarification: coordinate ownership, forces test merge, dead-reference cleanup | Adopted |
| 0027 | System/Dynamics separation retained: dynamics directory unsplit, two classes unmerged | Adopted |
| 0028 | Planar triangular libration point family via full-period pseudo-arclength continuation | Adopted (#428 seam revised by ADR 0029) |
| 0029 | Orbit family generation via unified Rust deep module | Adopted (implemented) |
| 0030 | algorithm/forces stays at algorithm layer: Python config/orchestration surface, numerics in crates | Adopted |
| 0031 | Orbit catalog: record format, storage layout, query interface | Adopted (decision 4 overturned by ADR 0045; decisions 1, 2, 5 revised by ADR 0045; decision 7 revised by ADR 0043) |
| 0032 | HJB dynamics in a new crate plus binding-layer generic entry | Adopted |
| 0033 | HJB low-thrust toolchain: value-function product contract and online query interface | Adopted |
| 0034 | Scope of the ephemeris force-model Hamiltonian | Adopted (decision 6(c) withdrawn 2026-11-26, #932) |
| 0035 | GUI sidecar stdio protocol: shared Facade envelope, large arrays over binary frames | Adopted |
| 0036 | CR3BP baseline orbit-family dataset: precomputed full-family data shipped with the package | Adopted |
| 0037 | Test suite time budget, minimal real-call coverage, and e2e test boundaries | Adopted (per-test and per-file time ceilings and their machine gate withdrawn 2026-10-16, decisions 2 to 4 stand) |
| 0038 | IAS15 integrator and force-model parametric variational equations (ASSIST-derived); MERCURIUS not adopted | Adopted |
| 0039 | Shared-kernel leaf modules at the package root | Adopted (implemented; MBSE clauses superseded by ADR 0086) |
| 0040 | transfer_design converged trajectory: unified synodic-frame contract with trajectory_times | Adopted (implemented) |
| 0041 | spatiography — cislunar partition (Primer) analytic core: five-province taxonomy, [primer] constants, scales/classify/boundaries tools | Adopted (implemented; capability moved to e2m2e-spatiography 2026-12-14, see revision) |
| 0042 | orbit taxonomy — 42-label classification of CR3BP periodic orbits: STK CODE vocabulary, self-defined analytic criteria, ingest stamping and response enrichment | Adopted (implemented; decision 5 tool-count clause superseded by ADR 0043/0044; label table relocated by ADR 0044) |
| 0043 | 接口类拆分，Facade 只留任务级方法，轨道库与 spatiography 各自成类 | 已采纳（已实现） |
| 0044 | 术语清单暴露，闭值集经单一注册工具出库 | 已采纳（已实现） |
| 0045 | 轨道记录粒度，一轨一记录，族为标签 | 已采纳（已实现） |
| 0046 | 贡献流程，模板、type/kind/area 标签与 Project 流水线 | 已采纳（已实施，决策 4 经 ADR 0064 修订） |
| 0047 | 轨道库归属，库不维护数据库，提供建库基础设施 | 已采纳（已实现，决策 4 分发位置经 ADR 0064 修订） |
| 0048 | 星历 datum 与 GM 的配对，GM 跟随已加载星历内核 | 已采纳（已实现，修订 ADR 0022 决策 4，位置差量级检查于 2026-11-26 撤回，见 #932） |
| 0049 | NRLMSISE-00 大气密度模型与大气接口的历元/地理位置扩展 | 已采纳（已实现） |
| 0050 | Sims-Flanagan 工具链双档保真度，问题级 backend，conic 快筛档先实现 | 已采纳（conic 档随 #725 实施，星历档另开 issue 实现） |
| 0051 | 纯 Rust DAF + SPK Type 2 星历读取后端（#639 Phase A） | 已采纳（已实现） |
| 0052 | Lambert 内核迁移 pykep-core（评估后否决） | 已否决（性能门 revs=1 未过） |
| 0053 | 通用多段参数优化框架，后置归纳，三个具体模块实现后一次性抽象回迁 | 已采纳 |
| 0054 | 行星际 MGA 与 Sims-Flanagan 预设计以独立 Facade 任务级工具暴露 | 已采纳（决策记录，实现随 #725/#726） |
| 0055 | 验收 oracle 类别化与文献数值边界，①–⑥ 断言、⑦ 仅注释 | 已采纳（断言实践随迁移工作项实现，Sims-Flanagan 的 Delta V sanity 带于 2026-11-26 撤回，见 #932） |
| 0056 | 纯 Rust BPC Type 2 帧旋转 + FK/文本 PCK/LSK 内核后端（#685 Phase B） | 已采纳（已实现） |
| 0057 | cspice 依赖从本地 vendor 切换至 cislunarspace/cspice-rs | 已采纳（已实现） |
| 0058 | e2m2e-forces 拆出 e2m2e-dyn，非力任务设计模块迁出 | 已采纳（已实现） |
| 0059 | CR3BP 多项式流，DA 算术传播内核 | 已采纳（已实现） |
| 0060 | 共享全周期 PAL 数值内核与多圈闭合、三维非对称实例 | 已采纳（已实现） |
| 0061 | DRO 振幅包络按族生成与轨道设计分开标定 | 已采纳（已实现，#838） |
| 0062 | LVLH 参考体选项与角动量符号约定 | 已采纳（已实现，#834） |
| 0063 | 二维不变环面的频闪构造（最小范围第一阶段） | 已采纳（已实现第一、二阶段，决策 3 经第三阶段修订） |
| 0064 | 仓库迁移 Jihulab，资产与 CI 脱离 GitHub | 已采纳（已实施，修订 ADR 0046、ADR 0047） |
| 0065 | 撤回 PyPI 公开发布，改为 Jihulab 内部发行与专有许可 | 已采纳（已实施，修订 ADR 0047、ADR 0064；决策 4 的平台矩阵经 2026-12-09 恢复 aarch64、2026-12-12 再次停发） |
| 0066 | qiao 地月空间轨道表征数值比对登记为离线诊断入口 | 已采纳（已实现，修订 ADR 0013、ADR 0025 的数值比对脚本排除条款） |
| 0067 | L3 Lyapunov 设计域与固定 x_0 延拓 | 已采纳（已实现，#863） |
| 0068 | 低轨设计、分类与相对运动接入约定 | 已采纳（已实现，#878 的实现与 #873 至 #877，修订 ADR 0042、ADR 0044、ADR 0062 决策 6） |
| 0069 | 三维不变环面的频闪构造（双振幅族，第一阶段） | 已采纳（已实现，#884，修订 ADR 0063） |
| 0070 | 缩写取舍与命名规则 | 已采纳（已实现，#872） |
| 0071 | L4/L5 李萨如单轨设计约定与振幅包络 | 已采纳（已实现，#913） |
| 0072 | Rust 依赖锁定，提交 Cargo.lock 并固定构建流程 | 已采纳（已实现，#900） |
| 0073 | 文档站按任务组织指南层，参考层由 autoapi 生成并注入字段描述 | 已采纳（已实现：#921 框架、#922 指南层、#923 参考层，#924 收尾待做） |
| 0074 | L4/L5 李萨如族生成约定、有界性验证与振幅包络 | 已采纳（已实现，#914） |
| 0075 | 三频李萨如与三维不变环面构造的统一（研究结论） | 已采纳（研究结论，不排实施，#915） |
| 0076 | CSPICE 在 e2m2e-integrators 与 e2m2e-spice 中改为必选依赖 | 已采纳（已实现，#917） |
| 0077 | 文档站改用 VuePress 重制，参考层由脚本从 docstring 生成 | 已采纳（已实现） |
| 0078 | 仓库迁移到自建 GitLab | 已采纳（已实现，修订 ADR 0064、ADR 0065、ADR 0077） |
| 0079 | 二维法向拟 DRO 的不变环面构造与延拓 | 已采纳（已实现，#947） |
| 0080 | 高保真摄动与月球真实姿态下的拟 DRO 环面结构（研究结论） | 已采纳（研究结论，#948） |
| 0081 | 平面全星历 HJB 不保留截面投影光压实验 | 已采纳（研究结论，#977） |
| 0082 | 杨驰航相对运动模型在高保真拟 DRO 抵近观测中的适用边界（研究结论） | 已采纳（研究结论，#968） |
| 0083 | 星历 DRO 模型方法的复现与三组验证（研究结论） | 已采纳（研究结论，#1004） |
| 0084 | CI 作业面与门禁模型，发版校验与发布收尾 | 已采纳（已实施，#1009） |
| 0085 | 开源并迁回 GitHub，恢复公开 PyPI 发行 | 已采纳（已实施，网页端操作待项目所有者完成。决策 1 的 levelset 例外由 ADR 0088 取代） |
| 0086 | 将 MBSE 移出 e2m2e 产品 | 已采纳（已实施，#883） |
| 0087 | 驻留轨道设计按任务对象进入同一入口 | 已采纳（随 #881 实现） |
| 0088 | HJB 与水平集工具链迁到独立研究仓库，主仓库移除 ACM 非商业许可例外 | 已采纳（已实施，#879） |
| 0089 | 行星际借力与低推力预设计迁到独立仓库，主仓库移除两个任务工具 | 已采纳（已实施，#877） |
