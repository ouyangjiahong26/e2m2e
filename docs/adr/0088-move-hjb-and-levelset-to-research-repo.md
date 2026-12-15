# ADR 0088: HJB 与水平集工具链迁到独立研究仓库，主仓库移除 ACM 非商业许可例外

**状态**：已采纳（已实施）
**日期**：2026-12-15
**相关**：ADR 0032（HJB 动力学 crate 与通用绑定入口，本篇修订）、ADR 0033（HJB 工具链，本篇修订）、ADR 0034（星历力模型 Hamiltonian 范围，本篇修订）、ADR 0081（截面投影光压不保留，本篇修订）、ADR 0085（开源并迁回 GitHub，本篇修订其决策 1 的 levelset 例外）、ADR 0017、ADR 0043、ADR 0058（#880 的转移研究栈删除，同一裁剪脉络）
**相关 issue**：#879（决策来源 #876 的范围审计与 2026-12-14 的维护者决定）

## 背景

e2m2e 的产品定位是地月空间任务算法工具集。范围审计（#876，`docs/plans/cislunar-toolset-scope-audit.md` 的候选 C6）把 HJB 与水平集工具链列为迁出候选：`e2m2e-levelset`、`e2m2e-hjb-dynamics` 与 `hjb` 绑定模块没有 Facade、MCP、CLI 或 sidecar 入口，e2m2e 包内没有实现调用方，只有两组测试与一个研究脚本使用。`crates/e2m2e-levelset` 派生自 Ian M. Mitchell 的 ToolboxLS，按 ACM 非商业许可授权，`e2m2e-integrators` 无条件静态链接它，使每个 wheel 都含非商业代码。ADR 0085 决策 1 以例外条款处理这一事实，备选节把“公开仓剔除 levelset 与 HJB”列为法律边界最干净的候选。维护者于 2026-12-14 决定把这部分能力迁到独立研究仓库，使主仓库 wheel 回到纯 Apache-2.0。

## 决策

1. 新建 GitHub 仓库 `ouyangjiahong26/e2m2e-hjb`（公开），承接 `e2m2e-levelset`、`e2m2e-hjb-dynamics` 两个 crate、由 `hjb.rs` 改成的独立 PyO3 扩展 crate `e2m2e-hjb-bindings`（模块 `e2m2e_hjb._integrators`）、Python 包 `e2m2e_hjb`（`integrators` 装载层与 `levelset.value_function_gradient`）、两组验收测试、研究脚本 `scripts/research_hjb_srp_section.py`、研究计划 `docs/plans/hjb-srp-section-projection.md` 与范围记录 `.out-of-scope/hjb-srp-section-projection.md`。两个求解绑定的签名与语义不变。该仓库自身的决策记录是它的 ADR 0001，名称与可见性按 issue 的授权在实施时确定，取同类先例 `e2m2e-spatiography` 的形状。
2. 主仓库删除上述代码与依赖：workspace 成员、`e2m2e-integrators` 对两个 crate 的依赖、`hjb` 绑定模块与两个绑定注册、`e2m2e.integrators` 符号表的两个符号、`e2m2e.algorithm.levelset`、两组测试、研究脚本与两份文档。`Cargo.lock` 同步，workspace 内再无使用方的 `ndarray` 依赖一并移除。`scripts/check_deleted_dir_refs.py` 的已删目录清单加入两个 crate 目录与两个 Python 包、测试目录。
3. Rust ABI 从 43 升到 44。
4. 许可面回到纯 Apache-2.0。`LICENSE` 删除 ACM 例外段落，写明 5.8.2 至 5.13.0 的 wheel 含该 crate 且按其发布时的声明授权，2026-11-04 之前公开发布的版本（3.1.11 至 5.9.11）按其发布时的 Apache License 2.0 授权。`NOTICE` 删除 ToolboxLS 节。`pyproject.toml` 的 `license-files` 只留 `LICENSE` 与 `NOTICE`。`Cargo.toml` 注释、11 种语言 README 与 `CONTRIBUTING.md` 同步。ADR 0085 决策 1 中关于 levelset 例外与 `LICENSE-ToolboxLS` 的表述自本次发布起不再适用，其余决策不变。
5. 留在主仓库的通用能力不动：`EphemCache` 的 `lookup_body_acceleration` 与 `enabled_span`、`e2m2e-forces` 的 `SRPVariableMass` 与 `acceleration_with_mass`、`scripts/research_box_wing_srp.py` 与 `.out-of-scope/box-wing-srp.md` 中对平面 HJB 的上下文提及、`docs/releases/` 与 CHANGELOG 的历史条目、`docs/plans/cislunar-toolset-scope-audit.md` 这份审计记录。`eppr_frame.py` 与 `eppr_dynamics.py` 沿用平面 Hamiltonian 的公式，docstring 改为指向新仓库。
6. 独立扩展静态链接自己的一份 `e2m2e-spice`，其 native 内核池与 `EphemCache` 与 `e2m2e._integrators` 里的那份互不可见。`ephemeris_planar` 的内核登记与缓存开关经 `e2m2e_hjb.integrators` 的 `furnish_kernel`、`enable_ephem_cache` 等绑定进入该实例，e2m2e 侧的同名调用对它无效。这是 e2m2e-hjb 仓库的事，本篇只记录主仓库不再承载 `ephemeris_planar` 的缓存约定。

## 理由

1. 许可边界是迁出的直接原因。只要 levelset 留在 e2m2e 的扩展里，wheel 就不是 OSI 意义上的自由软件，商业使用要替换 crate 或单独取得授权。把两者分到两个 wheel 后，e2m2e 的 wheel 不含非商业代码，新仓库如实声明例外，不需要重写 ToolboxLS 内核。
2. 调用证据支持迁出。两个绑定与值函数查询在 e2m2e 包内没有实现调用方，`design_orbit`、`propagate_orbit`、站保与转移路径都不经过这里，迁出不改变任何任务工具的行为。
3. 独立扩展是独立许可边界的必要代价。Rust 没有跨共享对象的进程单例，两个 wheel 并存意味着同一进程里两份 `e2m2e-spice` 状态。新仓库用四个薄绑定与文档说明处理，不改两个求解绑定的签名。
4. `ndarray` 随之移除。workspace 内只剩注释提到它，保留一个无人使用的依赖没有意义。
5. ADR 0032、0033、0034、0081 的技术决策在新仓库继续有效，所以用修订注指向本篇与新仓库的 ADR 0001，不改写原文。

## 后果

- e2m2e 的 wheel 自本次发布起只含 Apache-2.0 代码，商业使用不再需要替换 crate 或单独取得 ToolboxLS 授权。含该 crate 的 5.8.2 至 5.13.0 版本按其发布时的声明授权，不追溯变更。
- 调用 `e2m2e.integrators.solve_hjb_py`、`solve_planar_lowthrust_hjb_py` 或 `e2m2e.algorithm.levelset` 的代码改用 `e2m2e_hjb` 包。ABI 升到 44，普通调用方升级 wheel 即可，源码或 editable 安装运行 `make dev` 重建扩展。
- 商业使用 HJB 能力仍需 ToolboxLS 原作者授权，边界转移到 e2m2e-hjb 仓库的 `LICENSE`。
- `EphemCache` 的加速度查表与覆盖区间能力留在主仓库，当前没有包内使用方，下游新仓库经 git 依赖使用它们。
