# ADR 0076: CSPICE 在 e2m2e-integrators 与 e2m2e-spice 中改为必选依赖

**状态**：已采纳（已实现，#917）
**日期**：2026-11-15
**相关 issue**：#917（母单 #910）
**相关**：ADR 0002（修订其 2026-07 修订的构建命令与 2026-08 修订中 feature 默认值的表述）、ADR 0009（修订其决策 1 的 spice feature 构建）、ADR 0058（系统与动力学分离，`e2m2e-dyn` 以 `default-features = false` 依赖 forces）

## 背景

`e2m2e-integrators` 与 `e2m2e-spice` 把 CSPICE 包在名为 `spice` 的可选 feature 后面：前者 65 处 `cfg(feature = "spice")`、1 处 `cfg(all(test, feature = "spice"))` 与 1 处 `cfg(not(...))`，后者 10 处。两个 crate 都声明 `default = ["spice"]`，`pyproject.toml` 的 maturin 构建也显式传 `spice`，因此默认构建与发版 wheel 一直带 CSPICE。

这条可选组合没有任何调用方。Makefile、CI 与 `scripts/` 的构建命令都不传 `--no-default-features` 或 `--features spice`，只走默认构建。

这条组合也无法用于“无 CSPICE 编译”。`e2m2e-integrators` 对 `e2m2e-spice` 与 `e2m2e-forces` 的依赖声明没有 `default-features = false`，对前者执行 `--no-default-features` 后，`cargo tree -e features` 仍解析出 `e2m2e-spice feature "spice"` 与 `cspice-rs`、`cspice-rs-sys`，该开关只关掉 `e2m2e-integrators` 自己的门。

这条组合本身已经腐坏。`bindings::compiled` 与 `differential_correction` 都被 spice 门控，而 `#[pymodule]` 注册入口对 `bindings::compiled` 的 9 处引用里有 1 处（`propagate_segments_py`）不带任何门控，`family_generation` 的公共模块也无条件 `use crate::differential_correction`。关闭门后这些引用指向未编译的模块，编译必然失败，仓库也没有任何检查覆盖这条组合。

文档层面早已按必选表述：`pyproject.toml` 的构建注释写“spice 为必选 feature，不产无 spice 子集”，ADR 0002 的 2026-08 修订写“producing no no-spice subset”，`e2m2e/spice_ext.py` 与 `e2m2e/exceptions.py` 的报错文案写“spice 是默认且唯一支持的 feature”。

## 决策

1. **两个 crate 删除 `spice` feature**。`e2m2e-integrators` 只保留 `extension-module`，`e2m2e-spice` 删除整个 `[features]` 段。
2. **CSPICE 依赖改为无条件**。`cspice-rs` 与 `cspice-rs-sys` 在 `e2m2e-spice` 中不再 optional，`cspice-rs` 在 `e2m2e-integrators` 中同样不再 optional。
3. **删除两个 crate 内全部 spice 条件编译**。模块声明、导入、注册入口与测试模块只剩一条路径。`hjb` 的 `ephemeris_planar` 在无 spice 时返回错误的分支删除，该请求正常进入星历路径。
4. **依赖方向不变，feature 转发收敛**。`e2m2e-integrators` 在依赖声明上无条件启用 `e2m2e-forces/spice` 与 `e2m2e-hjb-dynamics/ephemeris`。后两者的 `spice` 与 `ephemeris` 仍是可选 feature，因为它们各自仍有“只编译纯 Rust 部分”的合法组合，`e2m2e-dyn` 依赖这一性质（ADR 0058）。它们对已删除的 `e2m2e-spice/spice` 的引用同步删除。
5. **面向调用方的文案按现状改写**。扩展缺失、符号缺失与 ABI 不一致的报错改为说明 CSPICE 是扩展的必选依赖，不再声称存在可关闭的 feature。
6. **决策与证据记入本 ADR**。ADR 0002 与 ADR 0009 的历史结论不改写，本 ADR 修订其中关于 feature 门控的表述，两篇已追加修订注。

## 修订关系

- 修订 ADR 0009 的 spice feature 门控条款：发版 wheel 仍带 CSPICE，但不再以 `spice` feature 开启，`--features spice` 不再是构建选项。
- 修订 ADR 0002 的 2026-08 修订中 `crates default = ["spice"]` 与 pyproject `features=["spice"]` 的表述：两个 crate 已无该 feature。
- ADR 0048 的 2026-09-26（c）修订第 4 条把 `spice_furnsh`/`spice_unload` 为 `None` 括注为“扩展未含 spice feature”。该条件此后只能来自扩展缺失或符号缺失，第 4 条的取舍不变，已在 0048 追加修订注。

## 考虑过的替代方案

- **保留无 spice 组合并补门禁**。要先修好 `compiled` 与 `differential_correction` 的引用断裂，再在 `make check` 与 CI 加一条 `--no-default-features` 构建。代价是每次改动都要维护两套编译分支，而这条组合没有调用方，收益只是保留一种目前无法整体达成的能力。
- **保留 `spice` 作为空 feature 别名**，让外部 `--features spice` 调用继续成立。仓库没有兼容层约定，仓库内也没有此类调用，留下空 feature 只会让构建声明与事实不符。
- **顺带把 `e2m2e-forces` 的 `spice` 与 `e2m2e-hjb-dynamics` 的 `ephemeris` 也改为必选**。它们承载真实的子集构建需求，`e2m2e-dyn` 依赖 forces 关闭默认 feature，改必选会破坏这条依赖。

## 后果

- 正面：构建声明与文档、pyproject、CI 一致。两条 crate 少 77 处条件编译，改动一个模块不再需要考虑两种编译形态。腐坏的组合不再假装存在。
- 负面：`e2m2e-integrators` 与 `e2m2e-spice` 再也无法在没有 CSPICE 的环境里编译。现支持平台都有 `cspice/v1` 预编译包，恢复这项能力需要重新引入条件分支。
- 风险控制：默认构建的产物、导出符号与 ABI 版本不变，`tests/_meta/test_rust_abi.py` 与 `make test-rust` 覆盖。
