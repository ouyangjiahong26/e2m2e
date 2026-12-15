# ADR 0089: 行星际借力与低推力预设计迁到独立仓库，主仓库移除两个任务工具

**状态**：已采纳（已实施）
**日期**：2026-12-15
**相关**：ADR 0040（transfer_design 收敛约定，本篇修订）、ADR 0043（接口类拆分与占位归属，本篇修订）、ADR 0050（Sims-Flanagan 双档保真度，本篇修订）、ADR 0053（通用多段框架，本篇修订）、ADR 0054（MGA 与 SF 独立工具，本篇修订）、ADR 0055、ADR 0058、ADR 0086（同一裁剪脉络）
**相关 issue**：#877（决策来源 #876 的范围审计与 2026-12-14 的维护者决定）

## 背景

e2m2e 的产品定位是地月空间算法工具集。范围审计（#876，`docs/plans/cislunar-toolset-scope-audit.md` 的候选 C1 与 C2）把行星际多借力链搜索（`mission_architecture_search`）与多段低推力预设计（`low_thrust_preliminary`）列为迁出候选：两者面向日心或行星际几何，`transfer_type` 术语清单与 ADR 0040 的地月收敛约定都不覆盖它们，ADR 0054 因此把它们作为独立 Facade 任务级工具暴露。维护者于 2026-12-14 决定把这两项能力迁到独立仓库，主仓库只保留地月空间任务能力。

## 决策

1. 新建 GitHub 仓库 `ouyangjiahong26/e2m2e-interplanetary`（公开，Apache-2.0），以 setuptools 的 `src` 布局提供 Python 包 `e2m2e_interplanetary`。入口类 `Interplanetary` 保留 `mission_architecture_search` 与 `low_thrust_preliminary` 两个方法及 `mcp_exposed(request_model=..., long_running=True)` 元数据，构造接收可选 `Config` 以注入 `kernel_dir`。10 个请求响应模型由 `e2m2e_interplanetary.models` 导出，复用 e2m2e 的 `OrbitError` 与 `ResultResponse`。算法模块 `mga`、`mga_refine`、`sims_flanagan`、`sep`、`nlp_core`、`nlp_scipy` 与 `multisegment` 迁入 `e2m2e_interplanetary.algorithm.transfer`，数值行为与公开签名不变。测试与文档随迁，新仓库只提供 Python 包入口与工具元数据，沿用 `e2m2e-spatiography` 的形状。
2. 新仓库通过 e2m2e 的公开接口复用保留能力：Lambert、Q-law 的开普勒换算、霍曼常数、推力弧、星历动力学、`scipy_slsqp_status`、`propagate_kepler_py` 与 `propagate_with_stm_py`、物理常量、内核管理与设计内核加载。`mga` 的飞越几何助手留在迁出模块内，主仓库与新仓库不互相依赖迁出代码。
3. 主仓库删除 `Facade.mission_architecture_search`、`Facade.low_thrust_preliminary`、`e2m2e/api/models/mga.py` 与 `low_thrust.py`、`e2m2e/algorithm/transfer/` 的 6 个模块与 `multisegment/` 子包，并同步 `e2m2e.api.models` 导出、`LONG_RUNNING_TOOLS`、`e2m2e.algorithm.transfer` 的 `__all__` 与 `_LAZY_EXPORTS`、`scripts/check_deleted_dir_refs.py` 的已删目录清单、测试、指南、11 种语言 README、`GLOSSARY.md` 与 `CHANGELOG.md`。`transfer_design` 的 `low_thrust` 路径与地月共用能力保留，行为不变。
4. ADR 0040、0043、0050、0053、0054 各追加一条修订注指向本篇与新仓库，不改写原文。迁出测试沿用 ADR 0055 的验收 oracle 分类。

## 理由

1. 能力边界与产品定位一致。MGA 固定日心 J2000 几何，Sims-Flanagan 预设计与 SEP 功率模型以行星际任务为主要场景，留在主仓库会让工具面混入非地月能力。
2. 迁移不复制共享实现。Lambert、星历动力学、常量层与积分绑定仍是主仓库能力，新仓库经 e2m2e 依赖复用，两个仓库职责清晰。
3. 工具接口保持稳定。两个方法名、请求字段、响应字段、状态三元组、错误码与进度语义不变，仅导入路径从 `e2m2e` 改为 `e2m2e_interplanetary`，调用方迁移成本可控。
4. 采用 `e2m2e-spatiography` 的纯 Python 包布局。两个能力没有新增 Rust 数值内核，新仓库不需要独立扩展构建链。

## 后果

- 主仓库工具面从 14 个工具减到 12 个，`LONG_RUNNING_TOOLS` 只含 `transfer_design` 与 `design_orbit`。升级后调用这两个工具的代码改用 `e2m2e_interplanetary.Interplanetary`，模型从 `e2m2e_interplanetary.models` 导入。
- 主仓库 `e2m2e.algorithm.transfer` 不再导出 MGA、Sims-Flanagan、SEP 与多段框架符号，地月转移路径不受影响。
- 迁出能力继续由新仓库维护与发布，主仓库文档只在转移指南保留指向新仓库的说明。
