# Changelog

本项目的所有重要变更都记录在此文件中。

条目格式基于 [Keep a Changelog](https://keepachangelog.com/zh-CN/1.1.0/)，版本号遵循[语义化版本](https://semver.org/lang/zh-CN/)。

## [Unreleased]

### BREAKING
- **进程内接口按能力域重组为三个命名空间，删除 `e2m2e.api` 层**：调用方改从包根的 `e2m2e.orbit`、`e2m2e.coordinate`、`e2m2e.catalog` 导入。`e2m2e.orbit` 提供轨道设计、轨道预报、轨迹优化、轨道保持的任务函数 `design_orbit`、`orbit_propagation`、`optimize_trajectory`、`control_orbit`，以及它们的请求响应模型、参数扫描模型。`e2m2e.coordinate` 提供 `TimeFrameSystem`、时空转换的请求响应模型，`e2m2e.catalog` 提供 `Catalog`、自动入库模块、轨道库请求响应模型。统一错误模型 `OrbitError`、响应基类 `ResultResponse`、`propagation_failure_details` 在三个命名空间都能导入。运行配置、序列化、进度回调、共享模型基类移入内部包 `e2m2e._core`，包根不导出它，需要运行配置的调用方从 `e2m2e._core.config` 导入。目录 `e2m2e/api` 不再存在，`e2m2e.api` 及其子模块不再可导入，公开符号名、请求响应字段、校验与错误语义不变。升级时把 `from e2m2e.api import ...` 改为对应命名空间的导入，把 `from e2m2e.api.config import Config` 改为 `from e2m2e._core.config import Config`。本文件与 `docs/releases/` 下已发布说明里的旧路径一并改写为新路径。（#919）

## [1.0.0] - 2027-01-01

### BREAKING
- **删除命令行、MCP、GUI sidecar 与只读轨道数据服务**：e2m2e 的公开能力只保留进程内 Python 接口。删除 `e2m2e` 命令行及其全部子命令、MCP 服务端与 `[mcp]` 可选依赖、GUI sidecar 的 stdio 协议与二进制帧协议，以及只读轨道数据 HTTP 服务和它的发布构建，随之删除只服务传输层的执行核心、帧编码、工具集合与工具元数据。进程内接口不变：`e2m2e.orbit` 的任务函数 `design_orbit`、`orbit_propagation`、`optimize_trajectory`、`control_orbit`，`e2m2e.coordinate` 的接口类 `TimeFrameSystem` 与 `e2m2e.catalog` 的接口类 `Catalog` 的签名、请求响应模型和错误语义保持原样，`design_orbit` 的进度回调照常工作。包元数据不再声明 `e2m2e` 命令，发布校验不再检查工具面。原先经命令行、MCP 或 sidecar 调用工具的调用方改为在 Python 程序里直接调用对应入口。（#917）
- **删除请求值域接口 `valid_ranges`，值域改由文档给出**：删除接口层的无参函数 `valid_ranges`、它的响应模型 `ValidRangesResponse` 与序列化模型 `RangeSpec`，以及只服务导出的类方法，分别是设计与族生成请求模型的 `valid_range_contexts`，拟 DRO 请求模型与内置 DRO 种子模型的 `valid_ranges`、`valid_options`、`valid_ranges_for_branch` 与 `field_units`。校验器调用的范围接口保留，越界请求仍在构造请求时被拒绝，报错信息里的字段与区间不变。设计、族生成与拟 DRO 请求的取值区间和离散选项改由文档站概念与约定页的请求值域一节给出，并新增 `tests/_meta` 门禁核对文档表格与模型值域一致。原先调用 `valid_ranges()` 取区间的调用方改为查该页表格。（#918）

### FIX
- **周期倍化族延拓成员改用固定时间星历修正**：`design_orbit` 的 `figure_eight` 与 `ring` 族延拓成员在成员星历修正中改用固定时间多重打靶，不再因自由时间打靶在 80 次迭代内不收敛而返回 `LEVEL1_CORRECTION_FAILED`。两族成员在固定时间下 5 到 14 次迭代收敛到容差内，其余轨道族与请求响应接口不变。（#915）

### CLEANUP
- 版本号从 5.14.0 重置为 1.0.0：该次重置保留 5.14.0 的全部功能与公开接口，包元数据、11 种语言 README 的引用版本、发版说明与发版校验同步改为 1.0.0。

## [5.14.0] - 2026-12-30

### BREAKING
- **删除统一门面，按任务与能力提供独立公开接口**：删除 `Facade` 类、`facade.py`、`Facade.spacetime_transform`。轨道设计、轨道传播、轨道保持、请求值域分别由接口层的顶层函数 `design_orbit`、`orbit_propagation`、`control_orbit`、`valid_ranges` 提供。`design_orbit` 继续统一五类设计任务，族延拓、参数扫描、族起点解析、成员星历修正、成员响应组装从 `Catalog` 迁入 `design_orbit`，`Catalog` 仅保留轨道记录管理、查询、标注、导出、术语清单、任务使用的自动入库接口、记录读取接口。新增独立构造的 `TimeFrameSystem` 时空系统类，首批提供 `synodic_to_j2000`、`j2000_to_synodic`、`j2000_to_eppr`、`eppr_to_j2000`、`gcrs_to_ebcrs`、`ebcrs_to_gcrs` 六个方法及各自的请求响应模型，删除 `SpacetimeTransformRequest`、`SpacetimeTransformResponse`。工具元数据与发现移至 `tooling.py`，工具集合由 `toolset.py` 的默认提供者构造，传输层与 worker 改为按 `Config` 重建独立工具集合并注入 `Catalog`。工具面由 11 个工具调整为 17 个工具，`design_orbit` 的长任务路由、二进制帧约定保持不变。全部 11 种语言 README、用户指南、参考索引、`AGENTS.md`、`GLOSSARY.md`、`docs/conventions.md` 同步更新。升级后把 `Facade().design_orbit(...)`、`Facade().orbit_propagation(...)`、`Facade().control_orbit(...)`、`Facade().valid_ranges()`、`Facade().spacetime_transform(...)` 分别改为调用对应顶层入口或 `TimeFrameSystem`，工具清单改用 `tool_inventory(default_tool_providers())` 生成。`design_orbit` 的请求响应模型、轨道族成员的逐成员状态、入库行为保持兼容。（#875）

- **统一 design_orbit 任务并让族延拓产出星历修正成员**：`transfer_design` 并入 `design_orbit` 的 `transfer_design` 任务，`design_orbit` 新增 `relative_motion_design` 任务，工具面只保留 `design_orbit` 一个轨道设计入口。`LONG_RUNNING_TOOLS` 只保留 `design_orbit`，族延拓、参数扫描与转移设计进入 worker 子进程。单轨、族延拓与转移请求按族或转移类型拆分形状模型，单轨与族任务的公共时间窗口和高级设置分别放入 `window` 与 `advanced`，跨任务、跨族或跨转移类型的字段在模型边界拒绝。族延拓成员逐条执行星历修正，每个成员同时返回 CR3BP 参考轨道与星历修正后的任务轨道，成员修正失败时保留其他成员并按成员返回状态三元组。族响应新增 `succeeded_members` 与 `stop_reason`，停止原因区分达到成员数上限、族端折叠、延拓行走失败与星历修正失败。族延拓起点可由内置初猜、已设计轨道结果或轨道库记录给出，轨道库继续按一轨一记录保存成功成员，并在同一条记录中写入 CR3BP 与星历数组段。CLI 的 `design-orbit` 继续使用 `--request-json` 接收统一任务对象，MCP 与 sidecar 随模型派生同一 schema。旧 `transfer_design` 调用应改为提交 `kind="transfer_design"` 的 `DesignOrbitRequest`，几何结果可经响应成员中的 `orbit` 读取，`TransferDesignResponse` 仍保留 `transfer_type`、`delta_v`、`trajectory` 等任务摘要字段。（#874）
- **行星际借力与低推力预设计迁出主仓库**：`Facade.mission_architecture_search`、`Facade.low_thrust_preliminary`、`models/mga.py`、`models/low_thrust.py`，以及 `e2m2e/algorithm/transfer/` 的 `mga.py`、`mga_refine.py`、`sims_flanagan.py`、`sep.py`、`nlp_core.py`、`nlp_scipy.py` 与 `multisegment/`，连同对应测试与文档迁至独立仓库 `ouyangjiahong26/e2m2e-interplanetary`，以导入名 `e2m2e_interplanetary` 提供 `Interplanetary` 类与两个同名工具方法，请求响应模型由 `e2m2e_interplanetary.models` 导出，请求字段、响应字段、状态三元组、错误码与进度语义不变。主仓库 `Facade`、接口层的模型包、`LONG_RUNNING_TOOLS` 与 `e2m2e.algorithm.transfer` 不再导出上述工具、模型与符号，CLI、MCP schema 与 sidecar 随之移除对应入口。`transfer_design` 的 `low_thrust` 路径与地月共用能力保留，行为不变。升级后调用行星际借力链搜索或低推力预设计的代码改用 `e2m2e_interplanetary`。（#877）
- **HJB 与水平集工具链迁到独立研究仓库，主仓库移除 ACM 非商业许可例外**：`crates/e2m2e-levelset`、`crates/e2m2e-hjb-dynamics`、`hjb` 绑定模块、`e2m2e.algorithm.levelset`、两组测试、研究脚本与两份研究文档迁至 `ouyangjiahong26/e2m2e-hjb`，以包 `e2m2e_hjb` 提供 `solve_hjb_py`、`solve_planar_lowthrust_hjb_py` 与 `value_function_gradient`，签名与语义不变。主仓库删除 `e2m2e.integrators` 的两个 HJB 符号与不再使用的 `ndarray` 依赖，Rust 扩展 ABI 升至 44。`LICENSE`、`NOTICE`、`pyproject.toml` 的 `license-files`、11 种语言 README 与 `CONTRIBUTING.md` 删除 ACM 非商业例外，wheel 自本版起只含 Apache-2.0 代码，含该 crate 的 5.8.2 至 5.13.0 版本按其发布时的声明授权。升级后调用 HJB 求解或值函数查询的代码改用 `e2m2e_hjb`，其余接口不变。源码或 editable 安装运行 `make dev` 重建扩展。（#879）
- **将 normal_form 改名为地月空间轨道表征**：算法层包 `e2m2e.algorithm.normal_form` 改为 `e2m2e.algorithm.orbit_characterization`，公开类 `NormalFormContext`、`NormalFormResult`、`NormalFormPipeline` 改名为 `OrbitCharacterizationContext`、`OrbitCharacterizationResult`、`OrbitCharacterizationPipeline`，可选依赖 extra `normal-form` 改为 `orbit-characterization`，诊断脚本改为 `scripts/diagnose_qiao_orbit_characterization.py`，Rust 模块 `normal_form` 改为 `orbit_characterization`。同步更新 `scripts/`、`tests/`、`GLOSSARY.md`、`docs/` 与 `AGENTS.md` 中的中文术语、文档标题与引用。旧导包路径、旧类名与旧 extra 名称按破坏性变更移除，不保留兼容别名。轨道表征算法行为、sympy 可选依赖与共线点李萨如路径不变。（#882）
- **清理重复模块与未接入的导出**：删除 `e2m2e.data.templates.force_config` 与 `e2m2e.data.templates.systems`、`e2m2e.data.frames.r2s2` 与 `e2m2e.data.frames.spice_frames`、`e2m2e.algorithm.coordinate.rho_bridge`，以及 `e2m2e.data.frames` 的 `R2S2Adapter` 与 `frame_rotation`、`e2m2e.algorithm.coordinate` 的 `eci_to_rho` 与 `rho_to_eci`、`e2m2e.algorithm.family` 的 `registry` 公开导出与对应测试。r2s2 句柄逻辑保留在 `GCRSEBCRSSystem`，族设计入口与坐标转换算法不变。直接导入被删模块或符号的调用方需要改用对应保留实现。（#884）
- **驻留轨道设计改用对象任务入口**：`design_orbit` 接受带 `kind` 的请求，`orbit_design` 设计单轨，`orbit_family` 延拓轨道族，`orbit_sweep` 扫描参数或完整族请求。三种任务使用独立请求模型，结果以共同成员返回状态三元组、参数、分类标签和实际写入的轨道库记录标识。`Catalog.orbit_family_generation`、`Catalog.catalog_sweep` 及旧请求响应模型删除，`Catalog` 保留查询与管理职责。族延拓与扫描共用全部十五个族的分派表，扫描新增 `family_requests` 逐项给出完整族参数。MCP、sidecar 与 CLI 使用同一任务模型，CLI 的 `design-orbit` 改用 `--request-json`。旧的直接参数调用应移到对应任务模型，读取旧响应顶层几何字段的代码改读唯一成员中的 `orbit`。`valid_ranges` 的族生成分区同时改名为 `orbit_family_ranges` 与 `orbit_family_options`。（#881）
- **删除没有任务工具入口的 transfer 研究栈**：删除 DRO 到 RO 的网格搜索与优化、通用推进和成本模型、多目标优化、任务评估、解数据库、porkchop、间接法低推力、低能转移和流形管生成，以及相应的 Python 与 Rust 实现、绑定、测试和基准脚本。`TransferConfig`、`TransferOptimizationResult`、`OrbitTerminal`、`TerminalCondition`、`NLPOptimizationVariables` 与专用原生符号同时移除。地月 `transfer_design` 继续使用 `manifold.sections`、`TransferArc`、`TransferSolution`、`StateTerminal` 与通用 SLSQP 接口。直接导入被删能力的调用方需要自行保存原实现或改用仍保留的任务工具。Rust 扩展 ABI 升至 43，普通调用方升级 wheel 即可。从源码或 editable 安装运行的人员执行 `make dev` 重建扩展。（#880）
- **将 MBSE 模型子系统移出 e2m2e 产品**：主线删除 `e2m2e.mbse`、包根导出、模型资料、生成文档、生成与漂移检查、构建命令、持续检查、测试和相关产品说明。其余公开导入和运行行为不变。仍导入 `e2m2e.mbse` 或运行 `make mbse` 的维护者需改用归档标签 `archive/mbse-2026-12-14`，该标签保存移出前的完整仓库快照，不随产品发布，也不参加主线检查。（#883）
- **地月空间分区分析迁出主仓库**：`Spatiography` 类与六个 `spatiography_*` 工具（`spatiography_scales`、`spatiography_classify`、`spatiography_interval_classify`、`spatiography_boundaries`、`spatiography_resonance_atlas`、`spatiography_dynamical_map`）连同 `spatiography.py`、`models/spatiography.py`、`e2m2e/algorithm/spatiography/`、分区测试、制图脚本、`docs/guide/spatiography.md`、两份分区研究计划、术语表分区条目与 `datasets/da_cartography/`、`datasets/da_flow/fate_map_timing.csv` 的 3 个 DA CSV 迁至独立仓库 `ouyangjiahong26/e2m2e-spatiography`，以导入名 `e2m2e_spatiography` 提供 `Spatiography` 类与六个工具方法。`Spatiography` 从接口层导出与模型导出去掉，`spatiography_dynamical_map` 的 sidecar 二进制帧约定与测试同步删除。主仓库保留 Rust 数值内核、`e2m2e-da`、`dace-rs` 基础 DA 原语与 `datasets/da_flow/uniform_radius_nrho_l2.csv` 供新仓库依赖。`soi_laplace_moon` 与 `PrimerConstants`、`PRIMER_DEFAULTS` 抽到 `e2m2e/algorithm/scales.py` 与 `e2m2e/data/constants/primer.py`，`transfer_design` 的 `pcn` 不依赖分区分析代码。升级后调用分区工具的代码改用新仓库的 `e2m2e_spatiography` 包，其余接口不变。相关测试、指南、参考页生成范围与 11 种语言 README 同步。（#878）
- **发行渠道改为公开 PyPI，仓库迁回 GitHub**：wheel 从自建 GitLab 的项目级包仓库改为发布到公开 PyPI，同一组文件附在 GitHub Release 上，安装命令回到 `uv pip install e2m2e`，不再需要 `UV_INDEX_URL` 与 `GITLAB_TOKEN`。仓库迁回 `ouyangjiahong26/e2m2e` 并保留完整历史，默认分支仍为 `master`，极狐与自建 GitLab 的项目归档只读。内部使用者过去按令牌配置的索引地址失效，升级时删掉那两个环境变量即可。发版流程见重写的 `docs/release.rst`。

### FEAT
- 新增旋转脉动系同伦序列凸规划多体轨迹优化任务：公开入口 `optimize_trajectory` 接受 `TrajectoryOptimizationRequest`，在统一旋转脉动系动力学下求解脉冲与连续推力最优转移，支持 CRTBP、BCRFBP 与由 SPICE 星历构造的 RPNBP 模型，支持固定步长递归与动态分辨率递归同伦、Sundman 时间变换、加权有效距离与最小飞越距离约束。算法的动力学、同伦、Sundman 与规划求解位于 `e2m2e.algorithm.dynamics.rotating_pulsating` 与 `e2m2e.algorithm.transfer.convex_scp`，结果遵循仓库状态三元组，求解器缺失、内核缺失与不可行搜索分别按约定报错或返回非成功状态。新增可选依赖组 `convex`（`cvxpy` 与 `clarabel`），`NOTICE` 与许可证门禁同步登记。（#904）
- 新增 CRTBP 拟 DRO 单条设计与单分支延拓入口：`design_orbit` 新增 `quasi_dro_design` 与 `quasi_dro_continuation` 任务，接受内置平面 DRO、已设计轨道结果或轨道库记录作为种子，按切片平均振幅 `w_xy`、`w_z` 构造二维平面、二维法向与三维混合拟 DRO 环面，可采样轨迹并返回不变性残差、共轭性残差、旋转数、两个第二周期、平均振幅、最大偏离与月心距范围。单条设计的频闪周期等于种子 DRO 周期。单分支延拓固定频闪周期，沿给定平均振幅方向保留已收敛成员并返回结构化停止原因。`valid_ranges()` 新增按任务与分支给出的 `quasi_dro_ranges` 与 `quasi_dro_options`。任务不写入轨道库。sidecar 调用声明 `binary_dtype` 时，环面与轨迹数组走 `E2M2` 帧。切片平均振幅定义与解析梯度位于 `e2m2e.algorithm.torus.amplitude`。（#897）

### FIX
- 环面族延拓在最小步长失败时保留底层牛顿状态三元组：`continue_invariant_torus` 与 `continue_invariant_torus_3d` 不再把 `MAX_ITERATIONS` 或 `DIVERGED` 的牛顿结局统一改写为 `STAGNATED` 与 `STAGNATION_DETECTED`，改为原样返回底层 `outcome` 的状态与原因，消息仍保留最小步长与求解器诊断。依赖旧 `STAGNATED` 失败码的下游调用方需要按新的状态三元组处理。（#897）

### CLEANUP
- **清理孤儿资产、旧文档残留与示例依赖声明**：删除 `docs/assets/ro-members/` 的 5 张无引用图片与 `assets/cislunarspace*.png` 的 2 张无引用图片，`tools/assets/build-assets.mjs` 与 `tools/assets/README.md` 不再生成或描述这两张标志。删除无构建入口的 `docs/contrib.rst` 与过时的 `docs/api/coverage.rst`，移除 `tests/_meta/test_placeholder.py`，同步 `AGENTS.md` 的文档目录说明、包内 docstring 与测试。开发依赖组补上 `matplotlib` 并更新 `uv.lock`。（#884）
- **CI 迁到 GitHub Actions，评审门禁与提交状态按 GitHub 事件重写**：作业面照 `ouyangjiahong26/mathtype-rs` 的形状重建，`review-gate.yml` 在 `cislunarspace-bot` 批准当前 head 后派发 `ci.yml`，`.github/actions/require-bot-approval` 在每个必需作业里核对派发 head 与当前 head，`report-checks` 为 `fmt`、`clippy`、`ruff`、`gates`、`tests-meta`、`typecheck`、`docs-check` 写同名提交状态，`.github/rulesets/main.json` 按这七个上下文要求合并。评审判定从读 GitLab 的 notes 与 approvals 改为读 GitHub 的 reviews 接口，逻辑收敛到 `ci/bot-review.sh`，`scripts/check_bot_approval.py` 与 `scripts/report_ci_checks.py` 删除，对应的元测试改为读工作流与规则集。Linux wheel 仍在 Debian 12 容器内构建以保持 glibc 2.35 下限，Windows 与 Linux 测试改用 GitHub 托管运行器，`rust-test-windows` 只在标签上运行，PR 阶段不再为它付一次冷启动的全量编译。文档站不再对外发布：内网 rsync 部署链与 GitHub Pages 都撤下，`scripts/deploy_docs.sh` 删除，只保留 `make docs` 本地预览与 `docs-check` 构建门禁。
- **协作配置迁到 `.github/`，issue 操作换 `gh`**：五套 issue 模板改用 front matter 的 `labels` 字段自动打 `type/*` 标签，PR 模板取原 MR 模板的四节，`CODEOWNERS` 与规则集入库。`docs/agents/issue-tracker.md` 按 `gh` 重写，记录评审判定规则、批准后派发 CI 的路径与 squash 合并约定。工作状态由 GitHub Project 的 `Status` 字段承载，`status::*` 与 `priority::*` scoped label 废止，`CONTRIBUTING.md` 的状态表与标签体系同步改写。
- **补全第三方许可声明并接入离线许可证门禁**：根 `NOTICE` 覆盖 CSPICE Toolkit、Lambert 求解器、`cspice-rs` 与 `cspice-rs-sys`、`dace-rs` 与 DACE 及其附带的第三方声明、`r2s2`、`calcephpy`、运行时直接依赖、可选 extra 与 Rust workspace 直接依赖，逐项写明许可证、版权或署名、来源与获取方式。将 `catalog_release.py` 的 `SOURCE_REPOSITORY` 改为 `https://github.com/ouyangjiahong26/e2m2e`，并按实际数据文件重写 `e2m2e/algorithm/forces/data/README.md`。新增 `scripts/check_licenses.py`，只用标准库离线核对 `LICENSE`、`NOTICE`、`pyproject.toml` 与依赖清单的声明覆盖，接入 `make check` 与 CI 的 `gates` 作业，正反例测试在 `tests/_meta`。同步 `AGENTS.md`、`CONTRIBUTING.md`、`docs/guide/`、`docs/reference/index.md`、`docs/release.rst`、`ci/README.md` 与 `docs/plans/cislunar-toolset-scope-audit.md`。`r2s2` 与 `calcephpy` 保持硬依赖与顶层导入，时空转换行为不变。（#885）

### DOC
- **最小距离约束保真度与轨迹优化请求无量纲换算说明**：在 `ConvexSCPSolver._obstacles()` 的实现处写明最小距离约束始终按高保真模型求值天体位置（`body_positions_rpf(tau, 1.0)`，即 epsilon 为 1.0），不随同伦参数混合摄动体，因此该约束按真实星历位置检查并保持保守。`TrajectoryOptimizationRequest` 的 `max_delta_v`、`min_distance_radius`、`initial_state`、`target_state` 字段描述补上无量纲到物理单位的换算，速度增量与状态的速度分量乘以 `velocity_unit_km_s(tau)`，距离与状态的位置分量在 crtbp 与 bcrfbp 下乘以 `length_unit_km`，rpnbp 下按随时间变化的脉动长度尺度换算。求解器行为与请求校验不变。（#909）
- **仓库协作记录改用英文为默认语言**：Issue、PR 标题与描述、评审评论、Agent brief、发布说明与 commit message 默认用英文，`CONTRIBUTING.md`、`docs/agents/issue-tracker.md`、`.github/PULL_REQUEST_TEMPLATE.md`、五套 Issue 模板与模板配置的写作提示改写为英文，`AGENTS.md` 与 `docs/agents/triage-labels.md` 只改声明默认语言、文档语言划分和章节引用的条文，内部维护文档保持中文。发布说明仍保持中英双语且两块都必需，改为英文块在前、中文块在后，约定、模板与起草说明同步。英文 commit 与 squash 标题用半角括号附关联编号，中文标题保留全角括号。注释与 docstring、新写入的 CHANGELOG 条目、README 译文与文档站保持原语言集合，历史记录不回改。（#910）
- **移除 ADR，新增架构约定**：删除 `docs/adr/` 及全仓库对 ADR 的引用，代码注释、测试、脚本、现行文档、Agent 配置、术语表与维护者文档中的编号引用改为直接技术说明。新增 `docs/conventions.md`，以简洁的战略性条款记录产品边界、分层与依赖、接口、数据与失败语义、验证与文档约定。已发布 CHANGELOG 与 `docs/releases/` 历史保留。
- **产品定位统一写入现行文档**：把地月空间工具集的定位与独立仓库边界同步到 11 种语言 README、文档站首页、指南、`AGENTS.md`、`CONTRIBUTING.md`、`GLOSSARY.md`、包元数据与 CLI 描述，并把定位与能力边界写入现行文档。README 与指南中的 `design_orbit` 示例改为带 `kind` 的任务对象与成员结果写法，与任务对象入口一致。
- **仓库范围调研报告**：新增 `docs/plans/cislunar-toolset-scope-audit.md`，按地月空间工具集定位盘点 22 个工具、算法层与数据层主要模块、8 个 Rust crate、依赖与数据资产、文档导航与默认测试范围，并给出保留、删除、移入算法层、合并与移出主仓库五类候选清单、影响面、风险与需维护者裁决的问题。报告不修改代码，所有分类都是候选，不写成已经生效的决定。与 #874 的统一 `design_orbit` 入口、#875 的 `TimeFrameSystem` 独立类相关，但不预设两条接口设计的结论。（#876）
- **README 支持多语言并加入 cislunarspace.cn 引导**：README 顶部的语言行给出 11 种语言入口，除默认的 `README.md`（简体中文）外新增 `README_en.md`、`README_zh-TW.md`、`README_ja.md`、`README_ko.md`、`README_ru.md`、`README_fr.md`、`README_de.md`、`README_es.md`、`README_pt.md`、`README_ar.md`，各语言正文按中文版逐节翻译，代码块、链接与工具名保持一致。徽标行加入指向 `cislunarspace.cn` 的站点徽标，正文补一句《地月空间入门指南》与术语词典的入口，文档一节之后新增相关站点小节，用标志与一句介绍指向该站，标志同样按主题切换亮色与暗色两张，入库的是 240 像素缩略图，由 `tools/assets/build-assets.mjs` 生成。顶部横幅改为透明底，新增 `banner-dark.svg` 母版与 `assets/banner-dark.png`，README 用 `<picture>` 按 `prefers-color-scheme` 切换，右侧第三行改为站点域名，横幅文案不再带中文副标题以便各语言共用。`tools/assets/build-assets.mjs` 一次生成两张横幅与两张站点标志，`tools/assets/README.md` 同步说明。译文里的 â、ê、î、ô 等字母属法语与葡语正字法，`scripts/check_math_symbols.py` 的拉丁附标字母一条改为只收加点、加横与字母上加号的预组合字母，`GLOSSARY.md` 的符号写法一节同步改写，`tests/_meta` 增两条用例分别验证正字法字母放行与加点字母仍拦截。
- **README 改按使用场景组织，发布说明源文件与模板入库**：`README.md` 与 `README_en.md` 重写为适用范围、安装、快速开始、按任务选工具、调用方式、文档与源码、开发与验证、贡献与许可证八节，工具清单与维护细节移出正文，正文只保留任务到入口的对照表并指向 `tool_inventory(default_tool_providers())`。其余九种语言的 README 按同一结构重译，十一份文件的标题层级、代码块、表格行与仓库内链接一致。新增 `docs/releases/TEMPLATE.md` 作为发布说明起草模板，`docs/releases/README.md` 写明起草流程与本地校验命令，`v5.9.11` 至 `v5.13.0` 八个版本补齐或整理源文件，GitHub Release 正文按源文件逐字更新并读回核验。发布说明以调用方为受众、把 CHANGELOG 对应小节提炼成稿的约定写入 `docs/agents/issue-tracker.md` 与 `AGENTS.md`。文档站的 `pagePatterns` 排除 `releases/**`，发布说明源文件不再作为站点页面参与构建。原 README 的仓库导读一节迁入 `docs/guide/concepts.md`，五个包根模块与六个 Rust crate 的 docstring 改指该节，指向 README 死锚点的链接随之消掉。

- **安装流程将 SPICE 内核列为必装步骤**：README 的 11 种语言版本与各业务指南移除纯 CR3BP 能力不需要内核的表述，统一为受支持的使用方式须先按安装指南准备内核。安装指南列出资产包内全部 13 个内核文件，并说明内核按需加载，准备内核不会在导入时预加载全部星历。Makefile 与下载脚本说明同步改为必装内核，下载或校验失败时命令中止。

## [5.13.0] - 2026-12-13

### FEAT
- **新增椭圆限制性三体（ERTBP）系统与动力学**：`e2m2e.algorithm.dynamics` 加 `ERTBPSystem` 与 `ERTBPDynamics` 一对类，按 ADR 0027 的扩展槽接在 CR3BP 与 BCR4BP 之间。模型取地月会合旋转系，月球轨道取椭圆，偏心率与初始平近点角是系统参数，相位由开普勒方程给出，瞬时地月距离、真近点角速度与角加速度随相位变化，运动方程因此显式含时间，强迫周期为 2 pi。无量纲单位沿用 CR3BP，距离单位为地月半长轴，平均运动为 1，偏心率取 0 时运动方程与雅可比逐项退回 CR3BP，同一初态给出相同轨迹。该档无 Jacobi 积分，`with_jacobi=True` 与 `compute_jacobi_constant` 抛 `NotImplementedError`，状态转移矩阵按时间依赖的雅可比构造，引力中心随瞬时地月距离沿径向移动，位置块含科氏项与欧拉项的反对称贡献。参考系枚举加 `ReferenceFrame.ERTBP`。传播走 `Dynamics` 基类的 scipy 路径，不加 Rust 后端，不在 Facade、MCP、CLI 与 catalog 上暴露，也不接入族生成与转移设计。（#1010）
- **拟双圆限制性四体（QBCP）系统与动力学**：新增 `QBCPSystem` 与 `QBCPDynamics`，按 ADR 0027 的模型阶梯在 BCR4BP 与 EPPR、星历档之间补一档把太阳偏心率列为显式参数的模型，两个类从 `e2m2e.algorithm.dynamics` 导出。会合系与无量纲单位与 CR3BP 一致，地球与月球固定在会合系 x 轴上，太阳绕地月质心作平面开普勒椭圆运动，由无量纲质量、半长轴、偏心率、惯性系平运动、近日点方向的初始会合系相角与初始平近点角六个参数描述，偏近点角由开普勒方程的牛顿迭代解出。运动方程与 BCR4BP 同结构，含太阳直接项与间接项，间接项分母取随时间变化的太阳距离，状态转移矩阵按时间依赖的雅可比构造，无 Jacobi 积分，传播走 `Dynamics` 基类的 scipy 路径，不接 Rust 后端。偏心率取 0 时太阳位置、运动方程与雅可比逐项退回 `BCR4BPSystem` 与 `BCR4BPDynamics` 在 sun_phase0 = varpi0 + M0、sun_angular_rate = n_s - 1 时的结果。地月默认配置的太阳质量与半长轴与 BCR4BP 相同，偏心率默认取数据层的 `PRIMER_SUN_ECC`（0.0167086342）。测试覆盖零偏心率退化、开普勒方程残差与近日点、远日点距离、太阳位置在一个恒星周期后的旋转对称性、雅可比的中心差分与 STM 的小扰动对照，以及与同一模型在不旋转的地月质心系里按牛顿方程独立积分的等价，从 L1、L2 邻域初值传播一个会合月时末态偏差与偏心率成正比。该档不在 Facade、MCP、CLI 与 catalog 上暴露。（#1011）
- **固体潮加入可选耗散分量（地球 IERS 异相位项与月球时滞、常数 Q 参数化）**：`GravityField` 新增 `tide_dissipation`、`tide_time_lag_s` 与 `tide_quality_factor` 三个构造参数，缺省耗散关闭，EARTH 与 MOON 在 solid 模式下的有效系数与加速度逐元素不变，并以改动前实现算出的快照作回归夹具。`iers_out_of_phase` 只对 EARTH 开放，Step 1 按 IERS Conventions (2010) 第 6 章表 6.3 的 Love 数虚部（Im k21 为 -0.00144，Im k22 为 -0.00130）计算异相位项：Delta C(op) = (ki / (2n+1)) F sin(m lambda)，Delta S(op) = -(ki / (2n+1)) F cos(m lambda)，等于同一 (n, m) 弹性部分按 ki / kr 的四分周旋转，量级约 0.4%，月球在 384400 km 处的 Delta S(op)22 约 2.8e-11，隆起相对日月东向超前，与月球轨道后退的方向一致。`time_lag` 为常数时滞，度 2 潮汐用扰动体在 t 减 Delta t 时刻的固连系位置。`constant_q` 为常数 Q，潮汐隆起相对扰动体固连系轨迹的滞后角 epsilon2 = asin(1/Q) 与扰动体的变化率无关，时域上按扰动体固连系位置的相对变化率折算等效时滞，等效时滞超过 30 天时该扰动体的耗散分量不计算。两种时滞参数化在滞后时刻查星历，启用星历缓存时窗口须覆盖滞后量，并对任何用实值 Love 数的中心天体开放。同时改正 Step 2 表 6.3a/b 的 op 列注释：该列是频率相关改正量 delta k 虚部的异相位振幅，属于滞弹性耗散项，已在现有实现中计入，本次不重复叠加。力元组 `("gravity", ...)` 末尾追加耗散元素，取值为 `None` 或 `("out_of_phase", 虚部表)`、`("time_lag", Delta t)`、`("constant_q", Q)`，单点查询 `gravity_field_acceleration` 与 `solid_tide_step1` 以带缺省值的关键字参数接收同一配置。配置序列化只在耗散开启时写出新字段，缺少字段的既有 JSON 配置按耗散关闭加载，`perturbation_to_force_config` 的输出不变。Rust 扩展 ABI 升至 42。迁移：默认调用无需改动，需要耗散时在构造 `GravityField` 时给出 `tide_dissipation` 与对应数值参数，`tide_mode="none"` 下开启耗散、对非 EARTH 天体用 IERS 异相位项、数值参数与模式不匹配都抛 ValueError。（#1012）

### CLEANUP
- **CI 作业面与门禁模型重构，发版校验、发版说明与发布收尾入库**：`.gitlab-ci.yml` 按职责切开，`fmt`、`clippy`、`ruff`、`gates`、`tests-meta` 与 `typecheck` 各自独立，任一失败不影响其余作业的结论。Rust 工具链、CSPICE 与开发虚拟环境由 `prepare-rust` 装配一次并写共享缓存，键按平台与工具链版本锚定，带两级前缀回退，其余 Linux 作业只读这份缓存。组内 local 标签对应多台 docker runner，本地缓存在同一台 runner 上才复用，公共片段因此自愈，缓存未命中时自行装配并打印原因，不因缓存缺失失败。target 按作业类型各存一份，恢复后运行 `ci/clean_workspace_target.sh` 清掉工作区包的编译输出，避免链接缓存里的旧 rlib。门禁取消 `.pre` 的 `verify-approval`，每个必需作业在检出后自己调用 `scripts/check_bot_approval.py`，head 移动后未重新评审时立即失败。新增 `report-checks` 与 `scripts/report_ci_checks.py`，把各必需作业的结果写成当前提交的 commit status。发版侧把 `release-version` 改为 `release-validate`，脚本 `ci/release/validate.py` 核对 tag、`pyproject.toml`、`Cargo.toml`、`Cargo.lock` 与 `uv.lock` 五处版本，CHANGELOG 对应小节非空，`docs/releases/<tag>.md` 存在且非空。发版说明源文件入库到 `docs/releases/`，写法见该目录的 README，CI 原样上传为 Release 正文并读回核验逐字相同。新增 `smoke-release` 与 `ci/release/smoke.py`，在项目目录之外装 wheel 并调用一次 `Facade().design_orbit`，产出带 `SHA256SUMS` 的证据目录，另有 `ci/release/check_smoke_evidence.py` 复核字段与校验和并带 `--self-test`。`publish-internal` 改为维护者核对证据后手动执行的 environment release 作业，由 `ci/release/publish.py` 上传 wheel 并创建或更新 Release，已存在的 wheel 跳过，Release 已存在时更新，支持 `--dry-run` 与 `--rollback`。规则写在 `ci/README.md` 与重写的 `docs/release.rst`，决策见 ADR 0084，ADR 0065 的修订记录、`AGENTS.md` 与 `CONTRIBUTING.md` 同步。`tests/_meta/test_ci_release.py` 覆盖发版校验的正反例、上传计划、提交状态折算，以及 `RUST_VERSION` 与 `rust-toolchain.toml` 的一致和必需作业清单与配置的一致。（#1009）

### DOC
- **README 新增仓库导读一节**：按一次 `design_orbit` 调用说明请求依次经过的模块，从接口层经算法层与 Rust 数值层到数据层，并给出分段打靶与多重打靶的族级分派。`docs/guide/concepts.md` 末尾加指向该节的链接，五个包根模块与六个 Rust crate 的 docstring 补回指向。（#1007）

## [5.12.1] - 2026-12-12

### FEAT
- **星历 DRO 模型的三组验证复现（A1 到 C0a）**：新增 `scripts/research/validation.py`、`scripts/research/run_validation.py` 与 `tests/tools/test_validation.py`，按研究包 `dro_ephem_model_20261206` 的 `validation/dm_val_*` 复现 A1 的 Fourier 与格点、A3 的非线性传播、B2 的作用量与二阶漂移、B3 的时间平移变换缺陷、B4 的族方向与 C0a 的 22 个检验目标，结果写成 npz、阶段摘要、manifest 与校验和，报告由摘要生成。研究记录按 ADR 0055 只作人工对照，不进入断言。C0a 的 22 个检验目标在两条参考轨道上构造并积分 100 年，参数精度下限取参考轨道自身匹配模式参数读数的均方根抖动，S46m 为尺寸 2.91、面内 9.24、面外 0.45、沿轨 3.83 km，与研究记录的 2.83、8.5、0.46、4.5 km 同量级，S46b 为 1.01、3.35、0.27、1.46 km（记录给出 1.01 与 3.2 km），逐目标参数读数与有效样本数见报告，dTheta 为 pi 的目标因时间平移变换失效只保留部分有效样本。S46m 的 A1 格点平方幅度占比 0.588、面内列截断残差 0.033 到 0.190，研究记录为 0.915 与 0.09 到 0.20。S46m 的 B 取自 #992 的 ±140 年选取，尺寸列带剪切漂移，做 10 年剪切规范修正后升到 0.693，按首线统计为 0.907。S46b 的占比 0.999、残差 0.035 到 0.156。A3 的 1 km 面内轨迹 100 年相对位置误差 S46m 0.435、S46b 0.304，10 天为 2.8e-4 与 1.4e-4，误差主要来自沿轨相位的二阶漂移。B3 的七个相位偏移缺陷 S46m 依次为 0.19%、0.04%、1.3%、3.9%、7.6%、9.4%、16.5%，S46b 为 0.05%、0.08%、1.2%、3.4%、7.1%、9.5%、18.3%，与研究记录的 0.21% 到 16.8% 逐点同量级。B4 在 S46m 参考下把 S46b 的邻近轨道映射到参考参数，真值 685.0 km、参数读数 681.9 +- 55.6 km。B2 的二阶漂移系数随模态相位与 B 的规范缩放，S46m 面内 -104.07、面外 -32.51、混合 -537.81，S46b 为 12.74、-16.96、-200.46，与研究记录的 -7.19、-17.09、-265 不能逐项吻合，报告按实测给出并说明归因。参数读取按轨迹与时间片分块并行并打印进度，匹配模式的参数读数在写回前用解出的参数重建状态核对自洽，往返位置差超过 1 km 的样本记为不可用，S46m 尺寸加 300 km 目标的坏分支样本被过滤后尺寸均方根从 4957 km 降到 46.57 km。C0a 的目标状态缓存记录轨迹名、窗口与初始状态，命中时逐项核对，不符即重算，缓存文件不登记进 manifest 校验清单。默认 pytest 只跑标准形指数的解析式、B2 的解析漂移律、目标定义、报告生成与旧 manifest 兼容，100 年长弧由手动入口运行。研究报告与模型方法的决策见 `docs/plans/dro-model-validation.md` 与 ADR 0083。研究脚本不进入 Facade、MCP、CLI 与 catalog。（#1004）
- **CR3BP 族与共振图、星历种子与长窗口的模态投影牛顿法、S46b 全流程与剪切规范**：新增 `scripts/research/crtbp_family.py`、`seed_pipeline.py`、`modal_projection_newton.py`、`b_gauge.py` 与 `s46b_pipeline.py`，把研究包 `dro_ephem_model_20261206` 的阶段 0、阶段 1、阶段 2 的长窗口模态投影牛顿法与剪切规范，以及 S46b 的整条计算流程按 Python 重写。阶段 0 的族表在 0.045 到 0.34 LU 上给出 119 个成员（0.0425 与 0.04 LU 在族窗口内换支，按失败半径记录），平均月心距 17,371 到 176,780 km，全部线性稳定，闭合残差最大 5.4e-13，单值矩阵辛缺陷最大 5.4e-13。共振图在 16,000 到 175,000 km 上给出 4,702 个低阶交点（P 1,394、V 1,228、T 612、PP 411、VV 416、PV+ 368、PV- 273），8 阶面内共振 `omega_D + 2l - 5D = nu_p` 落在 46,056 km，与 S46m 的记录位置相差 31 km，另给出 4 个无低阶交点的尺寸窗口。阶段 1 的脉动映射在 ET 0 前 3.82 天把 0.1175 LU 的成员放进 DE430 旋转系，30 年探测给出格点基频 3.5533 rad/TU、平均月心距 46,490 km，并写出两条自由谱线目标与目标基频。局部筛选记录与规范无关的作用量起伏、模态列的切向增长与最小共振距离，块间连续性判据可调。S46b 的全时段参考轨道 191,575 个节点、766,297 个 0.5 天采样，节点连续性 2.66e-15，月心距 42,850.6 到 51,080.5 km（记录 42,851 到 51,081），格点基频 3.5286520929（记录相对差 3.3e-9），三条自由谱线 0.758、0.210、0.221 km（记录 0.76、0.21、0.22），I_P、I_V、I_T 为 0.2533、0.3318、2.0848（记录 0.25、0.33、2.1）。全时段长期准 Floquet 变换 B(t) 的 lambda0 41.0624（记录 41.062），nu_p 0.94066592007、nu_v 0.71943709，六个结构验收判据全部通过，A2 残差最大 1.22e-13。剪切规范的 gamma 经规范尺度 0.6568 换算后从 -40 年的 0.974 到 120 年的 -0.305（记录 0.82 与 -0.26），修正后残差 0.1295，10 年再平滑的残差 0.0125，剪切系数相对变化平均 1.57e-4、最大 4.51e-4（记录 1.4e-4 与 4.4e-4），修正后乘积 4.566（记录 4.6）。长窗口的模态投影牛顿法在全时段上分开自由谱线与受迫谱线，给出四个自由模态坐标约 1e-6，初值修正 1.2837 km（记录 1.2793，相对差 0.34%），拟合残差 5.0e-6。环面两个窗口的位置残差 3.449 与 3.282 km（记录 3.4 与 3.3），面内与面外分别 2,141 与 1,500 条谱线。六参数标定 c_theta 15.420、s_r 178559 km、s_a 46810 km/rad、k_p 476117 km、k_v 164164 km，参数往返 6.0e-11，规范不变量 c_theta s_r 2753457、c_theta kappa / s_r -8.509e-5、kappa / s_r^2 -3.090e-11。族方向检验用修正后的 B 把两个邻近尺寸的轨道映射到 S46b 的匹配参数，-685 km 的真值 -671.7 km、参数读数 -679.0 +- 22.1 km，+286 km 的真值 +281.1 km、参数读数 +283.2 +- 9.1 km。四条判据全部通过，修正后 B 的 A2 残差 4.49e-4 与剪切系数的相对慢变同量级，按研究包的已知限制记录。结果文件按阶段分目录写 manifest 与校验和，研究脚本不进入 Facade、MCP、CLI 与 catalog，默认 pytest 只跑单条种子、几条半径的族延拓、合成信号与合成模板。（#1002）
- **S46m 抵近观测对比算例**：新增 `scripts/research/s46m_proximity_comparison.py`，把 #961 的任务模型与 #963 的段首单脉冲终端位置修正搬到 S46m。B 标称取 #992 的长期准 Floquet 变换 B(t)、#997 的环面与 #993 的六参数表征，绕飞入点满足 `p1 = 0`，脉冲按 `B(t)^-1 [0, dv]` 映射到六参数坐标，面内与法向相位在观测走廊与最小距离约束下扫描，接近与撤离各用两脉冲。脚本同时生成 46,000 km 一带的 CR3BP DRO 基准，按 Floquet 模态规划同几何的绕飞与转移，并在默认 4 个频闪周期的窗口与 7、14、21 段下比较高保真修正速度增量、终端误差、禁入球违约与走廊可见比例。10 周期窗口下 46,000 km 的 CR3BP 基准在星历模型第 5 周期后离开地月邻域，因此默认窗口缩短为 4 个周期，可用 `--periods` 调整。另给出高保真相对 STM 相对星历质点模型的雅可比残差、力项子集与差分光压诊断。结果写 npz 与 manifest 并附校验和，默认 pytest 只跑线性代数、任务模型与相位约定回归。（#1001）
- **DRO 族参数化适用区间扫描**：新增 `scripts/research/dro_family_scan.py`，在 4.4 到 4.8 万 km 区间取五个成员，覆盖 S46m 与 S46b，按参考构造、A2 的 D 常数性、自由谱线与近共振指数、环面残差与参数往返四条判据判定，给出通过区间、失效成员与失效模式，结果文件含成员表、`size_error.svg`、manifest 与校验和。S46m 与 S46b 之外的成员由两者的割线给出种子，用研究包 `dm_seed_clean` 与 `dm_mpn_step` 的模态投影牛顿法清理自由模态，再复用 #995 到 #999 的计算流程构造全时段参考轨道、频谱、长期准 Floquet 变换 B(t)、环面与六参数标定。新增 `long_term_b.constant_normal_form_defect` 按 `dm_val_nf` 的处理方式逐段计算 `B_{j+1}^{-1} Phi_j B_j` 的对数给出的有效 D 与常数 D 的差，新增 `six_parameter.canonical_invariants` 与 `gauge_scale` 统一报告规范不变量与规范尺度，并加入研究包的 S46b 预设。`propagate_symmetric_window` 与 `shoot_grid` 增加块间连续性判据参数，缺省值不变，种子清理用 1e-10。（#1000）
- **S46m 的六参数表征与相位匹配正反变换**：新增 `scripts/research/six_parameter.py`，按研究包 `dro_ephem_model_20261206` 的 `dm_pc_physical`、`dm_pc_fromz`、`dm_pc_toz`、`dm_pc_state2param`、`dm_pc_param2state`、`dm_pc_matched` 与 `dm_pc_matched_inv`，在 #992 的长期准 Floquet 变换 B(t) 与 #997 的环面表示之上标定物理换算系数并实现同步与匹配两种模式的正反变换。同步模式取同时刻参考轨道作基准，`z = B(t)^-1 delta`。匹配模式取环面上内相位相同的点 `K(theta_ref(t) + dTheta, phi(t))` 作基准，dTheta 由 72 点相位网格搜索加牛顿迭代求解，使 q1 分量为零，基取内相位相同处的时间平移变换 `B(t + dTheta / omega_d)`。研究包固定做两遍冻结基的牛顿，两遍不足以把 q1 残差压到 1e-10，这里改为迭代到不动点收敛，并用最终 dTheta 处的基计算残差与坐标，与反变换一致。标定得到 c_theta 8.340562、s_r 326768.9 km、s_a 46121.6 km/rad、k_p 495893.5 km、k_v 164430.0 km。研究记录 18.565、146803 km、46122 km/rad、503803 km、167278 km 取自研究包对全时段 -449 到 +600 年 B(t) 的标定。研究 B 相对本仓库 B 的规范尺度 s 由 kappa 与研究记录 kappa 之比的平方根给出，本仓库 ±140 年 B 的 s 为 2.2259，b1 乘 s、b2 除以 s、kappa 除以 s^2、c_theta 乘 s、s_r 除以 s。c_theta 与 s_r 的差异由 s 解释，s 由 kappa 之比定出：c_theta 乘 s 为 18.565，s_r 除以 s 为 146803。规范不变量 c_theta s_r 为 2725436（研究记录 2725398，相对差 1.4e-5）、c_theta kappa / s_r 为 -8.82611e-5（研究记录 -8.82616e-5，相对差 6.4e-6）、kappa / s_r^2 为 -3.23842e-11（研究记录 -3.23849e-11，相对差 2.1e-5），三者相对差最大 2.1e-5，说明窗口的残余影响在 1e-5 到 2e-5 量级。rms|b1| rms|b2| 为 7.80，与全时段研究记录 11.2 的差异来自选取窗口。s_a 只依赖环面，相对差 8.1e-6，k_p 与 k_v 的相对差 1.6% 与 1.7% 还含模态列归一化的影响。b1 与 c_theta dK/dtheta 的相对残差中位数 1.4e-4、最大 5.2e-4。两种模式各有一个算例，同步模式取 dS 5 km、dR 10 km、A_p 5 km、A_v 2 km，参数往返相对误差 1.5e-11、状态往返位置误差 0 km。匹配模式 dTheta 0.5 rad（dS 23060.8 km，超出同步映射的适用范围）、dR 100 km，参数往返相对误差 3.2e-11、状态往返位置误差 1.5e-11 km、q1 残差 7.6e-17。沿轨偏移超过 50 km 时同步模式的参数读数给出超出适用范围的提示。`BAtTime` 增加时刻处的旋转系，供状态与旋转正则坐标互换。结果文件目录含 `six_parameter.npz` 与带文件校验和的 `manifest.json`，manifest 记录窗口、标定定义、与研究记录的对照、各模式示例、验收判定、输入的结果文件与重跑命令。研究脚本不进入 Facade、MCP、CLI 与 catalog，默认 pytest 只跑解析构造的 B 与环面。（#993）
- **S46m 的全时段参考轨道、频谱与全时段长期准 Floquet 变换 B(t)**：`scripts/research/ephem_dro_reference.py` 的 `extend_reference_orbit` 由对称的 `half_years` 改为 `years_back` 与 `years_fwd`，命令行 `--half-years` 相应改为须成对给出的 `--extend-back` 与 `--extend-fwd`，manifest 的 `extension` 记两个方向的目标，schema 升为 `e2m2e.ephem_dro_reference/3`。`scripts/research/long_term_b.py` 的 `build_long_term_b` 新增 `select_window`，按研究包 `dm_B_select` 对 `window` 的处理方式先按节点历元筛选、再从窗口内第一个节点起取步长，窗口只限制参与准则的节点，B 与 D 仍在整条节点链上重建，命令行新增 `--select-window`，乘积 rms|b1| rms|b2| 改在选取窗口内的节点上统计，schema 升为 `e2m2e.long_term_b/2`，读参考轨道结果文件时同时接受第二版与第三版 schema，读 B(t) 结果文件时同时接受第一版与第二版，第一版缺 `select_window` 字段，读回时用节点跨度补齐，第一版的乘积本来就按整条节点链统计，语义不变。全时段轨道在 -449 到 +600 年上给出 191575 个节点、766297 个 0.5 天采样，102 个 10 年块全部收敛，节点连续性 2.97e-15，段辛缺陷中位数 3.70e-15，月心距 42283.9 到 50272.0 km。频谱的瑞利分辨率 7.27e-5 rad/TU，六个频带全部 resolved，omega_D 3.5880179027（相对预设 -1.81e-8），自由谱线 in-plane -nuP 0.00805 km、in-plane +nuP 0.00227 km、vertical wD-nuV 0.000168 km，I_P、I_V、I_T 为 9.346、0.0554、0.362，与研究记录的 9.35、0.06、0.36 相对差 0.04%、7.7%、0.47%。全时段窗口的瑞利分辨率比 ±140 年细约 4 倍，14 阶那一对谱线离基频谱线 0.55 个瑞利分辨率、条件数 17，分块延拓缺省 13 阶的理由不再成立，这里按研究包 `dm_lw_spectrum` 的缺省取 `--max-order 14`。取 13 阶时 I_P、I_V、I_T 是 9.345、0.0509、0.353，结论不变。±300 年窗口与全时段两套选取的乘积是 8.871 与 10.678，与研究记录的 9.0 与 11.2 相对差 1.4% 与 4.7%，节点连续性 6.16e-15 与 5.41e-15，归一化辛缺陷 6.74e-15 与 5.64e-15，两套选取的验收判定全部通过。两套 kappa 是 -3.0394684 与 -2.5250328，与研究记录的 -0.9387750 与 -0.6979300 相差 224% 与 262%。kappa 依赖规范与窗口：b1 乘 s、b2 除以 s 时 kappa 除以 s^2。由 kappa 之比定出有效规范尺度 s，±300 年与全时段的 s 为 1.7994 与 1.9021。上面两套乘积的 1.4% 与 4.7% 差异来自选取窗口，六参数表征条目（#993）另给出 ±140 年 B 的三个规范不变量，与研究记录的相对差最大 2.1e-5。研究包没有在 MATLAB 中运行过，这组值是记录而不是已验证的 oracle，manifest 的对照节按窗口与规范注明。研究脚本不进入 Facade、MCP、CLI 与 catalog，默认 pytest 只跑短弧、合成网格与合成信号。（#998）
- **S46m 的长期准 Floquet 变换 B(t) 与常数标准形**：新增 `scripts/research/long_term_b.py`，在 #996 的 ±140 年参考轨道与 #995 的 Floquet 起始变换之上按研究包 `dro_ephem_model_20261206` 的 `dm_B_build`、`dm_B_select`、`dm_B_chain` 与 `dm_B_at` 构造 B(t) 与常数标准形 D。起始变换先按平衡规范缩放（lambda0 44.123）并做辛 Gram-Schmidt，再在 22 维解族上用两级 Levenberg-Marquardt 选取节点上 ||B||_F^2 最小的成员，最后用精确节点链重建 B，逐节点做辛投影，并给出 0.5 天采样。段内 STM 先投影到辛流形。任意时刻的 B(t) 在采样点取存储值，采样点之间从前一个采样用 GBS 积分器带 STM 精确传递，不插值。准则在两个椭圆频率上是平坦的，因为 exp(-D' t) 在两个椭圆块上是正交阵，右乘它不改 Frobenius 范数。w 与 nu_v 是准则的零空间方向，选取结果只反映起始变换的频率与优化路径，报告与 manifest 按此注明，不作一致性判据。起始变换的初值与参考轨道 ET 0 的状态不一致时拒绝构造。±140 年窗口上节点上 ||B||_F^2 的均值从 263.21 降到 67.83 再降到 34.48，kappa -3.4579172，nu_p 0.944709440（相对预设 1.25e-5），nu_v 0.724869208（相对预设 3.5e-7），节点连续性最大 5.14e-15，归一化辛缺陷最大 5.62e-15。kappa 依赖规范与窗口，与研究记录（±300 年 -0.9387750、全时段 -0.6979300）不能直接比较，另给出与规范无关的乘积 rms|b1| rms|b2| 7.80（研究记录 9.0 与 11.2）。结果文件目录含 `long_term_b.npz` 与带文件校验和的 `manifest.json`，manifest 记录窗口、规范、选取参数、cost、诊断量、与研究记录的对照、验收判定与两份输入结果文件的校验和。研究脚本不进入 Facade、MCP、CLI 与 catalog，默认 pytest 只跑解析合成网格与 ±0.1 年短弧。（#992）
- **S46m 的拟周期环面表示**：新增 `scripts/research/ephem_dro_torus.py`，按研究包 `dro_ephem_model_20261206` 的 `dm_pc_qpfit`、`dm_pc_qpeval`、`dm_pc_torus` 与 `dm_pc_torus_eval` 在 #996 的 ±140 年参考轨道上拟合两个 ±60 年窗口的拟周期环面，中心 0 与 80 年，覆盖 -60 到 +140 年。每个窗口在格点谱线 `m*wD + k.we` 上做联合最小二乘，面内取 `k_F` 为偶数的谱线拟合 `x y vx vy` 并精修 `l` 与 `D` 的变率，面外取 `k_F` 为奇数的谱线拟合 `z vz`，沿用面内的精修基频与内相位多项式，只精修 `F` 的变率。每批取加窗残差谱的峰识别为阶数最低的格点候选谱线，第一阶段每批做高斯牛顿，第二阶段冻结相位并增量更新法方程，末一遍精修外频与内相位多项式。任意时刻的求值用中心最近的窗口。结果文件目录含 `torus.npz` 与带文件校验和的 `manifest.json`，manifest 记录窗口、拟合选项、常数取值、线数、三维与 z 向位置残差、输入文件与重跑命令。两个窗口各用一个进程同时拟合，384 核机器上约 17 分钟。S46m 的两个窗口分别得到面内 1733 与 1698 条谱线、面外 1346 与 1349 条谱线，三维位置残差 rms 7.42 与 5.88 km，z 向 0.43 与 0.39 km，最大 21.9 与 17.2 km。任意时刻的环面位置与参考轨道之差不超过所用窗口的最大残差。研究包注释里的“7.4 / 5.9 km rms”是两个窗口的三维残差，不是代码同一次打印的三维与 z 向那一对，manifest 的残差说明写明了这一点。研究脚本不进入 Facade、MCP、CLI 与 catalog，默认 pytest 只跑解析合成信号与合成参考轨道。（#997）
- **S46m 的 Floquet 起始变换**：新增 `scripts/research/ephem_analysis.py` 与 `scripts/research/floquet_start.py`，在 #990 的数值内核上按研究包 `dro_ephem_model_20261206` 的 `dm_propagate`、`dm_seed_floquet`、`dm_floquet` 与 `dm_lattice` 生成 Floquet 起始变换 B0 与常数标准形 D，结果文件是 #992 长期准 Floquet 变换 B(t) 的输入。±60 年对称窗口上带 STM 传播 S46m 初值，输出 0.2 TU 网格上的状态与旋转系 STM，经 NAFF 与格点识别构造切向 p0、有界五维子空间、对偶向量、Q/P 对、作用量方向 f0 与剪切系数 kappa。传播用分块锚定多重打靶并行（`scripts/research/ephem_parallel.py`），每块 2 步，块首初值由 12 阶 GBS 种子链给出，块间连续性缺陷用块末 STM 做牛顿修正到 1e-12，384 核机器上单次运行从约 36 分钟降到约 5 分钟，第一块与顺序单次打靶逐位一致，状态差在窗口中心 1e-6 km、边缘 1e-3 km 量级。分析阶段的两批 NAFF 同样并行。NAFF 复用 #991 的实现，`ephem_dro_reference` 的两个旋转系助手改为公开后由两处共用。结果文件目录含 `floquet_start.npz` 与带文件校验和的 `manifest.json`。nu_p 相对 preset 的验收阈值是 2e-6（preset 的 expect.nuP 与它自己的 nuGuess 相差 1.37e-6），另与 nuGuess 做 1e-8 的数值一致性核对，两个差值都写进 manifest。omega_D 与 nu_v 是 1e-6。研究脚本不进入 Facade、MCP、CLI 与 catalog，默认 pytest 只跑短窗口、解析合成窗口与合成信号。（#995）
- **星历 DRO 短弧参考轨道与长窗口频谱**：新增 `scripts/research/ephem_dro_reference.py`，在 #990 的数值内核上按研究包 `dro_ephem_model_20261206` 的 `dm_ms_orbit`、`dm_lw_spectrum` 与 `dm_naff` 复现 S46m 预设的参考轨道与频谱。节点每 2 天一个，ET = -0.5 天的节点固定为初值后退 0.5 天的状态，其余节点由连续性缺陷的锚定牛顿迭代修正，初值猜测由 DOP853 给出，末一遍保留各段 0.5 天采样的状态与旋转系 STM。频谱在抽稀到 1 天间隔的月心旋转系位置上做 NAFF、10 年 Hann^2 低通、30 天抽样与格点最小二乘，给出精修基频、六个频带的自由谱线与 I_P、I_V、I_T。结果文件目录含 `reference_orbit.npz`、`spectrum.json` 与带文件校验和的 `manifest.json`。内核的 `BatchIntegrator` 新增按各自节点历元成批积分的 `integrate_segments`，`epoch_double` 的非零偏移由静默忽略改为报错。±20 年窗口上频带未分辨，结果文件逐频带给出条件数与 `resolved` 标记。研究脚本不进入 Facade、MCP、CLI 与 catalog，默认 pytest 只跑短弧与合成信号。（#991）
- **星历 DRO 参考轨道扩展到 ±140 年并重测能分辨六个频带的频谱**：`scripts/research/ephem_dro_reference.py` 新增 `extend_reference_orbit`，按研究包 `dm_ms_extend` 的做法把已有参考轨道按 10 年一块向外推进。每块以已有解的一端为锚定节点，块内其余节点由 DOP853 给猜测，批量 GBS 积分与牛顿修正把块内节点连续性压到 3e-15，两个方向都推进完后再在整个窗口上做一次分块锚定多重打靶。批量积分与猜测可交给 spawn 进程池，两个方向同时推进，并行与单进程给出逐位相同的节点状态。命令行新增 `--half-years`、`--block-years`、`--workers`、`--serial` 与 `--guess`，`--guess fast` 把猜测的相对容差放宽到 1e-9，±140 年全流程从约 70 分钟降到约 11 分钟，收敛到同一条轨道。`--chunk` 的缺省值改为 512，它同时是进程池的任务粒度，分批段数须不小于 2。分块延拓时 `--max-order` 的缺省值改为 13，频带里有格点谱线离载频不足一个瑞利分辨率时命令行会标出。`SpectrumBand` 新增瑞利分辨率，`spectrum.json` 与 `manifest.json` 按频带给出瑞利分辨率、条件数与 `resolved` 标记，扩展轨道的 manifest 另记逐块推进历史、猜测设置与进程数，schema 升为 `e2m2e.ephem_dro_reference/2`。±140 年窗口上六个频带全部 resolved，阶数上限取 13 时 I_P、I_V、I_T 为 12.4、0.26、0.19，与研究记录 9.35、0.06、0.36 同量级。研究脚本不进入 Facade、MCP、CLI 与 catalog，默认 pytest 只跑短弧与合成信号。（#996）
- **光压实验参数与单点加速度查询**：`SolarRadiationPressure` 与 `EcomSolarRadiationPressure` 新增 `reference_irradiance_w_m2` 与 `compute_acceleration`。力元组携带自定义阴影半径与参考辐照度，`srp_acceleration` 绑定新增可选参数，新增 `ecom_acceleration` 绑定。自定义阴影半径在编译传播路径生效，空遮挡体、未知遮挡体与 SUN 作为遮挡体的行为显式化。面积、质量、反射系数、遮挡体、半径与参考辐照度的单点查询与传播共用同一组参数。默认参考辐照度仍由项目常量给出，基准选择见 #971。（#980）
- **ECOM 周期项按状态幅角变化**：`ecom_acceleration` 的幅角改为几何定义 `u = atan2(r·b, r·d)`，Y 取轨道法向 `normalize(r×v)`，B 取 `D×Y`，u 覆盖完整的 2 pi，dyb[1..8] 的 cos、sin 与倍频项随轨道相位变化。太阳方向与轨道面法向重合时 B 退化，u 取 0，加速度保持有限。单点查询 `ecom_acceleration` 新增速度入参，ABI 升至 41，速度雅可比 dadv 纳入 STM。仅 dyb[0] 非零时仍退化为炮弹光压模型。新增 dyb[2] 相位依赖与整轨轨迹分离测试、dyb[1] 半轨符号翻转测试、太阳方向接近轨道法向与穿越太阳原点连线的算例，补充外部 ECOM 系数到相对 dyb 的换算公式与算例，并修正模块注释中的幅角与 Y 轴描述。（#982）

### FIX
- **六参数变换的误差度量、匹配分支与长期准 Floquet 变换 B(t) 验收**：`scripts/research/six_parameter.py` 的参数误差改为线性分量按 1 km 的绝对下限折算，角度先按 2 pi 取环差再乘模态振幅并按同一个下限归一化，接近零的 dS、dR、A_p、A_v 与小角度目标不再假失败。匹配模式在距分支切割 ±pi 不足 0.1 rad 时明确报错，正反变换一致拒绝，不再静默返回另一支的 dTheta、dS 与 dR。时间平移变换的适用性按研究包 B3 的缺陷说明，Delta theta 为 0.1、0.3、1、pi/2、pi rad 时 Floquet 缺陷依次为 1.4%、4.1%、8.4%、9.8%、16.8%。离网格 B 的验收改为在覆盖范围内 17 个时刻取样并含两端，取最坏值按 1e-10 判定，替换原先只在 t 约 0 的单个点按 1e-12 判定。manifest 与报告改为给出规范尺度 s 与四个规范不变量，c_theta 与 s_r 的差异改按规范归因，不再归因于窗口。（#999）
- **STM 传播首点同一时刻判定采用 ulp 容差**：SPICE et 约 1e9 s 时双精度 ulp 约 1.2e-7 s，`ForceModel._prepare_t_eval` 的取整会让 `t_eval` 首点比 `t0` 高一个 ulp。编译 STM 路径此前用 1e-9 判定首点，把它当成独立输出点，首步被裁到 ulp 量级，再触发与弧长成正比的步长坍缩，2026-07-01 历元的高保真全模型 STM 在第一步失败。现在采用与编译 6D 主循环一致的同一时刻容差，取 64 个 ulp 且下限 1e-6 s，该点按 `t0` 输出。非 STM 路径行为不变。（#988）
- **站保光压误差覆盖 ECOM**：真实力模型为 `ecom_srp` 时，光压乘子乘到 `dyb[0]`（等效面质比），炮弹光压模型仍乘 Cr。只给 `srp_offset_m` 而不给 `srp_torque` 时入口显式报错，不再静默得到零力矩，`srp_offset_m` 当前不受支持，请改用 `srp_torque` 给出常值力矩。（#986）
- **设计模块的部分摄动字典按模块默认值补齐，DYB 长度在模型层校验**：`design_orbit` 此前只在 `perturbation=None` 时取 `DEFAULT_DESIGN_PERTURBATION`。传入部分字典时，缺 `sun_body` 或 `planets` 在力模型构建处抛 `KeyError`。含这两个键但缺 `solar_radiation` 或 `coupling` 的字典，缺键由 `perturbation_to_force_config` 回落到 `DEFAULT_PERTURBATION`，得到 ECOM 光压与开耦合项，与站保模块缺键时保持炮弹光压与关耦合项不一致。现在设计模块在三条计算流程的调用点先合并 `DEFAULT_DESIGN_PERTURBATION`，部分字典缺任何键都按模块默认值补齐，不再抛 `KeyError`，同一份部分字典在设计与站保模块得到同一份力模型配置。`DesignOrbitRequest.dyb` 增加 9 分量长度约束，与 `ControlOrbitRequest` 一致，非 9 分量在请求校验阶段报 `INVALID_PARAMS`。`area_to_mass` 的说明收窄为只对炮弹光压与大气阻力生效，ECOM 模式忽略该参数，配置语义记录在 `docs/plans/srp-config-semantics.md`。（#985）
- **闰秒加载簿记按 Python 池与 Rust 时间池分别维护**：`SPICEManager` 原先用一个进程级布尔标志记录闰秒内核已加载，Rust 桥不可用时只向 Python 池 furnsh 也会置真，显式卸载闰秒内核后也不复位。此后同进程的批量 ET 转 UTC、星历预采样缓存与 NRLMSISE-00 阻力传播一直报 Rust 侧无内核加载。现在两个池分别簿记并记录已加载的闰秒内核路径，只缺一侧时复用同一份表补齐。卸载后按两池的剩余实例更新簿记，池内已无该表时复位，下一次 `load_kernel` 重新加载。（#965）
- **统一圆锥阴影空遮挡体语义并量化多体合成误差界**：Python 纯几何合成 `_combine_body_fluxes` 对空遮挡体列表原先在 `min([])` 报错，现返回 1，与 Rust 侧 `flux_factor` 的无遮挡语义一致。`bodies` 可由力配置反序列化得到，因此这是可达的行为修正。新增两体小圆重叠与三体不相交小圆的精确并集对照，给出 `min` 相对精确光照份额的偏差公式与最坏值，两体约 0.019、三体约 0.034。新增地球与月球同时遮挡的日面网格算例，实测光照份额高估约 0.408。补齐 SUN 排除、内置天体半径覆盖、非正半径校验与空列表的边界测试。传播指南新增“圆锥阴影合成”模型说明，写明两体精确并集、重叠与三体以上的上界、误差量级与未建模项。（#983）

### CLEANUP
- **发版平台矩阵撤回 linux aarch64**：12 月 9 日合入的 arm64-ci 接入与三项 arm64 作业在本版发布前撤回，平台矩阵保持 linux x86_64 与 windows x86_64。arm64-ci 是 libvirt/QEMU TCG 全模拟的 aarch64 虚拟机，比原生慢约 10 到 20 倍，一次 tag 流水线的关键路径由它的测试、构建与校验三段决定，这些模拟负载换来的是与 x86_64 同一份 Rust 代码的重复验证。tag 流水线撤掉 `rust-test-linux-arm64`、`build-wheel-linux-arm64` 与 `verify-wheel-linux-arm64`，`publish-internal` 只汇总两种 wheel。需要 aarch64 wheel 时在 arm64 机器上本地构建补发，`pyproject.toml` 的平台 marker 与资产项目 `cspice/v1` 的 aarch64 编译包都保留。（ADR 0065 2026-12-12 修订，#1005，#1008，!1033，!1038）
- **AI 标记只保留在 issue 与 MR 标题**：正文首行不再写生成工具与执行者身份，评论不再写署名，提交标题不加标记。`CONTRIBUTING.md`、`AGENTS.md`、`docs/agents/issue-tracker.md` 与 `.gitlab` 的 issue 与 MR 模板同步。
- **合并请求 CI 改为 bot 批准后启动**：新增 `BOT_GATED_CI` 项目变量与 `.pre` 的 `verify-approval` 作业。打开该变量后，push 不再启动 MR 流水线，bot 对当前 head 的可合并结论与审批会创建带 `MR_IID`、`HEAD_SHA` 的 `api` 流水线。门禁核对流水线 SHA、MR head、源分支与 bot 结论时间，任一不符即停在 `.pre`。robomp 新增 `ROBOMP_PIPELINE_ON_APPROVE_REPOS`，只对列出的仓库触发。关闭变量即回到 push 触发。（#994）
- **研究脚本的共享模型包与统一 manifest**：新增 `scripts/research/dro_model/`，含 `naff`、`lattice`、`products`、`manifest` 与 `errors` 五个模块。NAFF 频率提取从 `ephem_dro_reference.py` 迁入，格点分类从 `ephem_analysis.py` 迁入并删除该文件，两者不再有第二份实现。`ReferenceOrbit`、`LongTermB`、`Torus` 与 `SixParameter` 四类结果数据类连同 `ReferenceOrbitPreset`、`GuessSettings`、`QpfitResult`、`TorusWindow` 与 `PhysicalScales` 等配套类型集中到 `products.py`，npz 字段映射由数据类的 `arrays()` 与 `from_arrays()` 给出。12 个研究脚本里各写一遍的 `_sha256`、`_file_entry`、`_input_entry`、schema 检查与逐文件校验和核对合并为 `manifest.py` 的 `file_entry`、`input_entry`、`write_sums`、`write_manifest` 与 `read_manifest`。新结果文件统一写 `schema = e2m2e.dro_model/1` 并记生成工具 `tool`，旧编号按登记表读取，编号不在表里或结果文件校验和不符时分别抛 `SchemaVersionError` 与 `ChecksumMismatchError`。数据类能读 #1003 之前的结果文件：参考轨道缺 `x0` 与 `anchor_index` 时按预设与节点网格补齐，收敛判据与收敛标记由调用方按 manifest 的 `convergence` 节传入，不补默认值，长期准 Floquet 变换 B(t) 缺 `select_window` 时由调用方按节点跨度补齐。子目录里的多份结果文件在 manifest 里记相对路径，`--p300` 一类同名文件不会互相覆盖。结果文件的数值与物理定义不变，研究脚本仍不进入 Facade、MCP、CLI 与 catalog。新增 `tests/tools/test_dro_model.py`、`test_dro_model_artifacts.py` 与 `test_dro_model_lattice.py`，真实结果文件的夹具在 `tests/tools/fixtures/dro_model`，是 S46m 与 S46b 结果文件的小子集，来源见该目录的 README。模型包说明见 `scripts/research/dro_model/README.md`。（#1003）

### DOC
- **相对运动模型适用性六章报告与 ADR**：新增 `docs/plans/relative-motion-applicability.md` 与 ADR 0082，汇总 #954 至 #967 的高保真参考闭合、频闪 Floquet 模态漂移、线性有效域、力项差分预算、差分光压与过程噪声、逐段修正频率、闭环 UKF 与三方法对比结果。结论是 CR3BP 时周期相对运动模型不能作为十周期抵近观测的主要方法，满足全部硬阈值的适用包络为空，绑定约束前四项依次为参考闭合速度、参考闭合位置、特征值模相对误差、速度增量增加。报告给出模型可用的弧长、分离量、振幅条件，以及高保真开环参考加逐段修正、闭环 UKF、在高保真相对动力学下重新设计标称计划、短弧 CR3BP 模板四种替代方法。GLOSSARY 新增适用包络、线性有效域、逐段修正频率、差分光压过程噪声、高保真参考轨迹五个术语。（#968）
- **平面全星历 HJB 截面投影光压研究结论**：新增 `docs/plans/hjb-srp-section-projection.md`、ADR 0081 与 `.out-of-scope/hjb-srp-section-projection.md`，并在 ADR 0034 决策 2 追加修订注。结论是不保留截面投影光压作为平面 HJB 值函数实验项，原因是名义面质比下光压开与关的值函数差异比 9 到 11 节点网格差异低三个到四个量级，阴影半影宽度远小于网格，截面投影还丢失法向分量与依赖真实 `z` 的阴影几何。`solve_hjb_py` 的 `ephemeris_planar` 分支新增默认关闭的 `srp_*` 诊断参数与 `EphemerisPlanar` 的炮弹光压分支，只用于复现研究，不推荐用于任务分析，不进入 Facade、MCP、CLI、sidecar 与 catalog。（#977）
- **地球反照、红外与热再辐射模型说明与研究脚本**：传播指南新增“地球反照、红外与热再辐射”一节，给出 Lambert 球反照与均匀 OLR 红外的闭式通量、LEO 400 km 至 DRO 400000 km 的量级、与直接光压和月球 J2 的比较、热再辐射 2% 至 10% 的标度、未建模项、当前不纳入包内 ForceModel 的判定与复议触发条件。新增 `scripts/research_earth_radiation.py`，纯 Python 与 numpy，`--table` 复算模型说明全部数值，`--json` 输出机器可读结果，常数取仓库常数层，Bond albedo 0.294 与 OLR 239.6 W/m^2 在脚本内注明来源。新增定义级测试，覆盖相位函数特值与归一化、独立球面积分的数值比对、能量守恒、红外逆平方、轨道平均相位极限、加速度比与面质比无关、月球 J2 数值梯度、太阳潮汐点质量差、热发射球面积分、球与薄板辐射平衡比值、热滞后极限，并用包内 `SolarRadiationPressure.compute_acceleration` 与直接光压公式做数值比对。结论是地月距离处地球辐射比直接光压低约 4 个量级，热再辐射为直接光压的 2% 至 10%，完整实现需要先定义姿态接口，本轮不进入 ForceModel。（#978）
- **按 #950 修复后的会合系转换器重算拟 DRO 光压预算与扫描表**：`docs/plans/quasi-dro-high-fidelity.md` 的 33 点与种子成员一周期、十周期光压预算、阴影开与关、面质比与反射系数扫描改用修复后的 `SynodicJ2000System` 数据，旧值保留为 #950 修复前数值的历史对照，并记录转换器提交、复跑命令与运行日期。ADR 0080 追加修订注，说明原文引用的是修复前数值。（#981）
- **高保真相对 STM 研究适配层**：新增 `scripts/research` 研究脚本层，提供高保真 `ForceModel` 构造、会合系相对 STM、目标 LVLH 相对状态与 STM 变换，以及可复现冒烟入口与回归测试。1 m 位置中心差分验收取 60 s 弧，6x6 相对误差约 2e-8，CR3BP 解析 STM 对数值 STM 约 4e-10。LVLH 法向沿用目标自身 J2000 速度的取法，`t_eval` 不含 `t0` 时线性外推与 LVLH 共轭仍用 `t0` 初值。研究层不进入 Facade、MCP、CLI 或 catalog，供 #951 的适用性研究复用。（#953）
- **阴影边界与 STM 分段**：传播指南新增“阴影边界与 STM 分段”小节，写明通量在边界连续而导数呈平方根型非光滑、包内实现不引入事件检测、STM 只在全光照或全阴影弧段使用、跨边界按解析事件时刻分段，并写明 6D 与 7D 编译传播的步长上限是 `h_init`，`ForceModel.max_step` 只对 STM 与 IAS15 路径生效。（#984）
- **ECOM 姿态模式研究变体**：包内 ECOM 已按状态幅角计算几何 u，Y 取轨道法向，B 未归一化。研究脚本在此基础上增加太阳指向、LVLH、自旋三类姿态模式与帆板轴 Y，给出各模式下 D、Y、B 与 u 时间线，并调用 ABI 41 的 `ecom_acceleration` 与 Python 参考公式逐项做数值比对，供 #951 的光压模型矩阵使用。（#958）
- **平板、N 板与 box-wing 光压研究**：新增 `scripts/research_box_wing_srp.py`，按 `e_S` 指向太阳、`e_N` 为受照面外法向的约定实现平板力、球面 `Cr = 1 + 4 delta / 9`、凸体投影面积、N 板与 box-wing 面元求和，以及月心二体加光压的轨迹对比与姿态扫描。模块 docstring 是模型说明，记录公式、两类代表航天器几何、逐点加速度、一周期与十周期轨迹差、最优单 Cr 残差、1 度姿态敏感性、自遮挡与互反射边界和复议条件。新增 `tests/numerical/forces/physics/test_box_wing_srp.py`，用三个力学极限、法向入射 Cr、受照半球数值积分、凸长方体投影面积与帆板正反面判定验收。研究结论是本轮不纳入包内 `ForceModel`，原因与最小的包内实现范围写入 `.out-of-scope/box-wing-srp.md`，包内光压模型继续只有炮弹光压模型与 ECOM。（#979）
- **全仓库文本的用词回到统一语言**：文档、注释、docstring 与给人读的运行期消息按 `GLOSSARY.md` 的术语和 `CONTRIBUTING.md` 的正文写作约定整理了一遍，只改语体与用词，数值、单位、公式、日期、编号、决策与结论不动。说一个量怎么定义的“口径”按所指写定义、约定、规则或取值，“产物”写结果文件，“生产”写包内实现，“链路”写计算流程，“对拍”写数值比对，“兜底”“钉扎”“落地”“交付”一类说人与进度的词逐词改写，全角分号、破折号与箭头按语境改为句号、逗号或文字。星历 DRO 模型、抵近观测与航天器光压模型三条研究线的术语按规范名称统一，研究脚本的模块名、函数名与常量名随术语改名，例如 `long_window_mpn` 写 `modal_projection_newton`、`route_comparison` 写 `method_comparison`，npz 字段名、manifest 的键与既有结果文件的子目录名不变。九篇决策记录的标题按规范用词改写并同步索引，术语表新增三条研究线的术语与语言约定一节。`scripts/check_doc_style.py` 的词表由 10 条扩到 114 条，收生活化比喻、管理与流程语汇，以及术语表各条“避免”行里明确不再使用的写法，术语表的“避免”行把词表里的词写在弯引号里。（#1006）
- **落实用词整理留下的术语决定与事实修正**：逐条追问 issue #1006 的待决定事项后，`GLOSSARY.md` 登记起链、族行走与扰动预算，写明研究脚本按术语表的规范名称命名而写出的数据不随术语改名，代码标识符里的 `contract` 不在避免之列。全仓库的“切片”按词义分开，几何截面写截面，工作项的一部分写工作项，数组切片保留。“槽位”按所指分别写行列位置、模型阶梯里的一级、子进程句柄与并发编号。修正十处事实问题：往返测试能否掩盖正向错误的两句说明统一成与代码一致的说法，MGA 能量差用例的残句补全，太阳 GM 的注释按数值改成 DE440 基准，SRP 雅可比测试的方向注释改成由太阳指向航天器，分区请求说明里的尺度名改成实际键名，示例注释的 2 年改成 30 天，算法层包删去过时的占位函数一句，特征时间与特征速度的说明直接写单位与换算，固体潮模块的保留原样改成对当前行为的描述，六个 crate 与包根模块删去指向已删除的 README 一节的句子。字符串里按含义判断的词补改 17 处，三篇决策记录相关行里的契约写约定。（#1006）

### TEST
- **阴影边界时刻、双遮挡时域区间与 STM 分段验证**：用太阳在原点、地球在 AU、航天器在背日侧横向匀速直线的几何，由外公切线与内公切线解析求本影与半影的进入、离开时刻，断言边界通量取值为 0 或 1。新增地球与月球同时部分遮挡日面的合成直线穿越算例，在 1 km/s 下给出约 651.7 s 的时域区间。新增跨阴影边界的 STM 对比，扫描 `ConicalShadowModel.flux_factor` 定位四个事件，比较整段与按事件分段拼接的 STM，整段结果有限且与分段的相对差约 6e-6。（#984）
- **原生 SPK 数值比对测试按平台的字符类型声明缓冲**：`native_spk_parity.rs` 直调 `dafrfr_c` 时把内部文件名缓冲声明为 `i8` 数组，aarch64 Linux 上 CSPICE 的 `char` 是 `u8`，测试目标无法编译。缓冲改按 `c_char` 声明，全工作区对 aarch64 目标的交叉编译检查通过。（#1008）

## [5.12.0] - 2026-12-03

### FEAT
- **新增只读轨道数据服务与版本化发布构建**：`data.cislunarspace.cn` 提供 `/v1` 只读 HTTP 接口与整包下载，包含数据集清单、按轨道族与分类等维度的记录查询与分页、单条记录元数据、NPZ 数组段，以及 v1 基线包与 v2 目录包。服务匿名可读，只允许 GET 与 HEAD，应用与 nginx 两层都拒绝写方法。发布构建从 `datasets/catalog_baseline` 展开 v2 记录，生成摘要索引与清单，数据集版本取基线版本加来源提交前 12 位，源目录有未提交改动时附加内容摘要，同版本但源内容不同时拒绝复用，发布目录原子切换 `current` 并按保留数清理旧版本，归档带 SHA-256。归档按块流式下载，同时下载数有上限，超出返回 503 与 `Retry-After`。部署在本机 local-server，经反向 SSH 隧道与 jump 的 nginx 对外提供，使用用户级 systemd 单元与 acme.sh 证书，运维步骤与排错入口写入仓库文档。`CatalogStore` 的本地文件语义不变，服务不向发布目录写入。（#949）
- **新增二维法向拟 DRO 的不变环面构造、延拓与采样**：新增 `e2m2e.algorithm.torus` 的 `construct_normal_quasi_dro`、`continue_normal_quasi_dro`、`sample_normal_quasi_dro` 与 `evaluate_quasi_dro`。以 2:1 DRO 为种子，按 ADR 0079 的 `w_z` 与 `phase_z` 口径构造二维法向分支，先把最大法向偏离钉到 `w_z`，再做自适应同伦，阶梯仍失败时接伪弧长延拓。相位映射为 `phi = pi/2 - phase_z`，现有 `phases` 的相位 0 沿 gauge 方向取法向偏离峰值。同一 2:1 DRO 种子在 33 点目标 0.029 未收敛，通用固定阶梯构造的末迭代在 0.02647，新入口的自适应同伦停在约 0.025575。153 点与 161 点可以到达 0.029，161 点是默认验收网格。标定脚本记录 33 点的如实失败、153 与 161 点的结果、10 周期窗口法向幅值与月心距范围。调用方的 11184 km 与 73200 至 109000 km 属结果性数值，只记录并人工对照。（ADR 0079, #947）

### FIX
- **会合系与 J2000 互转补上地月距脉动项**：`SynodicJ2000System` 的 `synodic_to_j2000`、`j2000_to_synodic` 与两条批量路径此前把特征长度 `l_c` 当常数，速度只做 `v_syn·l_c/t_c` 的换算，缺少位置尺度随时间变化产生的 `(r_syn+[mu,0,0])·dl_c/dt` 项，反方向也未扣除。`l_c` 取瞬时地月距，`dl_c/dt = (r_moon·v_moon)/l_c`。2026-01-01 的历元上该项约 13.7 m/s。修复后会合系中固定的月球点转出的 J2000 速度与 SPICE 月球速度一致，往返在任意历元回到机器精度。位置换算不变，`design_orbit` 的初值补丁点速度与后续修正结果、`EphemerisTable.synodic_position` 会随历元移动；纯 CR3BP 路径不经过该转换器。（#950）

### CLEANUP
- **二维不变环面频闪传播改为线程池并行**：与三维模块同口径按点并行，Rust 积分路径释放 GIL，计算结果与串行一致。（#947）
- **贡献流程与正文格式对齐技能约定，撤销统一语言要求**：MR 模板由七节改为四节，`关联 issue`、`Summary`、`Evidence`、`Merge Danger`，后三者字面取 `open-pr` 技能，改动脉络与关键文件指路并入 `Summary`，回退代价与影响范围并入 `Merge Danger`。Issue 模板中 bug 与 feature 两类改按 `file-issue` 技能的事实结构，分别为背景、复现、证据、影响、建议方向与背景、期望、边界。idea、research、task 三类技能没有口径，保留原有小标题，并继续在正文承载任务要求，因为实现类技能直接从 issue 正文取用。标题类型标签收缩为 `[FEAT]`、`[FIX]`、`[DOCS]`、`[TEST]`、`[REFACTOR]`、`[CHORE]`、`[STYLE]`，`[CLEANUP]` 不再使用，清理类标题按 commit 语义写 `[REFACTOR]`、`[CHORE]` 或 `[STYLE]`，`[DOC]` 改为 `[DOCS]`，`kind/dependency` 与 CHANGELOG 的 `DEP` 分节废止，依赖与构建更新的标题写 `[CHORE]`，commit 前缀用 `build` 或 `ci`，条目并入 `CLEANUP`。MR 的关联写法统一为 `Closes #NN` 与 `Related to #NN`，`Fixes` 不再使用。`AGENTS.md` 的写作要求与 `CONTRIBUTING.md` 的正文写作约定撤销统一中文的要求，改为同一篇文档内语言一致、作者按篇自选，口语化用词门禁按中文词表匹配，英文正文不受这一项约束。格式没有新增机器门禁，仍由评审把关，存量 issue、MR 与已发布条目不回改。维护者需在 GitLab 删除 `kind/dependency` 标签。（ADR 0046）

### DOC
- **新增高保真拟 DRO 扰动预算、帧链与环面保持性研究报告**：以 2:1 DRO 的 33 点 0.0255 法向成员为对象，量化地球与月球非球形引力、太阳、光压、金星、木星、固体潮与相对论修正的加速度与一周期、十周期状态差，给出光压面质比与反射系数扫描、差分光压相对漂移、月球 PA、ME、IAU 帧链与 de440s 配 DE421 姿态的混用误差。结论是 CR3BP 二维法向环面不是星历高保真频闪映射的不变曲线，种子一周期闭合残差 0.66 至 1.07 LU，环面映射残差 0.16 至 1.05 LU，阻尼牛顿迭代不下降。ADR 0080 记录适用包络，ADR 0075 追加修订注。新增 `scripts/diagnose_quasi_dro_perturbations.py`、`scripts/diagnose_quasi_dro_frames.py` 与 `scripts/diagnose_quasi_dro_high_fidelity.py`，只走进程内算法接口，不进入 Facade、MCP、CLI、catalog。调用方数值按 ADR 0055 只记录并人工对照。（ADR 0080, #948）

## [5.11.0] - 2026-11-27

### BREAKING
- **仓库迁移到自建 GitLab，安装地址与令牌变量改名**：wheel 的 PyPI 索引改为 `https://gitlab.cislunarspace.cn/api/v4/projects/7/packages/pypi/simple`，安装与发布用的令牌变量由 `JIHULAB_TOKEN` 改为 `GITLAB_TOKEN`。既有安装脚本、`make publish` 调用与 CI 配置里的旧地址与变量需要同步更新，极狐令牌对新实例无效。（ADR 0078）
- **运行期数学符号文案改用 ASCII 名称**：CLI `--help` 与 MCP schema 的文本随之变化，分区与共振结果的天体标签由符号改为 `earth`、`moon`、`sun`，例如 `5:1_moon`。依赖旧标签字符串的调用方需要同步。（#929）
- **`solve_ivp_events` 的右端回调失败改为抛出，RK89 的越界求值写入文档，`RelativeDynamics` 改用 PD78**：`solve_ivp_events_impl` 与 `solve_ivp_impl` 此前在右端回调返回错误时直接退出循环，把已到达的 `t_eval` 前缀当完整解返回，`terminal_event` 为 `None`，失败原因丢失。RK89 表的主解权重用到时间节点 4/3 的那一级，每个 RK89 步都在 `t + 4h/3` 处求一次右端，落在积分区间终点的末步会在终点之外最多再求 h/3，右端只在区间内有效时末步失败，末个输出点随之丢失。现在两个函数返回 `Result`，错误带级求值的失败时刻与原始错误，Python 侧 `solve_ivp_events` 与 `solve_ivp_py` 抛出回调的原始异常，3.11 起附一条记录失败时刻的说明。依赖截断前缀判断失败的调用方需要改为捕获异常。RK89 的节点 4/3 与适用边界写进文档，`RelativeDynamics.propagate` 与 `propagate_nonlinear` 改用节点都不超过 1 的 PD78，目标轨道覆盖 `[0, T]` 时区间 `(0, T)` 不再丢末点，这两条传播路径的数值结果在容差内变化。步数耗尽与步长塌缩仍返回文档化的前缀解。（#937）

### FEAT
- **带时间星历的历表进入内核资产，GCRS 到 EBCRS 的验收用例不再跳过**：公开资产项目的内核包升到 `kernels/v2`，在 v1 文件集上加入 INPOP21a 的 spice 格式历表对 `inpop21a_TDB_m100_p100_spice.bsp` 与 `inpop21a_TDB_m100_p100_spice_time.bsp`（22318080 与 5694464 字节），`scripts/download_kernels.py` 的 `VERSION` 与 `FILES` 同步，`make kernels` 与 `make dev` 一并取到，同时经 git-lfs 入库，旧的 `kernels/v1` 冻结保留给既有调用方。`GCRSEBCRSSystem` 的双向往返闭合与地心时间尺度对比共 9 条用例在标准开发环境里真实运行，此前因缺带时间星历的内核整组跳过。安装文档的手动下载清单与坐标页的内核要求同步。(#943)

### FIX
- **同一内核重复加载后卸载一次不再让 Rust 侧与 GM 簿记提前失去该内核**：`SPICEManager.load_kernel` 每次都双 furnsh，Python 的 CSPICE 池按实例计数并保留加载次序，卸载一次只去掉最近的一条，Rust 侧清单却按路径去重，`spice_unload` 首次调用就把内核从 native 星历、帧、时间三池与清单整体移除，cspice 池只少一条。用 `load_design_kernels` 先加载 DE421 再加载 DE440 设计链路，随后逐个卸载第二组时，共享的帧与 PCK 内核在 Rust 侧消失，`spice_pxform("MOON_PA", "J2000", 0)` 报 `NATIVE_FRAME_UNKNOWN_FRAME`，同一条查询在 Python 侧仍正常。现在 Rust 侧清单改为与 CSPICE 池同构的实例清单，卸载抹掉最近一条，尚有实例时按剩余实例的末次出现次序重排 native 三池，末次卸载才清池，与其他星历内核交错重载后的优先级也与 Python 侧一致。`unload_kernel` 同步改为在卸载成功后按池的实际状态重建 GM 簿记，重复加载的星历内核卸载一次后 `ephemeris_datum` 仍跟随池内生效者，末次卸载才回落。`load_kernel` 注释、Rust 绑定文档与双实例一致性测试的模块文档把 Rust 侧从“独立 CSPICE 实例”改述为纯 Rust 后端加自有 cspice 池。（ADR 0048, #938）
- **闰秒内核选择改为覆盖最新闰秒的一份**：`_find_leapseconds_kernel` 此前按目录遍历顺序返回第一个 `.tls`，`kernels/` 下 `naif0011.tls` 与 `naif0012.tls` 并存时命中前者，2017-01-01 及之后的历元在 UTC 与 ET 之间稳定少 1 秒，`deltet` 给出 68.184 而非 69.184，`et2utc` 用同一张表往返自洽，既有测试看不到。现在同一搜索目录内按 `DELTET/DELTA_AT` 的最晚生效日期选文件，与枚举顺序无关；搜索路径优先级不变，日期相同或都解析不出时按路径字典序取最后一份。`kernels/` 下两份并存时 `_ensure_leapseconds` 加载 `naif0012.tls`，Python 与 Rust 两个内核池同表。（#945）
- **EPPR 动力学补上第三体直接引力**：`EPPRDynamics` 的运动方程此前只有地球与月球对航天器的直接引力。质心平动项 `a_bc` 是地月质心原点的运动学换算量，不是第三体对航天器的引力。现在方程按 `rho^-3` 同尺度加入各第三体的直接引力，默认纳入太阳，`EPPRSystem` 的 `third_bodies` 可增删天体，空序列退回两主星模型并在模块文档写明适用边界。第三体的位置与 GM 由 `EPPRFrameModel` 随帧量一次给出，地心 J2000 与 EPPR 的纯转换路径不查询第三体星历。修复后 EPPR 传播与同一物理模型的地月日点质量惯性参照在一个会合周期内相差低于 1 km，缺项时该对比为 1e7 km 量级，合成星历的圆形退化与椭圆惯性等价测试不变。（#930）
- **EPPR 两主星的 GM 跟随已加载星历内核**：`EPPRDynamics` 的运动方程此前把地球与月球的无量纲 GM 写死为 `1 - mu` 与 `mu`，隐含的 GM 总量是 DE421 的地月之和，而星历位置与第三体 GM 取已加载内核的口径，默认内核 de440s 下两代 GM 并存，相对差 1.6e-8。现在两主星的 GM 与第三体走同一条路径，由 `EPPRFrameModel` 经 `SPICEManager.get_gm` 随帧量给出，运动方程按 `t_c^2/lstar^3` 换算，`EPPRSystem.gravitational_parameter` 返回同一个值。`mu` 仍只决定两主星的无量纲位置与质心偏移，不带 SPICE 的合成帧量模型退回 `1 - mu` 与 `mu`，加载 de421 时数值不变。加载 de440s 时传播结果随 GM 口径移动，与取同一口径 GM 的地月日点质量惯性参照在一个会合周期内相差 0.004 km，在传播自收敛的底噪以内。`scripts/verify_eppr_synodic_period.py` 的阈值从 1 km 收到 0.05 km，并打印两主星取 CR3BP 约定的参照差值。（#934）
- **`solve_ivp_events` 的步长控制改用按容差归一化的误差判据**：此前 `rtol` 与 `atol` 只参与初始步长选择，之后每一步拿主解与嵌入解之差的未归一化 L2 范数与写死的 1.0 比较，收紧容差不改变步数与结果。单位振幅的谐振子上 `rtol` 从 1e-2 收紧到 1e-10，RK89 表始终是 8 步与 4.5e-01 的末态误差，解的量级更小时精度完全由 `max_step` 与输出点决定。现在每一步对参与步长控制的分量按 `atol + rtol * max(|y|, |y_new|)` 归一化后取均方根，不超过 1 时接受该步，与 SciPy `solve_ivp` 的默认口径一致。同一算例 RK89 表的步数变为 9、17 与 41，末态误差变为 1.1e-02、9.8e-07 与 7.3e-11。纯 N 体状态与 STM 传播、间接法状态与协态传播、Lie 流积分复用同一个积分循环，随之生效。调用方在相同容差下的步数与此前不同：按容差应有的步长不小于 `max_step` 时步数与结果不变，否则步数增加，结果更贴近所给容差。例如近地轨道传播一天、`rtol` 与 `atol` 取 1e-12 时，不设 `max_step` 的末态位置分量在修正前后最大相差 703 km，`max_step` 取 60 秒时相差 1.3e-6 km 以内。依赖旧步数或旧数值的断言需要按新判据复核。（#936）

### CLEANUP
- **代码与文档的数学符号统一改写为 ASCII 名称**：注释、docstring、文档注释与 Markdown 正文里的希腊字母、数学运算符、上下标、组合附标与天体符号按 `GLOSSARY.md` 的符号写法一节改写，例如 `mu`、`Delta v`、`partial`、`rho_dot`、`a_moon`、`m^2`。新增门禁 `scripts/check_math_symbols.py`，扫描范围与引号门禁一致，`CHANGELOG.md` 只检查未发布段，接入 `make check` 与 CI 的 lint 作业，并以 `tests/_meta` 守护。（#929）
- **仓库迁移到自建 GitLab（ADR 0078）**：代码、issue、MR、标签、Release 与 CI 从 jihulab 迁到 `https://gitlab.cislunarspace.cn/cislunarspace/e2m2e`（项目 id 7），源项目归档只读。项目级 PyPI 包仓库随项目重建并重新上传 3 个版本。公开依赖项目 `cislunarspace/e2m2e-assets` 与 `cislunarspace/cspice-rs` 不迁移，继续在极狐只读，calcephpy 直链与 cspice-rs git 依赖不变。实例未启用 GitLab Pages，`pages` 作业改为 `build-docs`，`deploy-docs` 的产物来源随之改名。开发机需要把 `~/.netrc` 的 machine 条目、`glab` 登录主机与令牌换成新实例。
- **新增技术文本口语化用词门禁并补充写作约定**：注释、docstring、文档与运行期文案不得使用“记账”“顶掉”这类生活化比喻，概念按 `GLOSSARY.md` 的术语用词，必要时直接叙述技术关系，`AGENTS.md` 与 `CONTRIBUTING.md` 各补一条条款。新增门禁 `scripts/check_doc_style.py`，词表是独立数据文件 `scripts/doc_style_terms.json`，每条给出技术替代与说明，扫描范围与引号门禁一致，行内代码、中文弯引号内的引述、英文原文与 `CHANGELOG.md` 已发布段不检查，命中即失败。接入 `make check` 与 CI 的 lint 作业，并以 `tests/_meta` 守护。首轮词表在全仓的命中已全部改写。（#933）

### DOC
- **源码与测试里六份已删除计划文档的引用改为现存来源**：`docs/plans/` 下六份计划文档在 2026-08-12 的归档清理中删除，任务轨道设计入口、轨道保持入口、低推力力模型、低推力打靶与配点求解器、三个低推力测试与转移网格搜索基准脚本的文档仍按原路径引用，读者找不到 FR1、FR2 等验收口径。现在 FR1 指向 #254 与 #255，FR2 指向 #257 与 #261，其余没有现存承接文档的引用删除并保留既有行为说明，转移网格搜索基准补上 2026-08-07 的结果记录。`design_orbit` 的已知系统差一节不再把 ICRF 与 J2000 平赤道之间约 23 毫角秒的指向差折算成约 0.04 km 计入对比容差，改为说明 e2m2e 在 ICRF 下传播、与参考输出比较前先统一到同一参考系。（#941）
- **简化岁差章动模块写明多项式出处、章动精度与输出参考系**：`iau_2006` 的模块文档把实现称作 IAU 2006 简化理论并引用 Capitaine 等 2003，实际不符。`precession_angles` 的 zeta_A 与 z_A 不含 IAU 2006 Fukushima-Williams 参数里正负 2.650545 角秒的常数项，zeta_A 的二次与三次项、theta_A 的三次项系数也不同，出处未能确认，T 取 1 时三个角相对该参数分别差 2.65、2.2e-5 与 2.65 角秒，合成矩阵后保留常数项时元素差 1.25e-7，去掉后是 1.07e-10。`nutation_angles` 只取月球升交点项，文档却写精度约 0.1 角秒，对 ERFA `nut06a` 在 1975 到 2025 年上实测黄经章动最大差 1.85 角秒、交角章动 0.76 角秒。`nutation_matrix` 的合成把 eps0 + deps 放在外侧旋转，与同一组角度的真赤道到平赤道旋转差 13.7 角秒，`iau2000eq_true_matrix` 与 ERFA `pnm06a` 的转置因此差约 14 角秒。`iau2000eq_matrix` 与 `iau2000eq_true_matrix` 的文档原写映射到 ICRF，实际不含帧偏差，在 J2000 为单位阵，指向 J2000 平赤道，与 ICRF 的元素差最大 0.017 角秒。模块、各函数与 `IAU2000EqAxes` 的文档按此改写，并新增用例固定 J2000 处为单位阵，数值与签名不变。改多项式、补章动级数、改合成与加帧偏差留给维护者。（#942）
- **文档站改用 VuePress 重制，按使用任务重写页面，参考层由脚本从 docstring 生成**：Sphinx、myst-parser、sphinx-autoapi 与 shibuya 主题退役，`pyproject.toml` 的 `docs` 依赖组删除，站点改用 VuePress 2 与 `vuepress-theme-hope`，依赖由 `docs/package-lock.json` 固定。手写页面从六页扩为安装、快速开始、概念、轨道设计、传播、保持、转移、轨道库、分区、坐标、调用方式、研究级能力与排错，每页先给任务与前置，再给代码、参数来源、结果判读与失败处理。参考层改由 `scripts/gen_docs.py` 用 AST 静态生成 Markdown，渲染真实签名、docstring 与 Pydantic 字段描述，产物不入库。`make docs` 与 CI 的 `.docs-build` 改为先运行生成脚本再 `npm ci` 与 `npm run build`，产物在 `public/`，`build-docs` 与 `deploy-docs` 的部署链路不变。上一版站点的页面路径全部失效，不设重定向。（ADR 0077）
- **星历受限 N 体的原点加速度口径写入模块文档，并补同口径校核与回归测试**：`EphemerisDynamics` 的间接项取所列摄动天体对原点天体的点质量引力之和，运动方程与数值不变。issue #931 把它与在太阳系质心系按地月日积分再减去星历地球状态的参照之间的差值归因于原点加速度，核实后差值来自参照本身，星历地球的加速度含行星而参照里的航天器不受行星引力，差值等于未列入行星对航天器的直接引力。把原点加速度改取星历二阶导不会减小受限口径自身的误差：地月日列表漏掉的只有行星潮汐项，一个会合周期的位置影响为 0.15 km 到 2.9 km（地月日列表与加行星列表两次传播之差），而星历锚定的参照会把未列入行星对航天器的直接引力也带进差值。模块文档新增口径一节，写明未列入的天体只以潮汐项进入误差，两侧天体列表一致时的残余差值来自相对论修正，以及跨口径差值的来源，不作误差或验收指标。新增 `scripts/verify_ephemeris_origin_term.py` 复算这些数值并在同口径差值达到 1 km 时非零退出，`tests/algorithm/dynamics/test_ephemeris_origin_term.py` 把间接项固定在点质量口径上。（#931）
- **EPPR 质心平动加速度的口径写入模块文档，并补同列表校核与回归测试**：`EPPRDynamics` 的质心平动项 `a_bc` 取星历地月质心的绝对加速度，运动方程与数值不变。issue #935 把 EPPR 与地月日受限 N 体传播之间的差值归因于 `a_bc` 含未配置行星的引力。核实后帧量层面的主张成立，`a_bc` 减太阳对地月质心的引力等于七颗行星对地月质心的引力之和，差值本身则是两种口径之差：`a_bc` 是帧量的运动学换算量，同列表的太阳系质心系直接积分才是本模型的同模型参照，默认配置与它相差 0.004 km，把 `a_bc` 换成所配置第三体的点质量引力之和会使 EPPR 离开这一参照。模块文档写明未列入的天体以均匀加速度进入，默认只配太阳时约 2e-10 km/s^2，地月距离量级的地心初值传播 5 天约 19 km、一个会合周期 1.5e2 km 到 6.3e2 km（默认配置与加七颗行星配置两次传播之差），需要更小误差时把天体加进 `third_bodies`。两侧天体列表一致时 EPPR 与 `EphemerisDynamics` 是同一个点质量模型，残余差值与相对论修正同量级，EPPR 只配太阳而 `EphemerisDynamics` 取地月日时两者不是同一模型，差值属两种口径之差，不作误差或验收指标。`scripts/verify_eppr_synodic_period.py` 增加同列表一致性校核，差值达到 1 km 时非零退出，默认列表的截断误差只打印。`tests/algorithm/dynamics/test_eppr_origin_term.py` 把 `a_bc` 固定在星历口径上。（#935）
- **近似 ITRF 自转角的说明改用实际口径，并固定与 UT1 口径的差**：`ITRFApproxAxes` 的用例 docstring 与 ADR 0003 的修订小节此前把这个角写成已发表的 GMST82 公式加黄经章动在赤道上的投影，类文档与计算该角的私有函数没有交代口径，都没有说明多项式与它的高阶项按 TDB 日数代入，读者据此会以为这组轴只差岁差章动的截断误差。实际与以 UT1 日代入的同一公式相差 0.26 到 0.29 度，来源是 TDB 与 UT1 相差 63 到 69 秒，比这组轴相对 `ITRF93` 的其余偏差都大。现四处写明自变量口径、偏差量级与来源，新增用例 `test_rotation_angle_takes_tdb_days` 删去章动投影后把实现角与 ERFA `gmst82` 在 UT1 日上的取值之差固定为 TDB 与 UT1 时间差折算的转角，实测 2000-01-01 为 0.2667 度，2017-01-01 为 0.2866 度。数值不变，是否改取 UT1 日留待维护者决定。（#944）
- **评审 bot 的结论判定约定与合并约定写入 issue tracker 约定**：`docs/agents/issue-tracker.md` 新增两节。评审 bot 一节记录 bot 用户名 `cislunarspace-bot`、结论评论的标题行 `## 结论`、可合并判定词 `可以合并` 与阻塞判定词 `改掉`，并写明匹配口径：标题行按整行相等比较，判定词只对标题行之后的第一行非空内容做子串匹配，阻塞词先于可合并词判断，逐条讨论不参与结论判定。合并约定一节取 squash，squash 提交标题用中文 conventional commits 的单行格式，末尾用全角括号附关联 issue 编号，合并时显式改写而不沿用 MR 标题。`AGENTS.md` 与 `CONTRIBUTING.md` 里的评审流程改为按实际描述，MR 提交后由 bot 评审并给出结论评论与审批记录，CI 通过、结论为可以合并且讨论全部解决后由维护者合并。运行期行为不变。（#940）

### TEST
- **Sims-Flanagan 分段细化比较去掉 0.3 km/s 余量**：日心 1 AU 到 1.5 AU 算例的用例 `test_delta_v_does_not_worsen_with_refinement` 在 docstring 里声称细化后的解不应比粗离散更费，断言却给 16 段解的总 Delta V 留了 0.3 km/s 余量，相当于该解的 5.4%，细化后变差也在通过范围内。现在断言改为 32 段解的总 Delta V 不大于 16 段解，docstring 写明两个解的实测值 5.538573 与 5.442363 km/s、差值 -0.096210 km/s，以及 maxiter 200 到 2000、ftol 1e-7 到 1e-12、颠倒两次求解次序时差值稳定在 -0.096076 到 -0.096210 km/s 的复算依据。（#939）
- **跨参考系与跨建模口径的差值不再作测试阈值或验收口径**：测试、对拍脚本与文档里原先把两侧不是同一物理模型的差值设为阈值、比较大小或写成误差的十处，按能否换成同模型参照分别处理。双圆模型的传播改为与同一模型在惯性系积分再旋转回会合系的参照等价，de421 的位置改为与 Rust 侧纯 Rust SPK 后端直接查询同一内核的结果一致并以差不为零判别内核切换，GMAT 原生 ITRF 的旋转改为与同一组 TT、UT1 与极移输入经 ERFA `c2t06a` 的合成一致，`ITRFApproxAxes` 的旋转改为岁差矩阵与 GMST82 角的合成，简化岁差章动的角度改为固定为模块多项式在 T = 1 处的字面值，矩阵与文档给出的合成一致。星历平面值函数对 CR3BP 值函数的回归、GCRS 到 EBCRS 对牛顿式参照与 SPICE 链路的差分、GMAT 原生 ITRF 与 `ITRFApproxAxes` 对 ITRF93 的核对、简化岁差章动对 SOFA 的对比、Sims-Flanagan 离散解的 Delta V 带被删除，这些阈值只能发现整体出错，不能说明实现是否正确。ADR 0034、ADR 0048、ADR 0010、ADR 0003 与 ADR 0055 各追加修订小节，写明被删粗检原有作用与删除后的覆盖。两个 GMAT 对拍脚本不再把星历基准差或大气模型版本差写成误差或通过与否的判据。运行期行为不变。（#932）
- **DA 零推力基线的断言改为相对容差**：`tests/numerical/integrators/bindings/test_propagate_cr3bp_da.py` 的 `test_zero_thrust_matches_prechange_baseline` 此前把零推力 DA 传播的名义状态与线性系数同冻结位模式逐位比较，在开发机上一直失败，线性系数第 4 组第 2 项差 2 ULP，时间点、名义状态、步数逐位一致。同一失败在写下参照值的提交 23ee8b8f 上用同一环境复现，来源是同一份实现下浮点结果随构建环境差数个 ULP，不是实现回归，发版流程要求的 `make test` 因此无法全部通过。现在名义状态与线性系数改为逐项断言相对偏差不超过 1e-13，时间点与步数仍逐位比较，冻结常数保留原值。实测漂移约 4e-16，一阶线性映射的真实改动在 1e-8 以上，1e-13 高于前者、低于后者。相对量级小于 1e-13 的实现漂移不再触发失败，产品行为与公开接口不变。（#927）

## [5.10.0] - 2026-11-15

### BREAKING
- **cspice FFI 调用计数删除，Rust 侧内核卸载改为先卸 cspice**：`e2m2e.integrators` 的 `ephem_ffi_call_count` 与 `reset_ephem_ffi_call_count` 连同 Rust 侧导出一起删除。纯 Rust 后端接管全部查询后计数没有递增点，依赖它的零 cspice 断言在任何实现下都成立。零 cspice 改由结构保证，查询路径不存在 FFI 调用，阻力与星历 Hamiltonian 的测试改断言可观察行为：缓存覆盖传播窗时阻力传播成功而缓存窗口不含传播窗时报越界，星历 Hamiltonian 在预采样后从 Rust 池卸掉星历内核仍能求解。Rust 侧内核卸载改为 cspice 池成功卸载后再清 native 三池与已加载清单，cspice 一侧失败时三处状态保持卸载前并可重试，已加载清单的锁改用忽略中毒的写法且不跨 cspice 调用持锁。ABI 版本 37 升到 38。迁移：删除对这两个名字的调用，需要守护零 cspice 时改用缓存行为断言。（#897）
- **CLI 可选标量选项接收裸值，不再按 JSON 解析**：构建工具子命令选项时，可选注解的拆包只识别 `typing.Union` 写法，而请求模型的 `X | None` 写法在 Python 3.10 至 3.13 上的 origin 是 `types.UnionType`，导致 78 个可选标量字段（含可选枚举）被误归入 JSON 值分支：可选 `str` 必须写成带 JSON 引号的取值，可选 `bool` 失去 `--x` 与 `--no-x` 两种形式，可选枚举失去 `choices`，`--help` 的占位一律显示 `JSON`，同一命令在 Python 3.14 上又能正常解析。现两种联合写法都正确拆包，可选 `str`、`int`、`float` 接收裸值，可选 `bool` 恢复 `--x` 与 `--no-x`，可选枚举与 `Literal` 字段按成员值提供 `choices`，`--help` 对这些选项显示真实类型名。迁移：此前为绕开该问题写的带引号取值改为裸值，如 `--orbit-family '"dro"'` 改为 `--orbit-family dro`，`--backend '"conic"'` 改为 `--backend conic`；带引号旧写法对 `str` 字段会被当成含引号的字符串，对闭值字段会被 `choices` 拒绝。容器、epoch 等复杂类型字段仍按 JSON 值传递，不受影响。(#889)
- **Config 收缩为运行环境三字段，from_payload 校验字段齐全与类型**：`Config` 删除从未接线的 `rtol`、`atol`、`log_level` 三个字段，它们对任何计算无影响；工具面积分容差按请求模型字段传递，日志级别经 `configure_logging` 设置。`to_payload` 与 `from_payload` 的跨进程字段集随之收缩，属 #601 定义的协议变更。`from_payload` 新增两项拒绝：载荷缺字段不再经 `default_factory` 由 worker 环境变量补值，字段类型不符直接抛 `ValueError`，此前 `catalog_enabled` 传字符串 “false” 会按真值判断为真并静默打开自动入库。迁移：删除 `Config(...)` 构造处的这三个关键字参数，跨进程载荷改为只含 `kernel_dir`、`catalog_dir`、`catalog_enabled` 且类型正确。(#898)
- **工具面错误信封补异常类型名，算法阶段的裸 ValueError 与 TypeError 不再报 INVALID_PARAMS**：暴露类工具方法（Facade、Catalog、Spatiography）的兜底异常改写此前把 `E2M2EError` 子类与算法层内部缺陷一并折成工具级失败码，`error.details` 为空字典，调用方只能解析随 Rust 侧措辞变化的 message 文本来区分扩展缺失、内核覆盖不足这类可自行处置的错误。现兜底改写保留原工具级错误码与状态三元组，`error.details` 必带 `"exception": <异常类型名>`，异常自带的 details 原样保留，`orbit_propagation` 的 status、cause、diagnostic 字段与 exception 键共存。同时参数错误中间分支从捕获裸 `ValueError` 与 `TypeError` 收窄为只捕获 Pydantic `ValidationError`，api 层手写的请求一致性检查（PCN 目标参数恰一、MGA 发射窗口有序、spacetime states/times 等长、spatiography 尺度名与产品名、catalog_sweep 网格维度）仍报 `INVALID_PARAMS`，算法调用阶段抛出的裸 `ValueError` 与 `TypeError` 按工具级失败码报出并带异常类型名。受此换码的既有入口：未知 `transfer_type` 与 low_thrust 缺 `engine_config`、`initial_mass` 报 `TRANSFER_FAILED`，DPO 圈数预算超限报 `DESIGN_FAILED`，力配置与原点不一致报 `PROPAGATION_FAILED`，`spacetime_transform` 未知变换报 `TRANSFORM_FAILED`，spatiography 状态形状与边界集名报 `SPATIOGRAPHY_FAILED`。迁移：按 `INVALID_PARAMS` 判断算法阶段错误的调用方改为按工具级失败码加 `error.details.exception` 机读。(#892)
- **转移网格搜索、弱稳定边界与低能配对的 Rust 后端口入迁到算法层**：`e2m2e.integrators` 的 `grid_search_rust`、`grid_search_rust_serial`、`low_energy_patch_rust`、`wsb_search_rust` 四个名字连同参数整理与结果转换一起迁入 `e2m2e.algorithm.transfer`，分别落在 `search_parallel`、`low_energy`、`wsb` 三个模块，函数签名、参数含义与返回结构不变。门面保留扩展原符号与 ABI 校验，不再导出这四个名字。迁移：`from e2m2e.integrators import grid_search_rust` 改为 `from e2m2e.algorithm.transfer.search_parallel import grid_search_rust`，`grid_search_rust_serial` 同样来自该模块，`low_energy_patch_rust` 来自 `e2m2e.algorithm.transfer.low_energy`，`wsb_search_rust` 来自 `e2m2e.algorithm.transfer.wsb`。(#911)
- **l5 的 amplitude_in 输入域收窄到 95000 km**：`valid_ranges` 对 `l5` 声明 `amplitude_in` 的 (0, 95000] km 包络，该区间经请求校验成为硬性拒绝边界，`l5` 请求的 `amplitude_in` 落在 (95000, 100000] km 时从接受变为 `INVALID_PARAMS`。收窄依据是请求缺省一年时长下 `l5` 在 100000 km 修正收敛后长期传播步长塌缩（ADR 0071），避免调用方拿到长期发散的产物。`l4` 的包络是 (0, 100000] km，与字段级上限一致，行为不变。迁移：把 `l5` 请求的 `amplitude_in` 降到 95000 km 以内。确需更大振幅的 `l5` 只能在算法层绕过请求校验调用并自行确认长期有界性，或按 ADR 0071 的修订流程扩展包络（补扫显示 98000 km 仍收敛）。(ADR 0071, #913)
- **文档工具链改由 dependency group 声明，`[docs]` 可选依赖删除**：`[project.optional-dependencies].docs` 删除，文档工具链迁到 `[dependency-groups].docs`，CI 的 `.docs-build` 模板、`make docs`、README 与 AGENTS.md 不再各自列出包名串。CI 先安装 uv 再执行 `uv sync --only-group docs --no-install-project --locked`，本地 `make docs` 用同一命令加 `--inexact` 保留 `make dev` 装好的依赖，两者都按 `uv.lock` 安装 Sphinx 8.1.3，文档门禁不再随上游发布漂移到 Sphinx 9.x。迁移：`pip install e2m2e[docs]` 改为在仓库内运行 `make docs`，或自行安装 `sphinx>=8,<9`、`myst-parser>=4`、`sphinx-autoapi>=3.6`、`shibuya`。文档构建仍不安装项目本体、Rust 或 SPICE。（#901）
- **低能转移入口拒绝非空的 `epoch` 参数**：`design_low_energy_transfer` 的公开签名接受 `epoch`，但星历转换尚未接入，传入时只记一条 info 日志，返回值与历元无关，调用方会拿到看似与该历元相关的结果。现 `epoch` 非 `None` 即抛 `ValueError`，`None` 的行为不变，模块内过期的 TODO 删除，入口校验新增一条回归用例。仓库内没有调用方传入该参数。迁移：删除调用处的 `epoch` 实参，需要历元相关结果的调用方暂不能使用该入口。（#906）
- **传播绑定补齐空输入校验，五个长积分入口释放 GIL，主循环与停止语义合一**：`propagate_compiled_lowthrust`、`propagate_compiled_lowthrust_sensitivity` 与 `propagate_segments_py` 此前不校验 `t_eval` 非空，空数组直达主循环的末元素下标，Python 侧收到 `PanicException`，分段入口也不检查每段的 `t_eval`。几何入口的 `require_states6` 只查展平长度是 6 的倍数，空轨迹通过后在最近点索引处 panic。现在空 `t_eval` 与空轨迹返回 `ValueError`，分段错误指出段索引，6D 与分段入口还拒绝非单调或越出积分区间的 `t_eval`，低推力入口对递减 `t_eval` 明确报不支持反向，不再返回空轨迹冒充成功。`propagate_with_stm_py`、`propagate_with_state_py`、`propagate_compiled_stm_py` 与两个低推力入口此前全程持 GIL 跑积分，现与 `propagate_compiled` 一致，只在 GIL 内解析参数与构造返回值，积分核心放进 `allow_threads`。6D、7D、64D 三种右端项收成一份以闭包为参数的纯 Rust 主循环，方向、间断点切分与步长控制各只有一份，步数耗尽在所有入口统一报错，默认 6D 路径不再静默返回缺少末点的短结果，工具面沿用 `PROPAGATION_FAILED` 错误信封。退化状态（零位置或零速度）的初始步长改为整个积分区间，避免零加速度传播被拆成上百万步后命中步数上限。低推力打靶与 CR3BP 间接法入口同步释放 GIL，`propagate_indirect_py` 因每步回调 Python 保持持 GIL。迁移：直接调用绑定并依赖静默截断结果或空输入中性返回的代码，需要处理新的 `ValueError` 与 `RuntimeError`。（#896）

### FIX
- **包根 dir() 在首次访问前即列出 mbse**：`e2m2e` 的 `mbse` 由模块级 `__getattr__` 惰性导出，`__all__` 含该名字而模块没有 `__dir__`，`import e2m2e` 之后、首次访问之前的 `dir(e2m2e)` 漏掉 `mbse`，依赖反射、自动补全与文档生成的调用方看不到这个已声明的公开名字，且同一会话里访问前后的结果不同。现补模块级 `__dir__`，返回模块属性与 `__all__` 的并集，`mbse` 在首次访问前即出现在 `dir(e2m2e)` 中，求 `dir()` 本身不触发该子树导入。`import e2m2e` 不加载 `e2m2e.mbse` 的性质不变。（#919）
- **转移编排与坐标转换入口改用 DE421 地月质量比**：转移编排器的模块常量与弱稳定边界到达段精化、会合系与 J2000/EPPR 互转入口、HMN 显示转换默认参数共四处残留的 1965 年旧值 0.0121506683 字面量统一改为 `EARTH_MOON_MU`（DE421 基准，ADR 0022）。弱稳定边界链路的搜索段与精化段自此使用同一套质量比，不再混用两套动力学参数。受影响链路的数值结果随质量比变化整体微移（两值相差约 8.3e-8，会合系地球质心位置约 32 m），相关测试期望值同步改为与 DE421 同源。常量来源元测试新增两项守护：算法默认值断言扩展到转移编排与显示转换入口，并按 AST 全包扫描退役旧值的数值字面量，docstring 中的废弃历史说明不受影响。转移搜索基准脚本的系统常数一并同源化。（#893）
- **sidecar 长任务跳过 worker 的非 JSON 输出行，标准输入结束后回收在飞进程**：sidecar 读环此前把无法解析为 JSON 的输出行当作流结束，随后杀掉仍在运行的 worker 并回 `WORKER_CRASHED`。worker 的标准输出与算法层、数据层的 `print` 共用一条管道，任一调试输出落到标准输出就会中止分钟级计算，而同一请求在 MCP 与 CLI 下正常完成。现在非 JSON 行按协议跳过继续读，行解析与 `WORKER_CRASHED` 信封构造收进执行核心，三个传输适配器共用一份。`run_loop` 在标准输入结束后终止并等待在飞 worker 再返回，未带 `job_id` 与同名覆盖的任务同样覆盖，输出通道断开时也走同一收尾，长任务在正常结束、崩溃、取消三种路径下都从登记表注销自身，常驻 sidecar 不再随任务数泄漏子进程对象。MCP 侧的 kill 与收尸窗口提前到子进程创建之后，下发请求与关闭标准输入阶段的取消不再遗留进程。sidecar 新增坏行、标准输入结束与登记表释放三组用例，worker 崩溃信封另有回归用例。（#890）
- **轨道库标注写入改为原子写，损坏记录按文件报错，索引重建单个事务并在打开时对账**：`catalog_tag` 此前直接覆写记录 JSON，长任务取消时终止 worker 会留下截断文件，而同类的记录写入已经使用临时文件加改名。现在标注与记录写入共用一个原子写助手，终止最多丢掉当前这次标注。打开轨道库读取截断或损坏的记录文件时，`json.JSONDecodeError` 与截断在多字节字符中间的 `UnicodeDecodeError` 不再漏到信封层变成 `INTERNAL_ERROR`，数据层把它们与 `OSError`、数组文件的 `zipfile.BadZipFile` 一起翻译成带文件名和删除重算指引的 `CatalogError`。索引重建从先删表再逐条提交改为单个事务，中途失败回滚并保留旧索引。打开轨道库时对账记录文件数与索引行数，写入与删除路径中途终止留下的不一致在下次打开时自动重建修复。（#891）
- **Rust ABI 门改用随包分发的所需版本并要求两端相等**：所需 ABI 版本原本只由构建期的 `build.rs` 写入被 git 忽略的 `e2m2e/_rust_abi.py`，该文件缺席时门槛回落为 1，已发布 wheel 正属此列；比较用小于，二进制比源码新时不报错；构建脚本读不到版本文件、内容非法或写不出目标时只打 `cargo:warning` 并继续。现在该常量模块由 `build.rs` 按 `abi-version.txt` 生成并入库，随 wheel 分发，缺文件即导入报错，不再回落；构建脚本的失败路径改为终止构建；比较改为相等，二进制过旧或过新都抛带 `make dev` 指引的错误。版本一致性元测试不再因常量模块缺席而跳过，并新增两个方向的门槛行为用例与一条只读源码树的常量一致性用例，该一致性检查同时接入 `make check` 与 CI 的 lint 作业，改动版本文件却忘了重新生成并提交常量时在合并前失败；算法层 Rust `solve_ivp` 入口改走 `require_rust_extension`，`solve_ivp_py` 登记进数值门面符号表。（#895）
- **`catalog_sweep` 改走 worker 子进程，接口层四处导出声明与文档对齐派生面**：`catalog_sweep` 对网格每个参数点逐个做族生成，耗时与单次族生成同量级，但此前没有长任务标记，MCP 把它放在不可取消的工作线程，sidecar 在读取循环里内联执行并阻塞后续请求。现在它与其它长任务一样交给 worker 子进程，取消可靠，已入库记录不受影响。同时补齐 `Facade`、帧编解码、worker 与日志四个模块 `__all__` 漏列的名字（`mcp_exposed`、`resolve_tool_method`、`ProgressCallback`、`read_raw_frame`、`restore_config`、`KeyValueFormatter`），修正执行核心 `Facade` 类型导入的层级错误，并把 AGENTS.md、worker 模块文档与 `Spatiography` 类文档里手写的长任务名单与工具数量改为指向 `tool_inventory()` 派生面。（#905）
- **算法层与数据层六处宽泛捕获按异常类型收窄，扩展缺失与编程错误不再被静默转换**：`normal_form.coord_trans.rho_em` 的星历查询失败不再退回纯 CR3BP 常值矩阵，纯 CR3BP 只走 `context.force_cr3bp=True`，原先依赖隐式降级的测试改为显式设置该标志。`normal_form._solve_ivp_rust.solve_ivp_rust` 把 `solve_ivp_py` 抛出的扩展缺失错误原样上抛并保留 `make dev` 指引，不再折成 `success=False`。`MultiImpulseTransfer` 的目标函数与默认初猜、`normal_form.dynamical_substitution._bdot2a`、`transfer.search_parallel.search_single_departure` 都先放行扩展缺失，再按各自的预期失败类型收窄。`spice_optional` 退路只接受星历类失败，降级时改用纯 CR3BP 上下文副本，后续坐标变换与本次降级保持一致且不改写调用方对象。并行网格搜索的两个 future 回收点不再受 `verbose` 门控，工作单元失败改为返回一条 `FAILED` 候选，消息含出发索引与异常类型。`SPICEManager.enable_ephem_cache` 按天体逐个转换 NAIF 编号，一个未注册的名字只影响自身，不再让整批退回大写名。ABI 版本不一致也改抛 `RustExtensionUnavailableError`（仍是 `RuntimeError` 子类），陈旧二进制的重建指引不再被上游按预期失败吞掉。（#894）

### FEAT
- **L4/L5 李萨如族生成接入 orbit_family_generation 与 catalog 基线**：`orbit_family_generation` 的 `lissajous` 平动点从 L1/L2/L3 扩到 L1 到 L5。L4/L5 走新增的三角点拟周期族内核：面外振幅固定、面内振幅按成员从 1/n 线性扫到上限，面内振幅各 50% 给短周期与长周期模态，`phase_in` 同时作用于两个面内模态。成员由三模态线性初猜直接作非线性 CR3BP 传播（默认 3 个面内短周期名义周期），相对 L4/L5 的最大位置偏离不超过 1.5 倍线性振幅和才收录，未通过时以 `infeasible` 加 `constraint_violation` 软失败并保留已收录成员。族元数据新增 `mode_frequencies_rad_per_tu`（短周期、长周期、垂直三个线性频率）与 `boundedness`，成员参数新增 `max_displacement_km` 与 `jacobi_drift`。`valid_ranges` 对 `lissajous` 的 L4/L5 报告 (0, 40000] km 的面内与面外振幅包络，边界来自相位网格有界性扫描（ADR 0074，`scripts/calibrate_triangular_family_envelope.py`）。基线数据集新增 `baseline-lissajous-l4` 与 `baseline-lissajous-l5`，可经 catalog 按族与平动点查询。共线点路径、请求默认值与 `linear-amplitudes` 采样规则不变。Rust 扩展 ABI 升至 v39。迁移：无需改动，L1/L2/L3 请求行为不变。（ADR 0031、ADR 0036 修订、ADR 0074，#914，母单 #912）
- **L4/L5 李萨如单轨设计补齐文档与面内振幅包络**：`design_orbit` 的 `orbit_type=l4/l5` 分支从隐藏路径提升为标准能力。请求字段 `amplitude_in`、`amplitude_out`、`phase_in`、`phase_out` 的描述补充 L4/L5 语义（面内振幅按约定均分给短周期与长周期两个模态、面内相位同时作用于两模态、面外振幅给垂直模态），CLI `--help` 与 MCP schema 随之可见。`valid_ranges` 对 `l4` 与 `l5` 分别新增 `amplitude_in` 包络声明，`l4` 为 (0, 100000] km、`l5` 为 (0, 95000] km，边界来自按请求缺省一年时长标定的星历修正收敛域粗网格扫描（ADR 0071，`l5` 的 100000 km 档长期传播步长塌缩，上界取保守圆整值），`l4` 区间与字段级上限一致，`l5` 上界收窄见 BREAKING 节。术语表新增三角平动点李萨如轨道条目，新 ADR 记录三模态一阶初猜、面内振幅均分约定、不做 CR3BP 微分修正的原因（三频不可约无闭合周期目标）、固定时刻打靶与振幅包络声明五项口径。默认 pytest 补 l4 与 l5 的 30 天弧端到端回归。（ADR 0071, #912, #913）
- **MBSE 文档模型接回流程，包根不再急切加载它**：`e2m2e.mbse` 此前由包根在 `import e2m2e` 时加载，随 wheel 分发却没有任何流程消费，组件登记也落后于实现。现由模块级 `__getattr__` 惰性导出，`import e2m2e` 不再导入该子树，`e2m2e.mbse` 与 `from e2m2e import mbse` 仍然可用。接口层组件登记补齐工具执行核心、轨道库、分区分析与三种传输适配器。新增 `make mbse` 生成受管产物到 `docs/reference/mbse/generated` 并写入漂移清单，`make check` 与 CI 的 lint 作业用 `scripts/check_mbse_drift.py` 比对模型源文件与产物，文档站按 `exclude_patterns` 排除该目录。AGENTS、GLOSSARY 与文档站的两处说明同步。（#909）


### DOC
- **文档站重组收尾：全站引用核对、收录审计页改指新结构、字段描述覆盖率复核与 ADR 0073 状态回写**：`docs/` 下手写页面的 `:doc:` 目标逐条核对，全部落在指南层六页、参考层入口与术语表。留在仓库但不进站点的收录审计页 `docs/api/coverage.rst`，工具面与算法层两张表原指向已退役的 `tutorials/*` 与 `examples/*`，现改指 `docs/guide/` 下的页面、`docs/reference/` 下的入口与 `examples/` 下的脚本，并同步 #923 之后的收录范围（algorithm 层入 autoapi，`imported-members` 关闭，字段描述由构建期注入）。`AGENTS.md` 关键目录表补 `docs/` 一行，说明指南层与参考层的分工。ADR 0073 状态由部分实现改为已实现并追加落地记录。工具面的 22 个工具对应 20 个请求模型、共 231 个字段，描述全部非空，例外清单为空，`tests/_meta/test_request_field_descriptions.py` 守护。首页导语复核后保持原样，两句已覆盖站点分层、第一次来从哪页看起与查签名和字段的去处。(ADR 0073, #924)
- **L4/L5 三频李萨如补齐可视化与频率谱诊断示例、指南小节与 README 说明**：新增 `examples/main_triangular_lissajous.py`，上半张图给 `design_orbit` 的 180 天星历修正结果（会合系三维轨迹与三个坐标投影），下半张图给同一三模态初猜在纯 CR3BP 下传播 730 天的会合系频率谱，面内看 x 分量、面外看 z 分量，并打印面内短周期、面内长周期与垂直三个模态频率的实测值与相对线性频率的偏差。诊断弧取 CR3BP 长弧是因为星历修正后的轨迹随弧长漂移，730 天弧上 20000 km 面内振幅的 L4 轨迹相对 L4 的最大偏离约 250000 km（固定特征长度换算的量级值），长弧漂移会淹没谱峰；弧长也决定窗泄漏对峰位的影响，面内长周期峰（ω_l≈0.2982）与零频只隔约两个频点，实测偏差 L4 为 180 天弧 +0.17%、365 天 +0.07%、730 天 +0.02%，L5 为 +0.06%、+0.09%、+0.02%。面内两模态在 x 分量、垂直模态在 z 分量分别量测，近 1:1 共振（ω_v 比 ω_s 高 4.77%）按 ADR 0075 只作动力学风险记录，不与谱分辨混为一谈。指南的任务轨道全流程页新增 L4/L5 三频李萨如小节，覆盖设计与族生成调用、基线数据导入与查询、振幅包络（`l4` 100000 km、`l5` 95000 km、族生成 40000 km）、修正迭代数、有限弧长星历修正的相对 L4 最大偏离随弧长增长的事实，以及近 1:1 共振作为动力学风险的口径。README 的 `design_orbit` 与 `orbit_family_generation` 条目补 L4/L5 说明与示例指针。(ADR 0071, ADR 0074, #912)
- **新增 ADR 0075 记录 L4/L5 三频李萨如与三维不变环面构造的统一结论**：结论是三频李萨如属三维不变环面，由既有三维频闪构造承载，种子取三角点短周期族。短周期种子下垂直旋转数超过 2π，第二周期必须按未取模旋转数与绕数报告，按取模值会把 6.28 TU 报成 138.09 TU。已标定的环面振幅域约 0.033 月球距离，比族生成包络 40000 km 与单轨设计包络 100000 km 小 3 到 8 倍，工具振幅是线性模态系数而环面用横向平均振幅，参数化还需一层傅里叶分解映射，故不排实施，不开放工具面，不触及拟周期星历契约。（ADR 0075, #915）
- **文档站指南层六页按任务重写**：概念与约定、快速开始、任务轨道全流程、转移设计、轨道库与分区、研究级能力六页统一按目标、前置、代码、输出判读、失败处理、延伸写。快速开始三步到第一条 CONVERGED 轨道并在一页内给四条调用链，任务轨道全流程用 input_record_id 把设计与保持串起来，转移设计给出五种转移类型的输入与适用，轨道库与分区覆盖 Catalog 八类与 Spatiography 六类工具加坐标转换，研究级能力写明三块能力不在工具面。Python 脚本与 CLI 命令在 release 构建下实跑通过，安装、内核下载与 MCP、sidecar 属环境命令，不在实跑范围。（#922）
- **文档站骨架重排为指南层六页与参考层入口**：站点 toctree 收为指南层六页、参考层入口与术语表，10 篇教程、8 篇示例页与安装页下架，代码块与段落的去向记在 issue #921 的逐页迁移清单。新增的参考层入口与四个分组页取代 `docs/api/index.rst` 与 `docs/api/algorithm.rst`。发版流程、贡献流程与收录审计改用 `exclude_patterns` 移出站点，文件留在仓库且不再生成页面。旧站内路径 `tutorials/*.html`、`examples/*.html`、`install.html` 失效，按 ADR 0073 决策 7 不设重定向。(ADR 0073, #921)
- **参考层纳入算法层并注入模型字段描述**：`docs/conf.py` 的 `autoapi_ignore` 去掉 `*/algorithm/*`，不变环面、邻域相对运动与编队、轨道分类三块对外能力自此有签名级参考页。`autoapi_options` 关闭 `imported-members`，包级重导出不再与定义模块各注册一份，重复对象描述与歧义交叉引用告警随之消除。新增 `docs/_ext/e2m2e_docs.py`，构建期静态解析接口层模型包的 AST，把 `Field(description=...)` 的文本注入 autoapi 生成的字段条目，描述由同模块字符串常量与 `"/".join(...)` 拼成时一并求值，构建机不导入模型。docutils 压制由全局改为按路径，只丢弃 `docs/autoapi/` 下生成页的告警，手写页面的 reST 缺陷照常报告。站点自此能查到字段的单位、取值与缺省值，`make docs` 仍零告警，构建耗时约 105 秒。`tests/_meta/test_docs_field_docs.py` 钉住请求字段可静态取到描述、注入只写目标条目、缺描述的字段被登记、告警过滤只作用于生成页。同批补上 `FamilyGenerationResponse.metadata` 的字段描述，它是模型里 `Field(...)` 声明中唯一没有描述的一项。（ADR 0073，#923）
- **请求字段描述补齐并加元测试守护**：`tool_inventory(Facade())` 的 20 个请求模型共 231 个字段里有 13 个 description 为空，CLI `--help` 的选项说明与 MCP schema 因此只剩类型与数值范围。现为 `design_orbit` 的 10 个形状、传播与修正参数以及 `catalog_get`、`catalog_delete`、`catalog_tag` 的 `record_id` 补上单位、适用族与取值口径，同时删除控制力模型、轨道保持入口与设计默认常量里 ECOM 与耦合项未实现的过期措辞。新增 `tests/_meta/test_request_field_descriptions.py` 按工具面派生遍历请求模型，断言每条字段描述非空。（#904）
- **文档站标志补深色模式版本**：新增 `docs/_static/logo-dark.png`，`docs/conf.py` 改用 shibuya 的 `light_logo` 与 `dark_logo` 主题选项，浅色模式沿用原标志，深色模式切换到白色与浅灰笔画的新标志。统一的 `html_logo` 随之删除，`docs/_static` 改为经 `html_static_path` 整体复制，两版标志与图标都落进构建产物。（#888）
- **文档站内部部署到自有域名并接入统一登录**：master 的文档构建新增 `deploy-docs` 作业，把 `pages` 产物经 rsync 同步到主机 `e2m2e.cislunarspace.cn` 的版本目录并原子切换 `current` 软链，同步失败时线上保持上一版，部署身份是只写文档目录的受限账户，密钥走 file 类型保护变量。站点由 `login.cislunarspace.cn` 统一登录门控，许可证节的 `LICENSE`、`NOTICE` 从登录墙后的仓库链接改为随站点发布的可下载文件。README 的在线文档地址同步指向新域名。（#887）
- **文档站新增算法层参考页与覆盖审计页**：新增“算法层参考”，给出不变环面、邻域相对运动与编队设计、轨道分类三块对外能力的入口表、参数口径与已知边界，内部能力只点名不展开。新增“文档覆盖面与收录范围”，逐个列出 `tool_inventory(Facade())` 的 22 个工具与 `e2m2e.algorithm` 下各公开包的归类与去处，并记录算法层不自动收录、对外承诺范围、文档构建进门禁三项决策。（#886）
- **API 参考页的收录声明与构建配置对齐**：原文声称覆盖全部公开 Python 模块，实际构建配置排除 `algorithm`、`data`、`mbse` 与 `_rust_abi`。声明改为按实际收录范围列出接口层、数值门面与契约模块，算法层与数据层的去处指向新页。（#886）
- **新增四个算法层示例脚本与示例页**：`examples/main_torus.py` 演示 DRO 邻域一维不变环面的构造、三项定义级诊断与族延拓，`main_torus_3d.py` 演示三维双振幅构造与方向延拓，`main_formation.py` 演示以环面族为参考的三星有界编队与距离档位，`main_taxonomy.py` 演示分类器在 L2 Halo 与 DRO 上的标签输出。四篇示例页按现有版式给命令、脚本、产出与字段解读。绘图公共配置同时把坐标轴负号固定为 ASCII 减号，避免中文字体缺 U+2212 时的告警。（#886）
- **文档构建进入合并请求门禁**：CI 抽出 `.docs-build` 模板，`pages` 继续在 master 部署，新增 `docs-check` 在合并请求上执行同一套 `sphinx -W --keep-going` 零告警构建并保留产物，页面破损在合并前暴露。本地等价命令 `make docs` 不变。（#886）
- **教程新增多借力架构搜索与低推力预设计**：补上 `mission_architecture_search` 与 `low_thrust_preliminary` 两个工具此前只在 README 能力清单出现的缺口，给出可运行的请求参数、返回字段与不可行结局的读法。（#886）
- **术语表补齐新页面用到的术语**：新增中心乘子、生长方向、不变性残差、规范标签、承载成员、距离档位、不变流形、庞加莱截面、标准形、水平集值函数十条，各给英文名、定义与避免混用的说明。（#886）
- **README 设计类型清单补齐近地三类与 L4、L5 基础值**：`design_orbit` 的 `orbit_type` 清单补上 `low_earth_orbit`、`medium_earth_orbit`、`highly_elliptical_orbit` 与三角平动点的基础值 `l4`、`l5`，与 5.9.13 的值域一致，并指向文档站的覆盖审计页。（#886）

### CLEANUP
- **Rust 工作区依赖声明统一经 workspace 声明，删除两个未使用依赖与三处残留**：`rustfft` 与 `num-complex` 改由根 `Cargo.toml` 的 `[workspace.dependencies]` 单一来源提供，成员依赖表不再各写版本号，升级时不会在两处漂移。`e2m2e-forces` 的 `spice` feature 不再启用从未引用过的 `cspice-rs`，`e2m2e-integrators` 不再声明从未引用过的 `cspice-rs-sys`，默认构建的 feature 集合、链接的 CSPICE 与产物不变。同时删除 `e2m2e-dyn` 制图模块中挂在只有三个参数的函数上的过期 `clippy::too_many_arguments` 压制、`e2m2e-propagation` 构建脚本里无调用点的 `as_i64`，以及 `e2m2e-spice` 对拍测试的未使用 `Path` 导入。(#910)
- **积分器门面的符号清单收敛为单一来源，五个同构打靶包装器合为一个工厂**：`e2m2e.integrators` 此前分别维护装载清单、`__all__` 与类型声明三份符号清单，三者互不一致，三个扩展符号与五个被包装覆盖的名字缺类型声明，模块整体关闭未定义名检查所以漏写没有报警。现由一张 `_EXTENSION_SYMBOLS` 表驱动装载循环、公共面与模块属性，只读原始符号另有小集合排除出公共面，模块内直接调用的五个动态名字单独声明，其余公共名字由模块级 `__getattr__` 交给类型检查器当作 `Any`，新增 Rust 符号只改表里一处。五个打靶入口改由带名字参数的工厂生成，判空与报错文案统一走 `spice_ext._ensure_symbols`，不再按被同名包装器覆盖的名字做恒真的预检。装载表里无人引用的 `PlanarPalRustResult` 与 `WsbCandidate` 一并删除。`tests/_meta` 新增元测试守护装载表、公共面与类型声明三者一致。（#911）
- **脚本目录的七个 Colab 制作脚本迁到资产项目，九个脚本补齐复跑入口，基线生成改用项目虚拟环境解释器**：`scripts/` 下七个含 `from google.colab import drive` 的 `colab_*` 脚本只能在 Colab 里运行，记录的是资产包制作过程，不属于本仓库任何流程，却随每次 ruff 规则变化一起维护，检索时也只剩彼此提及。七个脚本迁到公开资产项目 `cislunarspace/e2m2e-assets` 的 `tools/colab/` 并附 README 说明用途，本仓库删除，ADR 0048 中 de421 内核与 `de421.cmt` 的两处取法指针改为指向资产项目。另外九个脚本此前只靠彼此提及与 CHANGELOG 历史条目留痕，新来的人无法判断是否还该运行，现在分别登记到 ADR 0049 的反向 GMAT 对拍、ADR 0059 的 DA 制图、ADR 0061 的 DRO 大振幅复核、ADR 0069 的三维环面标定，以及 `proximity/floquet_modes`、`proximity/formation`、`transfer/lowthrust_shooting` 的模块 docstring。`make catalog-baseline` 改由新增的 `VENV_PYTHON` 执行，未建虚拟环境时给出先跑 `make dev` 的提示，不再落到系统解释器用另一份 e2m2e 生成回归夹具，只跑标准库的下载脚本仍用系统解释器。三处 `uv run --no-sync python` 用法示例同步改为虚拟环境解释器口径。（#908）
- **代码内注释按当前实现改写，依赖与构建指引统一到现行约定**：四处声称存在 Python、sympy 或纯 CR3BP 回退的注释与当前抛错路径不符，改为说明扩展缺失、SPICE 资源缺失即报错；过期二进制提示区分 `make dev` 与 `make dev-release`，MCP 缺失提示改为 `uv pip install "e2m2e[mcp]"`，转移搜索基准脚本的用法示例去掉机器相关的 `CSPICE_DIR` 与 `LIBCLANG_PATH` 以及失效的 `--features spice` 建议。ADR 0057 之后的旧依赖名 `cspice-sys` 在脚本、Makefile、AGENTS、Rust 源与相关测试的注释里按实际调用层改为 `cspice-rs` 或 `cspice-rs-sys`，并删除对上游 `build.rs` 行号的引用。转移配置、SCipy NLP 约束、模板枚举与延拓回退处的迁移与修正过程叙述删除，只留当前代码的约束与语义。（#906）


### DEP
- **CSPICE 在两个 Rust crate 中改为必选依赖，删除 77 处条件编译**：`e2m2e-integrators` 与 `e2m2e-spice` 的 `spice` feature 删除，`cspice-rs` 与 `cspice-rs-sys` 改为无条件依赖，两个 crate 内 67 处与 10 处 spice 条件编译连同 `hjb` 的无 spice 报错分支一并删除。构建命令从不传 `--no-default-features` 或 `--features spice`，该组合也无法整体达成：依赖声明未关闭默认 feature，`compiled` 与 `differential_correction` 的引用在关掉门后编不过。文档与 pyproject 早已按必选表述。默认构建的产物、导出符号与 ABI 版本不变。`e2m2e-forces` 的 `spice` 与 `e2m2e-hjb-dynamics` 的 `ephemeris` 保持可选，只删除对已不存在的 `e2m2e-spice/spice` 的引用。pyproject 的 maturin features 收为 `["extension-module"]`，扩展缺失与符号缺失的报错文案改为说明 CSPICE 是必选依赖。(ADR 0076, #917)
- **Rust 依赖锁定，`Cargo.lock` 入库且构建与测试一律 `--locked`**：`Cargo.lock` 此前被 `.gitignore` 以库项目惯例排除，而工作区 `publish = false`、产物是随 wheel 分发的扩展，该惯例不适用。根 `Cargo.toml` 的依赖写成范围，两个发版作业直接 `maturin build --release`，同一 tag 重跑或跨平台可能解析到不同的 crate 小版本，本地已把 `rayon` 定到 1.12.0。现在锁文件入库，`Makefile` 与 `.gitlab-ci.yml` 的 `cargo test`、`cargo clippy`、`maturin develop`、`maturin build` 都带 `--locked`，锁文件与清单不一致时直接失败。`cspice-rs` 与 `cspice-rs-sys` 从 tag 改为固定提交 `cb743de9f1f82735dc3dae22c929b1e9b9f0efec`（对应 v0.1.1），tag 可被重指而提交不会。`lint` 与 `build-wheel-linux` 的缓存键加入 `Cargo.lock`，Windows 发版作业的 maturin 版本改从 `uv.lock` 读取。新增 `scripts/check_release_version.py` 核对 tag、`pyproject.toml`、`Cargo.toml` 与锁文件中各 workspace 成员的版本，接在 `make check` 与 CI 的 `lint`，tag 管道另由 `release-version` 带 tag 复核，改版本号漏更新锁文件不再拖到发版才失败。(ADR 0072, #900)

### TEST
- **架构元测试进入静态门禁，主标记守恒改到收集阶段执行，发版流水线补上测试环节**：`tests/_meta` 的架构契约检查（导出声明、常量来源、ABI 戳、原生符号门、`furnsh` 旁路、工具子集对账）此前只在有人本地跑全量套件时生效，现在 `make check` 与 CI 的 `lint` 作业都运行它，两边命令一致，且不需要 Rust 扩展与 SPICE 内核，本地耗时约 1.5 秒。主标记守恒从只读本次选中的用例改为收集钩子按过滤前的完整收集面判定，单独跑某个子目录或带 `-m`、`-k` 筛选同样生效，收集阶段即中止并列出违例 nodeid；`pyproject.toml` 的 `strict_markers` 打开后，标记名拼错由告警改为报错；`test_rust_abi.py` 去掉它并不需要的 `spice` 标记，`-m "not spice"` 不再连带排除 ABI 门。发版流水线新增 Linux 上的 `cargo test --workspace --locked -- --test-threads=1`，以及在干净虚拟环境里安装 Linux wheel、核对版本号与 ABI、读一次工具面并调用一次不依赖内核的工具的校验作业（依赖按 `uv.lock` 导出后安装，`pip` 不读 `[tool.uv.sources]`，直接装 wheel 会让 `calcephpy` 回落到需要现场编译的 sdist），`publish-internal` 依赖该作业，坏 wheel 不再进入包仓库；`docs/release.rst` 的发版流程新增发版前本地 `make test` 一步。tag 流水线不跑 Python 全量测试。(ADR 0021, #899)
- **四类测试纪律修正**：`test_dynamical_substitution.py` 的中心流形频率压制用例删除 `except Exception` 转跳过，改为 `spice` 标记加 `requires_spice` 与 `spice_manager` 的短窗口星历冒烟，完整 `0.1·2^16` TU 窗口的压制判定移入 `scripts/diagnose_dynamical_substitution.py` 手工诊断（只打印，不判定）。`test_hamiltonian.py` 删除唯一断言为 `elapsed < 30.0` 的时限用例。`test_itrf.py` 的两条 `pxform`/`sxform` 复制断言改为正交旋转、中心差分变化率与 IERS 角速度模长的定义级验收。`test_indirect_shooting.py` 的 4 处内联跳过与四个模块级 `allow_module_level` 跳过统一改用 `requires_native_symbols`，缺符号环境仍收集用例。ADR 0025 同步追加 2026-11-13 修订，记录验收标准 #3 此后没有自动化断言。(#902)

## [5.9.13] - 2026-11-10

### BREAKING
- **公开符号里缩写的 PascalCase 写法统一为全大写缩写加驼峰词**：旧名到新名：`CR3BP_Dynamics` 改 `CR3BPDynamics`，`CR3BP_System` 改 `CR3BPSystem`，`BCR4BP_Dynamics` 改 `BCR4BPDynamics`，`EPPR_Dynamics` 改 `EPPRDynamics`，`Cr3bpOrbitError` 改 `CR3BPOrbitError`。`BCR4BPSystem`、`EPPRSystem` 等已符合目标写法的类名不变。`repr` 与状态串里的类名同步，公开导入路径不变，Python 导入不保留旧名别名，旧名导入直接失败。改名前的 v2 及以上格式 `.npz` 持久化文件存有旧系统类名，加载时按别名迁移，无需重新计算，v1 格式仍要求重新计算。迁移：把 import 与调用处的旧名按上表替换。(ADR 0070, #882)
- **记录侧 orbit_family 闭值改用完整词**：`RECORD_ORBIT_FAMILIES` 的族名按 ADR 0070 展开。旧值到新值：`dpo` 改 `direct_prograde_orbit`，`elfo` 改 `elliptical_lunar_frozen_orbit`，`lpo` 改 `long_period_orbit`，`ro` 改 `resonant_orbit`，`spo` 改 `short_period_orbit`。`dro` 与 `nrho` 保留。设计入库映射、分类学期望表、族生成返回的 `family_type`、`catalog_terminology.orbit_families` 与基线元数据同步换值，旧值不再作为族名解析。基线资产沿用旧文件名与 record_id，`scripts/generate_catalog_baseline.py` 用映射保持对位。迁移：把存档脚本与查询里的旧族名按上表替换。基线束的 `baseline_version` 同步提高，`import_baseline` 会按版本不同先删旧成员再导入，已有基线记录的库直接重新导入即可，其余既有记录按新族名重新入库。分类标签与 `dro`、`nrho` 不变。(ADR 0070, #872)
- **transfer_type 五个闭值改用完整词**：旧值到新值：`HMN` 改 `hohmann`，`LGA` 改 `lunar_gravity_assist`，`WSB` 改 `weak_stability_boundary`，`PCN` 改 `patched_conic`，`low_thrust` 不变。编排器分派、`_STATE_FRAME_BY_TRANSFER_TYPE`、patched_conic 专用校验、请求与术语清单字段描述同步换值。旧值按参数错误失败，API 层映射为 `INVALID_PARAMS`。迁移：把 `transfer_design` 的 `transfer_type`、`catalog_query` 过滤值与 `catalog_terminology.transfer_types` 的消费处按上表替换。(ADR 0070, #872)
- **orbit_type 取值改为小写 snake_case 并精确匹配**：旧值到新值：`DRO` 改 `dro`，`DPO` 改 `direct_prograde_orbit`，`NRHO` 改 `nrho`，`HALO` 改 `halo`，`LYAPUNOV` 改 `lyapunov`，`LISSAJOUS` 改 `lissajous`，`AXIAL` 改 `axial`，`VERTICAL` 改 `vertical`，`RO` 改 `resonant_orbit`，`ELFO` 改 `elliptical_lunar_frozen_orbit`，`L4` 与 `L5` 改 `l4` 与 `l5`，`L4_SPO` 与 `L5_SPO` 改 `l4_short_period_orbit` 与 `l5_short_period_orbit`，`L4_LPO` 与 `L5_LPO` 改 `l4_long_period_orbit` 与 `l5_long_period_orbit`，`L4_HORSESHOE` 与 `L5_HORSESHOE` 改 `l4_horseshoe` 与 `l5_horseshoe`，近地三类改为全小写。设计、族生成与扫描请求不再把输入转大写，旧大写代码直接失败，响应原样回显请求值。`valid_ranges` 的条件键随之换形，例如 `HALO_L2` 改 `halo_L2`，`LYAPUNOV_L3` 改 `lyapunov_L3`。迁移：把请求、命令行与存档里的 `orbit_type` 按上表替换。(ADR 0070, #872)
- **算法层公开符号与 OrbitFamilyType 改用完整词**：`design_dpo` 改 `design_direct_prograde_orbit`，`design_dpo_family` 改 `design_direct_prograde_orbit_family`，`design_spo` 改 `design_short_period_orbit`，`design_spo_family` 改 `design_short_period_orbit_family`，`design_lpo` 改 `design_long_period_orbit`，`design_lpo_family` 改 `design_long_period_orbit_family`，`design_ro` 改 `design_resonant_orbit`，`design_ro_family` 改 `design_resonant_orbit_family`，`lpo_fixed_x0` 改 `long_period_orbit_fixed_x0`，`spo_fixed_x0` 改 `short_period_orbit_fixed_x0`。`OrbitFamilyType` 的 `DPO`、`SPO`、`LPO`、`RO` 改为 `DIRECT_PROGRADE_ORBIT`、`SHORT_PERIOD_ORBIT`、`LONG_PERIOD_ORBIT`、`RESONANT_ORBIT`，`LYO` 删除并统一使用 `LISSAJOUS`。`design_dro`、`design_nrho`、`design_lissajous` 不变。迁移：按上表替换 import 与调用，`family.registry` 的键同步为小写 `orbit_type` 取值，`CorrectionConfig.setup_type` 的 `spo_fixed_x0` 与 `lpo_fixed_x0` 同步改为 `short_period_orbit_fixed_x0` 与 `long_period_orbit_fixed_x0`，`generate_planar_periodic_family` 的 `family_type` 取 `short_period_orbit` 与 `long_period_orbit`。(ADR 0070, #872)
- **共振轨道支持顺行外共振 1:2 与逆行 2:1，`RO_SUPPORTED_RESONANCES` 改为方向三元组**：`design_orbit(orbit_type="resonant_orbit")` 与 `orbit_family_generation(orbit_type="resonant_orbit")` 新增 `resonance_direction`（prograde/retrograde，缺省 prograde）。p:q 定义为航天器惯性圈数绝对值:月球圈数，会合系周期仍为 T=2πq，净卷绕顺行 w=p−q、逆行 w=−(p+q)。原有五组顺行内共振保持不变，新增顺行外共振 1:2（精确成员振幅约 615000 km）与逆行 2:1（约 240600 km），两者走固定半周期对称修正入口，伪支守卫对外共振与逆行放宽偏心形态闸。resonant_orbit 振幅包络放宽到 145000 到 700000 km，比值包围盒改为 p 从 1 到 4、q 从 1 到 3，设计请求的 `amplitude` 上限同步放宽。分类学按 |n| 匹配比值并新增 `resonance_direction` 修饰，规范字符串与 42 标签集合不变，逆行 2:1 不再落到无标签；入库对 resonant_orbit 的期望比较同时看方向。其余比值保持确定性拒绝，常量注释写明依据。Rust 扩展 ABI 升至 37。破坏性变化有两处：导出的 `RO_SUPPORTED_RESONANCES` 元素由二元组改为 `(p, q, direction)` 三元组，按二元组解包或判断成员关系的外部代码需要跟随；resonant_orbit 族生成的缺省 `max_amplitude_km` 由 340000 放宽到 700000，默认调用的成员集与耗时随之改变。(ADR 0042, ADR 0044, #862)
- **制图域代码值由缩写改为长名**：`spatiography_dynamical_map` 的 `zone` 取值从六个缩写改为与 Table 4 术语逐字对应的长名。旧值到新值：`SC` 改 `secular_cislunar`，`CR` 改 `cislunar_resonant`，`CG` 改 `circumlunar_gateway`，`IT` 改 `inner_translunar`，`OT` 改 `outer_translunar`，`TF` 改 `translunar_fringe`。`MAP_ZONE_NAMES`、积分窗与诊断聚焦的键、`zone_grid`、`dynamical_map`、`da_dynamical_map` 的参数校验、API 请求的 `Literal` 与响应回显同步换值，MCP schema 与 CLI 帮助按新值生成。按仓库约定不保留旧缩写映射，传旧值抛 `ValueError`（API 层为 `INVALID_PARAMS`）。生产脚本经 `MAP_ZONE_NAMES` 自动跟随，标定脚本、教程、术语表与测试同步更新。调用方若在脚本、存档结果或外部调用里写死旧缩写，按上面的对照逐项替换，例如把 `zone="SC"` 改为 `zone="secular_cislunar"`。(#859)

### FEAT
- **三维不变环面的频闪构造与双振幅族延拓**：新增 `e2m2e.algorithm.torus.three_dimensional`，提供 `InvariantTorus3D`、`construct_invariant_torus_3d`、`continue_invariant_torus_3d`、`TorusContinuation3DResult` 与 `_3d` 诊断函数。构造入口在种子周期轨道邻域求解频闪映射的二维不变曲面与两个旋转数，曲面用两个奇数点数的相角网格参数化，平均振幅按面内与法向中心平面内的位置偏离定义，种子须恰有两个非平凡中心乘子对。延拓入口固定频闪周期，沿振幅平面内的给定方向按方向约束与伪弧长生成相邻成员。新增 `scripts/calibrate_invariant_torus_3d.py` 标定 9、17、33 三档网格的振幅与残差。现有 `InvariantTorus` 与一维构造、延拓的行为与签名不变，不开放 Facade、MCP、CLI 与 sidecar 工具面。(ADR 0069, #884)
- **catalog 记录与术语清单接入 `orbit_class`**：记录分类新增可空 `orbit_class`，`catalog_query`、`catalog_get` 与记录摘要透传该字段，未分类记录为 `None`。`design_orbit` 的近地三类与 `elliptical_lunar_frozen_orbit` 把设计结果的实测类别写入记录，CR3BP 周期族、站保与转移记录留空。`catalog_terminology` 新增 `orbit_classes` 闭值列表，取值与顺序同 `ORBIT_CLASSES`，摘要消息同步给出类别数。记录 schema 版本保持 2，`orbit_class` 是可选键，升级前写入的旧记录缺少该键时读到 `None`，读取、导出与索引重建都照常工作，不回填也不改写既有记录。派生索引新增对应列，存量索引因缺列自动重建。(ADR 0068, #876)
- **`TargetOrbit` 增加帧字段与 `gcrs_km` 参考体解析**：`TargetOrbit` 新增可选 `frame`，取 `synodic_barycentric_nd`（默认）或 `gcrs_km`，并在构造时校验非法取值。`RelativeDynamics` 按目标帧解析 LVLH 参考体位置，会合系继续用 CR3BP 常数，`gcrs_km` 用星历系统在对应历元的天体位置，PRIMARY 取星历原点地球的零矢量，SECONDARY 取月球位置，BARYCENTER 取按 GM 加权的地月质心位置，旋转率中心差分两端各用各自历元。`gcrs_km` 的 `times` 与查询历元取 J2000 起算的 ET 秒，要求动力学对象暴露星历系统、原点为地球，缺少月球状态或 GM 时抛 `ValueError`。现有 CR3BP 相对传播与 LVLH 转换输出逐位不变。(ADR 0068, #877)
- **`design_orbit` 增加近地类别入口**：新增 `low_earth_orbit`、`medium_earth_orbit`、`highly_elliptical_orbit` 三个 orbit_type，接收半长轴、偏心率、倾角、升交点赤经、近地点幅角与真近点角，换算地心惯性初值后按全摄动力模型传播，`cr3bp_orbit` 为空、`taxonomy_labels` 为空，响应新增 `orbit_class` 写传播星历的实测类别。三类默认值分别为 500 km 太阳同步圆轨道、GPS 轨道与 Molniya 轨道，`valid_ranges` 报告半长轴、偏心率与倾角窗口，近地点 200 km 下限与远地点 2000 km 分档由请求校验按根数组合强制，边界常量与分类器同源。`elliptical_lunar_frozen_orbit` 响应也填 `orbit_class`，CR3BP 参考轨道保持 None。实测类别与请求类型不同时保留实测并告警。MEO 的半长轴下限由近地点与远地点约束同时取等号确定，HEO 由近地点与高椭圆判据共同确定，两者都只有偏心率落在很窄的联合可行带内才能取到。记录侧 `RECORD_ORBIT_FAMILIES` 同步纳入这三个族名，开启自动入库时不再写出闭值集外的族名。(ADR 0068, #873)
- **新增低月轨 CR3BP 族入口（design_orbit 与 orbit_family_generation）**：`orbit_type` 新增 `low_lunar_orbit`，设计侧与族侧都可进入，记录族名统一为 `low_lunar_orbit`。新增可选 `direction`，取 prograde 或 retrograde，缺省 prograde。一次族生成只返回一个方向，`n_orbits` 只约束本次方向。顺行分支复用 direct_prograde_orbit 主族单圈低端延拓，逆行分支复用 dro 低端延拓。成员再按最大月心距不超过 0.031 DU 过滤，阈值与分类器同源。顺行成员覆盖 `low_prograde_eastern` 与 `low_prograde_western`，逆行成员得到 `low_retrograde`。设计侧振幅取一个周期内距月心距离最小与最大的均值。星历修正按方向复用 direct_prograde_orbit 口径（segmented，圈数预算）或 dro 口径（two_level，一年时长），显式冲突的 `correction_method` 告警并改写。`valid_ranges` 导出两条包络，设计侧 5500 到 11400 km，族生成侧 2100 到 11400 km，两条都取两个方向可达窗口的交集。族生成离散选项只暴露 `direction`，采样固定 natural-x0。`RECORD_ORBIT_FAMILIES` 补入 `low_lunar_orbit`，让 ADR 0044 的闭值集不变式重新闭合，完整 `orbit_class` 与术语清单更新留给 #876。(ADR 0068, #874)
- **分类器增加 `orbit_class` 类别分支与 `low_retrograde` 标签**：`classify_orbit` 新增 `frame` 与 `moon_states` 参数。`synodic_barycentric_nd` 保持既有周期族级联。`gcrs_km` 输入在周期闭合闸之前走类别分支，用密切根数按固定优先序判 `elliptical_lunar_frozen_orbit`、`low_lunar_orbit`、`distant_lunar_orbit` 或 `highly_elliptical_orbit`、`low_earth_orbit`、`medium_earth_orbit`，结果写入新增的 `TaxonomyResult.orbit_class`，`taxonomy_labels` 仍只承载周期族标签。`gcrs_km` 要求等长的月球 GCRS 状态与秒时间序列，缺失或非法时返回 FAILED 与 `INVALID_INPUT`。近地类先按偏心率 0.25 判高椭圆，再按远地点高度 2000 km 分低地与中地。环月类先按月心平均根数与长期漂移判 `elliptical_lunar_frozen_orbit`，再按全程最大月心距分低月轨与远月轨。月心逆行按同一 0.031 DU 阈值分流，标签总数从 42 增至 43。小 DRO 成员从 `distant_retrograde` 改判 `low_retrograde`，基线标签、catalog 期望与相关测试同步。(ADR 0068, #875)
- **Lyapunov 设计域扩展到 L3**：`DesignOrbitRequest` 的 `lyapunov` 接受 `collinear_point=3`，L3 默认振幅 10000 km，设计值域 5000 到 95000 km。`valid_ranges` 新增 `lyapunov_L3` 分区，L1/L2 的 5000 到 60000 km 与默认 12000 km 不变。`design_lyapunov` 与 `design_lyapunov_family` 对 L3 使用固定 x₀ 延拓，避免固定半周期修正收敛到平动点平凡解，5000、12000、60000、95000 km 等单轨采样点收敛，闭合误差低于 1e-12，分类得到 `lyapunov_l3`。`orbit_family_generation` 的 `lyapunov` 接受 L3，族包络 5000 到 200000 km，默认窗口 5000 到 40000 km，成员分类为 `lyapunov_l3`。L3 的默认传播时长取约一个周期（2400000 s），L1/L2 仍为一年。标定与决策见 ADR 0067。(#863)
- **Vertical 族的设计、族生成与分类对齐**：新增 `design_vertical` 与 `design_vertical_family`，移除 `OrbitFamilyType.VERTICAL` 的待实现标记。族从共线平动点线性法向模态起链，初始状态为 (x0, 0, 0, 0, ẏ0, ż0) 的 x 轴对称形式，族参数为面外速度 vz0，振幅取一个周期内 |z| 的最大值，带符号区分上下族。L1 与 L2 可设计，`design_orbit`、`orbit_family_generation`、`valid_ranges` 与 `catalog_sweep` 均已接入，生成成员经 `classify_orbit` 得 `vertical_l1` 或 `vertical_l2`，入库映射新增 vertical 的期望标签。振幅包络两侧均取 60 000 km（L2 折叠点约 98 000 km，L1 在 80 000 km 处族行走不可达），0 不在设计域内，低于起链种子振幅的目标（地月 L1 约 340 km、L2 约 430 km）由设计入口显式报错。分类判据同步改为方向型并前移：z=0 面穿越处 |vz| ≥ 3·sqrt(vx² + vy²) 且交点在共线点 0.1 邻域内，每周期至少两次即判 vertical，先于 halo 与 axial 的穿越计数。月心不可判闸对不绕月球且满足该判据的近共线几何放行，极轨等绕月空间轨道仍显式未分类。旧绝对速度门限让 8 000 km 以上的成员丢失标签，旧优先级让 vertical 成员被标 halo。标定与验证记录见 ADR 0042 的 2026-11-07 修订。(#864)
- **direct_prograde_orbit 族生成接入 orbit_family_generation 与 catalog_sweep**：新增 `design_direct_prograde_orbit_family`，在 Rust 族生成模块中与 DRO 同构地沿主族单圈分支按 x0 延拓并收集振幅窗口内的成员。族行走支持 `decrease-x0` 与 `increase-x0` 两个方向，成员保持顺行、单圈与周期闭合，修正链收敛容差按迭代内积分容差的 100 倍派生，相邻链点 Jacobi 常数差超过 0.1 时减半步长重试。`FamilyGenerationRequest` 的 `orbit_type` 增加 `direct_prograde_orbit`，默认窗口 2000 到 27000 km。族生成振幅包络按 CR3BP 可达域单独标定为 1737 到 27500 km，与设计侧 27000 km 上限分开，`valid_ranges` 同源报告。`catalog_sweep` 的请求模型、网格展开与分派表接入 `direct_prograde_orbit`，支持无平动点族的扫描与自动入库，逐点结局的 `libration_point` 为 None。基线生成脚本改用族生成入口，删除 direct_prograde_orbit 振幅网格替身。(#861)
- **Lyapunov 族生成接入工具面**：`orbit_family_generation` 新增 `lyapunov`，在 Rust 统一族生成模块内单次延拓 L1/L2 平面族成员，振幅为一个周期内 `max|y|`（km），支持 `increase-amplitude` 与 `decrease-amplitude` 两个收集方向，窗口不可达或延拓停滞时保留已收集成员。`valid_ranges` 的族生成分区按平动点报告族生成振幅包络，L1 为 5000 到 200000 km，L2 为 5000 到 210000 km，与设计侧 5000 到 60000 km 分开标定。`catalog_sweep` 接入一维振幅网格与 Jacobi 能量窗口，入库记录 `orbit_family` 为 lyapunov。(ADR 0061 修订, #860)
- **拟 DRO 远距离有界编队设计**：新增 `e2m2e.algorithm.proximity.formation`，提供 `design_bounded_formation`、`BoundedFormationDesign`、`FormationSatellite`、`FormationPair`、`TorusReference` 与 `relative_distance_tier`。入口收已收敛环面族、星数、目标相对距离与相位分布，在族内按目标距离挑选成员振幅，从种子轨道同一历元的同一相位向各星环面点求多脉冲插入，再逐段用 Encke 非线性传播做有限差分打靶修正，末脉冲按目标环面点相对种子轨道的速度计算。输出逐星参考轨迹、插入脉冲、到承载环面的长时距离、线性解与修正后的节点残差、星对距离包络与解析界、d/L 档位与修正预算。远距离判据以种子 DRO 月心距为尺度 L，近距小于 1e-3 L，中距从 1e-3 L 到 1e-2 L，远距不小于 1e-2 L。新增默认套件冒烟用例与 `scripts/diagnose_bounded_formation.py` 多星算例（四星、60 天窗口实测远距档 d/L 最大 1.67e-2，包络对解析界最大 1.000）。算法层能力，不设 CLI 或 MCP 工具面（#869）。
- **qiao normal-form 对拍登记为离线诊断入口**：新增 `scripts/diagnose_qiao_normal_form.py`，读入 qiao 导出的 `.mat` 或 `.npz` 链路状态，用同一初值跑 e2m2e 的 `NormalFormPipeline`，打印 rho 替代轨道与表征参数的逐点差异表，并对照基础频率、中心流形频率与作用量 I2、I3。脚本只打印不判定，不设阈值，差异大小不改变退出码，退出码只区分诊断是否跑完。输入键名按别名表匹配，只有初值 `x0` 必需，其余按组可选。脚本不进 pytest 集合，不被 CI 或 Makefile 调用，不作任何测试的 oracle，也不进发布契约。ADR 0066 据此收窄 ADR 0013 与 ADR 0025 在 2026-08-16 修订中对对拍脚本的排除，qiao 中间结果仍不作回归基准，仓库仍不附带 qiao 数据。(ADR 0066, #848)
- **DA 制图路径与 ADS 自适应分裂**：新增 `e2m2e.algorithm.spatiography.da_cartography.da_dynamical_map` 与 `DaMapLeaf`/`DaMapResult`。每个 ADS 子盒中心的初值写成 (a, e) 两变量多项式，用 #826 的地心 EM/EMS 宿命 DA 流传播一次得到子盒内状态、MEGNO 与三个宿命判据，再把各求值时刻的 MEGNO 均值与判据函数作为目标交给 dace-rs 的 ADS 驱动器递归分裂，一个基础格共 `2L - 1` 次传播（L 为叶子数）。边界格因判据在盒内跨零持续加密，光滑内部格在相对容差满足后收叶。叶子记录中心宿命、MEGNO 均值、加密深度、判据聚合状态与未达标目标，判据不一致的叶子标为 mixed，传播失败的基础格保留错误信息并把结果状态置为 FAILED。数值层新增由调用方多项式初值出发的地心宿命 DA 传播、任意维求值与判据多项式三个入口（ABI v35），原数值初值入口与点网格制图行为不变。对照脚本 `scripts/da_cartography_calibration.py` 以点积分当量分配同预算，输出边界定位误差、共点 fate 一致率与 MEGNO 差值，数据写入 `datasets/da_cartography/`。(#788)
- **DA 制图成本换精度的边界定位扫描**：新增 `scripts/da_cartography_cost_sweep.py`，承接 #788 合并时留下的性能组验收。在 `circumlunar_gateway` 制图域按目标边界定位误差三档（归一化坐标 0.05、0.02、0.01）找两侧最低成本：DA 侧沿 ADS 容差与叶预算阶梯收紧，均匀侧沿分辨率阶梯加密，成本统一折点积分当量（点积分按全窗计时，折算率只在同一构建同一机器内可比，终端早停的折扣按实测墙钟入账），报告成本比、边界格占比、ADS 叶深分布、共点宿命一致率及其有效点数、MEGNO 差值中位与 p90 与 DA 地板，另登记 19 年窗单次 2×2 配置的墙钟与点当量。三档共用一张 400×400 参考网格（每轴 399 个区间，归一步长 1/399，约最细目标的四分之一），DA 边界在同密度偏置节点网格上由多项式求值提取；DA 阶梯全档执行并逐档落行，DA 地板取全部执行阶梯中位的全局最小值并登记所在档与阶梯档号。数据写入 `datasets/da_cartography/cost_sweep.csv`，墙钟预算由参数控制，超预算的阶梯档跳过并记录。脚本不进 pytest 集合，不被 CI 或 Makefile 调用。(#858)
- **编队距离观测的设计期 CRLB 分析**：新增 `e2m2e.algorithm.proximity.crlb`，提供 `formation_crlb` 与 `FormationCrlbResult`。输入两条六维轨迹、一个标量星间距离噪声与十二维联合初始协方差，按分块对角状态转移矩阵预测并以 Joseph 形式更新，逐历元输出两星相对位置与速度的 1σ 下界、联合协方差与条件数。结果以 `kind="design-time-crlb"` 明确标注为设计期可达精度，不建测站、不做观测方程与偏导的估计器更新、不输出形式协方差，站保 `NavigationErrorModel` 语义不变。长弧信息形式条件数可达 1e19，本实现以协方差形式规避直接求逆失败。测试用匀速直线算例与信息形式逐历元递推独立对照，并在 2:1 DRO 邻域做短弧烟雾验证。(#844)
- **近距相对运动的多脉冲两点边值编排与两类参考几何**：新增 `e2m2e/algorithm/proximity/multi_impulse.py`。`multi_impulse_relative` 给定会合系相对位置节点与时刻，逐段用相对 STM 解两点边值求段初速度，节点处拼接脉冲并累计燃耗，返回各节点脉冲、总脉冲与分段轨迹重建（`MultiImpulseSolution.trajectory` 与 `state_at`）。首末停泊脉冲是否计入总脉冲由 `include_endpoint_impulses` 显式控制，`maneuvers` 始终列出全部节点脉冲。新增 `circular_reference_nodes`（LVLH 空间圆，法向量、圆心、半径参数化）与 `safe_transfer_reference_nodes`（论文式(14)(15) 的长度线性插值加罗德里格旋转两点安全转移曲线），参考体默认月球。`RelativeDynamics` 抽出公共的 `lvlh_rotation` 并复用到 `to_lvlh` 与 `from_lvlh`。论文 4.2 节算例在仓库 2:1 DRO 上复现：4 个中间变轨点、2 d 总脉冲约 0.103 m/s，燃耗最小值约 0.046 m/s，论文报告 0.097 与 0.046。(#833)
- **地心 EM/EMS 宿命的 DA 多项式流**：`crates/e2m2e-dyn/src/fate_da.rs` 把制图内核的地心动力学连同 MEGNO 累加量一起多项式化。以格心初值的六分量偏差为 DA 变量，固定步长 RK4 在 DA 算术下积分 14 个多项式（状态、切向量、MEGNO 的两级累加量），各求值时刻给出状态、MEGNO 瞬时值与均值的截断 Taylor 映射。切向量走变分方程且雅可比在 DA 算术下求值，MEGNO 的格内变化与状态同阶。步边界按常数模长重归一化，不改变 MEGNO 的比值。宿命判据沿用制图侧缺省（再入 `|r| ≤ R⊕`、撞月 `|r − r☾| ≤ R☾`、逃逸 `|r| ≥ r_H⊕`）：点求值按相邻求值时刻的判据函数符号变化与线性插值给出穿越时刻，格内一致性用单项式系数按半宽缩放后的保守包围表达为 met/unmet/mixed，分裂驱动仍留给后续工单。DA 流总积分满窗，不做终端早停，逃逸时刻分辨率由调用方的求值时刻序列决定。Python 侧新增 `propagate_geocentric_fate_da_py` 与 `evaluate_geocentric_fate_da_py`，只从 `e2m2e.integrators` 暴露，Facade 工具面不变，ABI 升至 v34。格心状态对直接 PD78 积分的残差约 1e-10 km，MEGNO 均值一致到 1e-8 以下，格内采样点与逐点积分宿命标签一致。`scripts/da_fate_map_timing.py` 在 600 s 步长下给出盈亏格点数，二阶约 300 至 600 点、四阶约 1600 至 3300 点，具体数字见 `datasets/da_flow/fate_map_timing.csv`。(#826)
- **L2 南 Halo 族 +1 合并改用零空间判据，butterfly 分支在该族上不可构造**：`MultiplierMerge` 新增 `transverse_resolved` 与 `null_gap`，新增公开常量 `BRANCH_NULL_GAP_TOLERANCE`（1e-3），`_is_startable` 要求 `M − I` 的次小与最大奇异值之比低于门槛，即 λ = 1 的零空间为二维且第二维在反对称分量上非零时才解析出横截特征向量并允许起链。废止 7×7 增广矩阵加绝对奇异值门槛的旧写法，旧门槛随矩阵尺度漂移，也分不清一维与二维零空间。精化区间内改按两端 ν 的连续预测跟踪同一乘子对，不再逐点按 ν 最接近目标重选。标定脚本打印零空间比值与解析状态。库内结论：L2 南 Halo 族唯一的 +1 合并（x0=1.082868、T=2.382171 TU）是面内 1:1 退化，非平凡对的两个特征向量在碰撞点与流方向合并，零空间比值 4.8e-2，不构成分岔。门槛正对照取平面极限，小振幅 Halo 成员的二维零空间读数为 6.6e-8，两边相差六个数量级。另一支非平凡对在走行末端 ν 为 1.75，离 +2 仍有 0.25；族再延伸进入月球本体的奇异区，深段在当前正确器下不可达，未观测到第二个 +1 合并。接口层与工具面零改动。(ADR 0060, #825)

### FIX
- **低月轨族入库方向校验按请求方向收窄，采样模式恢复严格登记**：`low_lunar_orbit` 的分类学期望此前取顺行东西与逆行三个标签的并集，而打标只比较共振方向，方向不符的成员既不触发期望集冲突也不触发方向告警。现在顺行请求只期望 `low_prograde_eastern` 与 `low_prograde_western`，逆行请求只期望 `low_retrograde`，设计入库、逐成员记录、族束与族生成响应富化都按请求方向打标，方向不符走既有分类学冲突告警并保留实测标签，不失败（ADR 0042 决策 5）。`low_lunar_orbit` 同时登记 `sampling_mode` 为 `natural-x0`，缺省 `natural-x0`，显式 `natural-x0` 接受，其它值以结构化校验错误拒绝。采样模式校验恢复严格查表，未登记该键的族不再静默跳过。其余族与 RO 的共振方向语义不变。(#883)

### DEP
- **Windows CI 作业按改动面裁剪、产物外置与无依赖并行**：`typecheck`、`rust-test-windows` 与 `pages` 加 `needs: []`，不再等前一 stage。`rust-test-windows` 按 Rust 输入裁剪，只改文档或 Python 代码的 MR 不再运行该作业，tag 管道保持无条件运行。Windows 作业的 `target` 与 SPICE 编译包移到 `C:\ci\<项目>\<并发槽位>`，跨作业保留并命中增量编译。工具链改用镜像装配的 `C:\Rust` 安装。缓存只留 `kernels/`，键按槽位区分，消除三个槽位互写 2.47 GB 归档。`lint` 的 Python 虚拟环境单独缓存，按 `uv.lock` 锚定。作业命令不变，`Makefile` 不同步。(#881)

### DOC
- **编目分区与解析分区的单值交接设计**：新增 `docs/plans/catalog-partition-handover.md`，按 Primer Table 1、Table 2、Table 4 给出编目分区的区域骨架、制图域参数行与单值归属规则。主分区复用五区分类，判据用密切半长轴 a/a☾，超过地球 Hill 界时归日心区域。单值归属分两层，第一层落到五个区域，第二层按制图域取参数行。边界用滞回，共振边界取 Gallardo 半宽，非共振边界暂取 1%。文档还给出地球区域的 orbit_class 子行与缺失兜底、近地点状态覆盖、无界轨道兜底、带上一次归属的交接接口与数值参数推导规则。文献给出模型级别、参考面与积分跨度，球谐阶数、容差、步长留空。GLOSSARY 新增解析分区与编目分区两条术语。本单不改库内行为。(#857)
- **Issue、MR 模板统一为固定小标题并恢复 type 标签自动打标**：五套 Issue 模板改用固定小标题，文件开头的 `/label` quick action 在创建时自动打上 `type/*`，不再依赖提交者手工补打。MR 模板改为关联 issue、问题与动因、方案与取舍、改动脉络、验证、回退与影响、后续阅读七节，新增回退与影响范围。CONTRIBUTING 的正文写作约定、AGENTS、issue tracker 约定与 ADR 0046 的 2026-11-08 修订同步更新，已有 Issue、MR 不回改。(ADR 0046, !893)
- **分区可容纳域可行性研究**：新增 `docs/plans/admissible-domain-feasibility.md` 与可复跑诊断 `scripts/diagnose_admissible_domain.py`。给定短弧 attributable，以五区分类 Table 1 半长轴带为约束，在 (ρ, ρ̇) 平面上枚举可容纳域。结论：域可算（单张 692 640 格点图 10 到 12 ms，全程约 140 s，不依赖 SPICE）且在登记网格内有界。角度与角速率观测下分区判别力为零，四条真值 attributable 的域内六个分区全部共存（15 个分区对共存指标全 1），原因是距离不可观测。毫米每秒级多普勒等同完美距离变率（+30 与 −30 mm/s 行平移均 0 列变化），把域收缩成行但不消除共存。同格重叠只有月外区域与日心区域（行重叠 0.20 到 0.31）与地月外带与环月区域（行重叠 0.000 到 0.012）两对，均来自判据体系 deliberate overlap。研究档位内（1 到 10 角秒、0.5 到 10 mm/s、10 min 到 6 h 弧）未发现精度不足型歧义，近地带真值 6 h 弧的三次 attributable 模型拟合残差达 249.15 角秒、超出全部噪声档，该档数字按模型内口径给出并显式标注。工具化规格草案随纪要交付。`GLOSSARY.md` 新增短弧观测几何一节，收录 attributable 与可容纳域。本单不改库内行为。(#789)
- **L3 Halo 与 Axial 构造路线研究**：新增 `docs/plans/l3-halo-axial-feasibility.md` 与可复跑诊断 `scripts/diagnose_l3_halo_axial.py`。沿地月 L3 平面 Lyapunov 族用固定 x0 延拓定位两个垂直临界轨道，第一个给出 Halo 分岔阈值（x0=-1.696747，C=2.423531，与 Ceccaroni 等 2016 的地月数值阈值一致），第二个给出 Axial 起链种子（x0=-1.896262，C=1.859090）。两族可用固定面外参数微分修正稳定延拓，Halo 测试到面外振幅 76880 km，Axial 测试到 108070 km。现有 `design_halo(3)` 与 `design_axial(3)` 的失败分别来自固定 z0 上界缺失与固定半周期延拓收敛到平凡解，加上 Jacobi 停止阈值过早。分类标签的 L3 邻域闸留给后续 feature issue。(#870)
- **DRO 近距离相对运动 Floquet 解析几何解的构造路线研究**：新增 `docs/plans/dro-relative-floquet-geometry.md` 与可复跑诊断 `scripts/diagnose_relative_floquet_geometry.py`。一阶几何解把面内相对椭圆的主轴、半轴、朝向、法向半宽与中心漂移写成 Floquet 模态振幅、相位与漂移系数的显式代数函数，模态重构与单值矩阵路径一致到 1.2e-18。二阶修正按奇偶对称差分提取，一周期偏差从 O(A²) 降到 O(A³)，实测系数 51.0 与 118。20 周长时测量显示二阶有界修正把 1e-3 振幅的每周期漂移斜率降低一个量级以上，残余漂移不是单一幂次，与弧长无关的几何解需要正规形。面内与法向频率的相对相位每周期前进 0.9763 rad，不超过 1000 周的两频率同时近回归为 843 周，残余 0.0163 周。本单不改接口、工具清单与请求模型。(#867)
- **LLNL 百万条地月轨迹数据集索引与停算编码实测**：新增 `docs/plans/llnl-cislunar-dataset-index.md`，登记数据源、历元、力模型、单位口径、`threebody_*` 的邻近轨道协方差语义、`ejection` 数值 0 至 4 的实测映射（0 稳定、2 低于 GEO、4 与 1 越出 2 LD、3 推定为月心遭遇，1 与 4 的细分和 3 的触发条件待作者确认）、`v0` 列缺陷与按需读取方法。结论是数据集保留为 ADR 0055 第七类外部对照索引，不接入轨道库。`scripts/probe_llnl_cislunar_orbit.py` 的停算码提示与 docstring 同步改为实测口径。(#807)
- **dragonfly 族起链路径与可实现性研究**：新增 `docs/plans/dragonfly-family-feasibility.md` 与可复跑诊断 `scripts/diagnose_dragonfly_branch.py`。沿地月 L2 Halo 族定位两处非平凡乘子对辐角 120 度的 1:3 自共振，固定 x0 的三维全周期 PAL 在共振点不能离开平凡族，振幅参数化打靶取得的 3T 分支只在小振幅窗口命中 dragonfly 标签。结论是不把 `DRAGONFLY` 接入 `orbit_family_generation`，不改 ADR 0042 判据，不新增请求模型字段。(#865)
- **分区与制图域中文术语统一**：fate 的中文统一为宿命，五个解析区域的中文名定为地球区域、地月区域（内部再分地月内带与地月外带）、环月区域、月外区域、日心区域，五省与省级不再使用。`GLOSSARY.md` 新增制图与宿命一节，收录宿命、宿命图、制图域、五区分类、ADS 叶与基础格，命运多项式流更名为宿命多项式流。当前代码注释、API 模型描述、教程、脚本与测试中的措辞同步。制图域代码值改长名另见 #856 的后续工作。(#856)
- **三维 DRO 前提的第二套参数化复核**：新增 `scripts/verify_dro3d_vertical_critical_alt.py`，换质量参数、延拓变量与判据重扫平面 DRO 族。质量参数取 DE440 的 0.012150584394709708 与 0.01215，后者是 #847 任务要求给出的四位有效数字档。延拓变量取整周期轨迹上测得的近月点 x，判据只取单值矩阵面外块特征值的模是否离开单位圆。两个质量参数下两侧各 100 条成员、199 条去重成员，覆盖近月点 x 0.296886 到 0.979854 与振幅 3 074 到 393 068 km，近月端止于成员预算，距月心 x 约 0.008 DU，结论只作用于该覆盖范围。穿越 0 处、跳支区间 0 个、正值成员 0 条，最近临界距离 2.34e-2 与 4.03e-2，两端尾段单调减小。结论追加进 `.out-of-scope/three-dimensional-dro.md` 作为第二条独立证据，脚本不进 pytest 与 CI。(#847)
- **环面族维数的两参数表述修正**：`docs/adr/0063-invariant-torus-construction.md` 追加第三阶段可行性核查修订，记录固定种子轨道下一维频闪不变曲线的解族只有一维、面内振幅是被奴役量、双钉扎残差随网格加密只缓慢下降，17 点上的平台不是该网格的频带截断误差、两个中心对辐角不可通约四条证据，原决策 3 的两参数族表述按此修订，历史结论不改写。新增 `.out-of-scope/torus-two-amplitude-1d-curve.md`，登记一维曲线双振幅请求的拒绝理由、复算入口与复核路径，并指向另开的三维环面路线设计单 #871。`construction.py`、`continuation.py` 与 `tests/algorithm/torus/` 的说明同步改为一维解族口径，说明其余中心对不贡献独立族参数。ADR 0063 的状态行与 `docs/adr/README.md` 索引同步标注第三阶段修订。二维环面构造与族延拓口径不变。(#868)

### TEST
- **HJB 动力学的测试与注释改用有出处的地月质量比**：`e2m2e-hjb-dynamics` 的单元测试常量、对拍常量与 doc 注释不再固定四位有效数字近似 0.01215，改用 DE421 的 0.012150585350562453（与 `constants.toml` 的默认地月质量比同源），注释写明取值依据；对拍参数化覆盖 DE421 地月值与非地月的 0.1、0.3。#847 复核脚本与 `.out-of-scope/three-dimensional-dro.md` 中作为独立档位保留的 0.01215 注明其等价于 DE421/DE440 地月质量比的四位有效数字截断。生产路径无行为变化。(#855)

## [5.9.12] - 2026-11-04

### BREAKING
- **发行渠道改为 Jihulab 内部包仓库，PyPI 公开发布撤回并归档，许可证改为内部专有**：e2m2e 不再向公开 PyPI 发布，wheel 改由 tag 触发的 CI 构建并上传到项目级 PyPI 包仓库 `https://jihulab.com/api/v4/projects/383769/packages/pypi`，安装方需要 Jihulab 令牌，`pip install e2m2e` 在公开索引上不再解析出新版本。PyPI 上 3.1.11 至 5.9.11 共 46 个版本的文件已删除并归档项目，名称保留但禁止再上传，已下载的副本按发布时的 Apache-2.0 授权继续有效。仓库许可证换成内部专有条款，`pyproject.toml` 与 `Cargo.toml` 的 `license` 改为 `LicenseRef-Proprietary`，workspace 加 `publish = false`，`NOTICE` 补 e2m2e 本体许可与 ToolboxLS 组件声明，wheel 随附该 crate 的许可全文。CI 放行 `vX.Y.Z` tag 并新增版本校验、双平台构建与上传作业，本地补发用 `make dist` 与 `make publish`，只发 wheel 不发 sdist，平台为 linux x86_64 与 windows x86_64，aarch64 因缺 arm64 runner 停发。README、`docs/install.rst`、新增的 `docs/release.rst` 与 `CONTRIBUTING.md` 的贡献授权口径同步改写。本版含三条破坏性变更而版本号取 patch 位，理由是本版同时切换发行渠道，安装必须显式指定索引与版本，公开索引上已无任何版本可供自动升级。(ADR 0065, !868)
- **DPO 轨道设计改从主族单圈分支行走并收窄振幅域**：`design_dpo` 的标准种子原为双圈解，族行走从小振幅端就沿多圈分支收敛，20000 km（DPO 请求默认振幅）返回 7 圈轨道（周期约 23.3 天），21000 与 22000 km 分别返回 3 圈与 4 圈。种子换为主族单圈成员（x0=0.96181641，振幅约 10007 km），修正后按整周期绕月圈数拒绝多圈解，按周期相对初猜的突变拒绝同一 x0 的另一条单圈分支，族行走遇拒绝退半步重试并允许步长增长。20000 km 现在返回单圈主族成员，周期约 3.33 天。主族单圈分支的自然参数延拓给出振幅折叠极值 27752 km（x0=0.856949，近月点 5186 km，周期 9.25 天），`design_orbit` 的 DPO 振幅上界从 110000 km 收窄到 27000 km。族行走在 27500 km 仍收敛，但默认两圈的星历修正在那里不收敛（残差 2.869e1 km），27000 km 两圈 14.32 天 169 秒收敛，`valid_ranges` 同源报告，越界请求在校验层确定性拒绝。`design_orbit` 的 DPO 默认时长从一年改为两圈，由算法层按修正后的单圈周期折算（20000 km 约 6.7 天），超过两圈的请求在参数层确定性拒绝并报出该成员的单圈周期与时长上限。segmented 修正的正规方程规模随圈数立方增长，一年默认在默认振幅下对应 110 圈、7040 个节点，实测一小时未完成。新增 `tests/algorithm/family/test_dpo_principal_branch.py` 钉住 20000 km 与近上界 27500 km 的分支选择与收敛，`tests/algorithm/design/test_design_orbit_smoke.py` 与 `tests/algorithm/design/test_dpo_duration_budget.py` 覆盖默认请求的端到端收敛与时长边界，`test_facade.py` 覆盖超限请求的 INVALID_PARAMS 翻译，`scripts/verify_dpo_design_envelope.py` 可复跑 20000、27000 与 27500 三点。ADR 0061 追加修订。(ADR 0061, #841)
- **DRO 星历修正的长期有界性判定与振幅包络上调**：DRO 的 two_level 最大迭代数从 80 提高到 150，200000 km 在默认一年 duration 下由 80 次未收敛变为 109 次收敛，位置残差 1.795e-2 km。公开轨道设计振幅上界从 150000 km 提高到 200000 km，`valid_ranges` 与请求校验同步。150000 到 200000 km、5000 km 步长的标定显示 175000 到 200000 km 的一年星历有界，150000 到 170000 km 属于逃逸带，150000 km 默认设计一年外推后地心距 1.644e7 km、速度 3.360 km/s，容差收紧到 1e-3 仍逃逸。新增 DRO 长期星历有界性判定：星历月距最大值超过设计振幅 3 倍时把结果状态置 DIVERGED、cause 置 DIVERGENCE_DETECTED，propagation 阶段同步为 DIVERGED，并发 UserWarning，工具面响应携带失败状态，修正残差达标不再视为长期星历可用的充分条件。160000 km 的长期传播积分失败改为抛 `DesignNotConvergedError`，cause 为 INTEGRATION_FAILED，扩展缺失仍按原类型报错。新增 `scripts/calibrate_dro_design_envelope.py`，记录每个振幅的 CR3BP 初值与修正后首状态，重复计算时按记录传播核验。ADR 0061 追加修订。(ADR 0061, #840)

### FEAT
- **稳定性与分岔的内部能力恢复，谱运算收敛为单一实现**：新增算法层内部模块 `e2m2e/algorithm/stability.py`，提供 `summarize_spectrum`（六个特征值组织成三对、稳定性指数 ν、稳定类型与到最近临界事件的距离）与 `locate_family_critical_points`（沿族跟踪 ν 轨迹、三类穿越判据、二分精化、跳支与失败分档）。平面 CR3BP 的 ν 由辛块迹的精确等式给出，通用路径按特征值倒数配对，平凡对由特征向量对流动方向与族切向的投影判别。`algorithm/proximity/floquet_modes.py` 的谱分类与报错、`algorithm/family/resonant_branch.py` 的乘子配对、`algorithm/family/orbits/period_doubling.py` 的乘子距离计算改用共享实现，`scripts/calibrate_dro3d_vertical_critical.py` 删除自含的谱计算、跟踪、判据、精化与扫描函数，标定输出与改动前逐字节一致。接口面与 `valid_ranges` 不变，稳定性与临界事件的闭值集不进跨边界契约。(ADR 0043, #846)
- **不变环面族伪弧长延拓与平面双中心对种子的面内规范（第二阶段）**：`e2m2e/algorithm/torus/` 补齐两项行为。构造侧把谱筛选提取为内部 `_center_directions`（法向中心对、恰一个其余候选时的面内中心对、候选总数），新增面内振幅规范行钉住未选中心方向的一阶余弦投影，平面 DRO 双中心对种子不再丢弃面内方向而真实收敛（1e-4、17 点：不变性残差 1.0e-12、共轭 1.2e-11、旋转数钉法向对辐角差 1.8e-6）。修复线性种子参数化相位：位置部分纯虚的特征向量使种子与慢相位规范差四分之一圈，钉扎锚落在解的近零偏离相位，最小二乘把差额堆进带边 k=(N−1)/2 模并落在 rho = π/2 − α/((N−1)/2) 的振幅无关伪吸引子，种子整体转相后消除。牛顿迭代数与残差历史跨锚刷新与振幅阶梯累计。`construct_invariant_torus` 新增 `growth_direction` 关键字，默认 `normal` 行为不变，`in_plane` 构造面内族种子。延拓侧新增 `continue_invariant_torus(seed, orbit, ...)` 自持伪弧长延拓，参数行替换为弧长约束复用同一份牛顿内核与结果收尾，族切向取删除参数行后保留规范行的最小右奇异向量并以谱隙 σ₋₂ ≥ 10·σ₋₁ 判唯一族方向。rho 贴近 m/k·2π 时自动追加共振流规范行钉住该阶（含倍频）流方向零化模式，谱隙仍不足时按末切向跃过 KAM 碎裂带且落点仍须达同容差。修正失败步长减半至最小步长，成功步迭代不超过 5 放大 1.25 倍、不少于 12 减半，目标旋转数按连续未取模值判定，延拓按种子乘子辐角跟随族，失败保留全部已接受成员。实测修正计划前提：3:8 共振（rho = 3π/4）在 DRO 面内族区间上，法向族扭转 rho ≈ α + 18.6·A² 且 17、33 点网格分别止于 rho 1.4206、1.4355，任何网格不可达。标准种子面内族到振幅约 0.113 才达共振，该处间隙宽于直线跃步（跃步 5e-3 至 0.15 均停在 1.7e-7 至 2.4e-5 平台）。共振邻接种子（x0=0.8090，面内辐角共振上方 0.0017 rad）在振幅 0.017 处穿越，65 点走行 137 成员到达 3π/4 − 0.05，成员 29 与 30（rho 2.356305、2.356175，inv 1.7e-12、6.95e-10）严格夹住共振，共振后成员 40 周期长弧距离 1.729e-11，退出码 0。复算入口 `scripts/calibrate_torus_continuation.py`。(ADR 0063 修订, #842)
- **Floquet 投影因子生产路径与注入式使用**：`algorithm/proximity/floquet_modes.py` 新增 `dual_basis`（对偶基表，逐历元模态基之逆，把偏差分解到模态坐标的机械算子表，控制律无关）、`modal_basis_at`（任意时刻在线重构模态基）、`invert_modal_basis`（求逆与乘积校验的共用守卫）与 `build_nominal_orbit`（把基表与对偶基表按 CR3BP 会合系无量纲口径注入 `NominalOrbit` 可选字段，运行时做相位原点一致性校验：历元须为模态采样网格的整数周期平移，违反抛 `FloquetModeError`，模态网格须等间距且有限）。站保 `target_point` 新增 Floquet 投影目标点律（Gómez vol I §8.2.3 方法学：漂移模态坐标清零的最小范数 Δv，速度分块相对全行退化且漂移坐标非零时确定性报错）、会合系口径的 `SynodicNominalView` 视图协议与两种模态量来源（注入表查表 `InjectedModalSource`、在线数值投影 `OnlineModalSource`），来源显式注入，既有严格、宽松两律与特征点律零改动。对偶基第 5 行（漂移对偶行，即有界子空间法向量的逐历元推广）T 周期，注入表按模 T 回卷查表，表历元平移整数周期不改查表结果，切向行跨圈由来源按带符号每圈增长系数（漂移列一周期沿单位切向的增量）修正，跨圈查表与在线重算一致。2:1 地月 DRO 上注入表与在线数值投影在表节点一致（1e-8 量级，积分容差口径），非节点查表误差按二阶收敛（101 对 301 网格误差比约 9），两种来源的端到端 Δv 序列一致（含跨两周期回卷节点）。`NominalOrbit` 容器不动：字段形状、默认值与 `state_at` 行为不变，`design_orbit` 产物不自动填充。trajectory 模块 docstring 残留的“FR1 预计算”旧声称收窄，`.out-of-scope/nominal-orbit-floquet-precompute.md` 追加复核结论小节，ADR 0015 追加 2026-10-31 修订，`CONTEXT.md` 增投影因子、对偶基表、相位原点、标称轨道、标称轨道视图五条术语。(#843)
- **二维不变环面频闪构造（最小口径第一阶段）**：新增 `e2m2e/algorithm/torus/`，构造入口 `construct_invariant_torus(orbit, amplitude, ...)` 以种子周期为频闪周期求解不变闭曲线与旋转数：未知量为奇数相位网格上的曲线采样加旋转数（偶数网格的 Nyquist 模不可一致旋转），不变性条件在两倍过采样相位上配点并以超定最小二乘钉住高次模，配振幅钉扎、慢相位参数化规范与快相位切片规范，求解用高斯牛顿加 Armijo 回溯线搜索（双中心对种子按未规范方向数丢弃最小奇异方向）并沿振幅同伦阶梯（从 1e-4 起 1.25 倍逐级热启动）。中心乘子对按谱自动选取（单中心对直接采用，平面种子按法向支撑判别，不可判确定性报错），输出含第二周期（T·2π/ρ 换算物理时间）、中心乘子、振幅、共轭性残差与残差历史，不可行以状态三元组如实报告并在消息中附终止旋转数与最邻近低阶共振。配套诊断 `invariance_residual`、`conjugacy_residual`、`torus_long_time_distance` 与带限插值 `evaluate_torus_curve` 独立可调用。L2 Halo 种子实测：振幅 1.5e-4 处不变性残差 6.4e-11、零振幅极限旋转数与中心对辐角差 6e-8。网格随振幅匹配时 17 点覆盖到 1e-2 量级、33 点达到论文法向振幅 0.031（残差 9.4e-11、共轭残差 2.0e-9），复算入口 `scripts/calibrate_invariant_torus.py`。平面 DRO 的双中心对形态仍需面内振幅规范（丢弃未规范方向后振幅塌缩），归第二阶段振幅延拓。(ADR 0063, #842)
- **L2 南 Halo 族乘子合并定位**：新增 `algorithm/family/resonant_branch.locate_halo_multiplier_merges` 与公开判别函数 `classify_multiplier_pairs`，沿族逐成员计算单值矩阵，按特征向量与流方向、族切向的投影显式判别平凡乘子对，连续跟踪非平凡对的稳定性指数 ν，记录 ν 跨越 +2 与 −2 的成员并用固定 x0 微分修正二分精化，返回 `HaloMergeScan`（全部 ±1 事件、逐成员乘子轨迹、共振点或未命中原因）。默认种子行走 326 个成员，定位到成员 95 至 97、162、254 的 4 个 −1 合并与成员 138 至 139 的 1 个 +1 合并。乘子过 +1 处的临界特征向量收敛到流方向，增广零空间没有反对称分量，按不静默落回平凡族的纪律不构造共振点。合并附近的反对称解通路经长走连接平面段而非 butterfly 分支，更深 NRHO 段的行走仍是开放问题。`scripts/calibrate_l2_butterfly_bifurcation.py` 复算并打印事件、轨迹与未命中证据。接口层与工具面零改动。(#825)
- **力配置与传播原点的一致性守卫**：`ForceModel.from_config` 新增校验，`PointMassGravity`、`DragModel` 与 `RelativisticCorrection.central_body` 必须取传播原点，`ThirdBodyGravity` 与 `IndirectTerm` 必须取非原点天体，违反时抛 `ValueError`，经传输层翻译为 `INVALID_PARAMS`。此前地心传播里写 `ThirdBodyGravity(EARTH)` 会让地球引力算两遍，写 `PointMassGravity(MOON)` 会把月球引力常数作用在地心相对位置上，两者都静默返回 `CONVERGED` 的错误轨迹。`CONTEXT.md` 增传播原点术语，`.out-of-scope/propagation-central-body-config.md` 记录已知边界的关闭与复核结论。(#845)
- **LVLH 参考体选项与角动量符号约定**：`LVLHAxes` 增加 `reference` 与 `mu` 构造参数，`to_lvlh` 与 `from_lvlh` 增加 `reference` 关键字，可选地月质心、主天体（地球）、次天体（月球）三种参考体。参考体只改变径向与法向的方向，不改变相对状态的参考原点。默认双质心，现有输出逐位不变。坐标层新增公共函数 `reference_body_position` 与 `lvlh_basis`，`LVLHAxes` 与相对运动层共用同一份基构造与退化阈值，proximity 层退化态从产出 NaN 改为抛 `ValueError`。法向用会合速度。实测 2:1 DRO 上双质心会合角动量在 t/T 约 0.21 与 0.79 过零，月心会合角动量与月心惯性角动量全程为负。默认双质心 LVLH 在该轨道上于角动量过零处基矢翻转，大 DRO 的公里级编队几何应显式选月心参考体。周期内 25 点采样回归固定 h1 的过零位置与 h2、h3 的符号，月心 LVLH 的切向基础解初值与杨驰航等 2023 航空学报式(13) 逐分量对照，最大残差 2.0e-4，容差 1e-3。非双质心参考体按 CR3BP 会合系常数计算，只适用于会合系状态，星历目标保持双质心默认。工具面不变。(ADR 0062, #834)
- **DRO 振幅包络按族生成与轨道设计分开标定**：`orbit_family_generation` 的 DRO 振幅域从 1737 到 110000 km 放宽到 1737 到 480000 km，覆盖 18 到 27.3 天的族成员，族生成窗口 475000 到 485000 km 的成员闭合误差约 5e-11。`design_orbit` 的 DRO 振幅域从 1737 到 110000 km 放宽到 1737 到 150000 km，150000 km 在默认一年 duration 下可完成星历修正。设计上界随后由 #840 提高到 200000 km。两层不再要求共用同一个振幅常量，`valid_ranges` 的 `design_orbit.DRO.amplitude` 与 `family_generation_ranges.DRO` 分别报告两个上限，DPO 维持 110000 km。设计上界随后由 #841 收窄到 27000 km。删除 `design_orbit` 算法层没有调用点的 `_validate_params`，请求模型成为唯一校验来源。ADR 0061 记录标定数据与边界理由，`CONTEXT.md` 增族生成振幅包络与轨道设计振幅包络两条术语，诊断脚本 `scripts/verify_dro_amplitude_envelope.py` 可复跑 200000 km 的星历路径。(ADR 0061, #838)
- **CR3BP 多项式流支持段常值连续推力**：`crates/e2m2e-dyn/src/polynomial_flow.rs` 新增 `propagate_cr3bp_da_with_thrust`，在 CR3BP 运动方程右端项的加速度三分量上各加一个段常值连续推力加速度，方向按会合系分量给出，单位与 CR3BP 无量纲加速度一致，固定步长 RK4 与事件循环不变，原 `propagate_cr3bp_da` 保留签名并以零推力委托新函数。这项能力用于低推力转移的 DA 腿映射：窗口筛选与微分修正可直接复用本仓库多项式流的分段积分、截断阶管理与一致半径工具，不必在仓库外另维护一套带推力的 DA 传播。零推力调用的时刻、名义状态、多项式系数与步数同改动前实现逐位相等，Python 行为测试以改动前 master 构建的位模式为冻结基准。Rust 测试覆盖四条验收：零推力逐位一致，常值项与同推力 f64 固定步长 RK4 一致，一阶系数与中心差分一致，二阶系数与有限差分 Hessian 抽查一致。Python 侧 `propagate_cr3bp_da_py` 增可选关键字 `thrust`，缺省零向量，给定时校验长度必须为 3 且各分量有限，违者抛 `ValueError`。原生 ABI 升至 v32。(#831)
- **周期轨道邻域相对运动的 Floquet 模态基础解集与有界性判据**：新增 `e2m2e/algorithm/proximity/floquet_modes.py` 与构造入口 `floquet_modes(orbit, dynamics, times=None)`，输入带周期的周期轨道与 CR3BP 动力学，返回单值矩阵特征值分类（切向约当链、面内与法向各一对单位模共轭复对）、六个模态基础解在指定网格上的采样、有界子空间法向量 n（相对运动长期有界的充要线性约束 n·x(t₀)=0）。切向方向用解析相位方向 ẋ(t₀) 把关（亏损平凡对在数值特征分解下分裂为 1±1e-6 量级的近实对），双曲对与退化结构确定性报 `FloquetModeError`，不静默返回部分结果。模块只支持平面周期轨道，面内与法向的归属按单值矩阵的分块结构确定（面内 4×4 块与 z-vz 块分别特征分解），三维轨道按跨块耦合确定性报错。2:1 地月 DRO 复现成员（月心近侧穿越 −0.192 LU、周期 14.75 d）上特征值与论文值（杨驰航等，航空学报 2023）前三位小数一致。按 ADR 0055 论文数值属结果性对照，进 docstring 不进断言，断言一律按物理定义（变分方程 RLM 对拍、周期化闭合、有界性方向验证）。仅算法层暴露，Facade 与工具面无变化，`CONTEXT.md` 增邻域相对运动术语（#832）。
- **间接低推力单打靶与可替换末端坐标**：`crates/e2m2e-integrators/src/indirect.rs` 新增固定质量、固定时间和 sigmoid 平滑燃料问题的状态协态传播，可选积分 `12 x 12` 变分矩阵，输出末态对初始协态的雅可比。提供 CR3BP 纯 Rust 动力学入口和通用自然加速度回调，回调同时返回加速度及其对位置、速度的雅可比。`algorithm/transfer/indirect_shooting.py` 新增阻尼最小二乘与回溯线搜索编排，支持笛卡尔和调用方注入的局部坐标残差、周期角最短差与独立物理验收，传播或坐标失败不记作收敛。`normal_form.coord_trans` 新增 qiao 约定的完整 `(I1, theta1, I2, theta2, I3, theta3)` 双向映射及奇异性检查，既有混合 `(q1, p1, I2, theta2, I3, theta3)` 接口与角定义保持不变。原生 ABI 升至 v31，新增行为测试覆盖变分雅可比、无自然场交会、坐标等价、根数往返和失败状态。
- **伪弧长延拓抽取共享数值内核，补上多圈闭合与三维非对称两类问题形状**：Rust 侧把平面全周期 PAL 中与维数无关的机器（传播与残差求值、相位规范、SVD 切向量、阻尼最小二乘牛顿、线搜索、步长收缩、秩诊断）抽成 `pal_core` 共享内核，问题形状由分量选择、缩放与闭合圈数参数化（ADR 0060）。`planar_full_period_pal_py` 增可选 `n_revolutions`（默认 1，既有调用与数值行为不变），闭合残差在 n·T 上求值、成员周期报告闭合周期 n·T。算法层平面适配器 `generate_planar_periodic_family` 对应增 `closure_revolutions`。新增 `spatial_full_period_pal_py` 与 `SpatialPalRustResult` 承载六分量闭合的三维非对称全周期形态（ABI 升 v30）。新增 `algorithm/family/resonant_branch` 分岔起链能力：沿平凡族二分定位 n 圈共振成员（非平凡复数乘子对辐角命中 360/n 度），沿共振平面 deflection 精化取振幅最大种子后交 PAL 行走，非平凡性与临界偏差显式校验。库内标定月心 DRO 族五周期共振点为 x0=0.900664、T=1.263943 TU，起链分岔支成员闭合残差不超过 1.1e-9 且单圈不闭合，`scripts/calibrate_dro_5rev_resonance.py` 可复算。接口层零改动，butterfly 不进工具面（#820）
- **地月 L2 两类周期倍化轨道族（8 字形与 0 形）的生成能力接入算法层与工具面**：新增 `e2m2e/algorithm/family/orbits/period_doubling.py`，沿 L2 halo 族自动定位周期倍化分岔，三条判据在同一成员上一致：Broucke 图 f = 2 + β − 2α 归零、2T 闭合雅可比对称扇区子块扣除族切向恒零核后的最小奇异值归零、单值矩阵乘子过负一。0 形族分岔定位值与高精度复算值 1.109352298816 差 3e-11，8 字形族分岔定位值 1.011829 与 Grebow 2006 表 3.13 四位小数文献值一致到舍入量级。从分岔成员沿负一特征向量 deflection 起链，复用共享全周期 PAL 内核（ADR 0060，n_revolutions=2）伪弧长行走，成员统一存为最大 x 的垂直 y=0 穿越点形态，闭合残差小于 1e-9。两族以 FIGURE_EIGHT/RING 进入既有 `orbit_family_generation` 工具面（族参数为成员最大 x 垂直穿越点 x 坐标的窗口，km，包络自分岔到已验证段末端），族名闭值进 `OrbitFamilyType` 与 `RECORD_ORBIT_FAMILIES`（ADR 0044 术语登记），`CONTEXT.md` 增周期倍化族术语，ADR 0060 追加工具面准入修订。8 字形族与 Grebow 表 3.13 十行逐行对照达标（z0、ydot0、周期最大偏差 1.1e-3，容差 5e-3），对照脚本 `scripts/compare_grebow_table_3_13.py` 可复跑。几何口径如实记录：0 形族有限振幅成员每周期 2 次垂直加 2 次斜 y=0 穿越，`classify_orbit` 实测为 halo 或 axial 标签而非 butterfly，分类穿越判据不改，族名闭值与几何标签并存（期望集按实测口径登记，冲突只告警不失败）。(#821)

### FIX
- **间接打靶末步验收与非线性变分验证**：`solve_indirect_shooting` 在迭代预算耗尽时补做最后一次物理验收，末步满足容差不再误报为达到迭代上限，并补齐返回的末端协态。传播失败、坐标失败、雅可比奇异和线搜索失败仍保留原状态，不被最终验收覆盖。Rust 测试新增 CR3BP 全部六个初始协态分量的中心差分验证，并隔离带变分与不带变分传播的自适应步长差异。
- **MGA 链精化的后验闸门对非收敛结束同样生效**：`refine_mga_chain` 此前只在 SLSQP 报成功时复核 flyby 等模原始差与转角越限，非收敛结束直接透传求解器退出码，于是把 `min_flyby_pericenter_km` 抬到不可达时，默认 `maxiter=200` 先用完迭代次数，结果报 `MAX_ITERATIONS`，而末点等模原始差约 0.61 km/s、转角越限约 0.95 rad，实际已远离可行解。现在闸门对任何结束状态都按末点复核，末点过不了闸门一律判 `(INFEASIBLE, CONSTRAINT_VIOLATION)`，消息附求解器退出码与实测残差，与同框架的 Sims-Flanagan 实例口径一致。Lambert 无解的惩罚评估由评估对象上的显式标记识别，同样归入不可行，不再可能落到 `MAX_ITERATIONS` 或 `CONVERGED`。`MAX_ITERATIONS` 只留给末点已满足 flyby 约束、仅因迭代预算耗尽未达目标容差的情形，默认 `maxiter` 与闸门阈值都不变。(#814)
- **RO 族生成在 Windows 上恢复收敛**：族生成修正链原先把修正容差硬编码为 `1e-12`、停滞阈值硬编码为 `1e-14`，修正迭代内积分直接沿用调用方的研究级 `Context.rtol`（生产默认 `1e-12`），判据因此落在积分噪声末位。2:1 RO 种子修正的第 3 轮残差约 `1.9e-12` 仍高于容差，而修正量约 `3e-15` 已低于停滞阈值，内核在残差还能继续下降时判停，生产默认参数下 `design_ro_family(2, 1, ...)` 在 Windows 上返回 `STAGNATED` 且零成员。现在 RO 修正链按 Python `DifferentialCorrection` 已记录的噪声间隔规则把收敛容差取迭代内积分容差的 100 倍，默认参数下迭代内积分容差 `1e-12`、收敛容差 `1e-10`，停滞阈值对齐 Python RO 族行走先例的 `1e-16`，族折返点附近仍在产生有效残差下降的小修正不再被提前判停。其余族的修正容差与停滞阈值保持原口径，族内成员 `1e-6` 与统一结果契约 `1e-8` 的闭合误差口径不变。(#816)

### DEP
- **仓库迁移 Jihulab，资产与 CI 完全脱离 GitHub**：代码与 issue 的权威地址改为 `https://jihulab.com/cislunarspace/e2m2e`，issue 与 MR 编号沿用迁移前的编号。CSPICE 编译包、SPICE 内核、calcephpy 预编译 wheel 与 CR3BP 基线数据集 zip 全部迁入公开资产项目 `cislunarspace/e2m2e-assets` 的 generic 包仓库（`cspice/v1`、`kernels/v1`、`calcephpy/v1`、`data-baseline/5.9.0`，匿名可下载），`scripts/download_cspice.py` 与 `scripts/download_kernels.py` 改指向该包仓库，鉴权通道改为可选的 `JIHULAB_TOKEN` 与 `CI_JOB_TOKEN`，`pyproject.toml` 的 calcephpy wheel 直链与 `uv.lock` 同步重锁。`cspice-rs` 与 `cspice-rs-sys` 的 git 依赖切到 Jihulab 镜像，tag v0.1.1 与原地址逐位一致。CI 由 GitHub Actions 迁移为 `.gitlab-ci.yml` 的 `lint`、`typecheck`、`rust-test-windows` 与 `pages` 四个作业，issue 与 MR 模板迁至 `.gitlab/`，`.github/` 删除。迁移当轮没有 tag 触发的构建与上传作业，发版以本地构建补位，这部分随后由 ADR 0065 补齐。工作状态由 GitHub Project 改为 `status::*` 与 `priority::*` scoped labels，issue 操作统一走 `glab`。在线文档站变更为 `https://e2m2e-629edf.pages.jihulab.net`。从 GitHub Release 下载基线数据集或内核的调用方改从包仓库下载，入口见 README 安装节。(ADR 0064, #853)

### DOC
- **写作要求与编码准则同步为标准原文**：`AGENTS.md` 的写作要求与编码准则两节按标准原文重新同步，更新四处较旧的措辞。(#855)
- **`docs/agents` 配置的术语统一为“任务要求”**：`docs/agents/issue-tracker.md`、`docs/agents/triage-labels.md`、`AGENTS.md` 的 Agent skills 节把任务要求义的“规格”改为“任务要求”，与标准中同一概念全文只用一个词的口径一致。(#855)
- **评论 AI 标记移到末行并写明 harness 与模型**：`docs/agents/issue-tracker.md` 与 `AGENTS.md` 的 AI 标记规则从评论首行的 `[AI Generated]` 标签改为末行注明 harness 与模型，issue 与 PR 的标题前缀不变，与技能仓库的统一约定一致。(#855)
- **决策记录：相对运动不设任务级工具，`relative_motion` 占位归属落定为算法层能力**：`e2m2e.algorithm.proximity` 保持算法层定位，进程内调用方直接 import 使用，CLI、MCP、GUI sidecar 不设对应工具。拒绝理由、复议条件与触发条件记在 `.out-of-scope/relative-motion-tool-face.md`，ADR 0043 追加修订小节同步决策 4 留待的占位归属。本版无行为变化，接口面与工具清单不变。(ADR 0043, #835)
- **`FloquetPair.a` 的单位化说明修正**：`algorithm/proximity/floquet_modes.py` 中 `FloquetPair.a` 的说明由实部向量取单位范数改为复特征向量整体单位化后取实部，最大模分量旋为正实的口径不变。仅 docstring 一行，无行为变化。(#851)
- **ADR 0043 至 0060 的表达、标点与段落折行统一**：18 篇中文 ADR 正文改为一段一行，清理破折号、分号、箭头与叙述性加粗，测试结果统一写通过，章节引用改为第 N 节写法。0048 的五个英文修订小节按中文书写约定译出，0057 至 0060 的元信息块改为状态字段式，状态词统一为已采纳，README 索引标题与各篇标题对齐。决策内容、数值、路径与代码片段不变。(#850)

### TEST
- **移除机器强制的测试时间预算门禁**：ADR 0037 决策 1 的单用例 10 秒与单文件 60 秒墙钟预算及其机器实施整体移除，涉及 `tests/time_budget.py` 的会话末审计、`pyproject.toml` 的 `time_budget` 标记、`tests/conftest.py` 的钩子再导出与四处显式覆盖。阈值标定自高性能工作站，慢机上不改动用例内容也会被判超预算，本机 `make test` 因此不能充当发布前门禁。ADR 0037 追加修订记录该废止，决策 2 至 4（真调用最小覆盖、筛选级容差、计算共享）保留，重负载验证仍归 `scripts/` 手工诊断与 benchmark。`CONTEXT.md` 的时间预算术语节与 `AGENTS.md` 的相关条款同步更新，`tests/conftest.py` 的线程池单线程 pin 保留，理由改为避免 xdist 下的超订。(#815)
- **CI 增补 Windows runner 上的 Rust 工作区测试**：CI 新增 `rust-test-windows` 作业（迁移前在 GitHub Actions 的 `ci.yml`，现为 `.gitlab-ci.yml` 的同名作业），在 Windows runner 上按本地 `make test-rust` 的 Windows 分支装配环境，串行执行 `cargo test --workspace -- --test-threads=1`，随推送到 master、合并请求事件与 tag 管道触发。此前唯一的 Rust 测试作业住在只在推 tag 时触发的 release 工作流里，且固定 ubuntu-24.04，平台相关的数值差异在 PR 阶段拦不住（#816 的失败在 Windows 本机稳定复现，同一代码在 ubuntu release run 上却是 success）。装配沿用 Makefile 的口径：`CSPICE_DIR` 由 `scripts/download_cspice.py` 从包仓库的 `cspice/v1` 取得并缓存 `.cspice`，`LIBCLANG_PATH` 固定 `C:/Program Files/LLVM/bin`，`scripts/python_dll_dir.py` 给出的目录注入 `PATH` 供测试 EXE 加载 python DLL。相对 Makefile 有两处必要差异。一是用 GitHub 的 setup-python 动作装 3.13（迁移后由 `.gitlab-ci.yml` 的 PowerShell 安装段替代）并显式设 `PYO3_PYTHON`，只注入 DLL 目录不解决 pyo3 构建脚本的解释器探测，runner 上的 MS Store python3 存根还会抢先解析。二是装配与执行都用 pwsh，runner 上没有 GNU make，且 PATH 需要 Windows 原生的分号语义。检出里没有真实星历内核，作业另跑 `scripts/download_kernels.py` 作为对 Makefile 分支的补充，否则 spice 门控用例静默跳过，作业覆盖变窄。(#822)

## [5.9.11] - 2026-10-16

### DEP
- **calcephpy 升至 5.0.1 并补齐预编译 wheel**：`pyproject.toml` 的声明与 `[tool.uv.sources]` 的 12 条 URL、`uv.lock` 一并从 5.0.0 升到 5.0.1，Windows 与 Linux（x86_64、aarch64）的 Python 3.10 至 3.13 用户继续直拉 `calcephpy-v1` release 的预编译 wheel，不触发现场编译。上游 5.0.1 在 PyPI 只发布 sdist，其包装层 API 与 C 库导出面相对 5.0.0 未变，唯一行为变化是 SPK 段类型 1 与 21 的最大求导阶数由 1 提到 3，本仓只用到段类型 2 与 C 侧固定 order 1 的 `compute_unit`，不受影响。wheel 由 `.github/workflows/calcephpy-wheel.yml` 在改版本号后重新构建发布。(#810)

### CLEANUP
- **README 品牌资产与工具链补齐**：README 新增 `assets/banner.png`，`tools/assets/banner.svg`、`build-assets.mjs`、`package.json`、`package-lock.json`、`README.md`、`logo.png` 构成可复现的品牌位图生成链，同时把 `tools` 接入 `scripts/check_doc_quotes.py` 与其元测试，并登记到 `AGENTS.md`。(#808)
- **LLNL 地月轨迹数据集按需读取探针**：新增 `scripts/probe_llnl_cislunar_orbit.py`，按 `orb_id` 用 HTTP Range 分块读取远端 HDF5，只提取元数据与序列切片，不下载约 8.7 TB 全量数据，并校验帧位、序列名、切片与 `.npz` 输出路径。(#807)

## [5.9.10] - 2026-10-06

### FIX
- **导出契约补齐 `models.__all__` 与 `exceptions` 导出声明**：接口层模型包的包级 `__all__` 补上 7 个已 re-export 的公开模型（`RangeSpec`、`ValidRangesResponse`、`BplaneInfo`、`BplaneTarget`、`DepartureAsymptote`、`ManeuverEvent`、`TransferCandidate`），星号导入不再漏这七个名字。`e2m2e/exceptions.py` 补显式 `__all__` 列出三个公共异常类，与共享内核叶其余模块一致。新增 `tests/_meta/test_export_declarations.py` 钉住共享内核叶的导出声明，以及 models re-export 与 `__all__` 的一致性，漏列会由测试报出。(#797)
- **`geodesy.rs` 的 WGS84 常量接入 constants.toml 生成链**：`crates/e2m2e-forces/src/geodesy.rs` 的 `WGS84_A_KM` 与 `WGS84_F` 原为手写常量（6378.137 与 1/298.257223563），改从 `e2m2e_propagation::constants` 的 `DATUM_WGS84_EARTH_RADIUS_KM` 与 `DATUM_WGS84_EARTH_FLATTENING` 取值，与 `drag.rs` 复用生成常量的既有模式一致。数值逐位不变（toml 存的扁率 0.0033528106647474805 与 1/298.257223563 浮点相等），改 constants.toml 从此能传导到 Rust 测地坐标转换。(#798)
- **转移优化碰撞半径改从 constants.toml 推导**：`DROTRONLPOptimizer` 的 `EARTH_RADIUS_ND` 与 `MOON_RADIUS_ND` 原为手写常数，分母混用 389703 与 384400 两种地月距离口径且月球半径 1738.1 与 toml 口径不一致；现按 `data.constants.bodies` 的天体平均半径除以 `data.templates.CHAR_LENGTH_KM`（DE421 特征长度 384400 km）统一推导。地球半径归一化值由 0.016367 变为 0.016592、月球由 0.004522 变为 0.004520，碰撞判定边界随口径修正有 1.4% 以内的移动，仍属量级守门精度。`tests/_meta/test_data_constant_dependencies.py` 增加两条断言钉住推导来源。(#799)

### CLEANUP
- **Axial 分岔种子备忘改为可失效的纯函数备忘**：`axial_initial_guess` 的模块级 `_bifurcation_cache` 原命中即返回缓存内数组且无失效手段，测试间互相污染；现拆出 `_scan_axial_bifurcation_seed` 承担真实扫描，备忘层在命中与写入两侧都复制状态数组，调用方改不到缓存，并新增 `clear_axial_bifurcation_cache` 供测试隔离强制重算。键 (mu, 平动点) 完备（CR3BP 动力学只由 mu 决定），命中结果与重算逐位等价，语义由 `tests/algorithm/family/test_axial_bifurcation_cache.py` 四项行为测试钉住：不重算、返副本、按键分隔、清空后重算。(#801)
- **normal_form 的 qiao 迁移常量裁决为对齐锚点并收敛重复表**：`normal_form/constants.py` 的整组 qiao 常量（`LU_KM`、`MU`、基频与中心流形参数等）与 constants.toml 的 DE421 口径有意不同（`MU` 1.215058560962404e-2 对 DE421 的 1.2150585350562453e-2），是 qiao 流水线 fixture 逐位校验的对齐锚点，裁决为不接入 loader 并在模块头注释写明理由与改值须同步的断言。`_ephemeris.py` 复制的共线平动点 γ 表（原注释称避免循环导入，实际 `constants.py` 无反向依赖）收敛为调用 `libration_gamma`，`tests/algorithm/normal_form/test_context.py` 新增两条守护断言：`_lp_state` 与登记 γ 的逐位一致性，以及 BASE_FREQUENCIES 与 L3/L5 中心频率的字面量钉值。(#800)
- **工具子集清单补派生校验与 wsb 缓存返副本**：`mcp_exposed` 元数据新增 `long_running` 标记（`transfer_design`、`orbit_family_generation`、`mission_architecture_search`、`low_thrust_preliminary` 四个分钟级任务标 True），`ToolInfo` 随之暴露该字段。新增 `tests/_meta/test_tool_subset_manifests.py` 断言 `LONG_RUNNING_TOOLS` 与该标记双向一致、`BINARY_FRAME_TOOLS` 名字都是真实工具，facade 面变化时测试先报。`test_wsb_rust_backend.py` 的 Python 参照结果缓存命中后返回 `copy.deepcopy` 副本，调用方拿不到缓存对象，满足昂贵数据函数级返副本的约定。(#805)

### DOC
- **两个 benchmark 脚本的用法示例改用虚拟环境解释器**：`benchmark_lowthrust_analytic_jacobian.py` 与 `benchmark_transfer_search.py` 的 docstring 原建议照抄 `uv run python` 会触发 editable 重建（缺 CSPICE_DIR 时直接构建失败），改为与同目录脚本一致的口径：直接用 `.venv/bin/python`，Windows 为 `.venv\Scripts\python.exe`，并写明勿用 `uv run`。(#803)
- **存量文档按写作要求清理四类标点**：README、CONTEXT、CONTRIBUTING、SECURITY 与 docs 下的教程、示例、安装、首页及 API 索引页按写作要求回改：中文破折号改括号补充或从句，流程箭头（含 CONTEXT 的数学极限记号）改文字表达，中文分号拆为独立句子或改逗号，叙述性加粗去标记改写句子。只动标点与配合标点的措辞，技术事实、数值、命令、代码示例与 rst 结构不变。CHANGELOG 已发布条目、docs/adr 与 docs/plans 的历史基准记录按不可变留档不回溯，docs/agents 配置不在本次范围。目标文件四类标点已清零，`make docs` 零告警构建通过。(#804)

### TEST
- **三处测试纪律修正**：`test_nrho_large_amplitude.py` 的 `time_budget(70)` 补 ADR 0037 理由注释（debug 实测约 29.8 秒，耗时大头是 9:2 大振幅单轨的设计侧近月高二分搜索与单周期传播，70 秒为两倍余量），与其余三处 time_budget 的写法一致。`test_itrf.py` 的无回退负路径用例改为用恒不存在的帧名构造缺失场景，断言改成强制执行（原来在 ITRF93 内核可用时跳过，装齐内核的环境里断言永不执行）。`test_nsga2.py` 删除恒为假的 dummy skipif 装饰器。(#802)

## [5.9.9] - 2026-10-03

### FEAT
- **微分代数原语面：`Da`/`CompiledDa` 与五个 `da_*` 入口**：引入 dace-rs（DACE 2.1 截断 Taylor 多项式的纯 Rust 实现，crates.io 0.1.0）作为 workspace 依赖，经 `e2m2e.integrators` 暴露最小原语面。`da_init_py(order, nvars)` 初始化进程级 DA 上下文，可重复调用；旧 `Da` 对象按代次隔离，跨代次混用会报错，调用方不应跨 `init` 混用对象。`Da.constant`/`Da.variable` 工厂构造多项式，支持与标量双向的四则运算、sin/cos/tan/exp/log/sqrt、powi/powf、系数读写（`cons`/`linear`/`coefficient`/`set_coefficient`/`monomials`/`term_count`）、点求值 `eval`、范数（`norm_inf`/`norm_one`/`norm_power`，p 向量范数要求 p >= 2）与域 `[-1,1]^nv` 上的保守包围 `bound`；`da_vector_invert_py` 做多项式映射求逆（线性部分须非奇异）；`CompiledDa.from_das` 编译共享 Horner 求值树供重复批量求值；`da_truncation_order_py`/`da_set_truncation_order_py` 读写线程截断阶。运算期错误（除零 641、log 非正 647、奇异求逆 642、未初始化 1003 等）映射为 RuntimeError，初始化失败（911）映射为 ValueError。该面是分区判据区间化、CR3BP 多项式流与自动域分裂等后续工单的公共底座，为底层原语，不进 Facade 工具面。Rust 扩展 ABI 版本升至 27。(#784)
- **带不确定度的分区区域分类 `spatiography_interval_classify`**：新增区间化分区诊断工具，输入标称 6 维会合系状态加各分量半宽的对角盒，输出带界的分区判定。判据链（瞬时地心距、月心距、osculating 半长轴、Jacobi 常数）在标称点按截断阶 Taylor 多项式展开（复用 #784 的微分代数原语，不新增 Rust 设施），经保守包围得区间后与分带阈值及 C1–C5 临界值比较；分带输出 possible（区间可能触及的分区）与 certain（区间整体落入的分区）双标签，Hill 拓扑 Case 给区间下界与上界，被区间严格跨越的临界 Jacobi 值在 `ambiguous_critical_values` 显式列出。包围口径是 k 阶截断多项式的保守包围而非解析函数的验证性包围，截断余项 O(|h|^(k+1))，半宽越小包围越紧；`truncation_order` 缺省 3、可调 1–12。半长轴分母整盒非正（全部逃逸）时 a 为无穷且不分带，与点版对非有限 a 跳过分带的语义一致；分母区间跨 0 时 a 上界无界。`half_widths` 全零时退化为点判定，与 `spatiography_classify` 逐位一致。算法层入口 `e2m2e.algorithm.spatiography.classify_state_interval` 与分带、Case 两个区间化子函数同步开放；进程内经 `Facade().spatiography.spatiography_interval_classify` 调用，MCP、CLI 与 sidecar 自动派生。(#785)
- **自动域分裂入口 `da_ads_split` 与 `AdsLeaf`/`AdsResult`**：dace-rs 升至 crates.io 0.2.0，其新增的 ADS（自动域分裂）驱动器经 `e2m2e.integrators` 薄封装为可编排入口：调用方给变量盒 `domain`、映射回调 `func` 与分裂配置，递归二分与逐子盒重展开全部在 Rust 内完成，分裂判据与驱动本体住上游 `ads` 模块，不重实现。参数与上游 `AdsConfig` 一一对应：`tolerances` 逐目标分量必填（正有限）；`tolerance_kind` 缺省 `absolute`（判据 `hi - lo <= tol`），可选 `relative`（`hi - lo <= tol * max(|lo|, |hi|)`）；`targets` 缺省全部分量；`max_splits_per_var` 缺省 32（0 禁止分裂）；`max_leaves` 缺省 1024，与上游缺省一致。回调契约：收到的 `Da` 已代换到当前子盒（`x_i = c_i + h_i * variable(i+1)`），必须由这些输入构造并返回 `Da` 列表，返回空列表报 RuntimeError（code 650）；回调抛出的 Python 异常原样穿透，类别不吞。返回 `AdsResult`（`leaves`/`splits_per_var`/`met_leaves`），每叶 `AdsLeaf` 给子盒中心、半宽、子盒单位变量上的重展开多项式、逐分量保守包围与 `met` 标记；叶序确定性（下半盒优先深度优先），预算或方向上限触顶的叶子显式 `met=False`，不谎报达标。驱动期间释放 GIL，每次子盒重展开回调时重新获取。Rust 扩展 ABI 版本升至 28。(#787)
- **CR3BP 多项式流（微分代数传播）**：新增 `propagate_cr3bp_da_py`，初值偏差作为 DA 变量做固定步长 RK4 传播，终点状态为 k 阶截断 Taylor 多项式，可与既有 `Da`/`CompiledDa` 原语组合在任意偏差处求值（ADR 0059, #786）

## [5.9.8] - 2026-10-02

### Added
- **文档与代码注释的引号口径落定并补机器门禁**：口径写进 `AGENTS.md`——文档与代码内中文注释、docstring 不得使用直角引号（U+300C/U+300D）与直角单引号（U+300E/U+300F），引用词语统一用弯引号（U+201C/U+201D），嵌套用弯单引号（U+2018/U+2019），同一文件内保持一致。按此清理仓库根文档、`docs/` 下页面（含 ADR）、`.out-of-scope/` 的 md、`e2m2e`/`tests`/`scripts` 的 Python 注释与 `crates` 的 Rust 注释里的直角引号残留，并把中文散文里原有的 ASCII 直引号一并归一为弯引号，能去掉引号的地方改写为无引号表述（代码示例、行内代码与英文原文引述里的 ASCII 引号保持不动）；`AGENTS.md` 规则正文引用被禁字符本身的元引用保留。新增门禁 `scripts/check_doc_quotes.py` 随 `make check` 与 CI 的 lint job 运行，扫描面含根 md 与 `NOTICE`、`docs/`（含 ADR）、`.out-of-scope/`、`e2m2e`/`tests`/`scripts`/`examples` 的 Python、`crates` 的 Rust 与 README，自测住 `tests/_meta/test_check_doc_quotes.py`。(#777)
- **通用多段参数优化框架 `e2m2e.algorithm.transfer.multisegment` 与 MGA 链精化（算法层）**：新增 multisegment 子包，把 Sims-Flanagan 与 MGA 沉淀的共性收拢为通用框架，框架只做问题组装，NLP 求解复用既有后端。组装面为 `evaluate_chain`：逐 leg 前向与后向 pass 到本 leg 匹配点，拼装 6 维连续性残差与归一化雅可比。传播内核 `LegKernel` 逐 leg 独立选档，conic 档只给 mu，星历档再给 EphemerisDynamics；`VariableLayout` 登记决策变量块；`flyby_node_constraints` 承担 flyby 节点的 V∞ 等模等式与转角不等式。跨 leg TOF 的窗口平移灵敏度链补齐星历档下前序 leg TOF 平移本 leg 时间窗的一阶精确项，时间不变动力学下该项恒为零，conic 档跳过该分支。三档解法中的 p=q 档由新增 `solve_square` 承担，Newton 步长回溯加 Broyden 秩一更新，雅可比奇异时报 SINGULAR_JACOBIAN 而非崩溃；minimax 档 `solve_minimax` 以松弛形式经 SLSQP 求解。Sims-Flanagan 单 leg 与多 leg 回迁为框架实例，`_evaluate` 与 `_make_layout` 白盒钩子签名不变，成本函数、段可行域与 flyby 决策变量的转录语义留在原层，对外行为不变；两个 solve() 改走仓库唯一 SLSQP 驱动入口 `nlp_scipy.solve_slsqp`，输入为 `nlp_core.NLPSpec` 问题描述，DRO 的 `solve_with_scipy` 同步重构为委托该入口，行为不变。新增 `refine_mga_chain` 对 MGA 网格候选做连续精化：决策变量为发射历元与逐 leg TOF，节点天体态随历元重查星历，逐 leg 解 short-way Lambert，成功解过后验闸门后重建 MgaCandidate，软失败以状态三元组随 `MgaRefinementResult` 携带。无 api 与 MCP 工具面变化。(ADR 0053, #726)
- **行星际 MGA 连接器与 `mission_architecture_search` 工具**：新增独立任务级工具，对行星际多借力链做纯网格搜索。链结构由 `body_sequence` 给出，取 SPICE 天体名，首项为出发体、末项为到达体、中间为飞越体，例如 `["EARTH", "VENUS", "EARTH"]`。发射窗口由 `launch_window` 配 `launch_window_step_days` 给出，窗口含起点，接受 UTC ISO 字符串或 JD_TDB 浮点；逐 leg 的飞行时间范围由 `leg_tof_ranges` 配 `leg_tof_step_days` 给出。两组参数展开成笛卡尔网格，逐格解 short-way 零圈 Lambert。中间天体按无动力飞越筛选：借力前后 v∞ 须等模，容差 `v_inf_match_tol_km_s` 默认 0.1 km/s；近心点半径逐飞越天体设下限 `min_flyby_pericenter_km`。响应按总 ΔV 升序给出至多 `top_n` 条候选，默认 5 条、上限 50 条，总 ΔV 取出发 v∞ 与到达 v∞ 之和，同值时再按到达 v∞ 排序。每条候选包含发射历元（JD_TDB）、逐 leg 飞行时间、出发与到达 v∞、逐次借力的 v∞ 模、转角、近心点半径，以及借力前后的日心 Tisserand 参数；转角为零的退化情形近心点半径以 null 表达，避免出现非有限值；Tisserand 的参考平面与参考半长轴取该飞越天体自身的日心轨道，cos i 相对天体轨道面而非赤道面，借力前后各报一个值供调用方自筛与审计，无动力飞越下 T 不变由 v∞ 等模约束承担，不另设剔除条件。搜索无候选时，状态三元组区分网格内 Lambert 无可行解的 `NO_INTERSECTION` 与有解格全被飞越约束剔除的 `CONSTRAINT_VIOLATION`。首版不含动力飞越与近心点冲量，也不含优化精化，结果不入 catalog；工具属长任务，经 worker 子进程路由，CLI 子命令为 `mission-architecture-search`。(#723, ADR 0054)
- **SEP 电推进功率模型与 Edelbaum 螺旋初猜（算法层）**：新增 `algorithm/transfer/sep.py`。可用功率分 SEP 与 NEP 两档，按 P(r)=P₀(1AU/r)²−P_bus 计算，负值截 0；功率限制推力按 T=2ηP/c_e 映射，特征速度 c_e=Isp·g₀，其中 g₀ 复用 `thrust_arcs.G0_MPS2` 的 9.81 口径；质量流为 ṁ=T/(Isp·g₀)。闭式部分给出 Edelbaum 共面形式 |v₁−v₂| 与含倾角形式 cos(πΔi/2) 的 ΔV，以及常推力下的转移时间与末质量；初猜部分给出沿 ±v̂ 方向常推力弧的螺旋猜测 `spiral_arc_guess`，产出 `ThrustArcSequence`。纯算法层新增，无调用方行为变化。(ADR 0055, #724)
- **新增 `propagate_kepler_py`**：conic 档的二体 Kepler 封闭解传播，采用 universal-variable 公式（Vallado 2013 §2-5），经 `e2m2e.integrators` 裸符号导出；可选输出 f 与 g 函数的解析 STM，由隐函数定理链式求导得到，辛性 det Φ = 1 由测试钉住。该符号是 Sims-Flanagan 预设计导数链的基座。Rust 扩展 ABI 版本升至 26。(#739)
- **Sims-Flanagan 单 leg 交会预设计（算法层）**：新增 `algorithm/transfer/sims_flanagan.py`。`SimsFlanaganProblem` 用段中冲量转录把固定时间交会写成直接法 NLP：前向与后向各按 conic 档 Kepler 传播到匹配节点，复用 `propagate_kepler_py` 的解析 STM，在节点处做 6 维连续性等式约束；质量维经统一火箭方程参数化后成为恒等式，不进约束。段可行域为 |ΔVᵢ| ≤ T_max(r̄ᵢ)/m̄ᵢ·Δt，SEP 功率随日心距衰减，消费 `sep.py` 的功率模型。求解用 SLSQP，默认走全解析雅可比，目标、等式与不等式三层都有闭式链，`use_analytic_jac=False` 时退数值差分。软失败以 `(ConvergenceState, FailureCause, message)` 三元组随 `SimsFlanaganSolution` 携带；成功解再过后验闸门，越界改判 INFEASIBLE，不谎报 success。`backend` 为必填关键字，当前支持 `"conic"`，`"ephemeris"` 未实现、显式报错。初猜支持显式 `x0` 或 `guess="edelbaum"`。纯算法层新增，未接入 Facade 与 MCP 工具面，接口切片归 #725。(#740)
- **Sims-Flanagan 多 leg 链与成本函数集（算法层）**：`algorithm/transfer/sims_flanagan.py` 新增 `SimsFlanaganMultiLegProblem`，把单 leg 的段中冲量转录推广到多 leg 链。节点分两类：rendezvous 节点做位置与速度双匹配，锚定后位置连续结构性满足；flyby 节点仅出现在中间，做位置匹配加 V∞ 旋转，v∞ 进入决策变量，配借力前后 v∞ 等模的等式约束与转角上限 δ ≤ δ_max(r_p_min, v_eff, μ) 的不等式约束，转角与近心点半径的闭式复用 `mga.flyby_turn_angle` 与 `mga.flyby_pericenter_radius`。质量链按全链段的全局时序递推，flyby 不改质量；逐 leg 飞行时间可选入决策变量，参数为 `tof_bounds_s`，带解析的 ∂/∂TOF 链。成本函数集扩为四个，全部带解析梯度：`min_fuel` 为默认，用平滑 L1 形式，等价于最大化末态质量；`min_time` 为 ΣTOF/t_ref；`weighted` 为 w_dv·Σ‖ΔV‖/c + w_t·ΣTOF/t_ref；`gtoc` 取 GTOC4 多交会口径，按本仓定义为 −Σ exp(−p_j/c)，求和含终点在内的全部交会节点，p_j 为该节点之前全段的 Σ‖ΔV‖。结果由 `SimsFlanaganMultiLegSolution` 携带，含逐 leg 解剖面、flyby 报告与软失败三元组；成功解过后验闸门，核对匹配点残差、段界、flyby 等模与转角裕度。`ephemeris` 档显式报错（ADR 0050）。纯算法层新增，未接入 Facade 与 MCP 工具面。(ADR 0055, #741)
- **Sims-Flanagan 预设计任务级工具 `low_thrust_preliminary`**：新增 Facade 任务级工具，把 `algorithm/transfer/sims_flanagan.SimsFlanaganMultiLegProblem` 暴露到 MCP、CLI 与 sidecar 的统一工具面。请求以 `nodes` 描述多 leg 链，节点分 rendezvous 与 flyby，单 leg 即一个 rendezvous 节点；求解为段中冲量直接法 NLP，用 SLSQP 且默认全解析雅可比。成本函数四选一，`min_fuel` 为默认，另有 `min_time`、`weighted` 与 `gtoc`。推进配置二选一，`propulsion` 的 `t_max_n` 与 `p0_w` 恰指定其一，分别对应常推力与 SEP。初猜支持 `guess="edelbaum"` 闭式给出；逐 leg 飞行时间可入决策变量，参数 `tof_bounds_s`。`backend` 必填，`"conic"` 为二体封闭解档，`"ephemeris"` 星历 n 体档见下一条。响应携带逐 leg 冲量与双 pass 状态剖面、flyby 报告与软失败状态三元组，转角以度给出，转角为零的零退化情形近心点半径以 null 表达。工具属长任务，MCP、CLI 与 sidecar 都经 worker 子进程执行，取消通过 kill 子进程可靠传播；结果不入 catalog。(ADR 0054, #725)
- **Sims-Flanagan 预设计星历 n 体档 `backend="ephemeris"`**：`low_thrust_preliminary` 的 `backend="ephemeris"` 自此可用，此前该档显式报错。各 leg 的半段传播从二体封闭解换成星历 N 体数值传播，经 `EphemerisDynamics` 走 Rust 的 `propagate_with_stm_py`，含状态转移矩阵、支持后向积分；段中冲量转录、匹配点约束、成本函数集、SLSQP 求解与软失败三元组的结构两档共用，内核传播失败抛 `PropagationFailure`，不进线搜索深罚、直接上抛。星历档新增三个请求字段：`epoch` 为出发历元，接受 UTC ISO 字符串或年月日时分秒六元组；`bodies` 为 SPICE 天体名列表，须含 `origin`，例如 `["EARTH", "MOON", "SUN"]`；`origin` 为坐标原点天体，中心引力由其提供。三者在 ephemeris 档必填、conic 档必须为 None，违者映射 `INVALID_PARAMS`。节点状态仍是约束数据，不随历元重查星历；leg 的起始绝对历元取出发历元加前序 leg 决策 TOF 的前缀和，保证 leg 时序连续；解析 ∂/∂TOF 链只覆盖本 leg 时长项，在时间不变的退化系下精确，跨 leg 耦合与逐 leg 重定目标归 #726 另行裁决。SPICE 内核经 `load_design_kernels` 加载后不卸载，与 `orbit_propagation` 同惯例。算法层构造接口 `SimsFlanaganProblem` 与 `SimsFlanaganMultiLegProblem` 同步开放 `epoch_et_s`（SPICE et 秒，TDB past J2000）与 `ephemeris_system`（`EphemerisSystem` 实例）两个必配对关键字参数；历元转换收敛到 `propagation.epoch_to_et` 唯一实现，原 `propagate_orbit` 的内联块抽出，行为不变。(ADR 0050, #727)

### Changed
- **Rust 帧旋转与时间转换改走纯 Rust 后端**：`spice_ffi` 的 `pxform` 与 `sxform` 改走新模块 `native_frame`，覆盖 BPC Type 2 帧旋转、FK 帧图、文本 PCK 的 IAU 多项式与内置帧，行为以 vendored CSPICE 的 `pckr02`、`pcke02`、`pckmat`、`tisbod`、`tkfram`、`refchg`、`frmchg` 逐操作移植为地面真值；`et2utc` 改走新模块 `native_time`，移植 `deltet`、`unitim`、`ttrans` 的 ISOC 路径；`ktotal` 改为 native 登记计数，覆盖 `SPK`、`PCK`、`FK`、`LSK`、`TEXT` 五类，未知 kind 显式报错。查询语义与 CSPICE 对拍：ITRF93、MOON_PA、MOON_ME、ECLIPJ2000、IAU_EARTH 到 J2000 的生产帧对在 1186 点 ET 网格上 `pxform` 与 `sxform` 逐位一致；10 个 IAU 文本 PCK 帧的元素差不超过 8.9e-16，约合 2e-10 角秒，其余逐位；`et2utc` 在网格点、28 个闰秒历元前后一秒与舍入边界上字符串全等；`deltet` 的可逆性 D1 等于 D2 逐位成立。文本内核（`.tf`、`.tpc`、`.tls`）经 `furnish_kernel` 与 `spice_unload` 登记进 native 文本池，池语义与 CSPICE 一致，后加载者生效、装卸幂等。生产路径错误面从 CSPICE 错误串改为带 `NATIVE_FRAME_*`、`NATIVE_TIME_*`、`NATIVE_KTOTAL_*` 前缀的项目语境消息；上述入口的 `ffi_call_count` 恒为 0，原 FFI 包装保留为 `spice_ffi::ffi_oracle`，仅供对拍测试。边界：仅支持 BPC Type 2、段参考帧 1 与 17、ISOC 格式与 prec 0 到 9；CK、动态帧与 `str2et` 全集显式报错，不回退。(#685)
- **Rust 星历几何查询改走纯 Rust SPK Type 2 后端**：`spice_ffi::spkezr` 的函数体改为进程内 DAF 解析加 SPK Type 2 求值，多段链经 `spkgeo` 从首公共节点链式求值，实现放在新模块 `crates/e2m2e-spice/src/native_spk/`，纯 std、零新依赖；Rust 内循环的星历查询自此不跨 FFI，也不碰 CSPICE 的进程级内核池。查询语义与 CSPICE 逐位一致：6 个二进制内核的 91 段描述符全等，含地球预测 BPC 的跨摘要记录链；de440s 与 de430 各 91 个天体对在 2143 点上共 390,026 组状态 `to_bits` 全等、零跳过。性能在 release 下多次实测约 1.3e6 至 1.6e6 qps，为逐次 `spkezr` FFI 的 4.2 至 4.4 倍。`cspice::spk::easier_reader` 的全部生产调用点同步改道，含 `ephem_cache` 采样、`spk_accel` 的非 strict 回退与 `spice_poc_body_position`；`spice_ffi` 测试内的对拍 oracle 仍直连 CSPICE。签名与 ABI 契约不变。边界：仅支持 `frame == "J2000"`、`abcorr == "NONE"` 与 Type 2 段，越界硬报错，消息含 `SPK_NATIVE_UNSUPPORTED_*`，不回退 CSPICE。状态 6 分量逐位不变，但 `lt` 恒为 0.0，不再计算几何单向光时；仓库内 Rust 调用方全部丢弃 lt，唯一可观察面是 Python 诊断口 `spice_spkezr`。天体名解析覆盖别名表、SSB 与数字串，`bodn2c` 内置表的其余名字如 PLUTO 不再可查，硬报“未知天体名”。内核装载改为 `e2m2e_spice::furnish_kernel` 的双登记，native 注册表与 CSPICE 池同时登记，文本内核自动只进 CSPICE 池；`spice_unload` 对称双卸载；绕过它直接调 `cspice::data::furnish` 会导致 native 侧缺内核。删除全仓库零调用方的 `spice_ffi::bodvrd`。BPC 的 NI=5 容器仅解析描述符供对拍、不求值，留待 Phase B。(#684, #639)
- **决策记录：行星际 MGA 与 Sims-Flanagan 预设计以两个独立任务级工具暴露**：`mission_architecture_search` 负责 MGA 链与发射窗口搜索，`low_thrust_preliminary` 负责 Sims-Flanagan 预设计，下辖 conic 与星历双保真度档；实施时加入长任务 worker 路由。不扩 `transfer_type` 术语清单，保持五值；不改 `transfer_design` 收敛契约；首版收敛结果不入 catalog。本版无行为变化，工具随实现链交付。(ADR 0054, #721)
- **cspice Rust 绑定依赖切换至 cislunarspace/cspice-rs**：移除 `crates/cspice/` vendor 与 `[patch.crates-io]`，改用 git 依赖，tag 为 `v0.1.0`；crate 名变为 `cspice-rs` 与 `cspice-rs-sys`，源码 `use` 路径相应为 `cspice_rs` 与 `cspice_rs_sys`。对调用方无 API 与行为变化：SPICE 工具面、`CSPICE_DIR` 契约、内核加载语义不变。换源后绑定层新增上游从未可编译平台的修复，含 aarch64 的 E0606 与 LP64 下的 `SpiceInt`；来源与维护记录见独立仓库。(#717, #756)
- **algorithm 层去重与正名（零行为变化）**：normal_form 打靶模块更名 `multiple_shooting` 为 `substitute_shooting`，公开符号名不变、旧路径移除，与 `solver.multiple_shooting` 正名区分；lambert 私有 `_parse_direction` 公开为 `validate_direction`；LGA 与 WSB 到达段精化的公共打靶段收敛到 `transfer/arrival_refine.refine_arrival_leg`，LGA 的精化未改进保留网格候选守卫留在 LGA 包装内，WSB 无条件采纳，差异原样保留并新增回归测试钉住；cr3bp、bcr4bp、ephemeris 三类动力学的 Rust 传播结果校验与组装收敛到 `dynamics.finalize_rust_propagation`，截断抛错消息逐字不变，ephemeris 仍抛 `PropagationFailure`。(#747)
- **solver 与 family 的分层倒置消除（CorrectionConfig 归位与打靶选支注入）**：`CorrectionConfig` 归位到 `e2m2e.algorithm.solver.differential_correction`，配置数据对象由数值层持有；`e2m2e.algorithm.family.strategies` 与 `e2m2e.algorithm.family` 的根导入路径不变，`family.strategies.base` 模块移除。`Continuation.pseudo_arclength_continuation` 的 `dc_scheme` 与 `libration_point` 参数改为必填的 `dc_config_selector` 闭包，签名取 `(sv0_corr, x0_last, z0_last, retry=False)`，返回 `CorrectionConfig` 或 None；选支工厂为 `e2m2e.algorithm.family.halo_family.halo_dc_config_selector`，Halo 包装 `halo_pseudo_arclength_continuation` 自动注入。数值行为逐位不变。依赖方向固化进 `scripts/check_layer_imports.py`：`algorithm.solver` 不得 import `algorithm.family`。(#748)
- **algorithm 层三个超大单文件按职责拆分（零行为变化）**：issue #749 指出 `family` 的 `cr3bp_orbits.py`、`design` 的 `design_orbit.py` 与 `transfer` 的 `__init__.py` 各自超过一千余行，把多种职责混在一个文件里，阅读和定位都困难。现按职责拆分：`cr3bp_orbits.py` 拆为 `family/orbits/` 子包，每个轨道族一个模块，共用的族行走骨架与度量助手留在 `walk.py`；`design_orbit.py` 把星历修正的实验调参常量拆到 `tuning.py`，把拼接点采样与 Rust 分段打靶封装拆到 `segmented.py`；`transfer/__init__.py` 把结果契约拆到 `contracts.py`，把 `transfer_orbit` 的编排实现拆到 `orchestrator.py`，包入口改为纯 re-export 的惰性门面，导入包不再急切加载全部 33 个子模块。三处都只搬代码不改逻辑：`__all__` 逐字不变，从包根导入的公开符号与私有助手照旧可用，受影响的测试 patch 目标同步迁移。导入开销实测：预热父包后 `import e2m2e.algorithm.transfer` 自身从约 37 ms 降到 0.08 ms，剩余耗时是 `e2m2e` 根包的固定导入成本，不在本次范围内。(#749)

### Removed
- **状态契约四符号的旧导入路径撤销**：`ConvergenceState`、`FailureCause`、`ResultStatus` 与 `CAUSE_STATUS` 的唯一导入源自此为 `e2m2e.status`；`e2m2e.data.templates` 与 `e2m2e.algorithm.results` 的 re-export 别名撤销，那是 ADR 0039 原定的永久别名，旧路径导入自此抛 `ImportError`。对象定义与身份不变，仅导入路径收拢。(#745)
- **`DifferentialCorrection` 的 11 个 `setup_*` 便捷方法移除**：统一替换为 `dc.configure(<factory>(...))`，工厂在 `e2m2e.algorithm.family.strategies`，例如 `dc.configure(halo_fixed_z0(z0, lp))` 与 `dc.configure(symmetric_2d_fixed_x0(x0))`；`configure` 返回 `self`，支持链式调用。(#748)
- **`differential_correction` 顶层 halo 初猜兼容重导出与 `Continuation` 的三个方法重绑定移除**：`generate_halo_seed_orbit`、`generate_halo_family` 与 `halo_pseudo_arclength_continuation` 不再挂在 `Continuation` 上，消费面统一走 `e2m2e.algorithm.family` 的模块函数，如 `generate_halo_seed_orbit(continuation, ...)`；`family` 包根导出不变。(#748)
- **算法层的稳定性与分岔分析能力删除**：`e2m2e.algorithm.stability` 整体移除——单轨 `StabilityAnalysis`（`analyze_bifurcation`／`classify_orbit`／`full_analysis`）、族级 `detect_bifurcation_in_family`（沿族按穿越判据定位并二分精化），连同闭值集 `StabilityType`／`BifurcationType` 与结果类型 `FamilyBifurcationScan`／`FamilyBifurcationPoint`／`BranchJump`／`MemberAnalysisFailure`。该能力自落地起零生产消费者：接口层对 stability 与 bifurcation 零引用，进程内 import、MCP、CLI 与 stdio sidecar 的任何调用链都取不到它。按 ADR 0043 决策 6 的准入判据（要么是任务级能力，要么其内容被既有响应字段引用）与决策 4 的归属留白，维护者裁定不登记为算法层内部能力，接口层与算法层都不留；`orbit_stability` 占位自此没有既有能力可暴露。(ADR 0043, #687)
- **稳定性与分岔能力的测试与追溯元数据删除**：`tests/algorithm/stability/` 三份测试（`test_stability.py`、`test_stability_branches.py`、`test_family_bifurcation.py`）移除；MBSE 追溯面同步删净——架构组件的 `StabilityAnalysis` 与需求 `REQ-110`（Floquet 乘子乘积的辛条件）。诊断脚本 `scripts/calibrate_dro3d_vertical_critical.py` 保留并改为自含：稳定性指数不再经被删模块的乘子配对得到，改由 monodromy 的辛块直接给出——面外 `ν_out = M[2,2] + M[5,5]`，面内由 x/y/vx/vy 的 4×4 辛块解 `ν² − tr(A_in)·ν + (m_in − 2) = 0`（`m_in` 为该块特征多项式的中间系数 `(tr² − tr A_in²)/2`）；扫描保留 #688 的量级缩放跳支判据（`|Δν| > 0.3·max(1, |ν|)`）与二分精化，并补 `--step > 0`、`--max-members ≥ 2` 校验与族参数域端点零判据成员的认领。(#687)

### Fixed
- **design_halo 对 L1 超界报错区分固定 z0 安全上界与族折叠点**：`design_halo(1, amplitude)` 此前对超过安全上界的振幅报“L1 Halo 族面外振幅上限约 26908 km（折叠点），目标不可达”，把固定 z0 延拓的保守截断值误标为折叠点——族折叠点实测在 |z0|≈0.085（约 32674 km），越过折叠点后族转入近月 NRHO 段继续延伸，按旧文案字面理解会误以为该振幅的 L1 Halo 不存在。现报错同时给出两个数值并说明区别，提示更大面外振幅成员可经 `design_nrho` / `design_nrho_family` 获得；种子常量 `_HALO_FOLD_Z0` 更名 `_HALO_FIXED_Z0_LIMIT`（值不变，L1=0.07、L2=0.15），族生成侧派生表同步更名 `_HALO_FIXED_Z0_LIMIT_KM`，注释与各 docstring 把折叠点口径统一为 L1≈0.085、L2≈0.20（消除旧 0.17 说法）；设计侧与族生成侧条件值域数值不变，仅注释措辞修正。(#773)
- **L1 NRHO 单轨设计可达（近月高参数化）**：`design_nrho(1, north_south, perilune_height_km)` 此前在 Python 伪弧长延拓（PAL）路径上抛 `Cr3bpOrbitError`——600 条轨道仍未到达目标近月距。两处缺陷叠加：PAL 的方向定向（`directional_increment`）只缩放欧拉预测步、未同步缩放牛顿迭代的弧长约束，牛顿解被拉向族的另一侧落到 z 镜像支；逐步方向反馈又把正常上行步误判为越过折叠点并锁存翻转。二者使步进陷入近月距双能级 2 周期振荡（z0 在约 1400/3100 km 交替）。南半球的 L1 还误走 `negative` 支（以 x0 为目标、走向平面分岔端，到不了近月段），现与北半球同走 `positive` 振幅增长支，单次 PAL 越过折叠点后以 z0 二分细化。现在 `design_nrho(1, 1, 5000.0)` 与 `design_nrho(1, 2, 5000.0)` 都返回近月点高 5000 km（±10 km 内）、一个周期传播闭合的周期轨道，两半球 z0 近似等值反号；未达目标时抛出的 `Cr3bpOrbitError` 消息区分族已到尽头、步进停滞与提前中断三种原因。L2 单轨与 Rust 族生成路径行为不变。(#772)
- **SUN 的 DE421 GM 两视图配对矛盾**：`[body.SUN.gm]` 此前无 DE421 行，与 `[datum.DE421].sun_gm` 的 1.32712428e11 矛盾——DE421 口径下按天体取太阳 GM 走 DE440 回退值 1.32712440018e11，相对差约 9e-8，按口径取则用聚合值，两条路径给出不同的数。现补齐同值行并标 `source = "DE421"`，DE421 口径下第三体太阳 GM 自此取 1.32712428e11，两视图一致性测试恢复 SUN 覆盖；权威文献出处待补，见 #670。(#713)

## [5.9.7] - 2026-09-26

### Added
- **轨道预报方向选择 `direction`**：`orbit_propagation` 请求新增 `direction`（`"forward"`/`"backward"`，默认 `"forward"`），`duration` 恒为正的时长幅值——反向请求自 `epoch` 倒退积分 `duration`、轨迹终止于 `epoch − duration`；响应按积分次序给出带符号（反向时递减）时间轴并回显 `direction`，正向输出逐位不变。底层 `ForceModel.propagate` 相应放行递减 `t_span`（`t_eval` 须沿积分方向单调），可变质量低推力 7D 路径暂不支持反向。星历缓存窗口须覆盖反向段到达的最早时刻（调用契约见 `SPICemanager.enable_ephem_cache` 文档）。(#640)
- **RTN 常值加速度力模型 `UniformAcceleration`**：新增与航天器质量无关的 RTN 三轴常值加速度（匀加速度）力模型，对应 CE-5 精密定轨策略（孔静等 2022）中的姿轨控匀加速度项。`UniformAcceleration(acceleration_rtn, direction_frame="RTN")` 在每个 RHS 求值处以当前状态的 RTN（RSW）基把 (aR, aT, aN) 旋转到传播坐标系，轴约定与 `FiniteBurn(direction_frame="LVLH")` 同为 R = r/|r|、N = (r×v)/|r×v|、T = N×R（沿迹轴垂直于径向）。支持 `ForceModel.from_config`/`to_config` 配置往返（type 名 `UniformAcceleration`，参数 `acceleration_rtn`/`direction_frame`）与 `with_stm=True` 变分传播；三分量全零等价于无该力，退化状态（|r|≈0、|v|≈0，或 r∥v 使 |r×v|≈0）在传播中显式报错、不静默丢弃分量（与 `direction_frame="LVLH"` 推力帧不同：后者共线时丢弃 N 分量）。(#667)
- **EPPR（星历脉动旋转系）转换与动力学**：新增 Earth–Moon EPPR——x̂ 沿瞬时地月连线、ẑ 沿瞬时轨道角动量、ŷ 右手补全，长度尺度取瞬时地月距离 d(t)。`spacetime_transform` 新增 `j2000_to_eppr`／`eppr_to_j2000`：输入输出与 synodic 同约定（地心 J2000 的 km／km·s⁻¹ ↔ **质心**无量纲 EPPR），`times` 为相对 `et0_jd` 的无量纲时间（t* = 375190.2588926273 s、l* = 384400 km），地球固定于 EPPR 无量纲 (−μ,0,0)、月球固定于 (1−μ,0,0)。算法层新增 `EPPRSystem`/`EPPR_Dynamics`：双主星引力 + 旋转-脉动系全部惯性项（科氏/离心/Euler/质心平动/脉动），帧量由真实星历（`SPICEManager.get_body_state`）解析推导（ḋ、d̈、ω、ω̇），速度含旋转角速度项与 ḋ/d 脉动项；圆形星历下精确退化为 CR3BP。时变系统无 Jacobi 积分、不提供 STM 与 Rust 快速路径，传播走 scipy。(#650)
- **PCN patched-conic 目标参数化（B-plane / 双曲渐近线）**：`transfer_design(transfer_type="PCN")` 新增地月圆锥曲线拼接路径，把月心 B 平面（Vallado 定义：B·R、B·T、近月点高度）与双曲渐近线（RHA/DHA/C3）作为目标/决策变量。请求侧新增 `bplane_target`（到达模式：给定近月点高度与 B·T/B·R，打靶求解出发渐近线命中）与 `departure_asymptote`（出发模式：给定出发渐近线，解算月心 B 平面与 LOI 脉冲），二者互斥、恰给一个；响应侧新增 `bplane`/`departure_asymptote` 回显达成值。近月点圆化 LOI 为单脉冲，机动事件为 departure/arrival 两条。月球几何取 CR3BP 圆型理想化（θ₀=0），不消费 `target_ephemeris`；出发按共面圆停泊轨道理想化、仅支持 C3>0。新增内核 `algorithm/transfer/bplane.py`（正逆映射、解析雅可比、闭式近心距）与 `algorithm/transfer/pcn.py`（打靶编排）。(#635)
- **Lyapunov 轨道设计入口**：`DesignOrbitRequest` 支持 `orbit_type="LYAPUNOV"`，为 L1/L2 设计平面轨道并完成分段星历修正与预报；振幅为一个周期内 `max|y|`（km），范围 5 000–60 000 km。(#628)
- **DE421 行星星历口径**：加载 `de421.bsp` 后第三体位置与 GM **同为 DE421 口径**（此前只能混合口径：de440s 位置 + 写死的 DE440 GM）。`SPICEManager.get_gm(body, datum=None)` 默认跟随已加载星历内核，`ephemeris_datum` 暴露当前口径；`load_design_kernels(..., datum="DE421")` 与 `find_ephemeris_kernel(..., preferred="DE421")` 可显式选择。`constants.toml` 补 `SUN/MERCURY/VENUS/MARS` 的 DE421 GM 行（`EARTH/MOON/EMB` 原有）。`de421.bsp`（16.8 MB）随 `kernels-v1` release 分发，`make kernels` 自动获取。(#665)
- **NRLMSISE-00 大气密度模型**：新增 `NRLMSISE00Atmosphere`（`e2m2e.algorithm.forces.atmosphere`），供地球停泊弧段的阻力建模使用。大气密度接口从“纯高度”扩为“高度 + 历元（年积日/UT）+ WGS84 大地经纬度 + 空间天气”；`ExponentialAtmosphere` 增加同签名的仅关键字参数（其自身忽略），仍是缺省模型。`DragModel` 接受两种大气模型，配置里以 `{"type": "NRLMSISE00Atmosphere", "params": {"f107_daily": …, "f107_avg": …, "ap": …}}` 选择：`ap` 传标量（或 7 元全等序列）即静态空间天气，传 7 元非全等序列则启用 3 小时分辨率的暴时先验；`f107_avg` 缺省取 `f107_daily`。密度口径为 drag 有效总质量密度（含 500 km 以上不可忽略的异常氧）。高度域与指数模型一致（0–1000 km，负高度钳到 0，1000 km 及以上返回 0）。历元换算优先走星历预采样缓存（`EphemCache` 新增 ET→UTC 预采样表），因此 NRLMSISE-00 阻力可用于打靶/分段积分的**并行**区而保持“零 cspice”（ADR 0016）；缓存未启用时回退 `et2utc`，故仍需已装载 SPICE 内核（含 leap second 内核），内核池为空时显式报错。数值与官方参考实现（NRL 公有领域 C 版，f64）在 nyx 公开的 72 工况验证集上逐位一致。(#637)

### Changed
- **Rust 扩展 ABI 版本 25**：新增 NRLMSISE-00 查询绑定（`nrlmsise00_density_py`）后 ABI 版本从 24 升到 25。旧扩展与新版 Python 侧并存时按下述现有 ABI 门**显式报错并提示 `make dev`**，不静默降级。
- **GM 基准改为跟随星历内核**：`de421.bsp` 被显式加载时，同一套代码的 GM 由 DE440 切到 DE421（月球 GM 4902.800118 → 4902.8005821478）。未加载 `de421.bsp` 的环境行为逐位不变——缺省星历选择仍是 `de440s > de430`，`kernels/` 里存在可选内核不会改变未声明口径的调用方。显式请求的口径内核缺失时抛 `FileNotFoundError` 而非静默降级；某基准下无该天体 GM 时回退 DE440 并发一次告警（木星及以外暂无 DE421 权威 GM）。(#665)
- **`de421.bsp` 纳入 git-lfs 跟踪**：DE421 行星星历内核（16 790 528 字节）不再只随 `kernels-v1` release 分发——`kernels/de421.bsp` 现按 de430/de440s 同一 LFS 规则入库，clone 并拉取 LFS 后 `kernels/` 直接具备三套星历，无网环境也能加载 DE421 口径。无 LFS 的环境（含 CI）行为不变：检出的 LFS 指针文件由 `make kernels` 按既有指针判据识别并从 release 重下；显式请求口径而内核缺失时的 `FileNotFoundError` 提示同步改为先给这条获取路径（拉 LFS，或 `make kernels`）。未显式加载 `de421.bsp` 的调用方口径逐位不变。(#665, #705)
- **`transfer_design` 的 `tof_range` 校验收紧**：请求侧现在要求恰好 2 个有限数且 `min < max`（与 WSB 搜索参数同口径），非法输入映射 `INVALID_PARAMS`。此前单元素列表会以 `IndexError` 被译成 `TRANSFER_FAILED`，反向或非有限窗口则被静默降级为求解结果（如 `NO_INTERSECTION`）。(#698)
- **NominalOrbit 契约声称收窄**：`NominalOrbit` 只保证等间距历元状态表；`floquet_basis`／`projection_factors`／`interpolator` 明确为**无生产者的可选扩展点**（此前 README、ADR 0015 与类 docstring 声称由设计侧预计算并“供轨道保持直接消费”，从未落地）。空占位模块 `e2m2e/algorithm/nominal_orbit/` 与空测试目录作为死重移除。需要预计算的调用方在上游生成后经这些字段注入；投影因子按控制律定义，不在契约层通用定义。(#629)

### Removed
- **`data/templates` 的两个无消费者枚举**：`StabilityLabel`、`BifurcationLabel` 从 `e2m2e.data.templates` 的导出面移除。二者与 `e2m2e.algorithm.stability` 的 `StabilityType`／`BifurcationType` 是同一概念的平行第二份定义，除本包 `__init__` 的 re-export 外全仓库零引用；分岔与稳定性的对外口径以算法层枚举为准。(#687)

### Fixed
- **空间月心轨道不再被误标为平动点族**：`classify_orbit` 的月心分支原要求轨道全程 `max|z| ≤ 1e-7`（严格平面），空间（z≠0）、绕月净卷绕且全程月心距在月球影响球内的轨道因此无法命中月心分支而落入共线回退，被误贴 `halo_l*`/`axial_l*`/`vertical_l*`（如空间顺行月心大圆误标 `halo_l2_southern`）。现月心分支接受空间输入并与平面输入共用同一标签选择：绕月净卷绕 ≥1.5π、全程月心距 ≤ μ^(2/5)（Chebotarev 影响球）、且月心顺逆可判（近月点角动量 z 分量非退化）的轨道取 `distant_retrograde` / `distant_prograde` / `low_prograde_eastern|western`，周期通约时照旧追加 `resonant_*` 辅助标签。空间、全程月心距在影响球内、不卷绕任何共线平动点、但月心判据不可判（近月点角动量 z 分量退化，如极轨/近极地）的输入改报显式 `unclassified_reason="moon_centered_indeterminate"`（此前误贴 `halo_l1_northern` 一类平动点标签），此类输入绝不贴平动点族标签；卷绕共线平动点的空间轨道（含完全落在影响球内的小型 halo）仍走共线分支。平面输入与随包 baseline 11 个周期族 392 个成员的标签逐位不变。(#707)
- **星历传播失败原因透传**：`EphemerisDynamics.propagate`（Rust N 体快速路径）失败时的 `RuntimeError` 不再一律写 "likely cause: SPICE kernels not loaded or step size collapsed"，改为按实际原因给出可机读的 `cause:` 段——内核未加载 / 内核覆盖不足（保留底层 SPICE 解释文本）/ 星历缓存窗口外（保留请求 et 与缓存区间）/ 缓存键未注册 / strict 区缓存未启用；力模型未报错时归为步长塌缩或步数上限；失败语义不变（覆盖外仍硬失败）。FFI 失败类型统一为 `PropagationFailure`（`E2M2EError` 子类，替代裸 `RuntimeError`）；MCP/CLI/sidecar 信封对 `E2M2EError` 层次新增 `E2M2E_ERROR` 翻译分支，信封 message 保留完整 cause 文本、details 给出异常类型名（传输层零丢失）；`orbit_propagation` 的 `PROPAGATION_FAILED` 路径 `error.details` 同步携带 `{status, cause, diagnostic}`（诊断为原样文本，不解析、不改写）。(#677)
- **反向多重/分段打靶收敛**：`multiple_shooting_correct`/`segmented_shooting_correct` 接受单调递减的 `t_patch`（反向传播工作流）。此前 compiled 传播路径（PD45/PD78）写死正向，递减 `t_patch` 立即报 "output length mismatch: got 1 time points, expected 2"；现传播方向由时间跨度/输出网格的单调方向决定，反向段积分与 STM 变分方程正确工作，正向行为逐位不变。(#640)
- **PCN 出发模式增加月交会可行域门禁**：出发模式此前在 tof 网格上取“最近月心距离”后一律报 `CONVERGED`，远距离飞越（最近点落在月球影响球外）甚至撞月（近月点半径 ≤ 月球半径）都会把飞越/撞月几何当成“达成的月心 B 平面 + 近月点 + LOI 脉冲”写出。现在要求近月点在月面以上且最近月心距离落在月球影响球（Laplace–Tisserand 代理 66 010 km）以内：撞月报 `COLLISION`/`BODY_COLLISION`，飞越报 `INFEASIBLE`/`CONSTRAINT_VIOLATION`，诊断文案给出实际距离与门限。失败解也回显实际使用的 `departure_asymptote` 与达成的 `bplane`（此前失败路径两字段为 null）。(#698)
- **`transfer_design` 响应的 `details` 不再携带非有限值**：PCN 等后端在缺几何/零结果时以 `nan`/`inf` 占位，`model_dump(mode="json")` 仍会保留它们、信封的 `json.dumps` 于是写出非法 JSON 记号（`NaN`/`Infinity`）；现在响应构造期统一递归清洗为 `null`（与 catalog 写入侧同口径）。顶层 `delta_v`（零结果为 `inf`）是既有零结果契约，不变。(#698)
- **SPICEManager 加载/卸载内核失败时不再留下半加载状态**：Rust 侧 `furnsh` 失败会撤销本次已生效的 Python 侧加载（且不改变 GM 口径簿记）；Rust 侧 `unload` 失败会撤销已生效的 Python 侧卸载（重新加载同一内核）并把该内核的簿记条目移到末位——恢复即重新加载，GM 口径跟随 Python 池实际生效的末位（Rust 池因卸载失败保持原次序，两池次序此时无法兼顾）。两种情况都按原异常上抛。并发加载不同内核时，GM 基准簿记与 Python 池的实际生效顺序保持一致。(#697)

## [5.9.6] - 2026-09-24

### Added
- **共振轨道（RO）设计与族生成落地**：`design_orbit(orbit_type="RO")` 与 `orbit_family_generation(orbit_type="RO")` 自此可用——按恒星共振比 `resonance_p:resonance_q`（航天器惯性圈数:月球圈数，Vaquero & Howell 2014 式（7）；支持 2:1/3:1/3:2/4:1/4:3 五档顺行内共振，缺省 3:1）生成绕地质心的顺行平面周期轨道。闭合条件为 q 个恒星月内绕地 p 圈：会合系周期 `T = 2πq`、净卷绕 `w = p−q`（如 3:1 图案周期约 27.3 天、惯性周期约 9.1 天；4:3 约 82 天），五档精确成员均锚定文献偏心族，并以闭合误差、Kepler 半长轴量级、偏心形态与卷绕数四重守卫拒绝伪支。可选 `amplitude`（距地心距离 min/max 均值，约 145,000–340,000 km 包络）沿族行走命中目标，族生成按振幅窗口收集成员；无法命中的窗口诚实报错。`valid_ranges` 同步导出 RO 的振幅包络与共振比值域。DRO→RO 转移测试改用 `design_ro` 生成的 3:1 RO，不再依赖外部数据文件。(#627)
- **Sphinx 在线文档站上线**：接口参考与教程文档发布于 https://cislunarspace.github.io/CODE-core/ ，随 master 合并自动部署；文档构建不编译 Rust 内核、维持零告警基线。(#651)

### Fixed
- **CR3BP 传播退化弧段少点报错**：`propagate_cr3bp` 对宽度 < 1e-12 的弧段（如周期轨道相位取模绕回 ~0 的重传播）时间界判据一步不走、末点不发射，报 "output length mismatch"；现循环推进到全部请求点发射完毕。(#627)
- **DRO 种子常量统一为收敛周期轨道真值**：测试、Rust 与生产侧 DRO 初猜统一为 vy0=0.536819842572739、周期 T=3.472535773770595（x0 保持 0.79188556619742），校正 `design_dro` 文档示例的振幅口径（距月心距离 min/max 均值），并新增一周期闭合回归测试锁死真值。(#656, #657, #658)
- **转移 NLP 松弛速度约束符号反置**：`Transfer.optimize` 的 SLSQP 后端在默认松弛速度约束下把不等式方向写反（实际强制速度夹角远离平行），求解器在插入速度与目标轨道速度近乎相反的物理不可行解上照报 CONVERGED；现约束方向与“夹角不超过容差”一致，不可行时如实报 INFEASIBLE/CONSTRAINT_VIOLATION。
- **Halo 伪弧长延拓的切向定向与镜像支回正**：`halo_pseudo_arclength_continuation` 逐步切向量（雅可比零空间基，数值符号任意）未与上一步对齐，预测步会沿族倒走（振幅 ±步长 回摆、跨 z=0 镜像跳支，北族延拓不再单调）；现逐步同向化，并把落在 z 镜像支的解按 CR3BP 镜像对称折回目标半球，正/负向延拓的振幅单调性恢复。

### Internal
- Linux 下 `make test-rust` 固定项目 venv Python 并把其 LIBDIR 注入动态库加载路径；取不到 LIBDIR 时明确失败退出。(#660)

## [5.9.5] - 2026-09-07

### Changed
- **轨道库出默认态：库不维护数据库，提供建库基础设施**：三处默认行为移除——计算产物（design/control/transfer/族生成/sweep）默认只随响应返回、不再自动入库，`catalog_enabled` 默认关（`$E2M2E_CATALOG_ENABLED` 显式开启）；`catalog_dir` 无隐式默认（`Config(catalog_dir=...)` 或 `$E2M2E_CATALOG_DIR` 显式指定），未指定时一切库操作报 `CATALOG_NOT_CONFIGURED`、不建目录，不再“跑哪建哪”地创建 `./catalog`；基线数据集移出 wheel（瘦身约 3.5 MB），改 GitHub Release 资产分发，`import_baseline(store, source_dir)` 源必填、显式导入建库。持有 v1 旧库的 schema 弃用语义不变（ADR 0045）。(#632)
- **design_orbit 的 NRHO/HALO 取值域放宽（HALO 逐平动点分档）**：NRHO `perilune_height` 上限 10 000 → 40 000 km（与族生成 NRHO 上限对齐）；HALO `amplitude` 按平动点分档——L1 止于族折叠常量 ±26 908 km（统一 ±73 000 对 L1 是谎报），L2 放宽到 ±77 000 km（L2 族 z0 折叠顶 ≈77 787 km 内留余量）。9:2 量级大振幅北族 Halo（近月高 ≈14 870 km）自此可完全经 `design_orbit` 设计生成（含星历修正与标称星历）。族生成域不变（HALO 按平动点折叠点、NRHO 1 000–40 000），`valid_ranges` 与校验器同源随之更新（design_orbit HALO 键拆为 `HALO_L1`/`HALO_L2`）。(#643)

### 升级注意
- **依赖自动入库的调用方**：升级后默认 `record_id`/`family_id` 为 `None`；设 `$E2M2E_CATALOG_ENABLED=1` 或 `Config(catalog_enabled=True, catalog_dir=...)` 恢复，库目录必须显式指定。design→control（`input_record_id`）链路要求先开启入库。
- **基线数据集**：不再随包分发、不再首用自动导入；从 GitHub Release（资产 `baseline-cr3bp-<version>.zip`）下载解压后经 `import_baseline` 导入。
- **Config 载荷（worker 协议）**：删 `catalog_baseline_import` 字段；旧版序列化载荷会被 `from_payload` 以未知字段拒绝，worker 双端需同步升级。

### Fixed
- **v1 旧轨道库记录的报错可定位、可处置**：持有 ADR 0045 之前库产物的用户，任何轨道库操作原先在索引重建处裸报“记录元数据缺少必备键：[…]”，既不带文件名也无处置指引。现在 schema 版本先于必备键检查——旧版本记录按“不支持的记录 schema 版本：…；旧产物不兼容读取，请删除后重算”报错；索引重建逐文件包装异常，消息携带违规记录文件名。打开即失败语义不变。(#625)

## [5.9.4] - 2026-09-04

### Fixed
- **`read_raw_frame` 多维帧整帧读齐**：sidecar 读循环解帧时 shape 只解了首维，ndim≥2 的画布帧数据段读取不足、帧流自此失步，后续帧报 magic 不符，`transfer_design` 与 `orbit_family_generation` 经 MCP/sidecar 的带帧调用全部失败；一维帧不受影响。现按全部 ndim 个 u32 解包，多维帧与一维帧同样整帧读回，帧后尾随字节原样留在流里。(#622)

## [5.9.3] - 2026-09-04

### Added
- **请求侧条件值域出口 `valid_ranges`**：调用方此前拿不到“设计某个族时各参数能填多少”的机器可读答案，只能试错撞校验报错或自抄一份范围。新增无参工具 `valid_ranges`：一次调用返回 `design_orbit` 的条件区间（17 键，LISSAJOUS 逐平动点拆 L1/L2/L3，L3 包络独立放宽到 100000 km）、族生成的条件区间（16 组，键为 `族_Ln`，含 `libration_point` 允许集；DRO 不带后缀）与族生成离散选项（8 族：延拓方向、采样规则）。区间与校验器同源，不另存副本；逐字段携带单位（如 km，缺省为无量纲或计数值）、开闭语义与区间内排除值（如 HALO 振幅排除 0）。MCP 工具、CLI 子命令 `valid-ranges` 与 Python 的 `Facade().valid_ranges()` 三面同源派生，工具面 18→19。(#620)
- **术语清单出口 `catalog_terminology`**：分类学标签图例（42 个，含类别、族、平动点、半球与共振比）、记录侧族名闭值集与转移类型清单，一次调用取回；包版本即术语版本，未知标签按可读规范串原样渲染。(#609)

### Changed
- **MCP 接口按属主分三类**：任务级方法留在 `Facade`，轨道库与族生成归 `Catalog`，空间分区解析归 `Spatiography`。MCP 工具名与 CLI 子命令不变；Python 调用方经 `facade.catalog` / `facade.spatiography` 访问库与分区方法。(#610)
- **族生成一轨一记录**：族生成不再落聚合记录，每个成员一条记录、族名降为标签；响应以 `family_id` 为族句柄，成员携带 `member_index`，`catalog_query(family_id=…)` 取回整族。(#611)
- **文档全面中文化**：README、注释与 docstring（含 MCP 工具描述和 CLI 帮助）统一中文，英文文档面撤销；接口字段的权威描述仍在请求/响应模型描述里，`--help` 与 MCP schema 与之同源。

### Internal
- 测试套件精简：删除元测试（契约、同步锁、派生对照类），保留行为级断言；pytest-xdist 升级（#615）。

### 升级注意
- **Python 调用方**：`facade.catalog_query` 等库方法改经 `facade.catalog.…`，分区解析改经 `facade.spatiography.…`；MCP/CLI 工具名不变。
- **族生成响应字段更名**：`record_id` → `family_id`，`member_count` → `member_index`，随帧载荷字段一并更名，下游数据模型需同步。
- **AI 贡献规约**：AI 生成的 issue 与 PR 标题前加 `[AI Generated]` 标记并带类型标签（`[FEAT]`/`[BUG]` 等），未正确标记不予受理；细则见 CONTRIBUTING.md。

## [5.9.2] - 2026-09-01

### Changed
- **CR3BP/BCR4BP rust event path EOM sunk into Rust** (#594, #546 disposition 2): `backend="rust"` event propagation no longer pays a cross-language callback per RHS evaluation. `solve_ivp_events` (`e2m2e/integrators`) gains a kernel-dispatch form for its EOM argument: passing a `RustEomKernel(kernel, params)` identifier (`cr3bp`/`cr3bp-with-stm`/`bcr4bp`/`bcr4bp-with-stm` + dimensionless params table) routes the RHS to a new `solve_ivp_events_kernel_py` binding that evaluates every step's RHS inside Rust, reusing the exact `e2m2e-forces` CR3BP/BCR4BP EOM/STM kernels behind `propagate_cr3bp_stm`/`propagate_bcr4bp_stm` (`cr3bp::stm_derivative` made `pub` so the `A·Φ` multiply is not duplicated); user-defined event functions keep the existing Python callback spec mechanism, and event semantics stay as-is (in-step bisection, no dense output, ADR 0020 decision 4). `CR3BP_Dynamics`/`BCR4BP_Dynamics` dispatch `_propagate_with_stm_rust_events`/`_propagate_state_only_rust_events` to the kernel identifiers; result contract unchanged (`t_events`/`y_events` per-event ndarray lists, states (n,6), stm (n,6,6), `last_trajectory`/`last_stm` side effects); `backend="scipy"` untouched, and the generic `solve_ivp_events` + Python-callback route remains for other dynamics classes (ephemeris etc.) and as the equivalence reference — states/STM/event times verified to match it within tolerance in `tests/numerical/integrators/bindings/test_solve_ivp_events_kernel.py` and `tests/algorithm/dynamics/test_rust_events_kernel.py`. Rust↔Python ABI bumped to v23 (new pyfunction; the v22 line the history comment was missing is recorded back).
- **Transport layer collapsed into a single execution core; injected Config crosses the worker boundary** (#601, ADR 0014 amendment): new `execution.py` owns tool-spec lookup, validation, error translation, and canvas frame extraction behind one entry — `execute_tool(facade, tool, arguments, *, progress_callback, binary_dtype) -> (envelope, frames)`; the MCP server and the sidecar become thin adapters and the worker subprocess executes through the same core. Two correctness/consistency repairs ride along: long-running MCP tools (`transfer_design`/`orbit_family_generation`) had silently discarded the constructor-injected `Config` — the worker request now carries the serialized config (`Config.to_payload`/`from_payload`; unknown fields raise `INVALID_PARAMS` instead of falling back to environment defaults, making the `Config` field set a cross-process contract — pinned by a nail test that injects a config without env vars), and the sidecar's unknown-tool error code is unified to `TOOL_NOT_FOUND` (was `UNKNOWN_TOOL`). Tool-spec lookup builds one schema on demand (`tools.tool_spec`) instead of rebuilding every schema per call; `LONG_RUNNING_TOOLS` and the worker command (`execution.WORKER_ARGV`) live in the core so both transports (and tests) patch/consume one place; `_finite_or_none` is public (`finite_or_none`, `catalog_ingest.py`).
- **CLI subcommands now mirror the MCP tool surface** (#602, ADR 0014 decision 5): every `mcp_exposed` implemented Facade method gets a same-named CLI subcommand (underscores → hyphens) derived from the same `tool_inventory` — args generated from the same Pydantic request models (types, defaults, requiredness, descriptions in `--help`; bool via `--x/--no-x`, enums via choices, containers/`Any` fields as JSON strings), envelope JSON on stdout, `ok` → exit 0 / `error` → non-zero, progress on stderr. Long-running tools route through the worker subprocess (same `LONG_RUNNING_TOOLS`), so Ctrl-C kills the computation and injected `Config` semantics match MCP. The `mcp-serve`/`serve-stdio` deployment subcommands are unchanged. Derivation-consistency, help-contract, real end-to-end (catalog-query on an empty catalog), error-exit-code, worker-routing and interrupt-kill coverage in `test_cli.py`.

### Added
- **Sidecar wire-level job cancellation and live progress** (#607, ADR 0035 amendment): the GUI sidecar's `run_loop` is now a concurrent read loop — long-running tools (`execution.LONG_RUNNING_TOOLS`; the sidecar joins MCP as the second consumer of the single execution-policy list) execute in a worker subprocess on a background thread while the reader keeps consuming stdin. A new request line `{"cancel": "<job_id>"}` kills the in-flight worker subprocess and emits a `status: "cancelled"` envelope line (`meta.job_id` echoed; idempotent for unknown/finished jobs); the cancelled request itself never gets a result line (mirrors MCP semantics). Cancellation racing job startup is deterministic: the job handle (cancel event + process slot) is registered synchronously in the reader before the worker thread spawns. Each job's output bytes (response line + frames) are written atomically under a lock, so frames never interleave across jobs; multiple concurrent long jobs are allowed (keyed by `job_id`, uncancellable without one; no queueing policy). Long-tool progress lines now forward the algorithm layer's real fractions via the worker, superseding the single fake percent=0 start line for those tools; short tools keep the start line. The worker subprocess protocol (internal to e2m2e) gains an optional request `binary_dtype` and a result-line `binary_frames: N` followed by N raw frames in the ADR 0035 §3 format (`frames.read_raw_frame` added for the pump); `frames.py` moved from `sidecar/` to `接口层` (the execution core's canvas extraction shares the codec; byte format and magic unchanged). Worker robustness: a crash without a result line surfaces as `WORKER_CRASHED` instead of silence, frame-decode failures as `INTERNAL_ERROR`, and the cancel path closes silently so the cancelled line stands alone. Documented in `docs/adr/0035` (amendment; supersedes the deferral in ADR 0014's #601 amendment).

### Fixed
- **Native-symbol absence now skips instead of failing; ghost test directories gated** (#603): the two spatiography failures on environments whose compiled extension lacks `propagate_geocentric_fate_map_py` (`test_map_smoke_with_gateway_note`, `test_ems_model_routes_through_facade`, and the sidecar binary roundtrip) are now skipped with the `make dev` remedy instead of hard-failing, via a `requires_native_symbols` guard aligned with the `requires_spice` precedent (`tests/kernel_helpers.py`; reason reuses the `spice_ext` wording pinned by existing tests). The guard reads `sys.modules` before importing — `import a.b as x` binds the parent package attribute preferentially, which made monkeypatched stand-ups ineffective. A meta-gatekeeper (`tests/_meta/test_no_ghost_test_dirs.py`) fails on directories containing only `__pycache__` (24 removed; legitimate fixture directories unaffected), with a repeatable `make clean-tests` target plus `scripts/clean_test_residue.py` (report by default, delete with `--fix`).

## [5.9.1] - 2026-08-31

### Changed
- **`normal_form` dynamical-substitution second derivative upgraded to high-order Vandermonde coefficients** (#544): `_second_derivative` in `e2m2e/algorithm/normal_form/dynamical_substitution.py` replaces its 3-point central difference (O(h²) interior, and first-derivative values at the endpoints — an O(1) error: measured max error ~2.7e1 on `sin(3t)+0.5cos(7t)`, non-converging in dt) with qiao's `deriv(deriv(y))` two-pass application of the migrated `list_deriv` (high-order interior central stencil, high-order one-sided endpoint stencils; imported lazily because `center_manifold` → `quasi_floquet` → this module would cycle at module level). Measured max error vs the analytic second derivative drops to 4.2e-3 at dt=0.05 and 2.3e-6 at dt=0.02 including the first/last sample (interior ≤4.1e-5 at dt=0.05). Call contract unchanged (equally spaced samples + dt → same-shape array; zeros for <2 samples; column-wise for 2-D input). Downstream (`_bdot2a` → `Adot`/`Wdot_poly`) is bit-identical on the pure-CR3BP smoke chain — its trajectory degenerates to a fixed point there, so Bddot ≡ 0 under both schemes; the improvement shows on generic data, where the old endpoints fed first-derivative values into `Adot`. Equivalence tests (analytic comparison including endpoints, dt-convergence, shape contract) in `tests/algorithm/normal_form/test_dynamical_substitution.py`.

### Added
- **Machine-enforced ADR 0037 time-budget gate** (#548): the 10 s per-test ceiling (ADR 0037 Decision 1) is now enforced by the suite itself instead of manual discipline — at session finish every test's call-phase wall-clock is audited against its budget (the 10 s default or an explicit `@pytest.mark.time_budget(<seconds>)` override, comment-required), and any violation fails the run with a remedy report (shrink scale, or move to `scripts/` diagnostics/benchmarks). The audit aggregates across xdist workers and works in single-process runs alike. xdist workers now pin their rayon/BLAS thread pools to 1 via conftest (`setdefault`, so explicit overrides win): full-core pools per worker inflated an isolated 6.5 s test to 19 s under `-n auto` on a 16-core box, distorting any wall-clock accounting. Reference invocation for budget calibration is a modest worker count (green at `-n 4`: 2213 passed / 34 skipped / ~31 s). The NSGA-II parallel-consistency test carries the first documented override (`time_budget(30)`, ≥2× its worst observed run; irreducible Windows spawn per the ADR amendment). The audit logic is unit-tested in `tests/_meta/test_time_budget.py` alongside end-to-end subprocess scenarios (violation exit codes, sorted multi-violator reports, override semantics, xdist aggregation, malformed-marker usage errors). Documented in `docs/adr/0037` (Amendment 2026-08-30).
- **`transfer_design` top-N feasible candidates contract** (#583, ADR 0040 amendment): `TransferDesignRequest`/`transfer_orbit` gain `top_n: int | None` (validated 1–50; `None` default keeps every response field identical to the single-solution contract). When enabled, converged results carry `candidates` — up to N `TransferCandidate` entries sorted by reported `delta_v_km_s` ascending, each with `delta_v_km_s`/`tli_epoch`/`tof_sec`/`trajectory` + `trajectory_times` snapshot annotated with the ADR 0040 `state_frame` vocabulary, plus two markers: `selected` (exactly one; Δv and trajectory identical to the top-level result the default path picks) and `refined` (Δv provenance: shooting-refined top-level grade vs pre-refinement grid estimate). Decisions recorded in the amendment: only the selected solution is refined (N−1 candidates return raw grid solutions with `refined=False`); unrefined snapshots are free-flight arcs (LGA CR3BP re-propagation, WSB BCR4BP with the candidate's `sun_phase0`; snapshot propagation failure degrades that candidate to `trajectory=None` only); catalog ingestion stays selected-only (`build_transfer_record` untouched, `SCHEMA_VERSION` stays 1). Backends without a candidate set return exactly one candidate under `top_n`: `low_thrust` (`force_model_state` frame, no `trajectory_times`, `tli_epoch=None` on the direct-`departure_state` path) and HMN (whose `tof_range` multi-TOF surfacing is deliberately deferred). Emission order is reported-Δv ascending and selection travels by marker, not position; truncation keeps the selected; zero-result searches emit no candidates. Recommended count `DEFAULT_TOP_N = 5` (tod #430's initial proposal) exported from `e2m2e.algorithm.transfer`. Facade translates result candidates to the new `TransferCandidate` response model (`candidates=None` when not enabled; ndarray → list like the top-level trajectory); MCP schema picks the field up automatically (transfer tools stay inline-JSON).
- **Long-running tool cancellation via worker subprocess isolation** (#588, #576 Phase 2, ADR 0014 amendment): `tools/call` for `transfer_design` and `orbit_family_generation` now executes in a one-shot worker subprocess — the interface-layer `mcp.worker` module, run with `python -m`, reads one JSON request line on stdin (`{"tool", "arguments"}`), writes throttled progress lines plus one final result line (the unified envelope) on stdout, and exits 0; it imports no mcp SDK (envelope/tools/facade only, same dependency constraint as the sidecar). MCP `notifications/cancelled` (the SDK's interrupt mode cancels the handler scope) and client disconnect (EOF tears down the dispatcher task group) both propagate to a kill: `run_tool_in_worker` awaits the worker on fully cancellable streams and on cancellation kills the process and reaps it inside a shielded scope before re-raising — the cancelled request is never answered. Data safety rests on the existing one-shot atomic catalog write (tmp + `os.replace`): a kill loses at most the current task, never committed records. Progress forwarding survives the process boundary (worker lines forwarded from inside the event loop; the thread-path `run_coroutine_threadsafe` reporter would deadlock on the loop thread); a worker dying without a result line surfaces as a structured `WORKER_CRASHED` error with the exit code. Windows spawn overhead measured at ~1.3 s per roundtrip (interpreter boot + imports) against minutes-level computations. Other tools keep the thread-pool path unchanged. Documented in `docs/getting-started/mcp.rst` (Tool cancellation) and `docs/adr/0014` (amendment).
- **Spatiography phase 3: Gallardo resonance widths / secular loci / vZLK, MEGNO chaos kernel with fate classification, and the six-region dynamical-map pipeline** (#578, #579, #580, ADR 0041 Phase 3): three additions to `e2m2e/algorithm/spatiography/` plus two MCP tools (tool inventory 22→24 per the 5.9.0 counting; 18 registered as implemented). (a) `resonances.py` extended with Gallardo's numerically averaged perturbing function (Eqs. 100–104: coplanar slice, 2ρ_H close-encounter truncation, Simon 1994 lunar elements, γ=0 invariance) yielding resonance half-width envelopes and the σ_s/σ_u stability convention (K's a-direction Hessian negative-definite ⇒ σ_s takes the R minimum); new `secular.py` with the secular precession frequencies (Eqs. 47/56), apsidal-line stationary loci (Eqs. 75–78), and vZLK phase portrait, characteristic frequency, timescale, and validity screen (Eqs. 64–71); MCP tool `spatiography_resonance_atlas` returns the three products and registers the `element_space_ai` / `vzlk_phase_plane` frame vocabularies. (b) Rust `megno.rs`: CR3BP/BCR4BP 14-dim augmented propagation (state + tangent variation + I₁/I₂ accumulators, Eq. 142) with δ·δ̇ taken over the full 6-dim phase space (the origin of the Ȳ→2 baseline) and step-boundary renormalization; FFI `propagate_cr3bp_megno_py` / `propagate_bcr4bp_megno_py` (GIL released); `fate.py` with fate diagnostics (escape / reentry / lunar impact / minimum distances / lunar-Hill entry count) and the eight-class fate classifier. (c) Rust `cartography.rs`: geocentric EM/EMS point-mass kernels (Moon/Sun on fixed Keplerian ellipses from ephemeris initial values, isolated evolution), 16-dim augmented propagation with in-loop fate-event detection (reentry/impact/escape early stop, lunar-Hill counting, min-distance tracking, max_step=6h perilune-miss guard), the named 2027-08-02 eclipse-epoch scenario and Table 4 six-region grid driver with the EM/EMS per-region comparison protocol, and MCP tool `spatiography_dynamical_map` (large arrays via the sidecar five-frame contract: Ȳ / fate id / escape epoch / min selenocentric / min geocentric distance, E2M2 frame); full-map production entry `scripts/spatiography_map_production.py`. Free parameters (MEGNO threshold band 0.2/1.0, lunar-impact criterion, terminal precedence, grid resolution, max_step) registered in the ADR 0041 phase-3 amendments.
- **`transfer_design` inertial-frame arc: `state_frame` vocabulary gains `gcrs_km`** (#584, ADR 0040 amendment): `TransferDesignResult`/`Response` gain `trajectory_gcrs_km` — geocentric origin, non-rotating axes (GCRS convention), km/km/s — row-aligned with `trajectory` and sharing `trajectory_times` (times not duplicated); the top-level `state_frame` still labels the synodic main arc, the inertial segment is self-describing via the vocabulary value `gcrs_km`. HMN takes the geocentric two-body arc before the display transform as-is; LGA/WSB rotate the synodic arc back to inertial (+[μ·DU, 0, 0] shift, Rz(ω·t) rotation, ω×r velocity term; θ₀=0 idealized orientation, no ephemeris semantics); `low_thrust` and zero-result searches return `None`. Transfer catalog records gain a `transfer/states_gcrs_km` NPZ segment (key absent when the field is None; times shared with `transfer/times`); `SCHEMA_VERSION` unchanged, zero index/filter changes. Tests: analytic ground truth for the conversion kernel (co-rotating point / inertially-static point / round trip), HMN two-body conservation, LGA/WSB hand-written inverse transform restoring the synodic geometry row by row, record-segment and envelope passthrough.
- **Orbit taxonomy: 42-label classification kernel with ingest labeling and response enrichment** (#581, ADR 0042): new pure-derivation subpackage `e2m2e/algorithm/orbit_taxonomy/` — a 42-label vocabulary (STK CODE wording, e2m2e's own analytic criteria) and classifier (whole-trajectory / minimal-geometry dual input, criterion cascade, multi-label, `unclassified` fallback), criteria anchored by full-member regression on the packaged baseline plus synthetic criterion-level cases for butterfly/dragonfly/vertical/lyapunov/resonance (ADR 0042 verification status table). Catalog ingest now labels records from measured geometry (`taxonomy_labels` plus member labels; design-side family labels kept as provenance, conflicts warn but do not fail); the derived SQLite index gains taxonomy columns (legacy tables rebuilt on detection). Responses enriched for `design_orbit` / `orbit_family_generation` / `catalog_query` / `catalog_get`; `orbit_propagation` deliberately not enriched (ephemeris force-model tool, deviation noted in ADR 0042). The packaged baseline's 13 families are backfilled; `catalog_promote` inherits member labels.

### Fixed
- **baseline dpo family members 0–3 were retrograde** (#587): the DPO design corrector `_correct_dpo` (`e2m2e/algorithm/family/cr3bp_orbits.py`) checked only the period-jump spurious solution, but the fixed-x0 symmetric correction (`setup_2D_symmetric_x_fixed_x0`) has coexisting prograde and retrograde solution branches at the same x0 — the family walk hopped onto the retrograde branch at the small-amplitude end, so the packaged baseline shipped 4 retrograde members (geometrically small retrograde lunar orbits, classified `distant_retrograde` per ADR 0042) and the 2000/2392/2878 km grid points could not resolve at all (11/20 hits). `_correct_dpo` now validates prograde moon-centered angular momentum after convergence (h_z = (x − x_moon)·vy > 0, equivalently vy0 < 0 at the near-side x-axis crossing) and rejects retrograde-branch solutions through the same `Cr3bpOrbitError` path as the period-jump check, so `_walk_family` backs off half a step and retries on the prograde branch. Baseline regenerated (`scripts/generate_catalog_baseline.py` + backfill): 14/20 grid points hit (was 11), amplitude envelope 2011–21010 km (was 3438–21010), all members prograde — record-level `taxonomy_labels` drop `distant_retrograde`, and the previously unreachable small-amplitude members classify as `low_prograde_*`. Regression suite `tests/algorithm/family/test_dpo_prograde_branch.py` (retrograde-branch guess rejected at the corrector level; `design_dpo` prograde sweep at 2000/5000/15000 km); the baseline taxonomy test's dpo expectation narrowed accordingly; ADR 0042 reproduction note updated (fixed).
- **NRHO L2 family generation returned the wrong hemisphere** (#586, ADR 0042): the Rust NRHO kernel's L2-branch hardcoded seed is itself a southern-family orbit (vy<0 crossing with z0<0), so the `state[2] *= z_sign` mirror semantics were inverted — a northern request produced the southern family and vice versa. The seed's z0 is negated to a northern-fold baseline member (vz=0; period and closure preserved by the z→−z mirror symmetry). Packaged baseline-nrho-l2 regenerated through the standard pipeline and backfilled with taxonomy labels: all members have z0<0, `halo_class=1 ↔ halo_l2_southern` is consistent, and the ingest conflict warning is gone. New four-way geometry regression (L1/L2 × north/south: stored-state vy<0-crossing z0 sign plus measured taxonomy primary); the baseline hemisphere test gains a halo_class↔geometry consistency assertion; ADR 0042 reproduction note updated (fixed). The Python `design_nrho` single-orbit path and the L1 PAL path were verified correct and untouched.

### Docs
- **Station-keeping chapter added** (#541): new `docs/algorithms/station-keeping.rst` section covering the station-keeping workflow and the persisted parameter-calibration rationale (Monte-Carlo dispersions and maneuver budget provenance).
- **Dynamics-layer Python numerical-path dispositions registered** (#546): maintainer rulings recorded for three paths in `docs/architecture/numerics-migration-status.md` — the events scipy backend stays in Python deliberately (dual backend, ADR 0020 decision 4), CR3BP/BCR4BP rust event-path EOMs are slated for sinking (#594, MIGRATING), and the ephemeris N-body Jacobian kernel stays in Python (reopen after hot-path measurement). Production consumers of the scipy event semantics listed as `spatiography/fate.py` only (`transfer/multi_impulse.py` uses no events; its `backend="scipy"` refers to the SLSQP NLP solver).

## [5.9.0] - 2026-08-30

### Added
- **Cislunar spatiography: region-taxonomy analysis kernel and three MCP tools** (#577, ADR 0041): the five-province taxonomy of Rosengren et al. 2026, *The Astrodynamics Primer on Cislunar and Translunar Space*, §5 (terrestrial → cislunar inner/outer belt → circumlunar → translunar → heliocentric) lands as the new pure-derivation subpackage `e2m2e/algorithm/spatiography/` — `scales` (Laplace radius, geocentric and selenocentric; Hill sphere; four SOI definitions including the Battin asymmetric one; tidal parity; Tisserand criterion), `resonances` (the 40-entry resonance ladder of Primer Tables 1–2), `regions` (the five-province classifier under the Table 1/4 dual criteria, with deliberate-overlap multi-labeling and Jacobi Cases I–V plus exact critical values), and `boundaries` (synodic-frame boundary geometry and the (a,e) corridor curve families). Its constants come from a new `[primer]` section in `constants.toml` plus `data/constants/primer.py` (SPICE GMs, Simon 1994 lunar elements, GGM02 J2/R⊕, IERS sidereal day; `ConstantSource` gains SIMON1994/GGM02/LEGNARO2024). Three new MCP tools `spatiography_scales`/`spatiography_classify`/`spatiography_boundaries` (tool inventory 19→22): `classify` is the first consumer of the `synodic_barycentric_nd` state_frame vocabulary and `boundaries` registers `element_space_ae`. Golden values are reproduced bit-for-bit (r_L = 48812.40 km, ρ_H = 61364 km, Battin 52009/64201 km, a_TP = 447948 km, derived T☾ = 27.34460 d, full Tables 1–2); the reproduction traps (derived T☾, the ρ_H approximation, the Table 2 mass factor (GM☾/GM⊕)^{1/3}, the Battin-angle zero at anti-Earth, deliberate-overlap multi-labeling) are encoded in the tests and ADR 0041. Documented in `docs/algorithms/spatiography` and the glossary.
- **`transfer_design` maneuver events contract** (#575, ADR 0040 amendment): `TransferDesignResult`/`TransferDesignResponse` gain `maneuver_events` — `{kind, t_sec, dv_km_s, note?}` entries with `t_sec` in seconds since TLI and `kind` ∈ `departure`/`perilune`/`arrival` (open enum). HMN emits departure (t=0) + arrival (t=tof; arrival *is* perilune, no separate event); LGA/WSB emit departure + perilune + arrival, with perilune time taken from the refinement's `perilune_time_dim` scaled by the same leg's characteristic time as the trajectory join (event time and geometry consistent by construction) and `dv_km_s=0.0` (the velocity kink is refinement's implicit correction, not in the Δv accounting per ADR 0040 §4); low_thrust stays empty (SPICE ET time basis, deliberately not converted). Total Δv remains the scalar sum of nonzero events. The legacy details Δv fields (`dv1_km_s`/`dv2_km_s`, `dv_departure_km_s`/`dv_arrival_km_s`) keep emitting unchanged for one release and are annotated deprecated in their docstrings pointing at `maneuver_events`.
- **Converged transfers auto-ingest as catalog transfer records** (#574, ADR 0040 amendment): `transfer_design` with a trajectory now writes a catalog record via the ADR 0031 `_auto_catalog` seam — `source_tool="transfer_design"`, classification keys `None`/`False` (no orbit-family semantics), transfer metadata in `scalars` (`transfer_type`, `delta_v_km_s`, `tli_epoch`, `tof_sec`, `state_frame`, `n_points`), arrays under the `transfer/` segment prefix (`transfer/states`, `transfer/times`), and the backend `details` block stored as-is under `details` (with the #575 `maneuver_events` appended — the shared contract per the ADR amendment), surfaced through `catalog_get`/`catalog_promote` via a new optional `CatalogRecordResponse.details` field (None for other record types). `SCHEMA_VERSION` stays 1; the derived SQLite index grows `transfer_type`/`delta_v`/`tli_epoch` columns and the summary/query surface gains `transfer_type`/`delta_v_km_s`/`tli_epoch` filters (`CatalogFilter` + `CatalogQueryRequest` with range validation); legacy index tables missing the columns are detected on open and rebuilt from record files (ADR 0031 decision 5). String-epoch runs index `tli_epoch` as NULL (range filters apply to numeric epochs only); diverged runs and trajectory-less responses ingest nothing; responses expose `record_id` like orbit tools.
- **MCP progress notifications for long-running tools** (#576 Phase 1): tools/call requests carrying a `progressToken` in `_meta` now receive `notifications/progress` with a monotone fraction in [0,1] (`total=1`) and a message — `transfer_design` reports start/end plus the WSB grid-search task counter mapped into (0.1, 0.9) (threaded through `transfer_orbit(..., progress_callback=...)` from the Rust `spawn_progress_drainer` channel), `orbit_family_generation` reports stage-level start/end only (single Rust call, no per-member channel). New interface-layer `mcp.server.make_progress_reporter(context)` bridges worker threads to the event loop: `asyncio.run_coroutine_threadsafe` onto the loop captured at creation (callbacks may fire from the Rust drainer OS thread, where `anyio.from_thread.run` cannot deliver), blocking send for backpressure and ordering, intermediate notifications throttled to 100 ms (final fraction-1.0 never throttled), delivery failures swallowed — progress never affects the computation. The callback is injected through the envelope layer as filtered extra kwargs (`dispatch_tool`/`invoke_tool(..., extra_kwargs=...)` matched against the method signature), so tools without a `progress_callback` parameter are unaffected; requests without a token take the zero-overhead path. Tool cancellation is explicitly out of scope (planned follow-up: subprocess isolation). Documented in `docs/getting-started/mcp.rst` (Progress notifications).

### Changed
- **Test suite purged of end-to-end debt back to the API-contract + math-derivation core** (ADR 0037 amendment): the default gate had re-accumulated heavy real-computation tests (real family generation, ephemeris-correction, whole-force-model propagation, production-scale grid searches) past the ADR's Phase 1–3 scope. Full-suite runtime dropped from `2164 passed / 29 min` to `1981 passed / 31 skipped / ~37 s` (xdist `-n auto --dist loadscope`) — 49 files changed (19 end-to-end files deleted with their registry/API contracts kept in place, 30 surgically shrunk), net −5304 lines. No default-suite test now exceeds the 10 s per-test ceiling (slowest: NSGA-II parallel-consistency at ~9.6 s, dominated by irreducible Windows `ProcessPoolExecutor` spawn). Shrinks kept assertion semantics intact: the REQ-003 Jacobi-conservation test moved to the `_walk_family` seed-side DPO amplitude (25000 km converges in one correction vs ~10 s at 20000 km; conservation is amplitude-independent), the value-function gradient test hoisted a loop-invariant `np.gradient` and coarsened its grid (which widens the asserted spline-vs-central gap), and the Jacobi-window grouping test stubs `generate_rust_family_windows` while the window-membership tests keep real generation. Production-side floors flagged but not changed (need maintainer decision): `MIN_TRACE_MEMBERS = 200` and the 25000 km / 1e-12 Rust family-generation defaults impose a ~5–6 s floor on every catalog window/sweep test. Recorded in `docs/adr/0037` (Amendment 2026-08-30).

## [5.8.10] - 2026-08-30

### Added
- **`transfer_design` responses carry a `state_frame` data-frame label** (#572, ADR 0040 amendment): the converged-transfer trajectory contract (5.8.9) declared the frame in prose only, so LLM/GUI consumers had to guess which coordinate system the data uses. `TransferDesignResult.state_frame` is now derived in `__post_init__` from the transfer type — HMN/LGA/WSB → `synodic_barycentric_km` (Earth-Moon synodic rotating frame, barycenter origin, physical km/km/s per the ADR 0040 contract), `low_thrust` → `force_model_state` (the force-model state system, i.e. the known inconsistency recorded in ADR 0040). Transfer types without a derivation rule raise `ValueError` unless the field is set explicitly — the documented extension path for future vocabulary (e.g. `gcrs_km`, `synodic_barycentric_nd`); the six existing construction sites are unchanged. `TransferDesignResponse.state_frame` is `Literal["synodic_barycentric_km", "force_model_state"]`, kept string-identical to the algorithm constants (the models schema surface stays light-dependency and does not import the transfer package); the Facade passes it through via `cast` (an out-of-vocabulary explicit override would additionally be caught by pydantic validation at response construction), and the MCP/sidecar schema gains the field automatically. ADR 0040 gained an amendment section; the field lands directly in the version that merges it, no deprecation window.

## [5.8.9] - 2026-08-29

### Added
- **`transfer_design` returns the converged transfer trajectory and `trajectory_times`** (#568, ADR 0040): HMN/LGA/WSB previously returned `trajectory=None` even on convergence - the contract existed but no producer populated it. Unified contract (ADR 0040): `trajectory` is `(n,6)` in the Earth-Moon synodic rotating frame, barycenter origin, physical km/km/s; `trajectory_times` is `(n,)` seconds from TLI. HMN samples 200 points along the two-body/Lambert arc (`multi_impulse.propagate_two_body` public wrapper) and applies a phase-aligned display transform (`eci_to_synodic_display` - arrival direction into the +x half-plane, geocenter->barycenter shift; a two-body-geometry display convention, not ephemeris-consistent, documented in the ADR). LGA/WSB no longer discard the arrival-leg arc already re-propagated inside refinement (`_refine_lga_candidate`/`_refine_wsb_candidate` now return `(candidate, arrival_arc|None)`); the departure leg is re-propagated in CR3BP (LGA) / BCR4BP (WSB) and joined (`_propagate_synodic_leg`, `_join_transfer_legs`). Assembly propagation failure degrades to a warning with `trajectory=None`. `TransferDesignResult`/`TransferDesignResponse`/Facade gain `trajectory_times`; the MCP/sidecar path inlines it in JSON (no `_BINARY_TOOLS` change). `low_thrust` is unchanged (force-model state frame, known inconsistency recorded in ADR 0040).
### Fixed
- **WSB delta-v unit mixing** (#566): `_wsb_worker` compared a dimensionless `total_dv` against the km/s-semantics `max_total_dv` threshold, and `_refine_wsb_candidate` produced `dv_departure`/`dv_arrival` in km/s on the success branch while the failure branch kept them dimensionless - the reported `delta_v` mixed the two unit systems. Threshold comparison now divides by the characteristic velocity (`max_total_dv / vu`, mirroring `lga.py`), the refine success branch is normalized back to dimensionless, and `_transfer_orbit_wsb` multiplies the departure/arrival burns by the respective CR3BP/BCR4BP characteristic velocities to report a consistent km/s total. Rust and Python backends kept in sync.

## [5.8.8] - 2026-08-29

### Added
- **`make docs` local Sphinx build entry point**: mirrors the CI Docs workflow (`uv sync --group docs --no-install-project` + `sphinx-build -b html docs docs/_build/html`), following the repo-wide `--no-sync` convention so it never triggers the duplicate editable build (issue #478); requires `make dev` first for the autodoc-importable extension. Docutils-level warnings (e.g. the fullwidth-paren docstring gotcha) can now be caught before CI.
- **IAS15 integrator and force-model parametric variational equations** (ADR 0038): adopts two algorithms from ASSIST (Holman et al. 2023). IAS15 (15th-order Gauss-Radau predictor-corrector with compensated summation) is implemented from the published algorithms (REBOUND/ASSIST are GPL; no code referenced); over long arcs round-off accumulates per Brouwer's law (n^1/2), with automatic step shrinkage near close encounters. Available via `ForceModel.propagate(integrator="ias15")`, with `with_stm` support. The STM augmented system gains force-model parameter sensitivity columns (`sens_params=["srp_cr", "drag_cd"]`, requires `with_stm=True`) - ASSIST-style first-order variational equations for the Cr/Cd partials - for orbit determination and covariance propagation. New Rust binding `propagate_compiled_ias15_py`; `propagate_compiled_stm_py` takes an optional `sens_params` (ABI v22). Under ephemeris force models IAS15's effective accuracy is limited by ephemeris sampling smoothness (~1e-11 relative); the engine detects this noise floor and raises the effective tolerance instead of rejecting steps indefinitely. MERCURIUS (Rein et al. 2019), the hybrid symplectic integrator, was evaluated and does not match this repo's problem domain; not adopted (rationale in ADR 0038).
- **Low-thrust discrete-gear and variable-duration-arc Hermite-Simpson collocation** (#555): `LowThrustCollocation` gains `solve_discrete(levels)` - each interval's throttle pinned to a gear in `{0, 60, 100}` % on a uniform grid (each segment's midpoint takes its interval gear, no interpolated throttle; minimum arc duration 1 h enforced as `(tf - t0) / n_segments >= 3600` s; NLP variables are node states and thrust directions only) - and `solve_variable_time(levels)` - same gear set with interior node times as NLP decision variables (`t0`/`tf` pinned; per-node decision vector `[state (7), control (3), time (1)]`; 1 h minimum arc as an inequality constraint plus a duration pre-check). Both maximize final mass and return the `LowThrustShootingSolution` container shared with the shooting solver. New Rust bindings `lowthrust_discrete_collocation_defects_py` and `lowthrust_variable_time_collocation_defects_py` (takes explicit `t_nodes`).
### Fixed
- **Variable-time collocation objective read the wrong mass slot** (#555): `_fuel_objective_vt` returned `-z[7*n_nodes+6]`, which is the placeholder throttle column of the controls block (ignored by the dynamics by convention), not the final mass - the maximize-final-mass NLP was pressing on a phantom quantity. Now unpacks node states and reads `states[-1][6]`, mirroring the continuous objective; regression `test_variable_time_objective_is_final_mass` (sentinel construction separating the two slots).
- **Body-fixed kernel list gained the predicted Earth PCK for future epochs** (#556): designing an orbit at a future epoch plus year-scale propagation crossed the end of `earth_latest_high_prec.bpc` (~mid-2026) and the Rust ephemeris cache build raised SPICE `FRAMEDATANOTFOUND` (J2000→ITRF93 orientation unavailable). `SPICEEarthPredictedKernel.bpc` is now inserted before the historical PCK in `_BODY_FIXED_KERNELS` (`algorithm/design/design_orbit.py`), `_kernel_paths` (`algorithm/station_keeping/monte_carlo.py`), and `BODY_FIXED_KERNELS` (`tests/kernel_helpers.py`) - SPICE's last-loaded-wins rule keeps the higher-precision historical reconstruction for past epochs while predicted data covers future epochs (predicted PCK ends ~2037-04). Regression `test_kernel_future_coverage.py` asserts load order and `pxform("J2000", "ITRF93")` through 2030 via the production load path.
- **MCP envelope fallback serialization preserves enum values** (#557): `_to_jsonable` in `mcp/envelope.py` fell through to the unknown-object placeholder for pure Enums, so responses taking the fallback path (`orbit_family_generation`, `catalog_get`) serialized `ConvergenceState`/`FailureCause` as `"<ConvergenceState>"` instead of `"converged"`/`"none"`. Added an `enum.Enum` branch returning the `.value`.
- **Catalog index connection unbound from the creating thread** (#559): the SQLite index connection was created with default thread affinity, so reusing a catalog opened in one thread from another (the `mcp-serve` stdio server's executor) raised `SQLite objects created in a thread can only be used in that same thread`. The index connection is now opened with `check_same_thread=False` and all catalog access is serialized through an `RLock`; query semantics are unchanged (single-process server, no cross-process sharing).
### Changed
- **Shared-kernel leaf modules fix three dependency-direction violations and make the CI import check enforce for real** (#545, ADR 0039): the ADR 0024 status contract (`ConvergenceState`/`FailureCause`/`ResultStatus`/`CAUSE_STATUS`) moved to the new package-root leaf `e2m2e.status` — `data.templates` and `algorithm.results` re-export with unchanged object identity, so all existing imports keep working (persistence/transport all use string values). The new `e2m2e.spice_ext` leaf owns the extension ABI gate (`_check_rust_abi`/`_abi_ok`) and exposes `spice_furnsh`/`spice_unload`/`enable_ephem_cache`/`disable_ephem_cache` directly from the compiled extension; `data/kernels/manager.py` now consumes it instead of crossing the numerics facade (dual-instance SPICE bridging per ADR 0016 unchanged), and `e2m2e.integrators` imports no algorithm/data symbols while keeping a thin `require_rust_extension` shell (ABI core shared, symbol check still against facade globals — all algorithm-layer call sites untouched). `design_orbit` replaces its `TYPE_CHECKING` import of `api.models.DesignOrbitRequest` with a minimal 22-field `Protocol` the api model satisfies structurally. `scripts/check_layer_imports.py` v2 resolves relative imports, expands `from e2m2e import <layer>` aliases, scans package-root modules (shared-kernel leaves and the facade import no layer), and adds `integrators`/`mbse` to the forbidden tables — full-repo simulation showed exactly the three audited seams and zero pre-existing violations. Four test files migrated their ABI/SPICE monkeypatch targets to `spice_ext`.
- **`make check` now runs the full CI check set** (local/CI drift fix): previously `make check` covered only `cargo fmt/clippy` + `ruff`, while `ci.yml` additionally ran `scripts/check_layer_imports.py`, `scripts/check_deleted_dir_refs.py`, and `mypy e2m2e/ --ignore-missing-imports` — a local-green/CI-red failure mode (previously hit with an outdated local ruff missing E501). The three are appended in CI order and a Makefile comment pins the constraint "keep in sync with ci.yml (CI does not invoke make)". `mypy` and `pytest` are invoked via `python -m` — on Windows the uv console-script trampolines can fail with "trampoline failed to canonicalize script path" (which broke the existing `make test-python` invocation; `ruff` ships a native exe and is unaffected). Root Makefile preamble reorganized into sectioned blocks (Python/uv, env exports, test params & shared commands) with condensed comments — no behavior change — and the duplicated `uv sync --group dev --no-install-project` in `dev`/`dev-release` factored into a `DEV_SYNC` variable. All documented target names unchanged (README/ADR references untouched); `docs/Makefile` and `docs/report/Makefile` untouched.
- Repository navigation story now lives at the entry points: README and the Sphinx landing page open with the map and the one-orbit-task journey; package and crate docstrings point back with a one-line reference.
- Corner quotation marks (U+300C/U+300D) removed repo-wide per project convention.
- **Documentation consolidated to English-only** (#549, #551): main README converted to English-primary with a new `README.zh-CN.md` Chinese mirror; repo-wide docs and public API docstrings bilingualized (#549) then consolidated to English-only (#551, 96 bilingual md/rst files); MBSE generation chain switched to English output; `docs/conf.py` `language = "en"`; CHANGELOG policy rewritten (new entries in English; released entries stay in the Chinese they were written in, immutable).
- **family_generation contract suite ~4x faster** (#552): `max_step` 0.01 → 0.05 and rtol/atol 1e-12 → 1e-9 (screening-level tolerances per ADR 0021), `member_limit` 2 → 1 for the two cost-dominated families; 54 tests from >300 s to 77 s with all contract assertions unchanged.
- **Misc cleanup** (#552): removed the never-implemented `homotopy.rs` module (332 lines, no bindings or callers; unrelated to the Python-side `homotopy_correction`); `srp.rs` references `SUN_MEAN_RADIUS_KM` directly instead of a static-table `unwrap` (removing the last bare unwrap in production code); the CR3BP parity test tolerance scales with reference magnitude (`1e-14 * max(1, |ref|)`) instead of demanding near-bitwise equality at components with |f| ≈ 68; atmosphere golden-value table exempted from the `excessive_precision` clippy lint (test-only).
### Docs
- **README drops the GMAT/DFH sub-100-meter propagation-accuracy claims** (#547): the comparison section no longer asserts meter-level agreement figures that were not backed by a reproducible benchmark; qualitative parity statements remain.
- **Technical whitepaper** (#554): bilingual (Chinese/English) LaTeX white paper under `docs/report/` - nine chapters (introduction, system architecture, spacetime reference and dynamics kernel, periodic orbit design, transfer orbit design, orbit control and Monte Carlo simulation, interfaces/data/ecosystem, comparison with existing tools, verification and conclusion), shared preamble, prebuilt PDFs committed, built with `latexmk -xelatex`, independent of the Sphinx build.
- **MCP user guide extended** (#558): `docs/getting-started/mcp.rst` +128 lines - interactive mission design (human-in-the-loop) workflow (reviewed loop, two status layers, chaining by `record_id`), a verified 13-call end-to-end session, a parameter cookbook of field-tested convergence recipes, and a troubleshooting section; Claude Code one-liner registration and MCP Inspector debugging notes.

## [5.8.6] - 2026-08-25

### Added
- **transfer_design 打通 low_thrust 分支**（#516）：`TransferDesignRequest` 补齐 `engine_config`（plain dict，facade 内构造 `EngineConfig`）、`initial_mass`、`n_segments`、`target_oe`、`solver_method`、`duration_days`、`departure_state`、`target_state` 字段，此前 facade 走 low_thrust 必然 ValueError。
- **通过 MCP 使用 e2m2e 用户指南**（#540）：新增 `docs/getting-started/mcp.rst` 并挂入快速开始导航——接入配置（通用 `mcpServers` / ZCode 工作区两种格式）、统一信封、13 工具速查表、典型工作流与注意事项（`target_ephemeris` 坐标系契约、单位约定、`catalog_delete` 不可撤销）；README 增设 MCP 章节给出配置示例，ADR 0014 状态行与 installation 可选依赖清单同步勘正。

### Fixed
- **target_ephemeris 坐标系契约写入文档**（#516）：`TransferDesignRequest.target_ephemeris` 字段 description 与 `transfer_orbit`/`_extract_target_state` docstring 明确：目标态按会合旋转系（synodic）物理单位解释并直接无量纲化，惯性星历须先经 `spacetime_transform(j2000_to_synodic)` 转换；此前下游把惯性星历直接传入时无任何提示，目标态几何全错。
- **LGA 搜索面外维度缺失与 Δv 单位语义**（#512）：`transfer_orbit("LGA")` 在发射倾角 ≥ 20° 时一律 INFEASIBLE：出发速度网格只有面内角，无面外自由度，候选在 dv 筛选前就被近月高度窗口筛光。`LgaSearchParams` 新增面外角网格（`out_of_plane_halfwidth_deg`/`n_out_of_plane`，中心随出发轨道面倾角缓慢负移，实测倾角 0°~90° 覆盖）；`LgaCandidate` 记录 `out_of_plane_angle`。同时修复 `max_total_dv` 语义：阈值 km/s 换算为无量纲后比较，`LgaTransferDetails` 与 `delta_v` 统一按特征速度换算回 km/s；ThreeBodyLambert 精化劣于网格候选时保留网格解（修复精化后 Δv 远超阈值仍报 CONVERGED）。
- **MCP 信封层降级序列化**（#526 补全，#540）：orbit_family_generation / catalog_get / catalog_promote 的响应含 ndarray/Orbit 对象，`model_dump(mode="json")` 抛 `PydanticSerializationError` 被兜底成 `INTERNAL_ERROR`，调用方拿不到任何结果（计算本身成功、记录已入库）。信封层 `_jsonify` 失败时降级为 python 模式转储 + numpy/Orbit 感知递归转换：ndarray 转嵌套 list，Orbit 取画布契约字段（states/times/period/family_type，与 sidecar 帧契约同款），System 鸭子类型透传 mu，未知对象以 `<类型名>` 占位。sidecar 二进制帧通道不受影响（共用 `dispatch_tool`）。
- **orbit_stability 标回 placeholder**（#510 决策，#540）：空参 schema 注册但处理函数要求 Orbit 对象入参，Agent 必然调用失败；按 placeholder 不注册的既定决策下架（tools/list 由 14 个变为 13 个），待记录引用式入参（`input_record_id`）落地后放开。
- **spacetime_transform 的 times 字段描述改为双单位契约**（#540）：原描述为 JD_TDB 时间值，对会合系转换是误导——实际要求无量纲会合时间 t_syn（0 = `et0_jd` 参考历元），误传 JD 会把换算历元推后上万年致 SPICE 星历越界（`SPKINSUFFDATA`）；现描述明确 GCRS↔EBCRS 用 JD_TDB、会合系转换用 t_syn。

## [5.8.5] - 2026-08-22

### Added
- **serve-stdio 族生成响应补 period 与 mu**（#525/#527）：orbit_family_generation 的二进制帧响应补充成员周期 period 与质量参数 mu，消费端无需再查内核即可从初态重采样。

### Fixed
- **catalog_get 进二进制帧映射**（#526/#528）：catalog_get 的响应含不可 JSON 化对象时改为走二进制帧路径，信封化失败不再炸进程。

## [5.8.4] - 2026-08-22

### Fixed
- **MCP/sidecar 工具回传 exclude_unset**（#524）：`dispatch_tool` 原先 `model_dump()` 全字段往返，未提供的可选字段被输出为显式 None，导致所有带 request_model 的工具在 serve-stdio 与 MCP 路径上被拒（#522）。改为 `exclude_unset=True` 只传调用方实际提供的字段，并加回归测试。
- **CI 星历内核 LFS 指针误判**：download_kernels 把未拉取的 LFS 指针文件（≤1 KiB 且以 `version https://git-lfs` 开头）视为不存在并重新下载。#517 起 kernels/*.bsp 由 git-lfs 跟踪，actions/checkout 未开 lfs 时按存在即跳过导致 CI 报 SPICE NOLOADEDFILES（v5.8.3 release test 4 项失败）。
- **清零测试代码的编译与 clippy 警告**（#521）：solve_ivp 测试未用变量加下划线前缀、测试常数 3.14 改 2.5 避开 approx_constant、needless_range_loop 改迭代器写法；atmosphere.rs 常量表保留文献原值不动。

### Changed
- **HJB 动力学热路径 powi 改乘法链**（#523）：cr3bp/ephemeris/planar_pal 的距离平方与立方倒数由 `powi(2)`/`powi(3)` 改为乘法，逐位结果不变，vector_field 提速约 37%（50M 次调用 4.1→2.6 ns/次）。

## [5.8.3] - 2026-08-22

### Added
- **MCP server 本体**（#510/#511，ADR 0014）：接口层的 `mcp.create_server(facade)` 落地：统一信封 `{status, data, error, meta}`（OrbitError 原样翻译，ValidationError → INVALID_PARAMS，未预期异常归 INTERNAL_ERROR 不泄漏 traceback）；工具规格由 `tool_inventory()` 纯派生（清单单一来源，placeholder 不注册）；工具调用经线程池避免阻塞事件循环。CLI 新增 `e2m2e mcp-serve`（stdio 传输），`[mcp]` extra 收紧为 `mcp>=2.0`，`[project.scripts]` 注册 `e2m2e` 入口。
- **平面全星历脉动会合系 Hamiltonian**（#498，ADR 0034）：`e2m2e-hjb-dynamics` 新增 `EphemerisPlanar`（feature `ephemeris`，随 integrators 的 spice 启用）：真实月球星历定义的时变脉动会合系（地心系，月球钉在 (1,0)），力为两主星点质量 + 太阳第三体（面内投影），非自治、5 维含质量或 4 维固定质量。ω、ω̇、脉动项全部由缓存的月球位置/速度/加速度导出，每个 RK 子步查一次星历缓存全网格复用，求解阶段零 cspice；min-fuel 控制解析消去（开关函数含质量协态项）；天体中心邻域按物理极限正则化（网格必命中主星坐标，MIN_DISTANCE 截断会产生伪加速度压垮 CFL）。配套：`EphemCache` 新增二阶导查表（`lookup_body_acceleration`）与 `enabled_span()`；`solve_hjb_py` 注册 `ephemeris_planar` 动力学（历元映射 et = et0 + t，构造期校验缓存覆盖求解窗，无新 PyO3 符号、ABI 戳不变）；`NegHamiltonian` 补时间参数反转（非自治必需）。验收：圆化定常极限退化对拍 `Cr3bpSynodic`（含地心↔质心坐标平移）、与 `compute_total_acceleration` 逐点力一致、小网格粗细模型回归（量级一致、等值面相关 >0.96）、求解全程零 cspice FFI。
- **GUI sidecar stdio 协议入口 serve-stdio**（#518/#519，ADR 0035）：新增 `sidecar/`（帧编解码 + 主循环），帧契约 magic 0x324D3245 / u8 dtype / u8 ndim / u32 shape / 小端 C 连续字节；JSON 行复用统一信封，响应行带 binary_frames 计数，帧后恢复 JSON 行流，进度行为可丢弃信封行。首个画布契约：orbit_family_generation 成员状态数组出帧（Orbit 不可 JSON 化，须声明 binary_dtype）。CLI 注册 `serve-stdio` 子命令；mcp 的 server 导出改惰性，sidecar 不依赖 [mcp] extra。

### Fixed
- **NRHO n_rev=2 合并层不收敛时回退单段两圈**（#508/#514）：9:2 贴月共振成员（近月高 ~1500 km）在 phase=0.5 下，两段独立打靶各自收敛后 seam 失配 ~10² km，合并层 LM 跳不出残差盆地（残差卡 9.4e2 km，容差 2e-2 km）；phase=0 端点恰好相反。两种策略按相位互补，无单一策略通吃。主路径保持生产默认（1 圈/段 + 合并层，#473）；NRHO 且 n_rev=2 主路径 DesignNotConvergedError 时自动回退单段 2 圈（无合并层）重试，回退路径 1500 km × 8 天 30 次迭代收敛到 2e-2 km；作用域不外推到 n_rev>2。

### Changed
- **de430/de440s 行星星历内核纳入 git-lfs 跟踪**（#517）：de430.bsp（115MB）超过 GitHub 单文件 100MB 限制，普通 git 无法推送，改用 git-lfs 入库；.gitignore 不再忽略 kernels/*.bsp，由 .gitattributes 的 LFS 规则管理。

## [5.8.2] - 2026-08-21

### Added
- **ToolboxLS 水平集/HJ 可达性求解器 crate**（#493）：自 Ian Mitchell 的 Toolbox of Level Set Methods 完整移植内核为 `e2m2e-levelset`（ACM 非商业许可，`LICENSE-ToolboxLS` 随附）：5 种鬼单元边界、一阶/ENO2/ENO3/WENO5 迎风格式、GLF/LLF/LLLF 耗散、odeCFL1/2/3 TVD Runge-Kutta、掩码/重初始化（含 Russo-Smereka 亚网格修正）与 TTR 后处理、隐式形状与集合运算、迭代法符号距离。验证 22 项全过：导数收敛阶实测 1/2/3/5、Burgers 方程与 Hopf-Lax 精确解对比 L∞ < 2e-2、重初始化误差 < 2.5 dx、双积分器 TTR 与解析解对照（LF 固有耗散误差随 51→101 网格收敛）。向量水平集与绘图动画不移植。
- **HJB 子系统：地月会合系 CR3BP Hamiltonian 与通用求解绑定**（#497）：新增 crate `e2m2e-hjb-dynamics`（Apache-2.0，与 ToolboxLS 移植的 ACM 许可边界见 ADR 0032），实现平面四维 CR3BP 会合系无量纲 Hamiltonian（bang-bang 油门 + 燃料权重开关，构造参数 μ/max_accel/fuel_weight）与带漂移平面双积分器；零控向量场与 `propagate_cr3bp` 逐项对拍，含 L4/L5 平衡点与 2π 周期轨迹对照。e2m2e-integrators 新增通用入口 `solve_hjb_py`（动力学标识 + 参数表，ENO2 + GLF + odeCFL2，时间反转由绑定层处理，快照按内存上界自动抽稀）与 geo-nrho 既有签名的兼容包装 `solve_planar_lowthrust_hjb_py`（ABI v21）。架构文档 `docs/architecture/hjb-subsystem.md` 与 ADR 0032 随附。
- **值函数网格高阶梯度查询接口**（#499）：`e2m2e.algorithm.levelset.value_function_gradient(axes, values, times, state, time)`：值函数离网点值/梯度查询。空间维张量积 not-a-knot 三次样条（逐轴求解组装 `NdBSpline`），梯度为样条解析导数（C² 连续，排除单元边界梯度跳变的局部模板路线）；时间维必选线性插值；维度无关；越界抛 `ValueFunctionQueryError`。架构口径见 ADR 0033 决策 4。
- **连续油门到离散工况映射工具**（#501）：新增 `e2m2e.algorithm.transfer.thrust_arcs`：`ThrustArc`/`ThrustArcSequence` 数据模型自 geo-nrho 迁入，档位集合、最短弧、推力/比冲全部参数化；`sequence_from_controls` 收段边界时刻 `(N+1,)`（均匀/非均匀时间节点均可），贪心合并满足最短弧约束，配点段密不再报错；`controls_from_sequence` 展开回均匀段控制供重传播验证。端到端验收：LEO 两圈连续油门解映射后重传播，终端残差实测 0.35 km / 0.0004 m/s（断言收紧至 5 km / 0.005 m/s）。架构口径见 ADR 0033 决策 5。
- **轨道族生成支持 DRO（远距逆行轨道族）**（#502）：`orbit_family_generation` 新增 `orbit_type="DRO"`（Rust 族生成 ABI v22）。DRO 是月心族不绑定平动点：请求不含 `libration_point`（显式携带即拒绝，跨族字段口径与其余七族一致），字段为 `min_amplitude_km`/`max_amplitude_km`（距月心距离 min/max 均值，默认 2000~60000，包络 1737~110000 km，与单轨 DRO 一致）与 `n_orbits`。算法层新增 `design_dro_family`：Rust 单次调用从标准种子做 x0 自然参数延拓（修正失败步长减半），按窗口与种子振幅（约 90,786 km）的相对位置自动选向、跨种子窗口双向行走，一次延拓覆盖振幅区间并按振幅升序返回成员，不以 Facade 循环调单轨 `design_dro` 凑数。
- **变质量 SRP 契约：SRPVariableMass 与 acceleration_with_mass**（#506）：`CompiledForce` 新增 `SRPVariableMass` variant：不存质量，经 `acceleration_with_mass` 从增广状态取当前质量，固定质量路径对其报明确错误（6D 传播误用不静默）；新增 `mass_derivative`（∂a/∂m = −a/m）与 `compute_total_*_with_mass` 求和入口，固定质量力在 with_mass 路径下行为不变；`augmented_eom_7d` 及 STM/灵敏度变体改走 with_mass 路径，质量列雅可比含力模型贡献。Python 新增 `VariableMassSolarRadiationPressure`（`to_rust_spec` 为 `srp_variable_mass` 元组，`parse_force_tuple` 增加对应分支），无新增 PyO3 符号、ABI 戳不变；`srp.body_position_cached` 增加 target==observer 归零守卫。测试：Rust 契约单测 3 项、Python 序列化契约 4 项、7D 传播物理对照 2 项（零推力逐位一致、点火质量通道可分辨）。

### Fixed
- **修正方法按族分派上提至请求校验层**（#490）：`correction_method` 对不稳定轨道族（HALO/NRHO/DPO）不是真参数，原实现算法层静默改写为 segmented，请求对象与响应均不反映实际执行的方法。现分派表 `SEGMENTED_CORRECTION_ORBIT_TYPES` 落 `data/templates`（api 校验与算法层防御共用，唯一事实源）：`DesignOrbitRequest` 校验时按族分派默认（不稳定族 → segmented），显式冲突值 UserWarning 后改写（不拒绝，兼容既有调用方），ELFO 不参与；算法层删静默覆盖改为 fail-fast 防御检查；`OrbitDesignResult`/`DesignOrbitResponse`/`build_design_record` 记录实际执行的 `correction_method`（ELFO 为 None）。
- **存量 SSRF 与路径穿越高危清零**（#491）：Mimosa 门禁扫出的 18 处 high 全为存量代码命中（相对 #490 改动零 diff），统一收敛：服务端请求边界（`download_kernels.py` 与 colab 下载脚本）仅允许 http/https，请求前校验 host，拒绝 localhost、环回、私有、链路本地与保留地址（`ip.is_global`），重定向目标逐一校验（防 302 跳向内网/云元数据端点）；路径写入口（`fft.py`/`store.py`/`orbit.py`/`generator.py`/benchmark 与 colab 脚本）统一 pathlib 显式安全写法，`fft.py` 临时文件解析后必须仍在临时目录内（resolve + `is_relative_to`）。Mimosa 复扫 findings 18 → 0。
- **固定 Rust 1.98.0 并修复 Windows Rust 测试**（#494、#495）：`rust-toolchain.toml` 固定工具链版本；Windows 下 `cargo test` 因 pyo3 `extension-module` 链接需运行时加载 python3.dll，虚拟环境 Scripts/ 没有该 DLL（须由 Python 安装根目录提供），新增 `scripts/python_dll_dir.py` 探测并在跑 Rust 测试前把该目录前置到 PATH，`make test-rust` 在 Windows 可一路跑通。

### Changed
- **ADR 0034：星历力模型 Hamiltonian 的范围裁决**（#498）：#498 正文要求把星历 N 体全保真力模型（地月 10×10 球谐、太阳第三体、变质量光压）接入 levelset 网格求解器直接求解 HJB，与同日合并的 `hjb-subsystem.md` §3（网格层维度上限 5、无 z 轴，保真度天花板是会合系内能平面表达的力）结论相反。核实物理事实后裁决：任务三段（GEO/Halo/NRHO）在地月会合系里全大幅离面，截面投影（z=0 取面内分量）产物的控制律定义域盖不住真实轨迹，闭环回放跑不起来；网格层在两级架构里的职务是基准与训练数据，缺的是时间依赖性而非空间保真度，故 #498 范围为**平面全星历 Hamiltonian**（月球瞬时星历定义旋转 + 脉动会合系，两主星点质量 + 太阳第三体取星历位置的面内投影，5 维 `(x, y, vx, vy, m)` 非自治、时间显式入动力学），在时间保真度轴上升级网格层而非撞空间保真度轴的墙；球谐与光压降级为缓议实验项，不进 #498 验收。求解链数据流见 `docs/architecture/hjb-hamiltonian-dataflow.md`。

## [5.8.1] - 2026-08-20

### Fixed
- **Axial 星历修正固定时刻打靶**（#485）：`AXIAL` 加入 `_FIXED_TIME_ORBIT_TYPES`。Axial 从 Lyapunov 族 1:1 共振分岔（Gómez Type B）产生，分岔邻域面内/面外周期相等，自由时间打靶的时间平移与面外相位平移近似简并，雅可比列病态，LM 停滞（STAGNATION_DETECTED；GUI 默认参数 L2/5000 km 下 15 次迭代后位置残差卡 1.5e-01 km，与 #366 的 Lissajous/L4/L5 同型）。固定时刻后约 10 s 收敛到容差内，two_level 与 segmented 两路径同时生效。新增 GUI 默认量级端到端回归（`test_axial_ephemeris_correction.py`）。建议下游固定到含本修复的版本。
- **DPO 列入不稳定轨道族，星历修正重定向 segmented**（#484）：DPO 族不稳定（vy0↔x0 映射非线性强），沿用 DRO 的单圈修正+自由外推在 GUI 默认参数下必发散（实测位置残差 1.31e+03 km）。现与 Halo/NRHO 同族对待，two_level/standard 入参自动重定向全程分段打靶；DPO 族策略为等时间 64 点/圈 + 最多 2 圈同组 + 固定节点时刻，GUI 默认量级收敛到 max_residual 6.1e-03 km。
- **Windows 源码构建修复**（#487）：修复 Windows 下 CSPICE 与 LIBCLANG_PATH 环境配置；make 依赖链改用 `python`（官方 Windows Python 无 `python3` 命令），`make dev` 在 Windows 可一路跑通。

### Added
- **catalog_sweep 参数空间补全：能量网格与 Lissajous 二维网格**（#476）：扫描主参数维度增至三选一（同传结构化报错）：既有振幅/近月点高度网格之外，新增 `jacobi_windows` 能量（Jacobi）窗口网格与 `amplitude_ins_km` × `amplitude_outs_km` LISSAJOUS 面内×面外二维振幅网格。能量窗口经新增 Rust 入口 `generate_cr3bp_family_windows_py`（ABI v20）实现：同一（族、平动点）只走一次延拓 trace，各窗口分别筛选成员（窗口边界包含），记录 jacobi 包络落在窗口内，窗口零成员时该点无记录、结局逐点可查；LISSAJOUS 二维网格逐点采样入库（相位取请求默认值），不再被扫描排除。

### Changed
- **源码开发入口统一为 `make dev`**（#478）：一条命令完成依赖同步（`uv sync --group dev --no-install-project`，不再构建 editable 扩展）+ CSPICE 编译包/SPICE 内核拉取（幂等）+ `maturin develop`。此前 `uv sync` → `make setup` → `make dev` 三步顺序自相矛盾（裸 `uv sync` 缺 `CSPICE_DIR` 必败）且一次 `make dev` 实际触发三次 cargo 构建；现 Makefile 内所有 `uv run` 带 `--no-sync`，全过程仅一次 debug 构建。文档不再把 `uv sync` 列为源码开发步骤，并新增裸 `uv sync` 报错的故障排除说明。pip 安装路径（build backend、wheel/sdist、release 工作流）零改动。

## [5.8.0] - 2026-08-19

### Added
- **轨道库 catalog**（#475，ADR 0031）：`design_orbit` / `orbit_family_generation` / `control_orbit` 成功产出后自动入库（Config 可关闭）。记录 = JSON 元数据 + NPZ 数组段（`schema_version` 自 1 起），双段并存（CR3BP 段 + 星历段，各自可空），带多维分类（族、平动点、Jacobi、主振幅、段存在性）、状态三元组、请求快照与谱系指针；`catalog.db` SQLite 只做派生索引，删掉可扫描重建。Facade 新增 `catalog_query`（多维组合过滤，摘要列表）/ `catalog_get`（完整记录，未知 id 抛 `RECORD_NOT_FOUND`）/ `catalog_delete` / `catalog_tag`（标注随 JSON 走）/ `catalog_promote`（族成员提升为独立记录并指向所属族）/ `catalog_export`（子集打包，可直接作为库打开）/ `catalog_sweep`（参数空间扫描，复用统一 Rust 族生成，部分点失败保留已产记录），CLI/MCP 按纯派生自动获得。`control_orbit` 新增 `input_record_id` 输入源：取库中记录星历作标称轨道，站保产物自动以 `source_record_id` 指向它；三个产物响应新增 `record_id` 字段。

## [5.7.3] - 2026-08-17

### Fixed
- **NRHO 星历修正 5.7.2 后续**（#473）：生产默认由删近月点附近节点 + 最长 3 圈/段改为等时间 + 1 圈/段（与 Halo 解耦）；`sample_patch_points_drop_near_perilune` 强制含历元 `t=0`，点数不足回退等时间；算法层 NRHO 相位范围与请求模型统一为 `[0, 1]`。GUI 默认量级（L2 南、近月高 5000 km、`phase=0.5`、约 1 个月）收敛且星历与时间网格等长；贴月短弧（2000 km / 8 天）与 Halo 默认策略不回退。建议下游固定到含本修复的版本（5.7.3）。

## [5.7.2] - 2026-08-17

### Added
- **中心流形化简完整下沉 Rust**（#466）：`CenterManifoldReducer` 两步 Lie 同调（invariant / center）、实值与复值+MAD 两套频域 W 求解器、`list_deriv`、全阶 Poisson 链与虚/实基底变换进入 `e2m2e-integrators`（`center_manifold_reduce_py`，ABI v19）；路径内嵌 Poisson 链所用多项式核，并与 #464 包级 `poly_*` 并存。默认 `backend="rust"`，`backend="python"` 仅显式等价性对照，禁止静默降级。
- **QF↔CM 高阶 Lie 流下沉 Rust**（#465）：复值 Hamilton 流以 12 实维分裂（`[Re X, Im X]`）走 DOP853；新增 `qf_to_cm_py` / `cm_to_qf_py`（ABI v18），完整保留实↔复基底、逐阶顺序、W 符号与容差默认值。Python `qf_to_cm` / `cm_to_qf` 默认 `backend="rust"`，`"python"` 仅作显式对照（关闭 #336 复值积分例外）。
- **normal_form 数值多项式核下沉 Rust**（#464）：`poly_poisson` / `poly_simplify` / `polylist_simplify` 及 `keys_by_order` / `trim_degree` 进入 `e2m2e-integrators`（`poly_*_py` 绑定，ABI v17）；完整支持标量与一维时间序列、实/复系数。Python 侧为薄封装，默认 `backend='rust'`，`backend='python'` 仅作显式等价性对照；sympy 符号路径仍留 Python。
- **不变流形种子生成与批量传播下沉 Rust**（#448）：单值矩阵双曲特征选取、STM 转运、±ε 种子与批量弧传播调度迁入 `e2m2e-forces`，经 `manifold_seeds_py` / `manifold_propagate_py` 暴露（ABI v16）；Python 只做参数校验、领域对象组装与事后截面截断，不保留 Python 数值回退；`n_workers>1` 走 Rayon。

### Changed
- **normal_form 迁移状态按 #449 拆包更新**：已下沉（积分、共线点 CR3BP Hamiltonian、H→QF 标量投影、数值多项式核、QF↔CM、中心流形化简）登记补全；符号 Legendre/星历 H、NAFF、pipeline 编排有意留 Python；P5/P6 后置未派发。更新 `docs/architecture/numerics-migration-status.md`。

### Fixed
- **NRHO 星历修正默认路径不收敛**（#463）：拼接点采样对 NRHO 改为删近月点附近节点（与 Halo 近月点加密解耦），固定容差下 segmented 路径在 GUI 默认量级（L2 南、近月高 5000 km、约 1 个月）与更贴月短弧（2000 km）上收敛；文档去掉 NRHO 星历修正暂不可用的表述。

### Docs
- **forces 的 Python 层位置裁决**（#429，ADR 0030）：`algorithm/forces` 留在 algorithm 层作配置/编排面，数值在 `e2m2e-forces`；不新建 Python 数值目录、不搬家。

## [5.7.1] - 2026-08-17

### Added
- **多族统一轨道族生成**（#428）：`Facade.orbit_family_generation()` 在 Halo 之外新增 NRHO、Axial、Lissajous、SPO、LPO 与 Horseshoe 分派；请求模型按族公开近月点、振幅、相位、延拓方向、采样规则与匹配容差，并拒绝跨族字段。Facade 统一返回兼容 `OrbitFamily` 读取接口的 Pydantic `FamilyGenerationResponse`，状态三元组直接位于响应上，软失败保留部分族。Lissajous 以同一族容器承载 Rust 非线性中心约化流上的拟周期有界轨迹并显式标注 `periodicity="quasi-periodic"`。种子构造、CR3BP 修正、PAL、步长控制、成员筛选、共线点中心模态、轨迹采样和族几何度量均收进单次 Rust 调用，Python 只做请求校验、领域分派和结果重包；新增统一 `generate_cr3bp_family_py` 及三个数值原子入口，ABI 升至 v15。

### Changed
- **低推力直接法数值内核下沉 Rust**（#445）：多段打靶的受控传播与灵敏度链式组装、Hermite-Simpson 配点缺陷批量求值进入 `e2m2e-integrators`；`LowThrustShooting` 与 `LowThrustCollocation` 新增 `backend` 参数，默认 `"rust"`，`"python"` 保留原实现作等价性对照和降级路径。公开 API 与求解结果契约保持不变，ABI 升至 v11。
- **NSGA-II 演化算子下沉 Rust**（#444）：约束非支配排序、拥挤度距离、锦标赛和环境选择、SBX 交叉与多项式变异进入 `e2m2e-integrators` 的 `nsga2` 内核（新增 `nsga2_*_py` 绑定，ABI v10）。`nsga2` 默认走 Rust，`backend="python"` 保留 NumPy 参照与降级路径；目标函数回调、进程并行评估、NumPy 随机数生成和结果组装仍在 Python，同一种子两后端演化等价。
- **Q-law 低推力初猜反馈内核下沉 Rust**（#442）：反馈积分、开普勒根数转换、Gauss 方程、Q 函数与推力方向评估统一进入 Rust；Python 侧只保留参数解析、轨迹重采样和 `LowThrustSegment` 初猜组装。新增 `qlaw_propagate_py` / `qlaw_segment_direction_py` 绑定（ABI v9），公开 `qlaw_guess` 行为保持不变。
- **延拓数值内核下沉 Rust**（#443）：伪弧长延拓（PAL）的 XZ 对称约束 F/dF 组装、切向量（零空间）与 PAL 牛顿迭代下沉 `e2m2e-forces`（`pal_continuation` 模块），新增 `pal_f_df_tangent_py` / `pal_newton_step_py` 绑定（ABI v7）；切向量零空间用广义叉积替代 SVD，牛顿步用部分主元高斯消元（沿 `multiple_shooting` 手写小矩阵求解惯例）。`pseudo_arclength_continuation` 与 `halo_pseudo_arclength_continuation` 新增 `backend` 参数：默认 `"rust"`，`"python"` 走保留的 numpy 参照路径（对照与降级），等价性对照见 `tests/algorithm/design/continuation/test_halo_pal_rust_equivalence.py`。公开 API 与行为不变；初始切向量计算、外层逐轨编排与微分修正（#441）仍 Python。

## [5.6.10] - 2026-08-14

### Fixed
- **GMAT 参考数据未随包分发**（#423）：EOP/闰秒裁剪数据此前在 `tests/data/frames/fixtures/gmat`，加载器按仓库布局用 `parents[3]` 定位，wheel/sdist 不含该目录，安装后 GMAT-compatible 坐标轴（显式 EOP/闰秒输入）取数失败。数据迁入包内 `e2m2e/data/frames/fixtures/gmat` 并声明为包资源，仓库与安装布局下定位一致，wheel/sdist 自动分发。

### Changed
- **MBSE 活模型校验与文档产物生成**（#422）：五层组件清单（algorithm/api/core/data/numerical/tools）与隔离注册表，覆盖测试改为校验活模型而非文档快照；BDD 场景、需求与追溯矩阵改由生成器产出 `docs/reference/mbse/generated/` 并纳入测试校验。
- **数据层测试按边界重组**（#423 连带）：`tests/data` 镜像数据层结构（atmosphere/frames/kernels/templates/types）；`test_no_furnsh_bypass` 迁 `tests/_meta`，新增数据常量依赖守门。
- **API 测试按接口职责重组**（#424）：`test_facade.py` 拆分出 `test_models.py`（模型默认值、按类型范围边界、非法输入拒绝）与 `test_facade_responses.py`（响应契约），WSB 容器测试按契约归位。
- **测试套件收敛**（#425，ADR 0025）：新增主功能类标记守恒守门员元测试（每测试恰 1 主类）；`tests/algorithm/correction` 更名 `solver` 镜像源码结构；family 纯 API 校验用例删除（#424 的 `test_models` 已等价覆盖）；design 集成改用 `make_design_request` 桩工厂，`tests/algorithm` 不再 import 接口层；normal_form 清除外部软件参照：qiao .mat 逐项比对迁 `scripts/diagnose_hamiltonian_vs_qiao.py` 手工诊断，5 个 skip 守卫空回归占位删除（转 #426 跟踪）。
- **测试套件层级澄清**（#432，ADR 0026）：coordinate 测试审查收尾与注释中文化，清理 `e2m2e.core`/`e2m2e.algorithms` 旧路径死引用，atmosphere 测试并入 numerical/forces 契约层。

## [5.6.9] - 2026-08-14

### Added
- **aarch64 Linux（arm64）构建与发布支持**：CSPICE 无官方 Linux ARM64 预编译包（NAIF 仅 x86_64，conda-forge 亦无），新增 `cspice-aarch64-build.yml` 在 GitHub 原生 arm64 runner 上从 NAIF 源码包（cspice-sys 同源 URL）编译静态库并发布到 `cspice-v1` release；`scripts/download_cspice.py` 按机器架构选择 x86_64/aarch64 资产（解压目录按架构隔离，避免缓存串用）；release 工作流构建矩阵增加 `ubuntu-24.04-arm`（maturin-action 自动用 manylinux_2_28_aarch64 容器）；calcephpy 增加 aarch64 预编译 wheel（calcephpy-wheel.yml 的 build-linux-aarch64 job）与 `[tool.uv.sources]` 条目，arm 用户免现场编译；CI 新增 arm64 回归 job（cargo test 全量跑在原生 arm64 runner）。
- **FiniteBurn 恒质量连续推力的 Rust 传播**（#407）：6D 编译传播支持 constant/pulse 推力、惯性/VNB/LVLH 方向帧和 STM；推力开关时刻作为积分边界，避免跨步累计冲量依赖输出网格。任意 Python callable 推力或方向仍显式报告 Rust 编译路径不可用；需推进剂消耗时继续使用 7D 的 `VariableMassFiniteBurn`。
- **Facade 轨道族生成模型与工具清单**（#411/#412）：新增 `FamilyGenerationRequest`，按轨道族公开平动点和 Halo 振幅的条件范围，第一版实现 Halo 族延拓；新增 `ToolInfo` 与 `tool_inventory()`，供 MCP/CLI 查询工具的实现状态和请求模型。
- **轨道设计条件范围 API**（#415）：`DesignOrbitRequest.valid_ranges()` 与 `NumericRange` 公开各轨道类型、平动点上下文下适用的参数范围，校验器与接口共用同一规则。

### Changed
- **CI/release 提速**：ci.yml 的 lint/typecheck 改用 `uv sync --no-install-project`：ruff、结构检查脚本（标准库 ast 静态扫描）与 mypy（`--ignore-missing-imports`）均不 import 项目本体，此前两个 job 各白编一次 Rust 扩展（30s/50s），现跳过构建、typecheck 连带免下 CSPICE 编译包；cargo 编译产物接入 `Swatinem/rust-cache`（ci clippy、release test、三平台 wheel 构建与 docs 构建），全量编译改增量（`CSPICE_DIR` 入 key 防串味，key 默认含 job id 与 OS/arch，各 job、各平台天然隔离）。runner 固定版本（ubuntu-24.04 / windows-2025），checkout 加 `persist-credentials: false`。
- **轨道设计剩余 Python 计算下沉 Rust**：synodic↔J2000 批量坐标转换、ET→UTC 日历分量（星历表组装，一年 8766 点的逐点循环）、ELFO 月心根数提取的月球状态查询改走 Rust 批量入口（`frame_convert`：`batch_synodic_to_j2000_py`/`batch_j2000_to_synodic_py`/`batch_et_to_utc_py`/`batch_body_states_py`）；leapseconds 内核双侧 furnsh（Rust 实例批量 ET→UTC 需闰秒表，原仅 Python 侧加载）。ELFO 经典根数换算向量化（`_cart2oe_batch`）。Rust 侧新增解析恒等式单测（往返对称性、尺度定义），Python 侧断言按 ADR 0013 用物理定义（月球位置、已知历元往返、退化分支）。
- **cargo test 链接 libpython**：pyo3 `extension-module` feature 不再在 workspace 硬编码（该 feature 使 Linux 上含测试二进制在内的所有目标跳过链接 libpython，`cargo test` 报 undefined symbol），改由 e2m2e-integrators 的 `extension-module` feature 按目标启用、pyproject `[tool.maturin] features` 显式传入：cdylib 产物仍不链接 libpython（abi3 可移植性不变），测试二进制可独立链接运行。
- **轨道保持 Facade 参数面收口**（#414）：`ControlOrbitRequest` 覆盖算法层全部业务参数并在 Facade 完整透传，补齐控制时间、误差、摄动、力模型、角动量管理和迭代配置的校验与 schema 元数据。

### Fixed
- **Halo/NRHO 长弧分段打靶合并不收敛**（#400）：移除合并层首末节点锚定，全部节点由 LM 最小范数更新；分段打靶、层级合并与逐段积分下沉 Rust 并行。60 天和 180 天 Halo 基准恢复收敛，180 天设计耗时从约 223 秒降至 63 秒。
- **轨道保持 API 参数未透传**（#414）：此前模型已接收的多项控制、摄动与 TIGHT/SPECIAL 参数未传给算法层，现按模型字段完整传递。
- **低能转移因单条流形弧步长塌缩而整体中止**：流形管生成现在捕获单个候选的 `PropagationFailure` 并跳过该弧，保留其余候选继续搜索；直接传播仍按 ADR 0020 显式抛出异常。

### Removed
- **Python 星历修正分发（homotopy/two_level）**：删除 `e2m2e/algorithm/ephemeris_correction` 子包与 `TwoLevelMultipleShooting`，`design_orbit` 的 homotopy 修正分支移除：星历修正统一走 Rust 多重打靶（segmented 与稳定轨道默认路径），`EphemerisCorrectionResult` 迁入 `algorithm/results.py` 作 Rust 打靶结果的领域重包。ADR 0005/0006 追加修订小节，关联测试同步删除。
- **`DesignOrbitRequest.correction_velocity_tolerance`**（#410）：该参数从未被算法层消费，现因 `extra="forbid"` 被明确拒绝，避免暴露无效配置。

## [5.6.8] - 2026-08-13

### Fixed
- **segmented 星历位置与时间网格错位，GUI 中 Halo 轨道一圈一圈偏离**（#398）：`_prepare_t_eval` 在 `t_eval` 末尾自动追加段终点 `tf`，segmented 逐段积分把每段多出的 `tf` 端点状态拼进 `states_dense`，位置数组比时间网格多出段数个点，`batch_j2000_to_synodic` 按索引配对位置与旋转时刻后错位逐段累积。逐段积分 mask 改右开区间（seam 整点只归后段）、每段输出截断丢 `tf` 端点，`states_dense` 与 `et_grid` 严格逐点对齐；ELFO 路径同类问题（duration 非整小时时多出 1 点）按 `min` 截断对齐；`_build_ephemeris_table` 加长度一致性断言防回归。
- **segmented 尾部窗口无段覆盖，长 duration 星历缺尾部数据**（#398 连带）：打靶节点采样不含圈终点（`endpoint=False`），右开 mask 只覆盖到最后打靶节点，`et_grid` 尾部（最后节点与 `n_rev` 圈终点之间）无段覆盖，状态点数少于时间网格（43 天 Halo 实测 1022 vs 1033，差 11 点），此前无断言时静默缺尾部数据。最后一段 mask 改闭区间、`t_span` 终点延伸到 `et_grid` 尾部；段间去重（右开后为死代码）删除；ELFO `min()` 静默截断改显式报错。新增 30 天 Halo 端到端与 43 天尾部窗口回归测试。

## [5.6.7] - 2026-08-12

### Fixed
- **发布物漏打包 `constants.toml`，5.6.6 wheel/sdist 均不可用**（#377 后续）：5.6.6 把物理常数单一来源放在仓库根 `constants.toml`，Python 加载器按仓库布局用 `parents[3]` 定位，wheel 不含该文件，安装后 `import e2m2e` 即 `FileNotFoundError`；sdist 同样缺失，从源码构建在 `build.rs` 直接 panic。单一来源迁入包内 `e2m2e/data/constants/constants.toml`（随 wheel/sdist 自动分发，仓库与安装布局下定位一致），Rust `build.rs` 改指包内同一份文件，单一来源关系不变。

## [5.6.6] - 2026-08-12

### Added
- **碰撞终止 + 天体半径注入**（#355，ADR 0020 决策 5）：`Dynamics.propagate` 新增 `collision_detection` 开关，启用时以 `g = |r − r_body| − R_body` 构造碰撞事件，探测器与主/次天体表面接触即终止积分，结果附 `collision` 键（天体名、终止时刻、终止状态）；`CR3BP_System`/`BCR4BP_System` 新增 `primary_radius_km`/`secondary_radius_km` 半径配置注入，保留机器精度正则化。

### Fixed
- **三脉冲优化对零脉冲初猜提前收敛**（#384）：`MultiImpulseTransfer.optimize` 的 SLSQP 对零脉冲初猜（双脉冲弧上的点，目标值恰为双脉冲成本）数值敏感：目标函数在该平坦走廊上梯度极小，收敛判据可能提前触发、一步即停，三脉冲对 ΔV 几乎无改善（`test_multi_impulse` 随主矢量检验采样密度约半数配置失败，issue 报的改善量 2.96e-11 即此现象）。首次优化相对初猜改善不足时，现自动从微扰初猜（时刻整体 ×0.5/1.5/2.0、位置 ×0.9/1.1）重试并取总 ΔV 最小者；实测该场景三脉冲确有 0.78 km/s（约 11%）改善空间，断言与阈值不变。新增 n_samples=200 回归测试。
- **Lissajous/三角平动点星历修正不收敛**（#366）：`design_orbit` 对 LISSAJOUS-L2/L4/L5 在 Rust 多重打靶（容差 0.02 km）下迭代到 80 次上限仍不收敛（位置残差 0.16~174 km）。根因是拟周期族（面内/面外频率不可约、短/长周期模态耦合，无周期闭合）在自由时间打靶下时间自由度与沿流状态自由度近线性相关，雅可比列病态、LM 线性收敛卡死；固定时间（`var_time=False`，新增 `_FIXED_TIME_ORBIT_TYPES` 族集合）下节点时刻保持 CR3BP 名义周期均匀采样，位置/速度修正直接吸收星历偏差，实测 L1/L2/L3/L4/L5 全部 4~6 迭代收敛（秒级到 37 s）。`test_lissajous_triangular` 重启用 L2/L4/L5 参数化，Jacobi 漂移断言改相对判据（|ΔC|/|C| < 1e-3，约化误差随振幅增长是固有量级）。
- **LPO 初猜网格搜索过慢**（#367）：`design_lpo` 网格搜索 45 点 × 微分修正 ~700 次 STM 传播，默认 `max_step=0.01 TU` 对长周期 LPO（~21 TU/圈）意味着每次传播 ≥2100 步，单次 `design_lpo` 112 s、`test_lpo_family` 全文件 12.7 分钟（默认套件 wall time 卡点）。`_correct_lpo` 搜索阶段临时放宽 `max_step` 到 0.1 TU（rtol=1e-12 自适应仍控精度，收敛产物一致），单次降至 46 s；`test_lpo_family` 收敛测试改吃共享 fixture，全文件降至 3.2 分钟。
- **lowthrust 解析雅可比加速比断言 flaky**（#367）：`test_analytic_jacobian_speedup_over_finite_difference` 硬绑绝对加速比 >5.0，机器负载下实测 3.1x；改为 >1.5（只守护解析实现未退化，不硬绑绝对量级）。
- **微分修正/延拓测试适配结果契约**（#367 连带）：#351 结果对象迁移后 `tests/algorithm/design` 的 12 个测试仍用已移除属性（`closure_error` 挂在结果对象、`correction_success`/`correction_iterations`/`ContinuationResult.orbits` 等改名），阻塞默认套件绿门；conftest 的 `_corrected_*_cached`/`corrected_*` fixture 改返回 `(orbit, result)`，correction/continuation 测试改用 `status`/`iterations`/`family.orbits` 新契约。
- **低能转移流水线流形空轨迹崩溃**（#379）：出发/目标轨道某流形分支数值发散时，Rust 积分返回空 states（#246 语义），流形弧以空 `Orbit` 构造触发 `np.max` 崩溃；`InvariantManifold.propagate` 现跳过空轨迹弧，`test_pipeline_converges` 恢复断言（status API）并移除 skip。
- **积分失败类型化**（#349）：新增 `PropagationFailure` 类型异常，消除步塌缩跨语言字符串匹配 catch。
- **redline 静默退化清理**（#352）：微分修正停滞不再短路为成功（`is_periodic` 用配置容差）；控制律未产出机动计为失败样本（修复无角动量管理 Δv 不累计回归）；Q-law 步塌缩抛 `PropagationFailure`、μ 解析失败不静默替换；网格搜索碰撞格进失败侧；propulsion 法向退化、third_body except 收窄、normal-form dense output/星历失败等静默退化改抛。
- **Rust 内核池双侧卸载**（#387）：`SPICEManager.unload_kernel` 对称调 Rust `spice_unload`（新增 pyo3 绑定 + `LOADED_KERNELS` 幂等清单，只卸载确已加载的文件），消除 Rust 内核池残留导致的测试顺序依赖。
- **LICENSE 与 NOTICE 未随 wheel 分发**：`license` 改 SPDX 字符串并加 `license-files`（PEP 639），wheel 的 `.dist-info/licenses/` 现含 LICENSE 与 NOTICE，补上 ADR 0009 的署名承诺；同步删除与 SPDX 冲突的 License classifier、移除从未使用的 `joblib` 依赖声明、maturin 下界抬到 >=1.8（PEP 639 支持）。

### Changed
- **显式事件的传播分派**（#378，ADR 0023）：CR3BP/BCR4BP 仅在调用者传入 `events` 时使用 SciPy 事件积分，该例外由输入触发，与 Rust 扩展可用性无关；未传事件时仍要求 Rust 路径，扩展缺失显式报错。ForceModel 事件传播明确未实现，Rust 事件细化由 `solve_ivp_events` 单独提供。
- **物理常数独立管理，默认地月 μ 切到 DE421**（#377，ADR 0022）：新建 `data/constants/` 常数层（与 `data/templates/` 平级），作为全库物理常数唯一来源：通用物理常量（光速、G、AU、时间常量、太阳常数）全库一套，天体参数按基准（datum）组织成自洽集合（DE421 / DE440 / WGS-84），调用方按场景取 `Datum.DE421.mu` 等。Python 与 Rust 从仓库根 `constants.toml` 单一来源构建期生成，两边数值不再各自漂移。此前同一物理量多套值并存的不一致（地月 μ 三套、地球 GM 五值、太阳半径 695700/696000 分叉等 9 类）随收编消除；太阳半径统一为 696000 km（Vallado）。**行为变化：默认地月质量比 μ 从 1965 旧值 0.0121506683 切到 DE421 0.012150585350562453，CR3BP 轨道族/平动点的数值结果会变**；旧值不再支持（一刀切，无 legacy 复现选项）。BCR4BP 太阳无量纲参数（MU_SUN/SUN_DISTANCE/SUN_OMEGA）保留 Topputo 文献约定；normal-form 的 qiao μ（0.012150585609624）为独立模型约定，不并入基准集。
- **移除隐式资源降级，能力缺失改显式报错**（#354/#388，ADR 0020 迁移第 5 步）：`Dynamics.propagate` 事件检测新增显式 `backend` 参数（不传报错、拒绝 auto；`events=[]` 等价无事件，走 Rust 快速路径）；`spice_optional` 默认改报错、QF method 显式选择；ephem cache enable 后 miss 一律报错（缓存 key 归一化，天体名↔NAIF ID 反查收敛）；COPT 不可用默认报错（`fallback_to_scipy` 默认 False）；`to_rust_spec` None 按资源/能力分流（`RustExtensionUnavailableError` vs `NotImplementedError`）；8 处 ADR 修订。
- **cspice-sys 去除 downloadcspice feature**：缺 `CSPICE_DIR` 构建直接报错，不再静默走 NAIF 官网源码下载；CSPICE 一律经 `scripts/download_cspice.py` 取 GitHub `cspice-v1` release 预编译包。
- **删除 slow 测试速度分层**：5.6.4 随 ADR 0021 引入的 slow 标记分层撤销（约 1040 行），测试组织回归功能类标记（`theory`/`orchestration`/`data` 等）。
- **删除超时端到端测试**：删除超时低推力端到端测试与 GMAT ELFO 长弧回归，治理默认套件 wall time。

### Docs
- 删除 `SECURITY.md`（GitHub 标准模板不再保留）。
- `constants.toml` 注释中的特殊符号改用 LaTeX 记号。
- CLAUDE.md 英文翻译为中文。
- 同步过时文档：spice 默认构建、DE421 μ、#351 结果契约。
- README 重写精简：删除使命叙述、配图与进度表格；能力按领域分组列写（时空系统/积分器与动力学/任务轨道设计/转移轨道设计/轨道控制/接口与工具）；安装只留 uv；快速开始缩为 Halo 最小示例；测试说明合并为七类边界清单；开头追加 stars 与 Rust stable 徽章。
- `docs/adr/` 新增 README 索引（状态词汇、编号规则、模板与全量索引）；ADR 0020 与 0024 互加修订指针；12 篇状态词汇统一。
- 删除 `archive/` 目录（20 篇已完成计划与讨论草案），任务跟踪归于 GitHub issue。
- NOTICE 补 Lambert 求解器的 BSD-3 署名（蓝本 jacobwilliams Fortran-Astrodynamics-Toolkit）。

## [5.6.5] - 2026-08-10

### Fixed
- **Halo/NRHO 星历修正多圈发散**（f70252c）：`design_orbit` 入口对 Halo/NRHO 自动重定向 segmented 修正：two_level/standard 的修正 1 圈 + 自由外推对不稳定轨道（STM ~1e7/圈）必发散（实测第二圈起圈间偏差 ~7 万 km、第三圈漂离 L2）；segmented 全程分段打靶拼接，第 1 步多圈长段（节点密、段内约束强）+ 固定节点时刻 `var_time=False`（对齐朱彦伟 2026、杨洪伟 2015、刘刚 2017），产出不发散的标称参考轨道。two_level/standard 仅留稳定轨道（DRO 等）。星历 Halo 的圈间漂移是固有准周期特征，由 `station_keeping` 处理，不在本转换范围。

## [5.6.4] - 2026-08-10

### Added
- **ELFO 冻结轨道设计**（#350，closes #348）：`design_orbit` 统一入口新增 ELFO 分支：经典六根数构造初值 → 全摄动传播 → 月心根数漂移分析，复用 CR3BP 管线的力模型路径（GRGM900C 10×10 + EGM96 10×10 + 第三体 + 炮弹光压）。`OrbitDesignResult`/`DesignOrbitResponse` 新增 5 个月心漂移字段（`drift_e`、`drift_aop_deg`、`drift_rp_km`、`secular_aop_rate_deg_per_year`、`moon_centric_elements`），ELFO 场景下 CR3BP 字段留空。
- **双 CSPICE 实例双侧同步**（#357，closes #334）：Python（spiceypy）与 Rust（cspice-sys）是两个独立 CSPICE 实例，内核池与名字表互不共享；本 PR 强制 `furnsh`+`boddef` 双侧同步，补齐 Rust 侧错误处理与诊断入口：新增 `spice_spkezr`/`spice_pxform` pyfunction 供 Python 直接查 Rust 实例做双侧对拍（`e2m2e-integrators` ABI v3→v4）。
- **测试套件按功能类目重组**（#359，ADR 0021）：7 类功能标记（`theory`/`integrator`/`force`/`data`/`orchestration`/`interface`/`aux`）+ `slow`/`spice` 正交标记，取代 L1~L4 速度分层；测试目录迁至镜像源包的 `tests/algorithm/`。CI 维持静态门，测试在 release 前跑全量。

### Changed
- **`design_orbit` 签名重构**（#350）：散参改为 `DesignOrbitRequest` 模型入口，`duration` 单位从年改为秒（clean break），参数校验迁移到 Pydantic `model_validator`；Facade 直接透传 request 对象，不再逐字段解包。
- **Rust SPICE 错误处理加固**（#357）：`erract`/`errdev` 显式设 RETURN/NULL，消除对上游 cspice crate 初始化顺序的依赖（默认 ABORT 出错即 exit）；错误信息由 SHORT 升级为 SHORT+LONG+traceback；`spkezr`/`pxform` 入口经 `ktotal` 预检内核池，空时报项目语境错误（ADR 0020，不走 FFI、不字符串匹配）。
- **SPICEManager 收口 boddef**（#357）：`_BODY_ID_ALIASES` 单一归属 `SPICEManager`（`design_orbit` 不再自带表），`load_kernel` 首次调用在 spiceypy 侧 boddef 全部别名，对称 Rust 侧 `register_bodies`；多进程 `_worker_init` 改走 `SPICEManager.load_kernel` 双侧 furnsh，不再直接 `spiceypy.furnsh`。
- **ADR 0013 的测试分层标注已被 ADR 0021 取代**（#359）：0013 其余不变。
- **calcephpy Windows 免编译**（#362/#363/#364）：新增 `calcephpy-wheel.yml` 为 cp310~cp313 构建 win_amd64 wheel 发到 `calcephpy-v1` release；`pyproject.toml` 经 `[tool.uv.sources]` 在 Windows 直拉预编译 wheel，免去 cmake+MSVC 现场编译，其他平台回落 PyPI sdist。
- **slow 测试 e2e 解散与契约下沉**（#361，ADR 0021）：A 类 e2e 按断言解散合并（lissajous + triangular 参数化、共享 fixture、新增 Jacobi 守恒漂移断言），B 类 fixture 共享收敛（pal_stagnation 延拓 24→2 次），字段形状契约下沉到零管线单元测试；homotopy/segmented 为开发中 feat，显式 `pytest.skip`。

### Fixed
- **frozen 轨道 e2e 静默 skip**（#371）：`test_frozen_orbit_e2e.py` 内核相对路径少算一级，`_SPICE_AVAILABLE` 恒为 False 致整组从未实跑（ADR 0020 禁止的隐式降级）；改用 `kernel_helpers.SPICE_KERNEL_DIR` 后首次实跑，暴露 `drift_e` 实测与设计报告量值不符（跟踪于 #370）。

### Docs
- 修正 #359 测试目录迁移后失效的 tests 路径引用（ADR 0006/0007/0008、`manifolds.rst`、`lambert.rst`）。
- README `design_orbit` 示例 `duration` 语义同步（年→秒）、bibtex 版本号同步。

## [5.6.3] - 2026-08-08

### Added
- **Rust 单元测试补充**（#329）：e2m2e-propagation 新增 4 个集成测试文件（Butcher 表行和条件、二体解析解对照、Lambert-Hohmann 一致检验、Cowell 匀加速），e2m2e-spice 新增 `EphemCache::from_raw_grids` 公共构造器 + 9 项无内核正确性测试（样条误差界、往返位插值、帧旋转正交性），全部基于解析解与物理不变量。
- **测试分层标记 l1/l2/l3/l4**（#328）：按 ADR 0013 为 39 个测试文件打上分层标记，默认排除 l3/slow，支持 `-m l1`/`l2`/`l3`/`l4` 按层独立运行。

### Fixed
- **大幅 DRO 星历发散**（#324）：Rust 多重打靶残差向量中位置残差（几百 km）单边主导速度残差（~0.04 km/s），LM 停在位置连续/速度跳变 25-50 m/s的局部极小。速度分量引入 `vel_weight` 加权使两者在容差尺度可比，大幅 DRO 从发散（20 万 km/月）修复到有界（~7 万 km/月）、速度残差归零。
- **BCR4BP 事件检测回退 scipy**（#333）：与 CR3BP_Dynamics 对齐，传入 events 时回退 scipy solve_ivp 并发出警告，不再抛出 NotImplementedError。
- **normal_form 分段积分边界时刻对齐**（#340）：段末状态边界时刻对齐，消除短窗口不一致。

### Changed
- **normal_form scipy → Rust 迁移**（#336）：新增 `_solve_ivp_rust.py` 适配器，中心流形 Hamilton 正则方程传播、段积分、稠密输出采样、QF 矩阵积分（36D/1296D）改走 Rust `solve_ivp_py`（DOP853），仅复值 Lie 级数流保留 scipy。
- **`spice_poc_furnsh` 重命名为 `spice_furnsh`**（#332）：移除生产 API 的 poc 前缀。
- **DFH 对拍残留移除**（#338）：删 tests/dfh/ 对拍回归与 scripts/ 下黄金样本/临时诊断脚本，`tests/dfh_format/` 更名 `tests/format/`，`dfh_perturbation_to_force_config` 改名 `perturbation_to_force_config`。
- **力模型 `compute_acceleration` 标注 DeprecationWarning**（#331）：8 个力模型类的 Python 加速度计算已被 Rust 编译路径取代，标注弃用提示。
- **golden regression 测试移入 scripts/**（#326）：DFH 比对脚本从 CI 路径移出，需时手动运行。
- **`tests/algorithm/` 归入 `tests/algorithms/`**（#327）：消除五层架构重命名后的目录并存。
- **ADR 0002 修订 3 措辞修正**（#330）：逐项列出 scipy 回退路径的保留场景（事件检测、防御性回退、NLP、normal_form 传播、平动点解算），替代已全部移除的绝对表述。
- **CLAUDE.md 入库**：项目级 Claude 指令随仓库版本化。
- **CI lint 缓存 `.cspice` 目录**（#347）：用 `actions/cache@v4` 缓存预编译包，`download_cspice.py` 检测到 `SpiceUsr.h` 存在即跳过下载。

## [5.6.2] - 2026-08-08

### Fixed
- **Lissajous 初猜改用中心流形约化，返回多点有界轨迹**（#323）：CR3BP 层 Lissajous 初猜从旧方法改为 `force_cr3bp` 中心流形约化，返回多点有界参考轨迹，修复 #323 大振幅星历长期预报发散问题。顺带补充 `two_level` 轨迹覆盖守卫。

### Changed
- orbit-design 代码清理（#325）：旋转阵去重、删除未使用的 `order` 形参、import 提至模块顶层、删除死代码。

### Docs
- 修正五层架构迁移后的过时文档与 rst 引用。

## [5.6.1] - 2026-08-07

### Added
- **Facade Response 补齐轨道几何字段**（#312）：`DesignOrbitResponse` 增 `mu` / `states` / `times` / `ephemeris`（CR3BP 参考轨道 + 标称星历），`ControlOrbitResponse` 增 `controlled_ephemeris` / `mu`（请求透传）。下游可退回 Facade、移除 algorithm 层直调（下游 ADR 0011 缓解措施 3 / ADR 0012）。`ephemeris`/`controlled_ephemeris` 为 `EphemerisTable` 全字段 dict，重建容器过滤 None 值即可。

### Fixed
- 积分器主循环补 `py.allow_threads` 释放 GIL（#318/#313）：`propagate_compiled`（#318）与 CR3BP/BCR4BP PD78 的 4 个绑定（含 STM 变体，#313）主循环整段释放 GIL，长期预报与 STM 修正段不再阻塞其他 Python 线程；design_dro STM 修正冻结主线程的根因消除；顺带修零跨度守卫（`compute_stm(t=0)` latent bug，释 GIL 前不可达）。各配心跳回归测试。
- Python STM 回退路径补 ∂a/∂v（#317）：`_compute_total_jacobian` 返回值由 ∂a/∂r 扩为 (∂a/∂r, ∂a/∂v)，无解析雅可比力走中心差分同时扰动位置与速度。消除速度依赖力（drag）在无 SPICE 走 Python 回退时静默丢失速度块雅可比的隐患（当前 drag 必走 Rust、回退不可达，属预防性修补）。
- `spk_accel` 月球第三体 sanity test 断言量级修正 + cspice 单测串行化：原断言把引力主项（~3×10⁻⁵ km/s²）误当第三体摄动，实际是直接项−间接项的潮汐残差（~6×10⁻¹⁰ km/s²，实测 8.3×10⁻¹⁰）；改为 [1e-11, 1e-7]，上限可捕获间接项漏算。另给 6 个调 cspice 的单测（spk_accel / spice_ffi）加 crate 级串行锁，避免多线程并发撞 cspice 全局状态（产品积分走 ephem_cache 内存表不受影响）。

### Changed
- 步长塌缩错误前缀提为跨语言命名常量（#317），Rust↔Python 稳定契约不再靠裸字符串匹配；新增 ADR 0018（Jacobian ∂a/∂v 接口）、ADR 0019（drag Rust ITRF93 帧旋转）为既有决策补文档落点。
- spice 升为默认 feature + 开发入口自动化（#313）：crates default 改 `["spice"]`、pyproject maturin `features=["spice"]` 双保险，不再产无 spice 子集，CI 单趟 clippy/test 即覆盖；新增 `Makefile`（setup/dev/test/check，自动 export CSPICE_DIR/LIBCLANG_PATH）与 `scripts/download_kernels.py`（从 kernels-v1 幂等下载内核）。

## [5.6.0] - 2026-08-07

### Added
- **转移网格搜索 Rust Rayon 化**（#316）：搜索路径全链路 Rust 化：5 个几何函数 Rust 化 → 6 步评估单元串行版 → Rayon 段间并行（`py.allow_threads` 释放 GIL）→ `TransferSearch` 接入（`set_parallel_backend='rust'` 路由）→ 基准对齐 + ADR 0017 + `parallel=True` → 进度回调 + n_workers 转发 + 轨迹过滤 → 默认后端切 rust
- **Drag 力 Rust 传播**（#315）：Rust atmosphere 模块（USSA76 大气密度）+ CompiledForce 雅可比扩 ∂a/∂v（3×6）+ Drag 接入 Rust 传播（ITRF93 pxform 取风系大气速度）；drag 路径透传 f107/ap 到 density，消除与 Python 静默分歧
- **动力学 Rust PD78 传播**：CR3BP_Dynamics（STM 路径透明加速）、BCR4BP_Dynamics（CR3BP + 太阳解析第三体）、EphemerisDynamics（新增 Rust 纯状态路径）接入 Rust PD78 步进器

### Changed
- **移除 scipy 回退**（迁移路线图）：EphemerisDynamics、proximity/manifold 积分改走 Rust `solve_ivp_events`，截面求根走纯 Python bisection
- 删除 `io` 包，DFH 格式读写迁入 `data/types`（第 5 批架构清理；顶层 `__init__` 未导出，不影响公开 API）
- 轨道设计测试重组：建 `tests/orbit_design/` 骨架（初猜 / correction / continuation 分层），design_orbit 端到端迁入 `scenarios/`（L3，默认不跑），清理低价值测试（类型/属性断言 + 元测试）

### Fixed
- `propagate_compiled` 逐段积分首点错置（#310）：打靶升级 PD78；补齐同类 eval_idx 硬编码与空 t_eval 守卫
- CR3BP 步长塌缩回归（task#3 遗留）：积分器抛错时 catch + 调用方走惩罚/插值降级
- 闰秒内核搜索路径增强（search_dir + 同级目录 + 告警不 raise）

## [5.5.0] - 2026-08-04

### Added
- **转移轨道设计（transfer/）扩展**：
  - WSB 太阳引力辅助间接转移模块（`e2m2e.algorithm.transfer.wsb`，#259）：BCR4BP 弹道网格搜索 + ThreeBodyLambert 到达段精化，以 H₂ < 0 判定弹道捕获（Belbruno 约定），`transfer_orbit("WSB")` 编排器接入
  - 小推力转移编排器接入（#260）：低推力直接打靶/配点求解器接入 transfer 编排层，提供端到端算例
  - LGA 月球引力辅助间接转移模块（`e2m2e.algorithm.transfer.lga`，#258）：`search_lga_trajectories` 弹道网格搜索（出发相位角 × TOF），圆锥曲线拼接的出发段 → 引力辅助 → 到达段全链路，精化到达段 TOF 计算
  - HMN 霍曼直接转移模块（`e2m2e.algorithm.transfer.hohmann`，#256）：`hohmann_delta_v`/`hohmann_tof`/`scan_lambert_delta_v`/`ephemeris_shoot_transfer`，支持 LEO→GEO 等共面圆轨道转移
- **轨道族扩展**：
  - DPO 顺行轨道族（`e2m2e.algorithms.orbit_design`，#288）：DPO（Distant Prograde Orbit）顺行族设计与延拓
  - Axial 轨道族（`e2m2e.algorithms.orbit_design`，#287）：Axial 轨道族实现（Gómez Type B 分岔），扩展平动点附近轨道族覆盖
  - L4/L5 SPO 周期轨道族（#289）：三角平动点附近短周期轨道族，短周期模态初猜 + 二分搜索 x₀ 逼近目标振幅，`design_orbit` 新增 L4_SPO/L5_SPO 分发
  - L4/L5 LPO 长周期轨道族及 Horseshoe 马蹄轨道（#290）：长周期模态初猜 + 平面周期修正，三层网格搜索解决振幅-x₀ 非单调，`design_horseshoe` 马蹄族封装，`design_orbit` 新增 L4_LPO/L5_LPO/L4_HORSESHOE/L5_HORSESHOE 分发
  - Lissajous + L4/L5 端到端验证（#255）：三类轨道的星历修正全链路验证，QPIT（Quasi-Periodic Invariant Torus）正确器实现
- **Facade 一档接口补齐**（#291）：`transfer_design`/`orbit_propagation`/`spacetime_transform` 三方法从占位升级为薄封装，Facade 五个一档方法（design_orbit/control_orbit/transfer_design/orbit_propagation/spacetime_transform）全部落地
- **力模型扩展**：
  - ECOM 9 系数光压模型（`e2m2e.core.forces`，#253/#276）：ECOM（Empirical CODE Orbit Model）光压模型，9 参数经验力，替代简单炮弹模型
  - 耦合项固体潮强制启用（#277）：力模型 `coupling=1` 配置映射为固体潮 `tide_mode="solid"` 强制启用
- **角动量管理联合控制**（#261）：姿态发动机联合控制实现，扩展轨道保持控制律
- **TIGHT/SPECIAL 控制律参数修正与收敛增强**（#280）：轨道保持控制律参数优化，改善收敛性
- **Rust 二进制过期防护**（#300）：靶向守卫 + ABI 版本戳 + 统一网关，防止 Rust 积分器二进制与 Python 源码不一致
- **EphemCache 扩展**：Relativistic 力缓存（sxform + de Sitter spkezr，#273）、tide 扰动体位置走 EphemCache 解锁 tide=1 并行打靶（#267）、EphemCache ADR（#272）
- **星历并行打靶**（#265）：Rust 侧星历预采样缓存 strict 模式 + rayon 并行段积分 + LM 阻尼打靶
- SRP 放行 Rust STM 快速路径，打靶提速 9.4x

### Changed
- 转移模块常量归一化 + Lambert 向量化（#293/#294/#295）
- CI 拆分 lint 与 test，lint 只做静态分析（#278）
- gcrs_ebcrs 测试随源码迁入 `tests/algorithm/coordinate/`（#252 收尾）

### Fixed
- LGA 精化到达段 TOF 计算修正（#258）
- 低推力 h_init 步长上限 + #257 遗留回归测试（#279）
- COF/GFC 文件读取增加 UTF-8 容错解码（#283）
- phasing mypy 类型错误：dynamics 参数类型从 CR3BP_Dynamics 改为 DynamicsLike（#266）
- 打靶与长期预报共用同一全摄动 ForceModel
- Rust 多重打靶治发散 + rayon 并行段积分
- 收敛容差 2e-2 km（20m）+ 各段收敛检查 + 真实残差上报
- `design_orbit` 分发测试因 Rust binding 导入失败（#301）：模块顶层引用导致测试收集阶段触发 Rust binding 导入链，改延迟导入与运行时默认值

## [5.4.0] - 2026-08-01

### Added
- **一档任务接口（ADR 0014）**：接口层的 `Facade` 接入真实编排器，`design_orbit`/`control_orbit` 薄封装 algorithm/ 编排器；Pydantic 请求/响应模型（`DesignOrbitRequest/Response`、`ControlOrbitRequest/Response`）与 `OrbitError` 结构化错误；MCP 工具清单 = Facade 上 `mcp_exposed` 方法全集（纯派生）
- **DFH 对齐（FR1/FR2/FR4/FR5）**：
  - 任务轨道设计全六类接入 `algorithm/design`（#254）：DRO/NRHO/Halo 与 L4/L5、Lissajous 设计入口，DFH 形状参数 → CR3BP 初猜 → 星历修正 → 高精度预报，DFH 同格式星历
  - 轨道控制模块（功能码 2，#257）：三控制律 + 蒙特卡洛，输出 SK_STATISTIC/MANEUVERS
  - DFH 文件格式互操作与轨道预报（FR4，#251）：inputs-dac 读写、`read/write_ephemeris`、`propagate_orbit`
  - 时空坐标转换（FR5，#252）：TDT+GCRS ↔ TDB+EBCRS（r2s2 后端）
- **五层架构迁移（ADR 0011-0015）**：数据层、算法层、接口层与工具层的分层迁移、顶层导出更新、旧包清理（5 批）
- **normal form**：Lissajous 中心流形约化基础设施（#255）及 Lie 变换残留耦合修复
- **推进系统建模**：混合推进系统建模与同伦法求解器框架；小推力（电推进）动力学模型
- **SPICE 编译包自动化**：预编译 MICE 工具包发布至 GitHub Release（`cspice-v1`，`cspice-windows.zip`/`cspice-linux.zip`）；新增 `scripts/download_cspice.py` 从 Release 下载解压并输出 `CSPICE_DIR`，CI 与本地构建绕开 NAIF 官网下载（国内网络常不可达）
- **转移轨道设计（transfer/）**：
  - 二体 Lambert 求解器（`e2m2e.algorithm.transfer.lambert`）：Izzo 算法 Rust 内核（`e2m2e-propagation` crate），`solve_lambert`/`solve_lambert_batch` 支持短程/长程与多圈解，基准对齐 Vallado 文献值
  - porkchop 扫描（`e2m2e.algorithm.transfer.porkchop`）：出发时间 × 飞行时间网格的双脉冲 ΔV 扫描，终端状态经 `TerminalCondition` 接口提取
  - 多脉冲转移与主矢量检验（`e2m2e.algorithm.transfer.multi_impulse`）：`MultiImpulseTransfer` 以中途节点 `[t_i, r_i]` 为决策变量、弧段 Lambert 封闭、scipy SLSQP 最小化总 ΔV；`check_primer_vector` 实现 Lawden 必要条件检验与 Lion & Handelsman 中途脉冲插入准则
  - porkchop 持久化与 Pareto 前沿（`e2m2e.algorithm.transfer.porkchop`，主题 8）：`PorkchopData.to_sqlite`/`from_sqlite` 把 ΔV 网格落盘为 SQLite 解数据库（scans 元数据表 + design_points 展平表，NaN→NULL，stdlib sqlite3 零新增依赖，多 scan 自增累积）；`pareto_front` 用经典非支配排序（Deb 2002 O(MN²)）从网格提取 ΔV/TOF Pareto 前沿（Topputo 2013 双目标范式），支持自定义目标字段组合，产出 `ParetoFront` 带绘图。10 测试全过（SQLite 往返等价、多 scan 累积、已知支配关系、LEO→GEO 前沿形态）
  - porkchop 插值代价查询（`e2m2e.algorithm.transfer.porkchop`，主题 8）：`PorkchopData.query(t_dep, tof)` 规则网格双线性插值查总 ΔV，NaN 格点传播 NaN；`PorkchopData.query_scan(path, scan_id, t_dep, tof)` 从 SQLite 解数据库读网格后插值（等价于 from_sqlite + query）。补 `(scan_id, t_dep, tof)` 索引。对应规划文档中的宋亮俊数据库在线查询：预计算网格 + 双线性插值替代逐点重算 Lambert。6 测试全过（网格点精确值、双线性权重、NaN 传播、越界报错、SQLite 路径一致性、LEO→GEO 谷区平滑性）
  - NSGA-II 多目标优化器（`e2m2e.algorithm.transfer.nsga2`，主题 8）：`nsga2(objectives, bounds, ...)` 经典 NSGA-II（Deb 2002），非支配排序 + 拥挤度选择 + 精英保留，SBX 交叉 + 多项式变异。约束用 Deb 可行支配规则（可行解支配不可行解，都不可行按违反量排序），无需罚因子。`ObjectiveFn` 签名 `fn(x) -> (objectives, violation)`，全部目标最小化。并行评估用 ProcessPoolExecutor（Windows spawn 安全，fn 须模块级可 pickle）。ZDT1 收敛验证（100 代平均误差 0.0013）、Schaffer N.1 收敛、约束问题前沿全可行、串行/并行一致性。11 测试全过
  - 任务综合评估与解数据库（`e2m2e.algorithm.transfer.mission_assessment`/`solution_database`，主题 8 收尾）：`MissionAssessment` 多指标静态加权（`evaluate`/`rank`/`best`，指标名自动推断或显式指定），在 Pareto 前沿上标量化辅助决策；`SolutionDatabase` 封装多 scan 聚合查询（`add_scan`/`get_scan`/`query`/`pareto_front`/`list_scans`/`filter`），`filter` 预留 Grossi 式主矢量筛选钩子。12 测试全过
- **不变流形与低能转移**：
  - 不变流形与庞加莱截面（`e2m2e.algorithms.manifolds`/`sections`）：`InvariantManifold` 种子生成与批量传播；`PoincareSection` 平面/近拱点截面，事后检测 + Brent 插值求精
  - 三体打靶与低能转移（`e2m2e.algorithm.transfer.three_body_lambert`/`low_energy`）：`ThreeBodyLambert` 以二体解为初猜在 CR3BP 下 Newton 打靶；`patch_manifolds` 截面拼接、`design_low_energy_transfer` 低能转移流水线
- **低推力转移（transfer/）**：
  - 可变质量低推力受控动力学基座（`e2m2e.core.forces.VariableMassFiniteBurn`）：质量作为状态量 `state[6]` 随推力消耗（`ṁ = −T/(Isp·g₀)`），`ForceModel.propagate` 自动把状态扩展为 7D `[r,v,m]` 并分流到 Rust `propagate_compiled_lowthrust`（复用 `augmented_state::augmented_eom_7d`）。本期支持常量推力与固定方向；半长轴变化率对标解析解误差 < 5%、质量消耗对标 < 1e-6。为后续最优控制求解层（直接法配点、间接法协态、月面动力下降）的共同基座
  - 低推力多段直接打靶求解器（`e2m2e.algorithm.transfer.lowthrust_shooting`）：`LowThrustShooting` 以各段常量控制（throttle + 方向）为决策变量、接龙传播复用 7D 地基、SLSQP 最小化燃料、归一化末端等式约束匹配目标。`LowThrustShootingSolution` 含控制历史与质量剖面。文献参数（Zhang 2025: T=20mN, Isp=3000s, m0=500kg）短弧 min-fuel 闭环验证
  - 低推力解析雅可比（灵敏度方程法）：`augmented_eom_7d_with_sensitivity`（Rust，64D 增广 `[x₇, Φ₆ₓ₆, S₇ₓ₃]`）一次传播同时产出末端状态、STM、状态对控制 (throttle,θ₁,θ₂) 的灵敏度；`propagate_compiled_lowthrust_sensitivity` PyO3 出口。`LowThrustShooting` 改角度参数化方向（Du 2024 式 5，决策变量 4N→3N），目标/约束提供解析雅可比喂 SLSQP。文献调研（Zhang 2015 式 21-24）。每迭代传播次数从 3N+1（数值差分）降到 1（增广积分），实测 24x 加速。有限差分对标（throttle/θ₁/θ₂ 单段 + 全链式雅可比）逐元素一致
  - Q-law 低推力初猜生成器（`e2m2e.algorithm.transfer.qlaw`）：`qlaw_guess` 用 Lyapunov 反馈律（Holt 2024 式 6-10、Petropoulos Q-law）前向积分产出次优控制历史，治满推力初猜推过头的发散问题。`rv_to_keplerian` 自写 rv→经典根数（项目原无）。架构：rk_step 单步循环（每步重算 Q-law 方向跟随轨道）+ 重采样成分段常量控制喂求解器，不用 propagate_compiled_lowthrust（它段内固定惯性方向，长段不跟随速度）。`LowThrustShooting.solve_from_qlaw` 串联 Q-law 初猜 + 解析雅可比打磨，完成 gap-analysis 的 Q-law 作初猜→打靶优化两级流程。最简版控 a,e,i；验证：Q 单调下降、a 朝目标收敛、初猜约束残差小于满推力
  - Hermite-Simpson 配点求解器（`e2m2e.algorithm.transfer.lowthrust_collocation`）：`LowThrustCollocation` 并列于直接打靶（`LowThrustShooting`），把节点状态+控制都作决策变量、HS 缺陷约束保证段间动力学连续，比单弧打靶更鲁棒。复用地基 Rust `augmented_eom_7d`（新增 `augmented_eom_7d_py` 单点 EOM PyO3 出口供配点频繁求值），Q-law 初猜可用（`solve_from_qlaw`）。决策变量 10(N+1)（节点状态7D+控制3D），Simpson 缺陷约束。验证：HS 缺陷在真实轨迹上随弧长 O(dt⁴) 下降（转录正确）、min-fuel 闭环收敛、对标直接打靶末态一致；3 测试全过。解析缺陷雅可比（块三对角）留后续性能优化
  - `PointMassGravity.to_rust_spec`：补齐 `("point_mass", mu)` 序列化，让点质量引力走 Rust 编译路径（与 GravityField degree=0 对齐但更轻量，不查星历）
- **proximity 相对运动**：
  - CR3BP 相对运动动力学（`e2m2e.proximity`，主题 3 第一版）：`TargetOrbit` 目标轨道包装（线性插值 `state_at(t)`）；`RelativeDynamics` RLM 时变线性化（`linear_model(t)` 返回 A(t) 矩阵，`propagate(rho0, t_span)` 传播 6 维相对状态，`propagate_with_stm` 复用绝对 STM 传播相对状态+相对 STM）。复用 `CR3BP_Dynamics.compute_jacobian_A` 在目标状态处求值。9 测试全过（TargetOrbit 插值、A(t) 与绝对雅可比一致、小扰动传播、STM 一致性）
  - 相对运动扩展（`e2m2e.proximity`，主题 3 后续）：**Encke 式非线性相对方程**（`encke_eom`/`nonlinear_eom`/`propagate_nonlinear`），Encke 改写引力差分项避免近距离两式相减截断误差（Battin 标准形式，f(q)·q·r + g(q)·δr），与牛顿式机器精度一致；**LVLH 系相对状态转换**（`to_lvlh`/`from_lvlh`），含 Ṙ 中心差分修正，往返转换零误差；**调相设计**（`phasing.py::phasing_search`），基于相对 STM 的两脉冲调相（Fossa 2022 NRHO 范式），在 tof 网格上解两点边值。8 测试全过（Encke/牛顿式一致性、LVLH 往返、调相两脉冲结构）
  - 星历相对动力学与保持点安全分析（`e2m2e.proximity`，主题 3 后续）：**星历 RLM**（`RelativeDynamics` 鸭子类型适配 `compute_jacobian_A(t, state)`，CR3BP/星历接口统一，星历 Encke 留占位）；**保持点安全分析**（`safety.py`）：`SafetyRegion`（球/锥，keep-out/approach 语义）、`check_passive_safety`（自由漂移违背检测）、`max_collision_probability`（Chan 公式，协方差最大特征值方向）。9 测试全过（球/锥包含、违背检测、碰撞概率）
- **动力学模型与数值方法**：
  - 事件检测：`Dynamics.propagate(events=...)` 透传 scipy 事件语义（terminal/direction），`PoincareSection.event(direction, terminal)` 生成截面穿越事件函数；Rust `solve_ivp_events_py`（薄封装 `e2m2e.integrators.solve_ivp_events`）在积分内循环完成事件检测与二分求精，`ForceModel.propagate` 事件走此快速路径
  - BCR4BP 双圆限制性四体模型（`e2m2e.core.bcr4bp_system`/`bcr4bp_dynamics`）：`BCR4BPSystem` 在 CR3BP 会合系上叠加太阳解析圆轨道摄动（m_s=328900.56、a_s=389.17、ω_s=−0.9252，DE440/GMAT 来源），`BCR4BP_Dynamics` 含太阳直接/间接项与 STM；无 Jacobi 积分，与星历 1 天外推误差约 1e3 km（主误差来自月球圆轨道近似）
  - Rust 侧星历预采样缓存（`e2m2e._integrators.enable_ephem_cache`/`disable_ephem_cache`）：积分前把天体状态与帧旋转矩阵在均匀网格上预采样、建三次样条存内存表，`GravityField`/`ThirdBody`/`IndirectTerm` 每步查表替代 cspice FFI。Python 侧 `EphemCache` 对 Rust 积分内循环无效（Rust 直接走 spice_ffi），故缓存做在 `e2m2e-spice` crate。三次样条保 C² 连续避免自适应积分器缩步长。附优化：`GravityField` 在 `body==origin`（地心系地球重力场等）时跳过 origin→SSB 查询（该量在 r_body_icrf 短路分支未被使用），零误差省 FFI

### Changed
- README 快速开始改写为 `Facade.design_orbit` 一档接口示例（L2 Halo）；低层 CR3BP 轨道族示例移至在线文档与 `examples/`
- 版本同步升至 5.4.0（Cargo 工作空间、README bibtex 拉齐）

### Fixed
- 修复 README 能力表 MCP 行乱码占位文本

## [5.3.1] - 2026-07-29

### Added
- `e2m2e.algorithms` 导出 `sample_patch_points_perilune_clustered`（multiple_shooting.py:551），与 `sample_patch_points` 并列，面向 NRHO 近月点欠约束场景；此前需从 `e2m2e.algorithms.multiple_shooting` 模块路径导入

### Fixed
- `ForceModel` 类 docstring 仍自述不支持 STM，与 `propagate(with_stm=True)` 现状矛盾；改为以代码实际为准（支持 STM，不支持 Jacobi）

### Changed
- 发版前 GitHub Pages 文档全面审查与更新（PR #250）：50+ 处问题修复
  - 硬错误：quickstart 力模型组合三连错、stability 整节旧 API 重写、TransferConfig 9 个旧字段改 `nlp_*`、terminal/propulsion 虚构签名、visualization 两个不存在的绘图方法、orbit 的 `save/load`、dynamics/ephemeris 的 dict 属性访问、coordinate transform 参数序与 `UnitSystem.CR3BP`、halo 族编排四文件签名、两层打靶参数/字段名
  - 过时描述：Orbit 显式字段、System 基类三问题、halo_class 南北族（3 文件写反）、EphemerisDynamics 内部实现地位、ITRFSpiceAxes 标注、ReferenceFrame 枚举成员、内核下载指向 GitHub Release（kernels-v1）等
  - 新功能文档：ForceModel STM 与 propagate_compiled 快速路径、`rk_step` `state_error_dim`、SPICEManager 星历缓存、STM 截断抛错契约、`NormalFormResult.save/load`、近月点加密采样；API 页补 `indirect_term`/`relativistic_correction`/`ephemeris_correction`/`normal_form`/`two_level_multiple_shooting` 等模块
  - 审查中追加：halo 种子示例 `amplitude_z` 由 0.01 改 0.001（Richardson 近似在 0.01 不收敛、与 `examples/halo_orbit_design.py` 一致）；stability 分岔判据措辞由穿过改为接近（与代码 `abs(lam±1.0) < tol` 一致）
- 源码 docstring RST 排版修复以支撑 Sphinx 构建零警告：normal_form 11 个模块、ephemeris_correction、physical_model、visualization/config、force_model 等 docstring 解析干净；`api/e2m2e.mbse.rst` 与 `api/e2m2e.visualization.rst` 用 `:exclude-members:` 消解 ProjectionPlane/PlotConfig 的重复对象描述与交叉引用歧义

## [5.3.0] - 2026-07-10

### Added
- rho↔ECI 坐标桥接（#193）：`rho_to_eci`/`eci_to_rho` 把 qiao 的 rho 无量纲状态接入 `ForceModel`（ECI 积分），往返误差 < 1e-9
- `NormalFormResult.save/load`（#192）：npz 序列化，含 W_series 三层嵌套复值 dict，正规化结果可预计算反复用
- `ForceModel.propagate` 开放积分器选择（#191）：`method` 参数支持 PD45/PD78/RK89，PD78 与 qiao Rust / GMAT 逐字一致

### Fixed
- **rho↔ECI 速度变换 bug**：`v_eci` 公式末项误旋转已是 J2000 速度的 `v_LP`（多乘 `C`），致 ECI 积分 72h 轨迹发散 120,065 km。修正后 python-e2m2e 星历链 vs qiao Rust 72h 差异 0.035 km
- `rho_bridge._jd_to_et` 时间格式：`spice.str2et(f"JD {jd}")` 把 TDB 当 UTC，差 ~68 秒；改用 `f"{jd:.20f} JDTDB"`
- `SynodicAxes` 数值微分步长 1e-5s→1.0s：原步长严重吃有效数字，Cdot 相对误差 1.36e-3；1.0s 处于舍入-截断平衡，误差降到 ~1e-7

### Changed
- **坐标系族提为 `core/coordinate/` 子目录**（#197）：12 文件从 core 根层收入子包，与 tests/core/coordinate/ 对齐；`sys.modules` 别名保持 `from e2m2e.core.axes import` 等旧路径零破坏
- **ForceModel 移除对 Dynamics 的假继承**（#140）：原继承只为复用几个数据属性却全部重写 propagate、对 STM/Jacobi 抛 NotImplementedError（LSP 违反）；改为独立类自持属性
- 折叠单实现 ABC（#196/#203）：删 PropulsionModel、AtmosphereModel、ShadowModel（各仅一个实现，死灵活性）；XysProvider 按 ADR 0003 保留（GMATXysProvider 是真实需求）
- `rho_bridge` 用 Protocol 消除 core→algorithms 反向依赖（#198）
- `MultipleShooting` 三并行后端的段收集逻辑统一（#143），消除 ~30 行重复
- `DifferentialCorrection` 清理死代码（#141）：`_compute_error_vector` + 3 个从不读取的实例属性
- `NormalFormResult` 删两个从不填充的幽灵字段（#201）；`_wrap_orbit` 移除过宽 `except Exception`（#204）
- `propagate` 的 `_prepare_t_eval`/`_estimate_initial_step` 标为 staticmethod（#147）
- 删废弃 `SearchConfig` 别名与死常量（#202）；修正示例失效导入（#199）；`.gitignore` 修 `*.pyd`/`scripts/*.png` 粘连 bug（#200）

### Removed
- `EphemerisDynamics` 从 `e2m2e.core` 公开导出移除（降级为内部实现，子模块路径 `e2m2e.core.ephemeris_dynamics` 仍可用）
- `PropulsionModel`/`AtmosphereModel`/`ShadowModel` ABC、`SearchConfig` 别名（见 Changed）

## [5.2.0] - 2026-07-09

### Added
- 第三体引力 `ThirdBodyGravity`（#181~#183）：力分解路径补上缺失的第三体点质量引力，使 `ForceModel` 能外推 cislunar 轨道。每个摄动天体一个实例，含直接项与间接项，与 `EphemerisDynamics` 的解析 N 体公式物理等价（自洽性测试 < 1 mm）
- 月球非球形引力（#185~#189）：`GravityField` 改造为天体无关，支持任意天体的球谐引力场
  - 按 `body` 自动切换 body-fixed 轴：地球 ITRF93、月球 MOON_PA（DE421 principal axes）
  - COF 格式引力场文件解析（移植 GMAT `LM_LoadCof`），引入月球 GRGM900C（360×360，GRAIL）
  - 固体潮 Step1 重构为天体无关（扰动体列表 + Love number），地球 Step2/极潮保留专用；月球固体潮（k₂=0.024116）
  - 引入完整 EGM96（360×360），替换此前只有 n≤2 的截断文件，地球引力场真正支持 10×10
  - DFH 非球形-大天体耦合项即固体潮，`tide_mode="solid"` 启用
- `PointMassGravity` 配置序列化（补历史欠账，#183）
- SPICE 内核：地球 ITRF93（`earth_latest_high_prec.bpc` + `SPICEEarthPredictedKernel.bpc`）、月球 MOON_PA（`SPICELunaCurrentKernel.bpc` + `SPICELunaFrameKernel.tf`）

### Changed
- 地球 body-fixed 从低精度 `ITRFApproxAxes`（岁差+GAST）升级到 SPICE ITRF93（IAU 2000 CIO 方法）
- `solid_tide_step1` 签名重构为接收扰动体列表 + Love number 表（天体无关），地球潮汐回归逐字一致（误差 < 1e-19）

### Fixed
- COF 解析器注释跳过：GMAT EGM96.cof 用 `CCCCC` 边框注释，原逻辑只跳 `COMMENT`/`C ` 开头

### 验证
- e2m2e vs DFH 满配（无 SRP）力模型对齐：Halo 7 天 88 米、Lissajous 7 天 201 米
- SRP 诊断结论：残余差异 97% 来自 ECOM vs cannonball 光压模型差异，力模型基线已对齐到亚百米级

## [5.1.0] - 2026-07-08

### Added
- Hamiltonian 正规化流水线 `e2m2e.algorithms.normal_form`（#168~#176）：把 CR3BP 平动点附近的非线性动力学逐层化简为少数表征参数
  - `NormalFormPipeline` 一键式流水线：动力学替代 → quasi-Floquet 变换 → 中心流形化简 → rho↔param 坐标变换
  - `NormalFormContext`/`NormalFormResult`、`DynamicalSubstituteCorrector`、`QuasiFloquetReducer`、`CenterManifoldReducer`、`LibrationCatalogTransformer`
  - NAFF 频率分析（不可用时降级 FFT）、块三对角多重打靶、函数式坐标变换链 `coord_trans`
  - `[normal-form]` 可选依赖（sympy、joblib），惰性导入不阻塞基础包加载
  - 文档 `docs/algorithms/normal-form.rst`、示例 `examples/normal_form_example.py`
  - `CONTEXT.md` 与 `docs/reference/glossary.rst` 新增 Hamiltonian 正规化术语小节

### Fixed
- 修正 quasi-Floquet Lie 代数法的 dexp 公式误差：原实现假设 `d/dt exp(ξ)=exp(ξ)·ξ̇`（仅 [ξ,ξ̇]=0 成立），改为 commutator-free 4 阶 Lie group RK4
- 修正中心流形 Step 2（center）的 W 归零 bug：MAD 离群抑制在常系数输入下把 W 缩到 0，且 `reduce()` 取实部丢弃了纯虚 W
- 修正 rho↔param 坐标变换的插值时间网格缺陷：原用 `dt=0.1` 兜底网格，改为取 `qf_result.tlist` 的真实采样点

## [5.0.0] - 2026-06-19

### Added
- 力模型体系：球谐重力场（J2）、指数大气阻力、太阳光压与圆锥阴影、脉冲/有限推力、相对论修正
- 潮汐模型：固体潮 Step1/Step2 修正、极潮（含 Desai 海洋极潮）、永久潮汐 tide-free/zero-tide 约定、`GravityField` 潮汐集成
- 积分器族：Rust 工作空间 + maturin 绑定，新增 PD45、RK89、PD78、Cowell 8 阶、ABM 4 阶步进器
- 坐标系：ITRF 框架、`standard_icrf()` 工厂、ICRF↔ITRF 端到端测试、IAU 2006 简化模型 pyerfa 黄金参考对比
- 转移轨道：推进模型与终端条件抽象、SciPy/COPT adapter 化、二层/标准多重打靶固定步长同伦星历转换
- System 抽象：`CR3BP_System` 与 `EphemerisSystem` 实现 `System` ABC，`UnitSystem` 与 `ReferenceFrame.J2000`
- 数据模型：`BoundaryMode`、`TwoLevelMultipleShootingStatus`、`OrbitFamilyType`（15 个轨道族）
- 动态坐标轴 VNB/LVLH 与 `FiniteBurn` 方向帧
- Sphinx 文档补齐：力模型、积分器、大气、SRP、策略、转移工作流
- 真实 SPICE 小样例验证、月影真实几何测试、LEO 潮汐端到端自洽验证、GMAT LEO 参考轨道对比工具链

### Changed
- **BREAKING**: `Dynamics` 签名改为接收 `system: System`
- **BREAKING**: `ForceModel` 改为配置驱动，容器按名管理；命名与移除接口对齐 #69 关闭共识
- **BREAKING**: 星历修正从字符串分发改为 `PatchPointCorrector` 接缝与注册表
- **BREAKING**: 统一枚举定义中心到 `mbse/data/enums.py`
- **BREAKING**: 二层多重打靶接口与收敛语义重构，Level 2 修正接口与回溯逻辑简化
- `MultipleShootingResult` 升级为 frozen dataclass
- 回退 `CoordinateSystem` 冻结（#76 决策反转）
- `CONTEXT.md` 重写术语表，ADR 全量译为中文，传播/坐标术语对齐
- CLAUDE.md 增补写作要求段
- CI 依赖升级

### Fixed
- 修正 `ITRFApproxAxes` GAST 旋转符号
- 延迟加载 `spiceypy`，避免顶层导入强制加载
- 修正 Halo PAL 延拓折叠振荡与南 Halo 分支方向
- 清理 `Orbit` 派生属性边界
- Sphinx 构建零警告收口（#123-#129）
- 同伦动力学权重、失败路径与残差可观测性补强
- 统一结果类型验证与收尾

### Removed
- **BREAKING**: 删除 `from_known_system` 及迁移调用点
- **BREAKING**: 移除 `System.transform()` 快捷方式
- 删除冗余 `test_basic.py`
- 删除浅层 MBSE 元数据测试
- 移除 `AGENTS.md` 与 `CONTRIBUTING.md`

## [4.2.1] - 2026-05-25

### Fixed
- 修正 `e2m2e/core/orbit.py` 导入块排序（ruff I001）

## [4.2.0] - 2026-05-24

### Added
- 新增两级多重打靶求解器
- 新增同伦星历修正分发器
- 新增 `PlotConfig.from_env`，支持从环境变量读取绘图配置
- 可视化模块支持 3D 天体 Billboard PNG 图标
- `generate_halo_family` 增加 `z_range` 与全局 `n_orbits` 上限
- 转移搜索记录首次可行解耗时

### Changed
- 微分修正迭代增加 `callback` 参数，支持实时迭代监控
- 稳定性分析补充缺失的动力学回退
- 简化 CI 测试矩阵为 Python 3.13 on Ubuntu / Windows
- 测试覆盖率阈值从 60% 降至 55%

### Fixed
- 修正 `Orbit` 类中未使用代码
- 修正坐标、稳定性、GEO、配置、SPICE 等模块分支覆盖
- 修正 CI lint 与 typecheck 失败

## [4.1.0] - 2026-04-24

### Added
- 新增 `CR3BP_SRP_Dynamics`，支持圆型限制性三体问题下的太阳光压动力学
- 新增 Sphinx 文档站，替换原有 Docusaurus 站点
- 新增 core、ephemeris、transfer 用户文档

### Changed
- README 重写，提升准确性与简洁性
- 文档依赖与 CI 流程适配 Sphinx 迁移
- 移除过期计划文件

### Fixed
- 修正 SRP 动力学中基类返回值被原地修改的问题

## [4.0.0] - 2026-04-14

### Added
- MBSE：带 `@runtime_checkable` 的 Protocol 接口（`SystemModel`、`EOMProvider`、`Propagator`、`OrbitContainer`、`CorrectorStrategy`、`Optimizer`、`Visualizer`）
- Pydantic 数据模型：`PropagationResult`、`OrbitProperties`、`OrbitStability`、`JacobiResult`
- 基于策略的微分修正：`halo_fixed_z0`、`halo_fixed_x0`、`symmetric_2d_fixed_x0` 等
- 需求注册表与 Mermaid 图表自动生成
- `MultipleShooting` 类，支持多进程并行传播
- `GeoTransferSearch`：DRO→GEO 并行网格搜索
- `BodyName` 常量类，含太阳系 GM 数据
- `HomotopyEphemerisDynamics`：同伦星历动力学

### Changed
- 重构星历层，改进数值稳健性
- 将单体微分修正拆解为策略模式
- `convert_to_j2000` 参数由 `tu_seconds` 改为 `tu_days`
- 可视化重构，统一用 `PlotConfig` 配置

### Fixed
- `EphemerisDynamics` 方法签名与 `Dynamics` 基类对齐
- 修正 SPICE `bodvrd` 返回值索引与 Pylance 类型错误
- Jacobi 常数族绘图排序，消除错位伪影
- 修复 core/algorithms 22 项、可视化 32 项测试

## [3.2.0] - 2026-04-10

### Added
- 星历动力学（`EphemerisDynamics`），支持 SPICE 内核
- `EphemerisSystem`：多体引力建模
- SPICE 内核管理工具
- 同伦动力学：跨解分支延拓

### Changed
- 文档改为任务导向风格（中英）

### Fixed
- 修复文档中 90 处失效锚点警告

## [3.1.11] - 2026-03-19

### Fixed
- 修复延续算法 verbose 参数传递问题，改进停滞检测逻辑

## [3.1.10] - 2026-03-19

### Added
- 新增 y 轴对称微分修正配置与步长控制

## [3.1.9] - 2026-03-15

### Added
- 新增 3D 轨道族局部放大视图绘制方法

## [3.1.8] - 2026-03-14

### Added
- 自然参数延拓支持双向延拓与自适应步长，优化 corrector 复用与轨道创建逻辑
- 可视化新增学术规范字体配置与图像下载缓存

## [3.1.7] - 2026-03-11

### Changed
- `out/` 纳入 .gitignore，调整 continuation 算法调试输出

## [3.1.6] - 2026-03-11

### Changed
- 重构 OrbitFamily 初始化逻辑，优化 DifferentialCorrection 返回类型

## [3.1.5] - 2026-03-11

### Added
- 差分修正算法新增误差与收敛历史记录

## [3.1.4] - 2026-03-11

### Added
- 新增 Orbit 深拷贝方法与 OrbitFamily 属性方法

## [3.1.3] - 2026-03-11

### Docs
- 移除 differential_correction 模块中的 TODO 注释

## [3.1.2] - 2026-03-11

### Changed
- 移除 Orbit.copy 方法，简化 OrbitFamily 类

## [3.1.1] - 2026-03-11

### Changed
- 移除 ContinuationDirection 枚举，简化 Continuation 类
- 为核心与算法模块添加完整类型注解，DifferentialCorrection 初始化改经 self.dynamics
### Added
- 新增 DRO 轨道生成与延拓测试

## [3.0.8] - 2026-03-11

### Added
- 补充稳定性分析与动力学模型测试

## [3.0.7] - 2026-03-11

### Changed
- 补充 numpy 数组转换注释

## [3.0.6] - 2026-03-10

### Changed
- 重构延拓算法以使用新的微分校正接口

## [3.0.5] - 2026-03-10

### Changed
- 更新差分修正算法输出格式与注释

## [3.0.4] - 2026-03-10

### Changed
- 测试导入语句适配新模块结构

## [3.0.3] - 2026-03-10

### Fixed
- 修正平面对称周期轨道搜索的初始 x 坐标类型

## [3.0.2] - 2026-03-10

### Changed
- 重构包导入结构，简化顶层 API，提升模块化

## [2.0.1] - 2026-03-10

### Added
- 新增 py.typed marker 并补齐缺失符号导出，扩展 continuation 模块导出接口
- 增强轨道文件保存功能并补充单元测试
### Changed
- 增强微分修正算法灵活性与健壮性（setup_2D_symmetric_x_fixed_x0 默认 x0=0）
- 可视化强制要求传入 system 对象并简化 mu 初始化，大幅扩展可视化模块文档

## [2.0.0] - 2026-03-06

### Changed
- 微分修正算法改用基于 STM 的牛顿法
- CR3BP_System.info() 支持多模式输出
- Orbit 插值器支持单点轨道初始化
### Added
- 重构测试结构，新增微分修正单元测试

## [1.0.0] - 2026-03-06

### Changed
- 引入 .gitignore 并扩展 CR3BP_System 信息输出
- 用 ruff 修复代码规范与格式问题，移除临时文件

## [0.1.1] - 2026-03-04

### Added
- 新增 LICENSE
### Docs
- 更新 README：移除标题中的 emoji，修正导入路径

## [0.1.0] - 2026-03-03

### Added
- CR3BP 系统建模（`CR3BP_System`、`CR3BP_Dynamics`）
- 轨道数据结构，含状态向量与周期记录
- 2D/3D 对称轨道微分修正
- 自然延拓与伪弧长延拓
- 稳定性分析（Floquet 乘子）
- 转移轨迹设计：网格搜索 + NLP 优化
- 2D/3D 轨道可视化
