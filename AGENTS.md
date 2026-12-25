# AGENTS.md

本指南面向 AI 助手与贡献者，记录当前代码、构建和验证的约定。先读本文件、`GLOSSARY.md` 与 `docs/conventions.md`，再改动。以源码和配置为准，不以旧文档中的工具数量或版本示例为准。

## Agent 协议

本仓库工程技能的配置入口。`triage`、`code-review`、`open-pr`、`merge-pr` 等技能运行时读取 `docs/agents/` 下的仓库级配置。改动这些文件即改变技能行为，需同步本文件。`docs/agents/issue-tracker.md` 用英文书写，其余配置与本文档保持中文。

- `docs/agents/issue-tracker.md`：issue 与任务要求的存放位置（GitHub）、`gh` 操作约定、AI 贡献标记、PR 是否作为请求渠道、PR 评审 bot 的结论判定约定（bot 用户名、结论标题行、判定词与匹配模式）、合并约定（squash 与 squash 提交标题）、预览环境约定、发布说明的起草要求（以调用方为受众，把 CHANGELOG 对应节提炼成稿，中英双语单正文且英文块在前、中文块在后，条目末尾附 issue 与 PR 编号，小标题取 `CONTRIBUTING.md` 的 Label taxonomy 统一表，复制 `docs/releases/TEMPLATE.md` 起草，禁止把自动生成的 notes 直接用作发布说明），以及工作状态在 GitHub Project 上的约定（`Status` 与 `Priority` 字段）。由 `/code-review`、`/issue-pipeline`、`/merge-pr`、`/open-pr` 按路径读取，`/triage` 读取其中的渠道标记与标签约定。
- `docs/agents/triage-labels.md`：分类角色（`type/*` 轴）与五个分诊角色到本仓库标签字符串的映射，供分诊流程按角色取用。映射缺失时 `/triage` 会要求运行 `/setup-ouyangjiahong-skills`。
- `docs/agents/domain.md`：探索代码库时如何读 `GLOSSARY.md` 与 `docs/conventions.md`、如何按术语表用词、如何标注约定冲突。供探索代码库的技能使用。术语确立时由 `/domain-modeling` 更新 `GLOSSARY.md` 与 `docs/conventions.md`。
- `docs/agents/multi-session-concurrency.md`：多会话并发约定。

### 等待外部结果

PR 评审、派发运行的 CI、标签发布这类外部结果一律用有限次轮询，不要在前台挂长时间
等待。前台 bash 里的 sleep 不产生输出，会话被新消息打断时命令会被取消，结果也读不
到。轮询放后台任务，间隔 30 秒左右，超时按对象设（评审 30 分钟，wheel 构建与
Windows 测试 60 分钟），任务结束后先读它的输出再判断。等待评审与提交状态优先用
`docs/agents/pr-status.sh <PR> review|checks|all [间隔秒数] [超时秒数]`，它按同一约定
轮询，超时返回 124，判定走 `ci/bot-review.sh`。同一轮等待只发起一次，收到完成通知
后立刻读结果并继续下一步，不要重复发起同样的等待。

## Project Overview

`e2m2e`（Earth to Moon, Moon to Earth）是一个地月空间工具集，承载地月空间各类任务所需的算法。只要任务发生在地月空间，所需算法和能力都可以在 e2m2e 中找到并按任务组合，并以稳定、高保真的方式实现。Python API 编排领域逻辑，Rust/PyO3 扩展 `e2m2e._integrators` 承担数值密集路径。主仓库只保留地月空间任务能力，分区分析、HJB 与水平集、行星际借力与低推力预设计分别由独立仓库承载。

调用方入口：

- 进程内：从 `e2m2e.api` 导入独立任务函数（`design_orbit`、`orbit_propagation`、`control_orbit`、`optimize_trajectory`、`valid_ranges`）与独立接口类（`TimeFrameSystem`、`Catalog`）。地月空间分区分析已迁至独立仓库 `ouyangjiahong26/e2m2e-spatiography`。HJB 与水平集工具链迁至 `ouyangjiahong26/e2m2e-hjb`，行星际借力与低推力预设计迁至 `ouyangjiahong26/e2m2e-interplanetary`。
- CLI：`e2m2e <工具名>`。部署命令为 `e2m2e mcp-serve` 和 `e2m2e serve-stdio`。
- MCP 与 GUI sidecar 的工具面、请求模型和描述均从同一接口元数据派生。

## Architecture & Data Flow

### 分层与依赖方向

源码由底至顶为：

1. `e2m2e/data/`：常数、SPICE 内核、帧数据、模板、通用类型和轨道库。
2. `crates/` 数值层：传播、力模型、SPICE FFI，以及 `e2m2e._integrators` 的 PyO3 绑定。
3. `e2m2e/algorithm/`：构造领域问题、选择轨道族和约束、调用数值后端、解释结果。
4. `e2m2e/api/`：任务入口、`TimeFrameSystem`、`Catalog`、Pydantic 边界和传输适配器。
5. `e2m2e/tools/`：日志等辅助能力。

包根的 `exceptions.py`、`status.py`、`spice_ext.py`、`integrators.py` 是共享叶模块，不得导入任何业务层。

硬门禁在 `scripts/check_layer_imports.py`：`data` 不得依赖 `algorithm/api/tools/integrators`，`algorithm` 不得依赖 `api/tools`，`api` 不得依赖 `tools`。新增 import 前先检查这一边界。

算法层通常由 Python 构造和编排问题，积分、力模型、族生成、打靶和搜索等性能敏感路径由 Rust 实现。仓库仍保留显式选择的 SciPy 路径，不要把“Rust 快速路径”误改成无条件替换。Rust 扩展要求在使用处校验 ABI 和符号，缺失时抛错，不得静默回退到 Python/scipy。

### 工具执行链

```mermaid
flowchart LR
    Caller[进程内调用方] --> F[任务入口 / TimeFrameSystem / Catalog]
    Transport[CLI / MCP / sidecar] --> E[execution.execute_tool]
    E --> V[mcp.envelope 参数校验与异常翻译]
    V --> F
    F --> A[algorithm 编排]
    D[data] --> A
    A --> I[integrators / spice_ext]
    I --> R[e2m2e._integrators PyO3]
```

- `e2m2e/api/tooling.py` 的 `ToolInfo`、`mcp_exposed`、`tool_inventory` 和 `resolve_tool` 是工具元数据唯一来源，`e2m2e/api/toolset.py` 组合默认独立工具提供者。MCP、CLI、sidecar 不得维护第二份工具清单或手写工具数量。描述取函数或方法 docstring 首行。
- `e2m2e/api/execution.py::execute_tool` 是传输层工具调用的共享执行核心：规格查找、Pydantic 校验、调用、错误翻译和可选二进制帧抽取都在这里统一。进程内 API 仍可直接调用独立任务函数与接口类方法。
- 分钟级工具由 `@mcp_exposed(long_running=True)` 标记，当前只有 `design_orbit`。它的 `orbit_family`、`orbit_sweep` 与 `transfer_design` 三类任务走 worker，`orbit_design` 与 `relative_motion_design` 仍在进程内执行。清单与标记以 `tool_inventory()` 的 `long_running` 字段和 `e2m2e/api/execution.py` 的 `LONG_RUNNING_TOOLS`、`requires_worker` 为准，文档不逐个列举。MCP/CLI/sidecar 把这些调用交给 `e2m2e.api.mcp.worker` 子进程执行，worker 通过 `Config` 重建同一工具集合。取消通过 kill 子进程，不要试图在线程中强行终止 Rust 计算。
- 统一文本信封为 `{status, data, error, meta}`。sidecar 的大数组使用 `e2m2e/api/frames.py` 唯一实现的 `E2M2` 帧，支持 `f32`/`f64`。不要在传输适配器中复制帧编码逻辑。

## Key Directories

| 路径 | 用途 |
|---|---|
| `e2m2e/data/` | 常数、内核、帧、模板、类型、catalog，`constants/constants.toml` 是物理常量源文件 |
| `e2m2e/algorithm/` | design、family、dynamics、forces、solver、transfer、coordinate、manifold、station_keeping、orbit_taxonomy、orbit_characterization、proximity、torus 等编排 |
| `e2m2e/api/` | `design_orbit.py`、`time_frame_system.py`、`catalog.py`、`tooling.py`、`toolset.py`、`models/`、`execution.py`、`frames.py`、MCP、CLI、sidecar 和配置 |
| `e2m2e/tools/` | 日志等辅助工具 |
| `crates/` | Rust workspace，`cspice-rs`/`cspice-rs-sys` 绑定来自 git 依赖 cislunarspace/cspice-rs，无本地 vendor |
| `tests/` | 按 data、numerical、algorithm、api、tools、`_meta` 镜像分层 |
| `scripts/` | 构建资源下载、架构检查、基线生成、benchmark 和手工诊断 |
| `scripts/research/` | 研究脚本及其共享定义包 `dro_model`，复现研究结论，含结果文件与 manifest 的读写。不进入 `e2m2e` 包，不提供公开接口、MCP、CLI 或 catalog 入口。重计算放这里，默认 pytest 不跑长弧 |
| `tools/assets/` | README 品牌资产的矢量母版与位图生成工具链，需要 Node 与 npm，用法见该目录 README |
| `docs/` | 文档站源（VuePress 2 + vuepress-theme-hope）。`docs/guide/` 按任务组织，`docs/reference/` 的模块页由 `scripts/gen_docs.py` 从源码 docstring 与字段描述生成，`docs/package-lock.json` 固定 Node 依赖，`make docs` 构建到 `public/`。`docs/` 下的 `conventions.md`、`agents/`、`plans/`、`releases/`、`release.rst` 与 `catalog-data-service.md` 是维护者文档，不入站 |
| `docs/conventions.md` | 架构约定，记录影响边界与取舍的长期约定，`GLOSSARY.md` 是唯一领域术语表 |
| `kernels/` | 运行期 SPICE 内核，大型 `.bsp` 由 Git LFS 或 `download_kernels.py` 管理 |
| `datasets/catalog_baseline/` | 回归夹具和 data-baseline 分发包资产源，不随 wheel 分发，须显式导入 |

## Development Commands

源码开发使用 Makefile，不要手工拼接 editable 构建：

```bash
make dev            # setup + uv sync --group dev --no-install-project + maturin develop
make dev-release    # 同上，Rust 扩展以 --release 构建
make setup          # 下载 CSPICE 编译包和 SPICE 内核
make cspice         # 只准备 CSPICE_DIR
make kernels        # 只准备 kernels/
make test           # Rust workspace + Python 全量测试
make test-python    # pytest，默认 -n auto --dist loadscope
make test-rust      # cargo test --workspace，串行运行
make check          # fmt、clippy、ruff、ABI/版本/层级/旧路径/引号/数学符号/用词/许可证检查、tests/_meta 架构门禁、mypy
make fmt            # Rust/Python 就地格式化
make docs           # 生成参考层并构建 VuePress 站点到 public/
make dist           # 构建当前平台 wheel 到 dist/（不发 sdist）
make publish        # 上传 dist/ 的 wheel 到公开 PyPI（需 UV_PUBLISH_TOKEN）
make catalog-baseline
make clean-tests
```

重要约束：

- 禁止裸跑 `uv sync`。它会触发 editable Rust 扩展构建并与 `make dev` 重复。`uv run` 一律带 `--no-sync`，例如 `uv run --no-sync python -m pytest ...`。
- 定向验证示例：`uv run --no-sync python -m pytest tests/api/test_cli.py::TestWorker::test_cancel`、`uv run --no-sync python -m pytest tests/algorithm -m "not spice"`、`cargo test -p e2m2e-forces srp_jacobian -- --test-threads=1`。
- 基线生成和回填脚本的 docstring 要求直接使用 `.venv/bin/python`，不要用会触发项目重建的 `uv run`：`.venv/bin/python scripts/generate_catalog_baseline.py`。
- 文档站用 VuePress 2 与 vuepress-theme-hope，Node 依赖由 `docs/package-lock.json` 固定，`make docs` 先运行 `scripts/gen_docs.py` 生成参考层，再执行 `npm install` 与 `npm run build`，生成的站点文件在 `public/`。CI 的 `docs-check` 用 Node 22，`npm ci` 拒绝锁文件漂移，并用系统 Python 运行生成脚本。文档构建不需要安装项目本体、Rust 或 SPICE。
- `make check` 是本地静态总门禁。GitHub Actions 按职责切分作业：`fmt`、`clippy`、`ruff`、`gates`、`tests-meta`、`typecheck` 在 `ubuntu-24.04` 上各自独立运行（`gates` 是结构门禁脚本，`tests-meta` 是 `tests/_meta` 架构门禁，都不构建 Rust 扩展也不读内核），`rust-test-windows` 只在标签上运行，在 `windows-latest` 上装 CSPICE、内核与 Python 后执行与 `make test-rust` 的 Windows 分支相同的命令并串行跑 `cargo test --workspace --locked -- --test-threads=1`，`docs-check` 在派发运行上做文档构建（`python3 scripts/gen_docs.py` 加 `npm ci` 与 `npm run build`），站点暂不对外发布，构建只为守住页面破损。合并请求侧都不跑 Python 全量测试。作业面与规则见 `ci/README.md`，修改 Makefile 或 CI 命令时同步检查两边。
- PR 的 CI 不随 push 启动。评审 bot `cislunarspace-bot` 对当前 head 批准后，`.github/workflows/review-gate.yml` 在 PR 分支上用 `workflow_dispatch` 派发 `ci.yml`；每个必需作业在 checkout 之后调用 `.github/actions/require-bot-approval`，核对派发 head 与当前 head 一致、bot 对 `head_sha` 的最后一条算数评审为 `APPROVED`，判定在 `ci/bot-review.sh`。派发运行的作业检查不进入 PR 的检查列表，由 `report-checks` 为七个必需作业写同名提交状态，`.github/rulesets/main.json` 按这些上下文要求合并。
- Rust 依赖由入库的 `Cargo.lock` 固定。会解析依赖的 cargo 与 maturin 命令一律带 `--locked`，锁文件与清单不一致时直接失败。改 workspace 版本后用 `cargo update --workspace` 同步锁文件。`scripts/check_release_version.py` 在 `make check` 与 CI 的 `gates` 作业核对 `pyproject.toml`、`Cargo.toml` 与 `Cargo.lock` 三处版本，tag 管道再由 `release-validate` 带上 tag 与发版说明一起复核。
- 发版走 `tag vX.Y.Z` 工作流：`validate-release` 调用 `ci/release/validate.py` 核对 tag、`pyproject.toml`、`Cargo.toml`、`Cargo.lock` 与 `uv.lock` 五处版本一致，另查 CHANGELOG 对应小节与 `docs/releases/<tag>.md`。`rust-test-linux` 在 `ubuntu-24.04` 上跑 `cargo test --workspace --locked`（与 Windows 侧同一串行做法），两个构建作业出 linux x86_64 与 windows x86_64 wheel（Linux 在 Debian 12 容器内构建以保持 glibc 2.35 下限），`verify-wheel-linux` 在干净虚拟环境里安装 Linux wheel 并校验版本、ABI、工具面与一次不依赖内核的调用，`smoke-release` 装 wheel 调 `design_orbit` 并产出带校验和的证据目录，`publish` 在 `release` 环境人工批准后执行，用 `ci/release/publish.py --plan` 判定上传、经 PyPI Trusted Publishing 上传 wheel，再创建或更新 GitHub Release，正文取 `docs/releases/<tag>.md` 且读回核验逐字相同。linux aarch64 于 2026-12-09 恢复进平台矩阵、2026-12-12 再次停发，需要时在 arm64 机器上本地构建补发。只发 wheel，不发 sdist，流程见 `docs/release.rst`。

## Code Conventions & Common Patterns

- Python 用 ruff：100 列、`target-version = "py310"`，规则集为 `E F W I UP B SIM`。Rust 用 `cargo fmt` 和 `cargo clippy --workspace --locked -- -D warnings`。类型检查为 `mypy e2m2e/ --ignore-missing-imports`。
- Python 模块、函数和变量用 `snake_case`，类用 PascalCase。公共模块维护显式 `__all__`。请求/响应成对命名为 `*Request`/`*Response`。错误码用大写下划线。Rust FFI 函数通常以 `*_py` 命名，SPICE 包装以 `spice_*` 命名，但以实际导出表为准，不要强行重命名所有非 `*_py` 符号。
- 新的公开输入输出模型放 `e2m2e/api/models/` 对应主题子模块，并在 `models/__init__.py` re-export（公开导入路径 `e2m2e.api.models` 不变），继承公共 API 模型并保持 `extra="forbid"`。算法层使用 numpy、dataclass 和领域类型，不把 Pydantic 边界放进算法层与数据层。字段描述是 CLI `--help` 和 MCP schema 的权威来源。
- 确定性错误使用 `E2M2EError` 层次。不可行搜索或部分成功使用 `(ConvergenceState, FailureCause, message)` 状态三元组，不用异常伪装软失败。API 信封把请求校验失败（Pydantic `ValidationError`）映射为 `INVALID_PARAMS`，保留领域 `OrbitError` 的 code、message 与 details。暴露类工具方法的统一改写保留工具级错误码与状态三元组，details 必带异常类型名，异常自带的 details 原样保留（`orbit_propagation` 的传播诊断字段共存）。未经改写到达信封的 `E2M2EError` 映射为 `E2M2E_ERROR`，保留 message 并在 details 给出异常类型名。算法调用阶段抛出的裸 `ValueError` 与 `TypeError` 不映射为 `INVALID_PARAMS`，按工具级失败码报出（#892）。其余异常映射为 `INTERNAL_ERROR` 且不泄露 traceback。
- 核心同步。异步只放传输层。MCP 短任务用 `anyio.to_thread`，长任务用 worker 进程。进度回调形状为 `cb(fraction, message=None)`，进度回调失败不得中断计算。Rust 长计算用 `py.allow_threads`，可用 Rayon 并行。
- 通过 `Config` 注入运行环境，不新增全局单例。`Config.to_payload/from_payload` 是 worker 跨进程的约定，未知字段必须拒绝。catalog 的 `records/*.json + *.npz` 是事实来源，`catalog.db` 是可重建索引。目录配置和自动入库都必须由调用方显式开启。
- 物理常量只改 `e2m2e/data/constants/constants.toml`，让 Python loader 和 Rust build script 同步生成。动力学基准使用研究级容差，筛选和测试使用筛选级容差，不把长弧/密网格塞入默认 pytest。
- 新增工具分四步。第一步做算法实现。第二步给顶层工具函数或独立接口类的方法加 `@mcp_exposed(request_model=...)`。第三步检查 `tool_inventory()` 派生面。第四步补接口行为测试。不要在 MCP、CLI、sidecar 中复制业务逻辑。
- Issue、PR 标题与描述、评审评论、Agent brief、发布说明和 commit message 默认用英文。注释与 docstring 的语言由作者按篇自选，同一篇内一致。新写入 `CHANGELOG.md` 的条目用中文。存量 Issue、PR、提交与已发布记录不回改。面向调用方的行为变化更新 `CHANGELOG.md`。影响边界的架构约定写入 `docs/conventions.md`。
- Issue/PR 正文、AI 生成的评论、commit body 与 CHANGELOG 条目按 `CONTRIBUTING.md` 的“Body writing conventions”写：完整叙述回答固定问题集、平实句子、少特殊符号、细节不进折叠区。开单与 PR 模板已内联固定小标题，Issue 模板的 `labels` 字段在创建时自动打 `type/*` 标签。
- AI 标记只加在 issue 与 PR 的标题上，形式为 `[AI Generated][<类型>]` 前缀，见 `docs/agents/issue-tracker.md`。提交标题不加标记，评论不写署名。
- 仓库有评审 bot `cislunarspace-bot`。PR 提交后它会评审，按条目给出阻塞项、应改项与建议，提交一条 review 与一条结论评论。CI 通过、结论为可以合并且所有讨论已解决后，由维护者复核 diff 与评论并合并，合并方式按 `docs/agents/issue-tracker.md` 的 Merge convention 取 squash。
- 文档（README、NOTICE、CHANGELOG、GLOSSARY、`docs/` 与 `.out-of-scope/` 下所有页面，以及代码内注释与 docstring）不得使用直角引号「」『』（U+300C/U+300D/U+300E/U+300F），引用词语统一用弯引号“”（U+201C/U+201D），嵌套用弯单引号‘’（U+2018/U+2019），同一文件内保持一致。引号只在确为引用时使用，能直接叙述的就不要加引号。代码示例、行内代码与英文原文引述里的 ASCII 引号属代码语法或原样引述，保持不动。机器门禁为 `scripts/check_doc_quotes.py`，随 `make check` 运行。

## Important Files

- 入口与组合：`e2m2e/__init__.py`、`e2m2e/api/design_orbit.py`、`e2m2e/api/time_frame_system.py`、`e2m2e/api/toolset.py`、`e2m2e/api/cli/main.py`、`e2m2e/api/mcp/server.py`、`e2m2e/api/sidecar/__init__.py`。
- API 约定：`e2m2e/api/models/`、`e2m2e/api/tooling.py`、`e2m2e/api/toolset.py`、`e2m2e/api/config.py`、`e2m2e/api/execution.py`、`e2m2e/api/mcp/envelope.py`、`e2m2e/api/frames.py`、`e2m2e/api/mcp/worker.py`。
- 共享内核：`e2m2e/exceptions.py`、`e2m2e/status.py`、`e2m2e/integrators.py`、`e2m2e/spice_ext.py`。
- 领域实现：`e2m2e/algorithm/design/design_orbit.py`、`algorithm/family/__init__.py`、`algorithm/dynamics/`、`algorithm/forces/`、`algorithm/transfer/`。数据和 catalog 在 `e2m2e/data/`。
- Python 与 Rust 之间的边界：`crates/e2m2e-integrators/src/lib.rs`、`crates/e2m2e-integrators/build.rs`、`crates/e2m2e-integrators/abi-version.txt`、各 crate 的 `Cargo.toml`。
- 构建与版本：`pyproject.toml`、`Cargo.toml`、`Cargo.lock`、`Makefile`、`rust-toolchain.toml`、`.python-version`、`uv.lock`。
- 发行与许可：`.github/workflows/ci.yml`（检查、构建与发版）、`.github/rulesets/main.json`（默认分支保护）、`docs/release.rst`（发版流程与平台矩阵）、`LICENSE`（Apache-2.0）、`NOTICE`（第三方组件声明）。
- 门禁与测试基础设施：`scripts/check_layer_imports.py`、`scripts/check_deleted_dir_refs.py`、`scripts/check_doc_quotes.py`、`scripts/check_doc_style.py`、`scripts/check_math_symbols.py`、`scripts/check_licenses.py`、`scripts/check_rust_abi_sync.py`、`scripts/check_release_version.py`、`ci/bot-review.sh`、`docs/agents/pr-status.sh`、`ci/clean_workspace_target.sh`、`ci/release/validate.py`、`ci/release/publish.py`、`ci/release/smoke.py`、`ci/release/check_smoke_evidence.py`、`tests/conftest.py`、`tests/marker_audit.py`、`tests/kernel_helpers.py`、`tests/_meta/`。
- 维护规则：`README.md`、`CONTRIBUTING.md`、`GLOSSARY.md`、`CHANGELOG.md`、`docs/conventions.md`。`README.md` 是简体中文正文，`README_en.md`、`README_zh-TW.md`、`README_ja.md`、`README_ko.md`、`README_ru.md`、`README_fr.md`、`README_de.md`、`README_es.md`、`README_pt.md`、`README_ar.md` 是同一正文的各语言译文，顶部语言行与徽标行保持一致，徽标文案按语言本地化，链接、顺序与行数一致，改正文或链接时同步全部版本。`docs/agents/` 下的配置见上文“Agent 协议”节。

## Runtime/Tooling Preferences

- 运行时最低 Python `>=3.10`，开发环境由 `.python-version` 固定为 3.13。Rust 由 `rust-toolchain.toml` 固定为 1.98.0，并要求 rustfmt/clippy。包管理使用 uv，锁文件为 `uv.lock`。Python 与 Rust 的联合构建使用 maturin。
- 普通开发不需要 Node、Bun 或 Docker。文档站构建与 README 品牌位图生成两处例外，分别用 `docs/` 下的 VuePress 工具链与 `tools/assets/` 下的 Node 与 npm 工具链。容器化构建 wheel 属发布实现细节，不改变本地 `make dev` 流程。
- 发行是公开行为：仓库按 Apache License 2.0 开源，wheel 发布到公开 PyPI 并附在 GitHub Release 上，不对外提供 sdist。依赖从公开 PyPI 获取，资产项目继续公开。
- 普通构建的 CSPICE 与 SPICE 内核来自公开资产项目 `cislunarspace/e2m2e-assets` 的 Jihulab 包仓库（`cspice/v1` 与 `kernels/v2`，匿名可下载），不要启用 `cspice-rs-sys` 的官网下载路径。`make` 自动准备 `CSPICE_DIR`，bindgen 需要 `LIBCLANG_PATH`。支持的平台和资产规则以 `scripts/download_cspice.py` 为准。
- Rust 扩展缺失、ABI 版本不一致或符号缺失时应明确报错并提示 `make dev`，不得静默降级。`crates/e2m2e-integrators/abi-version.txt`、入库的 `e2m2e/_rust_abi.py`（由 `build.rs` 按该文件生成并提交，随 wheel 分发）与 Rust `_py_abi_version()` 必须相等，不是大于等于。
- 运行时常用配置为 `SPICE_KERNEL_DIR`、`E2M2E_CATALOG_DIR`、`E2M2E_CATALOG_ENABLED`。并行度和测试线程环境变量应遵循 Makefile、Rust 入口及 `tests/conftest.py` 的现有命名，不自行引入同义开关。
- 可选依赖按功能安装：`[mcp]` 提供 MCP/anyio，`[orbit-characterization]` 提供 SymPy。文档站的 Node 依赖不进 wheel，也不进 `pyproject.toml`。新增直接依赖前先复用标准库或现有依赖，并同步 `pyproject.toml`、`uv.lock` 与 `NOTICE`，`scripts/check_licenses.py` 核对登记与许可证声明。Rust 依赖统一放 workspace。

## Testing & QA

- Python 使用 pytest、pytest-xdist、pytest-cov。Rust 使用 `cargo test`，测试既有 crate 内 `#[cfg(test)]` 也有 `crates/*/tests/` 集成测试。Rust 全量测试必须 `--test-threads=1`，因为 CSPICE 有进程级全局状态。
- 每个 pytest 用例恰好一个主功能标记：`theory`、`integrator`、`force`、`data`、`orchestration`、`interface`、`aux`。`spice`、`low_thrust` 是正交标记。不要新增 `slow`、`e2e` 等速度层标记，也不要让一个用例承担多个主类。守恒由 `tests/marker_audit.py` 在每次运行的收集阶段校验，判定基于过滤前的完整收集面，违例即中止运行。`pyproject.toml` 的 `strict_markers` 打开后，未声明的标记名直接报错。
- 缺少外部能力才 skip：使用 `requires_spice`、`requires_native_symbols`、`pytest.importorskip` 或现有 fixture。代码错误必须 fail。SPICE fixture 用完卸载内核，catalog 测试用 `tmp_path` 隔离目录，昂贵轨道用 session/module 缓存并在函数级返回副本。
- 默认 pytest 集不放长弧、密网格与发行用的图，这类重负载验证归 `scripts/` 的手工诊断与 benchmark。套件不设机器强制的单用例时长上限。
- 按物理定义、解析解、守恒量、对称性和文献公式验收。不把外部软件运行时输出当 oracle。文献数值区分定义性（论文采用的常数、系数、可复算表值，可断言并记录复现陷阱）与结果性（他人仿真输出，仅 docstring 人工对照，禁入断言）。协议字节、闭式公式等固定值可以验证，但不要用脆弱的实现细节或复制同一实现的断言替代行为测试。
- Python 覆盖率配置为 branch coverage、`fail_under = 55`，需显式运行 `uv run --no-sync python -m pytest --cov` 才启用。`make test` 本身不带 `--cov`。修改行为时先补最小真实调用或回归测试，并运行受影响测试、`make check`。跨层约定变化再扩大到 `make test`。
- `_meta` 测试守护层级与导出约定、常量来源、Rust ABI、共享叶、请求字段描述、工具子集清单、文档生成、发版与许可证门禁、测试标记与残留。它们不依赖已构建的 Rust 扩展与内核，`make check` 与 CI 的 `tests-meta` 作业会运行 `tests/_meta`。主标记守恒不在其中，它由收集钩子承担，任何一次运行都生效。

## 写作要求

所有供人阅读的文本（注释、GLOSSARY.md、issue 评论、PR 描述、agent brief、分诊记录、文档、Agent 回复）应当：

- 准确、清楚、简洁。先理解材料，再提炼结论。
- 按逻辑组织，区分相近概念。不用空泛、夸大的修饰语。
- 面向实际读者，从已知事实推到陌生结论。用分析说服，不装腔作势，不堆砌辞藻。
- 语言统一中文，不中英混用。命令、代码、路径、专有名词保留原文。
- 概念不直译。没有通行译名的概念用功能描述，不生造译名。同一概念全文只用一个词：用“标准”不用“规范”，用“任务要求”不用“规格”，测试结果用“通过、失败”不用“红、绿”。
- 标点符号：中文语境用全角中文标点（句号“。”、逗号“，”、顿号“、”）。纯英文句子用英文标点。行内代码、文件名、命令后的标点根据所在句子语境选择。引号：中文用弯引号“”，英文用直引号""。列举用顿号（“、”）分隔，最后一项前不加“和”或“与”。
- 不用破折号（“——”、“—”）、分号、箭头（“→”）、markdown 加粗和表情符号。补充说明用括号，并列与分支写成独立句子，顺序与对应关系用文字表达。
- 单位用国标：带单位的数值用 GB 3100～3102 的法定计量单位。写单位符号时，数值与符号之间留一个空格（`200 ms`、`5 min`、`64 MB`），不写 `200MS`、`64MB` 这类变体。中文行文里用汉字单位名称（30 秒、5 分钟）同样合规。

## 编码准则

- 先理解再改动：完整阅读目标文件、相似实现和相关测试。不确定 API 或惯例时查源码或文档，不猜。
- 明确目标与决策：需求或验收条件不明确时先澄清。架构选择、假设和关键取舍要说明。
- 保持简单：只实现当前需求。复用已有模式。不为单一用例过早抽象、配置化或引入依赖。
- 精准修改：只改与任务直接相关的代码，贴合既有风格。删掉本次修改产生的废弃代码，不重新格式化无关内容。
- 注释不留历史：删掉只对读过旧版本的人有意义的注释（“原来是 X”“改成 Y 是为了修 Z”）。注释解释当前代码为什么这样写，变更过程由 git 记录。
- 完整迁移：变更接口或行为时更新所有调用方、测试和文档。不保留无需求的兼容层。
- 按根因修复：先复现并读完整错误信息。一次处理一个原因，不靠吞异常或特判掩盖问题。
- 验证行为：按影响范围运行相关检查。测试可观察行为、边界和错误路径，不测试实现细节。无法测试时说明原因并做可行的烟雾验证。
- 审慎依赖：优先现有依赖和标准库。新增依赖前确认必要性、维护状态和成本，并说明理由。
- 清楚沟通：说明做了什么、为什么、验证结果和已知风险。对不确定性给出具体事实，提交信息描述实际改动。

## 仓库写作约定

以下约定在标准节之外保留，标准节每次同步整节替换时不动这些内容。

- 写作要求中的“语言统一中文，不中英混用”在本仓库不适用。Issue、PR、评审评论、Agent brief、发布说明和 commit message 默认用英文，注释与 docstring 由作者按篇选择，新 CHANGELOG 条目用中文，README 与文档站保持现有语言集合。同一篇文档内语言一致，固定小标题名与发布说明的中英双语块同样按此处理，发布说明英文块在前、中文块在后。
- 本仓库的 PR 指 GitHub Pull Request。标准节里的“MR 描述”按“PR 描述”理解，本仓库正文一律写 PR。
- 不用生活化比喻。技术关系直接写出来，概念按术语表用词，不用日常动作或物品作比喻。也不用来历不清的工程行话：说量怎么定义、文件、实现与计算步骤时用本文件和术语表的既定名称，不用另造的词。机器门禁为 `scripts/check_doc_style.py`，只匹配词表里的词，词表收生活化比喻、管理与流程语汇和术语表“避免”行里明确弃用的写法，词表与准入规则在 `scripts/doc_style_terms.json`，随 `make check` 运行。
