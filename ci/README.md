# CI 与发布

`.github/workflows/` 是作业面的唯一来源，本文件说明每条规则为什么这样定，
以及改动时要同步哪里。发版流程面向维护者的部分在 `docs/release.rst`，发版
说明的写法在 `docs/releases/README.md`。

## 工作流

| 工作流 | 触发 | 内容 |
| --- | --- | --- |
| `ci.yml` | 推送 `master`、推送 `v*` 标签、`workflow_dispatch` | 检查、测试、构建与发布 |
| `review-gate.yml` | `pull_request_review` | bot 批准当前 head 后在 PR 分支上派发 `ci.yml` |
| `pages.yml` | 推送 `master`、`workflow_dispatch` | 构建文档站并部署到 GitHub Pages |

PR 的 CI 不随 push 启动。bot 对当前 head 给出 `APPROVED` 后，`review-gate.yml`
检出被批准的提交，用 `ci/bot-review.sh` 确认最后一条算数的评审仍是批准且 head
未移动，再用 `gh workflow run` 派发 `ci.yml`，传 `pr_number` 与 `head_sha`。
`ci.yml` 的每个必需作业在 checkout 之后调用
`.github/actions/require-bot-approval`，核对派发 head 与当前 head 一致。head
移动后没有重新评审时，作业在第一步失败，耗时的构建与测试不会白跑。

## 作业面

| 作业 | 运行环境 | 运行时机 | 内容 |
| --- | --- | --- | --- |
| `fmt` | ubuntu-24.04 | 全部 | `cargo fmt --check` 与 `ruff format --check` |
| `clippy` | ubuntu-24.04 | 全部 | `cargo clippy --workspace --locked -- -D warnings` |
| `ruff` | ubuntu-24.04 | 全部 | `ruff check` |
| `gates` | ubuntu-24.04 | 全部 | 八个结构门禁脚本 |
| `tests-meta` | ubuntu-24.04 | 全部 | `pytest tests/_meta`，另跑 `ci/bot-review.sh --self-test` 与冒烟证据检查器自测 |
| `typecheck` | ubuntu-24.04 | 全部 | `mypy e2m2e/` |
| `docs-check` | ubuntu-24.04 | 派发 | 文档站构建 |
| `rust-test-windows` | windows-latest | 标签 | Windows 上的工作区测试，串行 |
| `rust-test-linux` | ubuntu-24.04 | 标签 | Linux 上的工作区测试，串行 |
| `validate-release` | ubuntu-24.04 | 标签 | 发版校验 |
| `build-wheel-linux` | ubuntu-24.04 加 Debian 12 容器 | 标签 | 构建 linux x86_64 wheel |
| `build-wheel-windows` | windows-latest | 标签 | 构建 windows x86_64 wheel |
| `verify-wheel-linux` | ubuntu-24.04 | 标签 | 干净环境安装 Linux wheel 并校验 |
| `smoke-release` | ubuntu-24.04 | 标签 | 干净环境装 wheel 调 `Facade().design_orbit`，产出证据目录 |
| `publish` | ubuntu-24.04，`release` 环境 | 标签，人工批准后 | 上传公开 PyPI 并创建或更新 GitHub Release |
| `report-checks` | ubuntu-24.04 | 派发 | 把七个必需作业的结果写成提交状态 |

作业各自是独立节点，一个失败不影响其余作业的结论。新增作业时按职责命名，
一条命令一个作业，不要把所有静态检查串进一个作业。

`rust-test-windows` 只在标签上运行。PR 阶段的 Rust 代码由 `rust-test-linux` 与
各 crate 的单测覆盖，Windows 专有的编译与链接路径（MSVC、bindgen、python 运行库）
由标签构建与发布前的人工核对承担。Windows 作业没有 `target` 缓存，每次都是冷启动
的全量编译，放在 PR 上会拖慢每一轮反馈，因此只在发版关键路径上付一次。

## 门禁

- bot 门禁：每个必需作业在 checkout 之后调用 `.github/actions/require-bot-approval`，
  核对派发 head 与当前 head 一致，且 bot 对 `head_sha` 的最后一条算数评审为
  `APPROVED`。判定在 `ci/bot-review.sh`，评审线程里的空正文回复略去，其余评审
  取最后一条。标签运行没有 PR，动作不参与。
- 提交状态：`workflow_dispatch` 的作业检查不进入 PR 的检查列表，也不满足规则集
  的必需检查。`report-checks` 在运行结束后为 `fmt`、`clippy`、`ruff`、`gates`、
  `tests-meta`、`typecheck`、`docs-check` 写同名提交状态，通过写 `success`，
  否则写 `failure`。规则集按这七个上下文判定合并。清单在
  `.github/rulesets/main.json` 与 `ci.yml` 的 `report-checks` 两处，由
  `tests/_meta` 核对一致。
- 发版校验：`validate-release` 调用 `ci/release/validate.py`，核对五处版本、
  CHANGELOG 小节与 `docs/releases/<tag>.md`。
- 结构门禁：`gates` 的命令集与 Makefile 的 `check` 目标一致，改动任一边时同步
  另一边。

## 缓存

`.github/actions/cargo-cache` 统一管理 Cargo 注册表缓存与第三方依赖编译缓存：

- 注册表缓存按操作系统与 `Cargo.lock` 哈希缓存 `~/.cargo/registry` 与
  `~/.cargo/git/db`，同平台的作业共享。
- 编译输出缓存按运行环境、工具链版本与构建配置隔离 `target`，键为
  `cargo-target-<标识>-<Cargo.lock 哈希>`。Linux 的 `clippy` 与 `rust-test-linux`
  互设回退前缀，复用过程宏与构建脚本的编译输出。
- 每次恢复后运行 `ci/clean_workspace_target.sh`，清掉工作区各包的编译输出。
  缓存里的 rlib 修改时间来自上次构建，检出源文件的修改时间来自当前写入时刻，
  两者先后不确定，不清掉会让 cargo 误判旧 rlib 仍有效。

Windows 作业只缓存 Cargo 注册表与 `kernels/`，不缓存 `target`，因此不需要清理
步骤。`build-wheel-linux` 在容器内构建，不复用宿主缓存。

## 并发与取消

`ci.yml` 的并发组按事件与 PR 编号或引用名区分，派发运行与标签运行互不取消，
派发运行之间后一次取消前一次。标签上的发版作业不因新推送被打断。`pages.yml`
的并发组固定为 `pages`，且不取消进行中的部署。

## 发版脚本

- `ci/release/validate.py`：五处版本、CHANGELOG 小节与发版说明源文件。
- `ci/release/publish.py`：`--plan` 按 PyPI 上的文件集合判定是否需要上传，
  `--release` 创建或更新 Release 并读回核验正文，`--rollback` 撤回 Release，
  `--dry-run` 不访问网络。
- `ci/release/smoke.py`：干净环境安装 wheel、调用 `Facade`，写证据目录。
- `ci/release/check_smoke_evidence.py`：复核证据的字段与校验和，`--self-test`
  跑正反样例。
- `ci/clean_workspace_target.sh`：清理工作区包的编译输出。
- `ci/bot-review.sh`：判读 bot 对某个 head 的最后一条算数评审。
- `docs/agents/pr-status.sh`：等评审与派发运行的提交状态。

## 仓库设置

`master` 由规则集保护，定义在 `.github/rulesets/main.json`：禁止删除、禁止强推、
要求线性历史、要求 PR 与一个批准、要求代码所有者批准、要求会话全部解决、只
允许 squash 合并，并要求上面七个必需检查通过。规则文件改过之后在 Settings 的
Rules 页面同步，线上规则集与文件不一致时以文件为准改正线上。

`release` 环境配置仓库所有者作为必需审批人。标签 CI 的 `publish` 作业在批准前
不会上传 wheel，也不会创建 Release。人工批准前先用 `qa` 的眼光读一遍
`smoke-evidence` 构件里的 `manifest.json` 与各阶段日志。

公开 PyPI 的 Trusted Publishing 在本项目设置里登记：仓库 `ouyangjiahong26/e2m2e`，
工作流 `ci.yml`，环境 `release`。登记之后上传不需要令牌密钥。项目当前为归档
状态（ADR 0065），首次公开前须先解归档（ADR 0085）。
