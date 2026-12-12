# CI 规则

.gitlab-ci.yml 是作业面的唯一来源，本文件说明每条规则为什么这样定，以及改动
时要同步哪里。发版流程面向维护者的部分在 docs/release.rst，发版说明的写法在
docs/releases/README.md。

## 作业面

| 作业 | 阶段 | 运行时机 | 内容 |
| --- | --- | --- | --- |
| prepare-rust | prepare | 全部流水线 | 装配 Rust 工具链、CSPICE 与开发虚拟环境，写共享缓存 |
| fmt | lint | 全部流水线 | cargo fmt --check 与 ruff format --check |
| clippy | lint | 全部流水线 | cargo clippy --workspace --locked -- -D warnings |
| ruff | lint | 全部流水线 | ruff check |
| gates | lint | 全部流水线 | 八个结构门禁脚本 |
| tests-meta | lint | 全部流水线 | pytest tests/_meta |
| typecheck | typecheck | 全部流水线 | mypy e2m2e/ |
| docs-check | lint | api 与合并请求 | 文档站构建 |
| rust-test-windows | test | tag、api、master 与合并请求（按 Rust 输入变化） | Windows 上的工作区测试，串行 |
| rust-test-linux | test | tag | Linux 上的工作区测试，串行 |
| build-docs、deploy-docs | deploy | master | 文档站构建与部署 |
| release-validate | lint | tag | 发版校验 |
| build-wheel-linux、build-wheel-windows | build | tag | 构建两种平台的 wheel |
| verify-wheel-linux | verify | tag | 干净环境安装 Linux wheel 并校验 |
| smoke-release | smoke | tag | 干净环境装 wheel 调 Facade，产出证据 |
| publish-internal | deploy | tag，人工确认 | 上传 wheel 并创建或更新 Release |
| report-checks | .post | api | 把各必需作业结果写成提交状态 |

作业用 needs 各自成为流水线的独立节点，不按阶段等前一阶段全部结束，一个作业失败不影响其余作业的结论。静态检查与 Linux 测试以 prepare-rust 为 needs，Windows 测试、docs-check 与 build-docs 自备环境，用 needs: [] 立即启动。
新增作业时按职责命名，一条命令一个作业，不要回到把所有静态检查串进一个作业的
写法。

## 门禁

- bot 门禁：每个必需作业在检出后第一步调用 scripts/check_bot_approval.py。
  api 流水线核对流水线 SHA、MR head、源分支、审批人名单与 bot 结论时间，任一
  不符立即失败。tag 与 master 流水线没有 MR 变量，脚本不参与。
- 提交状态：report-checks 读流水线的作业状态，按 scripts/report_ci_checks.py
  的必需作业清单写成当前提交的 commit status。清单与 .gitlab-ci.yml 的作业名
  一一对应，由 tests/_meta 核对。写提交状态需要 api 范围的项目访问令牌
  CI_STATUS_TOKEN，BOT_GATE_TOKEN 是 read_api，CI_JOB_TOKEN 没有这个权限，
  两者都不能用。未配置该变量时本作业按规则跳过，不伪造检查结论。
- 发版校验：release-validate 调用 ci/release/validate.py，核对五处版本、
  CHANGELOG 小节与 docs/releases/<tag>.md。
- 结构门禁：gates 作业的命令集与 Makefile 的 check 目标一致，改动任一边时同步
  另一边。

## 缓存

共享缓存由 prepare-rust 写，键为 rust-shared-<工具链版本>-<runner 标签>，回退
键 rust-shared-<工具链版本>- 与 rust-shared-。工具链版本写在 .gitlab-ci.yml 的
RUST_VERSION 变量里，必须与 rust-toolchain.toml 的 channel 一致，由 tests/_meta
核对。其余 Linux 作业以 policy: pull 读同一份缓存。

组内 local 标签对应多台 docker runner，本地缓存目录不跨实例共享，缓存命中只
发生在同一台 runner 上。因此公共片段都自愈：.rust-toolchain 找不到 rustc 时自行
安装，.cspice-env 由下载脚本按需补齐，.python-env 在 .venv 缺失时重新同步。缓存
命中时省掉下载，未命中时作业仍能完成，并在日志里打印未命中的原因。

target 目录按作业类型各存一份键。恢复后编译前运行
ci/clean_workspace_target.sh，清掉工作区各包的编译输出，只留第三方依赖。缓存
恢复后的编译输出修改时间来自上次构建，检出源文件的修改时间来自当前写入时刻，两者
先后不确定，不清掉会让 cargo 误判旧 rlib 仍有效。

apt 包不进缓存，clang、libclang 与 build-essential 由每个作业现装，这是 bindgen
的运行期依赖。

## 并发与取消

interruptible 默认 true，同一 MR 的新派发与同一分支的新提交会取消仍可中断的
旧运行。tag 上的发版作业与 master 的部署作业置 false，已开始的发布与部署不因
新提交被打断。deploy-docs 另用 resource_group 保证同一时间只有一个部署。

## 发版脚本

- ci/release/validate.py：五处版本、CHANGELOG 小节与发版说明源文件。
- ci/release/publish.py：上传 wheel、创建或更新 Release，--dry-run 与
  --rollback。
- ci/release/smoke.py：干净环境安装 wheel、调用 Facade，写证据目录。
- ci/release/check_smoke_evidence.py：复核证据的字段与校验和，--self-test 跑
  正反样例。
- ci/clean_workspace_target.sh：清理工作区包的编译输出。

上传前的人工确认用 environment release 加 when: manual 的作业。本实例为
GitLab Free，部署审批属 Premium 功能，手动作业是上传前的第二次确认，维护者
先核对 smoke-release 的证据再执行。
