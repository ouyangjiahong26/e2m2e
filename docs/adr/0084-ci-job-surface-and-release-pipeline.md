# ADR 0084: CI 作业面与门禁模型，发版校验与发布收尾

状态：已采纳（已实施）
日期：2026-12-12
相关 issue：#1009
相关：ADR 0021（CI 与测试分层）、ADR 0065（内部发行）、ADR 0072（Cargo.lock 固定依赖）

## 背景

5.12.1 的发版在既有流水线上暴露了几处结构性成本。tag 流水线 3442 与 3446 都卡在 rust-test 阶段超过十分钟，publish-internal 要等七个作业，任一作业失败整条流水线从头再来。lint 一个作业串了 cargo fmt、clippy、ruff、六个门禁脚本与 tests/_meta，任一检查失败都只给出一条总失败。verify-approval 是 .pre 的单点核对，head 移动后未重新评审时，耗时的构建与测试会先跑完才在门禁处暴露。每个 Linux 作业各自下载 rustup 与 CSPICE，同一 tag 上重复付出装配成本。发版版本校验散在 `scripts/check_release_version.py` 与 release-version 作业两处。发版说明由维护者手工写成正文再用 API PUT 到 Release，仓库里没有源文件，CI 不检查它是否存在。发布前的干净环境冒烟只写在文档里，没有脚本也没有证据。

## 决策

1. 门禁模型保留 `BOT_GATED_CI` 的 api 派发，取消 .pre 的单点核对。每个必需作业在检出后的第一步调用 `scripts/check_bot_approval.py`，核对流水线 SHA、MR head、源分支、审批人名单与 bot 结论时间。head 移动后未重新评审时各作业立即失败，并打印评审状态与 head 的差异。判定集中在一个脚本里，不散进 YAML。

2. 派发流水线的结果写成当前提交的 commit status。`report-checks` 在 `.post` 阶段读取流水线作业状态，按脚本里的必需作业清单逐个写状态，MR 页面的检查区据此显示结论。写状态需要 api 范围的项目访问令牌 `CI_STATUS_TOKEN`，`BOT_GATE_TOKEN` 是 read_api，`CI_JOB_TOKEN` 没有这个权限且只认 `JOB-TOKEN` 头。未配置该变量时作业按规则跳过，不伪造结论。GitLab 的 external status checks 强制合并属 Premium 功能，本实例为 Free，合并判据仍由维护者按 CI 结论、bot 结论与讨论状态确认，本 ADR 不假装有强制门禁。

3. 并发与取消的边界写进配置注释。interruptible 默认 true，同一 MR 的新派发取消旧的进行中运行，同一分支的新提交取消仍可中断的旧运行。tag 上的发版作业与 master 的部署作业置 false，已开始的发布与部署不因新提交被打断。

4. 作业按职责切开：fmt、clippy、ruff、gates、tests-meta、typecheck、docs-check、rust-test-* 各自独立。静态检查与 Linux 测试以 prepare-rust 为 needs，Windows 测试、docs-check 与 build-docs 自备环境，用 needs: [] 立即启动，它们都成为流水线的独立节点，不按阶段等前一阶段全部结束。任一失败不影响其余作业的结论，失败原因直接落在对应作业的日志里。

5. Rust 工具链、CSPICE 与开发虚拟环境由 prepare-rust 装配一次，写共享缓存 `.cargo-home/`、`.rustup/`、`.cspice/` 与 `.venv/`。键为 `rust-shared-<工具链版本>-<runner 标签>`，带两级前缀回退。工具链版本写在 `RUST_VERSION` 变量里，与 `rust-toolchain.toml` 的一致由 tests/_meta 核对。其余作业只读缓存，命中时不再下载 rustup 与 CSPICE。组内 local 标签对应多台 docker runner，本地缓存不跨实例共享，命中只发生在同一台 runner 上，因此公共片段都自愈：找不到 rustc 时自行安装，CSPICE 与虚拟环境按需补齐，未命中不导致失败。target 按作业类型各存一份键，恢复后编译前运行 `ci/clean_workspace_target.sh` 清掉工作区包的编译输出，避免链接缓存里的旧 rlib。

6. 发版校验收进 `ci/release/validate.py`，核对 tag、pyproject.toml、Cargo.toml、Cargo.lock 与 uv.lock 五处版本，CHANGELOG 对应小节非空，`docs/releases/<tag>.md` 存在且非空。脚本只读文本，不导入 e2m2e，反例由 pytest 构造。

7. 发版说明的源文件入库到 `docs/releases/<tag>.md`，写法见 `docs/releases/README.md`。CI 原样上传为 Release 正文，读回核验与源文件逐字相同。代价是每次发版多一个提交，换来的是发版说明可评审、可校验、可回溯。

8. 发布收尾可重入，脚本为 `ci/release/publish.py`。先查包仓库已有的文件，已存在的 wheel 跳过，未存在的再上传。Release 已存在时更新，不存在时创建。上传先于 Release 创建，中途失败时 Release 尚未创建，重跑同一 tag 的流水线即可补齐。`--dry-run` 不访问网络，`--rollback` 撤回 Release 并保留 Git tag 与已上传的 wheel。

9. 发布前冒烟写成脚本，生成物是带校验和的证据目录。`ci/release/smoke.py` 在项目目录之外建干净虚拟环境，安装依赖与 Linux wheel，调用一次 `Facade().design_orbit`，写 manifest.json、各阶段日志、被安装的 wheel 与 SHA256SUMS。`ci/release/check_smoke_evidence.py` 复核字段、阶段结论与校验和，`--self-test` 覆盖一个正样例与九个反例。人工确认的对象是这份证据，不是流水线的绿色。

10. 上传前的人工确认用 `environment: release` 加 `when: manual` 的作业。部署审批在本实例所属的 Free 版不可用，手动作业承担同一作用：维护者核对 smoke-release 的证据后手动执行 publish-internal。项目侧把 release 环境登记为受保护环境即可，不依赖付费功能。

11. 规则写在 `ci/README.md`、`docs/release.rst` 与 `docs/releases/README.md`，与 .gitlab-ci.yml 逐条对应。改动任一处时同步其余。

## 备选

- 保留 .pre 的单点核对。省一次重复判定，代价是 head 移动后整条流水线的耗时工作先跑完才失败，且失败原因只有一个总入口。
- 回到 push 触发加作业内核对。少一次派发等待，但评审结论与 CI 结论会脱节，push 之后的改动在评审前就开始跑。
- 用独立的下游流水线或在 robomp 侧编排作业。需要改仓库外的服务，且 GitLab 的父子流水线对 artifact 与 needs 的表达更绕。
- 每次发版继续手工拼 Release 正文。省一个提交，代价是发版说明不可评审、不可校验，正文与 CHANGELOG 容易脱节。
- 用 external status checks 强制合并。需要 Premium，本实例不可用，不写进方案。
- 引入 cargo-semver-checks 一类 API 兼容检查。本仓不对外发布 crate，公开 API 的冻结约定不在本次范围。

## 后果

- 每次发版多一个 `docs/releases/<tag>.md` 提交。发版说明可评审、可校验，正文与源文件逐字相同。
- tag 流水线多一个 smoke-release 作业，关键路径增加一次 design_orbit 与一次干净环境安装。换来的是发布前有可核对的证据，而不是文档里的一句描述。
- prepare-rust 在每类流水线上都运行一次。缓存命中时它只做 apt 安装与版本核对，缓存未命中时付出一次 rustup 与 CSPICE 下载。
- 共享缓存键依赖 `RUST_VERSION` 与 `rust-toolchain.toml` 一致，漂移会让缓存键与实际工具链脱节。tests/_meta 的 CI 配置检查兜住这一条。
- MR 的合并按钮不由提交状态强制，Free 版没有 external status checks。派发运行的结论在 MR 页面可见，最终判断仍在维护者。
- 作业数增加到十九个，配置变长。规则按作业写在 ci/README.md 的表格里，读配置与读文档可以互相印证。
