内部发行
========

发行渠道
--------

e2m2e 不向 PyPI 公开发布（ADR 0065）。wheel 托管在私有项目
cislunarspace/e2m2e 自带的 Python 包仓库，装包需要自建 GitLab 实例
（gitlab.cislunarspace.cn）的访问令牌，匿名不可读。仓库只发 wheel，不发
sdist，源码留在仓库内。

包仓库地址按用途分两个：

- 上传：https://gitlab.cislunarspace.cn/api/v4/projects/cislunarspace%2Fe2m2e/packages/pypi
- 安装：https://gitlab.cislunarspace.cn/api/v4/projects/cislunarspace%2Fe2m2e/packages/pypi/simple

仓库里没有的依赖由实例转发到公开 PyPI，安装方不需要另配索引。

平台矩阵
--------

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - 平台
     - 说明
   * - linux x86_64
     - 在 Debian 12 容器内构建。maturin 按构建输出实际需要的 glibc 符号版本打标签，
       5.9.13 的构建输出为 manylinux_2_35_x86_64，要求 glibc 2.35 及以上（Ubuntu
       22.04、Debian 12 起）。标签随依赖与构建机变化，以实际 wheel 文件名为准
   * - windows x86_64
     - 组内 Windows runner 原生构建

linux aarch64 于 2026-12-09 恢复进平台矩阵，2026-12-12 再次停发（ADR 0065
修订）。arm64-ci 是 QEMU TCG 全模拟的虚拟机，比原生慢约 10 到 20 倍，发版
关键路径由它决定。需要 aarch64 wheel 时在 arm64 机器上本地构建补发。

二进制使用 abi3 py310，一个 wheel 覆盖 Python 3.10 到 3.13。

CI 作业面
---------

.gitlab-ci.yml 按职责切分作业，一条命令一个作业。作业用 needs 各自成为流水线的
独立节点，不按阶段等前一阶段全部结束，任一作业失败不影响其余作业的结论。静态
检查与 Linux 测试以 prepare-rust 为 needs，Windows 测试、docs-check 与 build-docs
自备环境，用 needs: [] 立即启动。作业清单与 ci/README.md 的表格一一对应。

.. list-table::
   :header-rows: 1
   :widths: 24 12 64

   * - 作业
     - 阶段
     - 内容
   * - prepare-rust
     - prepare
     - 装配 Rust 工具链、CSPICE 与开发虚拟环境，写共享缓存
   * - fmt
     - lint
     - cargo fmt --check 与 ruff format --check
   * - clippy
     - lint
     - cargo clippy --workspace --locked -- -D warnings
   * - ruff
     - lint
     - ruff check
   * - gates
     - lint
     - 结构门禁脚本，见下文门禁一节
   * - tests-meta
     - lint
     - pytest tests/_meta
   * - typecheck
     - typecheck
     - mypy e2m2e/
   * - rust-test-windows
     - test
     - Windows 上的 cargo test --workspace --locked，串行
   * - rust-test-linux
     - test
     - Linux 上的同一组测试，只在 tag 上运行
   * - docs-check
     - lint
     - 合并请求上的文档站构建
   * - build-docs、deploy-docs
     - deploy
     - master 上的文档站构建与部署
   * - release-validate
     - lint
     - 发版校验，只在 tag 上运行
   * - build-wheel-linux、build-wheel-windows
     - build
     - 构建两种平台的 wheel，只在 tag 上运行
   * - verify-wheel-linux
     - verify
     - 干净环境安装 Linux wheel，核对版本、ABI、工具面
   * - smoke-release
     - smoke
     - 干净环境装 wheel 调 Facade().design_orbit，产出证据目录
   * - publish-internal
     - deploy
     - 上传 wheel 并创建或更新 Release，人工确认后执行
   * - report-checks
     - .post
     - 把 api 流水线的各必需作业结果写成提交状态

门禁
----

bot 门禁：bot 批准 MR 后，robomp 以 api 流水线在源分支上派发检查。每个必需
作业在检出后的第一步调用 scripts/check_bot_approval.py，核对流水线 SHA 与 MR
head 一致、MR 打开且非草稿、bot 在审批人名单、bot 的最新结论评论为可合并且晚于
head 提交时间。head 移动后没有重新评审时，作业在第一步失败并打印评审状态与
head 的差异，耗时的构建与测试不会白跑。tag 流水线没有 MR，门禁自动跳过。

提交状态：api 流水线属于源分支的 ref，不进入 MR 的流水线列表。report-checks
读取流水线的各必需作业，把结果写成当前提交的 commit status，MR 页面的检查区
据此显示派发运行的结论。写提交状态需要 api 范围的项目访问令牌 CI_STATUS_TOKEN，
BOT_GATE_TOKEN 是 read_api，CI_JOB_TOKEN 没有这个权限，未配置时该作业按规则
跳过并在文档里说明。本实例为 GitLab Free，external status checks 强制合并属
Premium 功能，合并仍由维护者按 CI 结论、bot 结论与讨论状态确认。

发版校验：release-validate 调用 ci/release/validate.py，核对五处版本一致
（tag、pyproject.toml、Cargo.toml、Cargo.lock、uv.lock），CHANGELOG.md 有对应
版本的非空小节，docs/releases/<tag>.md 存在且非空。任何一项不满足即停在 lint
阶段，不进入构建。

结构门禁：gates 作业依次运行 check_rust_abi_sync.py、check_release_version.py、
check_layer_imports.py、check_deleted_dir_refs.py、check_doc_quotes.py、
check_math_symbols.py、check_doc_style.py 与 check_mbse_drift.py。本地等价命令是
make check，改动任一边时同步另一边。

缓存
----

Rust 工具链、CSPICE 与开发虚拟环境由 prepare-rust 写一份共享缓存，键为
rust-shared-<工具链版本>-<runner 标签>，带两级前缀回退。其余 Linux 作业只读
这份缓存，命中时不再下载 rustup 与 CSPICE。组内 local 标签对应多台 docker
runner，本地缓存不跨实例共享，命中只发生在同一台 runner 上。公共片段因此都
自愈：找不到 rustc 时自行安装，CSPICE 与虚拟环境按需补齐，未命中不导致失败，
只在日志里打印原因。target 按作业类型各存一份，恢复后先运行
ci/clean_workspace_target.sh 清掉工作区自身的编译输出，避免 cargo 依据修改时间
误判旧 rlib 仍有效。

同一 MR 的新派发会取消仍可中断的旧运行。tag 上的发版作业与 master 的部署作业
把 interruptible 置 false，已开始的发布与部署不因新提交被打断。

发版步骤
--------

1. 改版本号：pyproject.toml 的 [project] version、Cargo.toml 的
   [workspace.package] version 与 README.md 引用条目里的 version 同时改。随后
   运行 cargo update --workspace 更新 Cargo.lock 里各 workspace 成员的版本，
   锁文件与清单必须在同一次提交里。uv.lock 里 editable 项目 e2m2e 的版本号同样
   要随 pyproject.toml 改，用 uv lock 更新并运行 uv lock --check 校验。文档站
   页脚显示的版本号由 docs/.vuepress/version.ts 在构建时读取 pyproject.toml，
   不另改。
2. 更新 CHANGELOG.md：把 Unreleased 下的条目整理成新版本节。
3. 写发版说明：按 docs/releases/README.md 把新版本节整理成
   docs/releases/v<版本>.md，与版本号、CHANGELOG 放进同一次提交。
4. 提交并合入 master。
5. 在本地运行 make test 并通过：Rust 工作区测试加 Python 全量测试。Python
   全量测试只有这一步，tag 流水线不运行 Python 测试（ADR 0021 修订）。
6. 打 tag 并推送：git tag vX.Y.Z && git push origin vX.Y.Z。
7. rust-test-linux 在 prepare-rust 之后立即开始，release-validate 通过后
   build-wheel-linux 与 build-wheel-windows 并行构建，verify-wheel-linux 安装并
   校验 Linux wheel，smoke-release 在项目目录之外建干净虚拟环境装 wheel、调用
   一次 Facade().design_orbit，产出带校验和的证据目录 smoke-evidence。
8. 维护者核对 smoke-release 的证据（manifest.json 的 verdict 为 pass、各阶段
   exit_code 为 0、wheel 校验和与上传文件一致），然后在流水线里手动执行
   publish-internal。该作业挂在 environment release 上，本实例为 GitLab Free，
   部署审批属 Premium 功能，手动作业承担上传前的第二次人工确认。
9. publish-internal 依次上传 wheel、创建或更新 Release，读回核验 Release 正文
   与 docs/releases/<tag>.md 逐字相同。

失败重入与回滚
--------------

包仓库同一版本号不能重复上传，重入靠预检与幂等判断。publish-internal 先查包
仓库已有的文件，已存在的 wheel 跳过，未存在的再上传。Release 已存在时更新标题
与正文，不存在时创建。上传先于 Release 创建，中途失败时 Release 尚未创建，
重跑同一 tag 的流水线即可补齐，最终状态与一次跑通相同。

撤回 Release 用一条命令，保留 Git tag 与已上传的 wheel：

.. code-block:: bash

   python3 ci/release/publish.py --tag vX.Y.Z --rollback

看发布收尾会做什么而不访问网络：

.. code-block:: bash

   python3 ci/release/publish.py --tag vX.Y.Z --dry-run

发版后发现 wheel 本身有问题时改版本号重发，不覆盖旧文件。撤回 Release 只影响
GitLab Release 页面，不影响包仓库里的 wheel。

手工补发
--------

CI 不可用或需要补发其他平台时在本机构建并上传。令牌用个人访问令牌或部署令牌
均可，用户名任意：

.. code-block:: bash

   make dist
   GITLAB_TOKEN=<令牌> make publish

make dist 用 maturin 以 --release --locked 构建当前平台 wheel 到 dist/，依赖
版本取自入库的 Cargo.lock。make publish 用 twine 上传同一目录下的 wheel。构建
需要 CSPICE_DIR，make 已自动导出。

安装
----

.. code-block:: bash

   export GITLAB_TOKEN=<令牌>
   export UV_INDEX_URL="https://token:${GITLAB_TOKEN}@gitlab.cislunarspace.cn/api/v4/projects/cislunarspace%2Fe2m2e/packages/pypi/simple"
   uv pip install e2m2e
