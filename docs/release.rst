公开开源发行
============

发行渠道
--------

e2m2e 以 Apache License 2.0 开源，wheel 发布在公开 PyPI，同一组文件附在 GitHub
Release 上（ADR 0085）。仓库只发 wheel，不发 sdist，源码在仓库内。

- 上传：`ci.yml` 的 publish 作业，环境 `release`，走 PyPI Trusted Publishing。
- 安装：`uv pip install e2m2e`，不需要令牌。
- Release 正文：`docs/releases/<tag>.md`，CI 原样上传并读回核验逐字相同。

2026-11-04 之前发布的 3.1.11 至 5.9.11 版本仍按其发布时的 Apache License 2.0
授权。PyPI 项目在 ADR 0065 被归档，首次公开前须在网页端解归档。

平台矩阵
--------

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - 平台
     - 说明
   * - linux x86_64
     - 在 Debian 12 容器内构建。maturin 按构建输出实际需要的 glibc 符号版本打
       标签，5.9.13 的构建输出为 manylinux_2_35_x86_64，要求 glibc 2.35 及以上
       （Ubuntu 22.04、Debian 12 起）。标签随依赖与构建机变化，以实际 wheel
       文件名为准
   * - windows x86_64
     - windows-latest 原生构建

linux aarch64 于 2026-12-09 恢复进平台矩阵，2026-12-12 再次停发
（ADR 0065 修订）。迁移到 GitHub 托管的运行器不改变这一判断：需要 aarch64
wheel 时在 arm64 机器上本地构建补发。

二进制使用 abi3 py310，一个 wheel 覆盖 Python 3.10 到 3.13。

CI 作业面
---------

`.github/workflows/ci.yml` 按职责切分作业，一条命令一个作业。作业各自是独立
节点，一个失败不影响其余作业的结论。作业清单与 `ci/README.md` 的表格一一对应。

.. list-table::
   :header-rows: 1
   :widths: 24 12 64

   * - 作业
     - 时机
     - 内容
   * - fmt
     - 全部
     - cargo fmt --check 与 ruff format --check
   * - clippy
     - 全部
     - cargo clippy --workspace --locked -- -D warnings
   * - ruff
     - 全部
     - ruff check
   * - gates
     - 全部
     - 八个结构门禁脚本，见下文门禁一节
   * - tests-meta
     - 全部
     - pytest tests/_meta，另跑评审判定与冒烟证据检查器的自测
   * - typecheck
     - 全部
     - mypy e2m2e/
   * - docs-check
     - 派发
     - 文档站构建
   * - rust-test-windows
     - 标签
     - Windows 上的 cargo test --workspace --locked，串行
   * - rust-test-linux
     - 标签
     - Linux 上的同一组测试，串行
   * - validate-release
     - 标签
     - 发版校验
   * - build-wheel-linux、build-wheel-windows
     - 标签
     - 构建两种平台的 wheel
   * - verify-wheel-linux
     - 标签
     - 干净环境安装 Linux wheel，核对版本、ABI、工具面
   * - smoke-release
     - 标签
     - 干净环境装 wheel 调 Facade().design_orbit，产出证据目录
   * - publish
     - 标签，人工批准后
     - 上传 PyPI 并创建或更新 Release
   * - report-checks
     - 派发
     - 把七个必需作业的结果写成提交状态

文档站暂不对外发布，只有 `docs-check` 在派发运行上做构建门禁，防止页面破损进主分支。

门禁
----

bot 门禁：PR 的 CI 不随 push 启动。bot 对当前 head 给出 `APPROVED` 后，
`review-gate.yml` 在 PR 分支上派发 `ci.yml`。每个必需作业在 checkout 之后
调用 `.github/actions/require-bot-approval`，核对派发 head 与当前 head 一致，
且 bot 对 `head_sha` 的最后一条算数评审为 `APPROVED`。head 移动后没有重新
评审时，作业在第一步失败。判定在 `ci/bot-review.sh`。

提交状态：派发运行的作业检查不进入 PR 的检查列表。`report-checks` 在运行结束
后为 `fmt`、`clippy`、`ruff`、`gates`、`tests-meta`、`typecheck`、
`docs-check` 写同名提交状态，规则集按这七个上下文判定
合并。清单在 `.github/rulesets/main.json` 与 `ci.yml` 两处，由
`tests/_meta` 核对。

发版校验：`validate-release` 调用 `ci/release/validate.py`，核对五处版本一致
（tag、pyproject.toml、Cargo.toml、Cargo.lock、uv.lock），`CHANGELOG.md` 有
对应版本的非空小节，`docs/releases/<tag>.md` 存在且非空。任何一项不满足即停在
validate，不进入构建。

结构门禁：`gates` 作业依次运行 `check_rust_abi_sync.py`、
`check_release_version.py`、`check_layer_imports.py`、
`check_deleted_dir_refs.py`、`check_doc_quotes.py`、`check_math_symbols.py`、
`check_doc_style.py`、`check_licenses.py`。其中 `check_licenses.py` 只用 Python
标准库离线核对 `LICENSE`、`NOTICE`、`pyproject.toml` 与依赖清单的声明覆盖。
本地等价命令是 `make check`，改动任一边时同步另一边。

缓存
----

Cargo 注册表缓存按操作系统与 `Cargo.lock` 哈希共享，编译输出缓存按运行环境、
工具链版本与构建配置隔离。恢复后先运行 `ci/clean_workspace_target.sh`，清掉
工作区各包的编译输出，避免 cargo 依据修改时间误判旧 rlib 仍有效。Windows 作业
只缓存注册表与 `kernels/`，不缓存 `target`。细节见 `ci/README.md`。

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
4. 提交并经 PR 合入 master。
5. 在本地运行 make test 并通过：Rust 工作区测试加 Python 全量测试。Python
   全量测试只有这一步，tag 工作流不运行 Python 测试（ADR 0021 修订）。
6. 打 tag 并推送：git tag vX.Y.Z && git push origin vX.Y.Z。
7. release-validate 先跑，通过后 build-wheel-linux 与 build-wheel-windows 并行
   构建，rust-test-linux 并行运行，verify-wheel-linux 安装并校验 Linux wheel，
   smoke-release 在项目目录之外建干净虚拟环境装 wheel、调用一次
   Facade().design_orbit，产出带校验和的证据目录 smoke-evidence。
8. 维护者核对 smoke-release 的证据（manifest.json 的 verdict 为 pass、各阶段
   exit_code 为 0、wheel 校验和与上传文件一致），在 GitHub 的 release 环境批准
   publish 作业。
9. publish 依次判定 PyPI 上传、上传 wheel、创建或更新 Release、把 wheel 附到
   Release。读回核验 Release 正文与 docs/releases/<tag>.md 逐字相同。

失败重入与回滚
--------------

同一版本号不能重复上传，重入靠预检与幂等判断。publish 先用
`ci/release/publish.py --plan` 读 PyPI 的公开 JSON 索引：版本不存在时上传，
文件集合与本次构建完全相同时跳过上传，集合不同时报错并交给人工判断，因为
PyPI 的版本号不可覆盖，缺平台的版本不能靠重传补齐。Release 已存在时更新标题与
正文，不存在时创建。

撤回 Release 用一条命令，保留 Git tag 与 PyPI 上已发布的文件：

.. code-block:: bash

   python3 ci/release/publish.py --rollback --tag vX.Y.Z

看发布收尾会做什么而不访问网络：

.. code-block:: bash

   python3 ci/release/publish.py --release --tag vX.Y.Z --dry-run

发版后发现 wheel 本身有问题时改版本号重发，不覆盖旧文件。PyPI 上的版本不可
删除后再上传同号，必要时用网页端的 yank 标记该版本。

手工补发
--------

CI 不可用或需要补发其他平台时在本机构建并上传。PyPI 上传用 `uv publish`，
令牌取账号的 API token：

.. code-block:: bash

   make dist
   UV_PUBLISH_TOKEN=<令牌> make publish

make dist 用 maturin 以 --release --locked 构建当前平台 wheel 到 dist/，依赖
版本取自入库的 Cargo.lock。构建需要 CSPICE_DIR，make 已自动导出。

安装
----

.. code-block:: bash

   uv pip install e2m2e

SPICE 内核不随包分发，获取方式见 `docs/guide/install.md`。
