内部发行
========

发行渠道
--------

e2m2e 不向 PyPI 公开发布（ADR 0065）。wheel 托管在私有项目
``cislunarspace/e2m2e`` 自带的 Python 包仓库，装包需要自建 GitLab 实例
（gitlab.cislunarspace.cn）的访问令牌，匿名不可读。仓库只发 wheel，不发
sdist，源码留在仓库内。

包仓库地址按用途分两个：

- 上传：``https://gitlab.cislunarspace.cn/api/v4/projects/cislunarspace%2Fe2m2e/packages/pypi``
- 安装：``https://gitlab.cislunarspace.cn/api/v4/projects/cislunarspace%2Fe2m2e/packages/pypi/simple``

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
       5.9.13 的构建输出为 ``manylinux_2_35_x86_64``，要求 glibc 2.35 及以上（Ubuntu
       22.04、Debian 12 起）。标签随依赖与构建机变化，以实际 wheel 文件名为准
   * - windows x86_64
     - 组内 Windows runner 原生构建
   * - linux aarch64
     - 组内 arm64-ci runner 原生构建（ADR 0065 2026-12-09 修订恢复）。在
       Debian 12 容器内构建，glibc 下限的确定规则与 linux x86_64 相同，标签以
       实际 wheel 文件名为准。runner 是 QEMU TCG 模拟的虚拟机，慢于原生

二进制使用 abi3 py310，一个 wheel 覆盖 Python 3.10 到 3.13。

发版流程
--------

1. 改版本号：``pyproject.toml`` 的 ``[project] version``、``Cargo.toml`` 的
   ``[workspace.package] version`` 与 ``README.md`` 引用条目里的 ``version``
   同时改。随后运行 ``cargo update --workspace`` 更新 ``Cargo.lock`` 里各
   workspace 成员的版本，锁文件与清单必须在同一次提交里。``uv.lock`` 里
   editable 项目 ``e2m2e`` 的版本号同样要随 ``pyproject.toml`` 改，可用
   ``uv lock`` 更新并运行 ``uv lock --check`` 校验，否则 ``--locked`` 安装文档
   依赖时直接失败。文档站页脚显示的版本号由
   ``docs/.vuepress/version.ts`` 在构建时读取 ``pyproject.toml`` 的版本，不另改。
2. 更新 ``CHANGELOG.md``：把 ``Unreleased`` 下的条目整理成新版本节。
3. 提交并合入 ``master``。
4. 在本地运行 ``make test`` 并通过：Rust 工作区测试加 Python 全量测试。Python
   全量测试只有这一步，tag 流水线不运行 Python 测试（ADR 0021 修订）。
5. 打 tag 并推送：``git tag vX.Y.Z && git push origin vX.Y.Z``。
6. 流水线自动执行。``release-version`` 校验 tag、``pyproject.toml``、
   ``Cargo.toml`` 与 ``Cargo.lock`` 四处版本一致。``rust-test-linux`` 与
   ``rust-test-linux-arm64`` 分别在 x86_64 与 aarch64 上串行跑
   ``cargo test --workspace``，``rust-test-windows`` 同样无条件运行。
   ``build-wheel-linux``、``build-wheel-linux-arm64`` 与
   ``build-wheel-windows`` 各自构建 wheel。``verify-wheel-linux`` 与
   ``verify-wheel-linux-arm64`` 在项目目录之外的干净虚拟环境里安装两种
   Linux wheel，核对版本号、Rust ABI、工具面，并调用一次不依赖内核的工具。
   ``publish-internal`` 要等三个构建作业、两个 wheel 校验与两个 Linux
   Rust 测试全部通过才用 ``CI_JOB_TOKEN`` 上传到包仓库。wheel 装不上、
   导入失败或任一测试失败时，流水线止于对应作业，不会上传。aarch64 的
   runner 是 QEMU TCG 模拟的虚拟机，慢于原生，发版流水线整体耗时因此变长。
7. 验证：按下面的安装命令在干净环境安装，``import e2m2e`` 后调一次
   ``Facade().design_orbit``。这一步是真实使用面的人工冒烟，流水线里的
   校验只调不依赖内核的工具。

同一版本号不能重复上传，GitLab 会以文件已存在拒绝。发版后发现 wheel 有问题
时改版本号重发，不覆盖旧文件。

手工补发
--------

CI 不可用或需要补发其他平台时在本机构建并上传。令牌用个人访问令牌或部署
令牌均可，用户名任意：

.. code-block:: bash

   make dist
   GITLAB_TOKEN=<令牌> make publish

``make dist`` 用 maturin 以 ``--release --locked`` 构建当前平台 wheel 到
``dist/``，依赖版本取自入库的 ``Cargo.lock``。``make publish`` 用 twine
上传同一目录下的 wheel。构建需要 ``CSPICE_DIR``，``make`` 已自动导出。

安装
----

.. code-block:: bash

   export GITLAB_TOKEN=<令牌>
   export UV_INDEX_URL="https://token:${GITLAB_TOKEN}@gitlab.cislunarspace.cn/api/v4/projects/cislunarspace%2Fe2m2e/packages/pypi/simple"
   uv pip install e2m2e
