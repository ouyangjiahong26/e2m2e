# ADR 0065: 撤回 PyPI 公开发布，改为 Jihulab 内部发行与专有许可

**状态**：已采纳（已实施：流水线、文档与 PyPI 侧撤回均已完成）
**日期**：2026-11-04
**相关 ADR**：ADR 0047（分发包，决策 4 的发行位置经本篇补充）、ADR 0064（仓库迁移，决策 5 留待的发版流水线由本篇补齐）

## 背景

仓库已于 ADR 0064 迁到 Jihulab 并转为私有，但公开面还剩两处：PyPI 上的 46 个版本（3.1.11 至 5.9.11，全部 Apache-2.0），以及 README 与 `docs/install.rst` 的 PyPI 安装说明。PyPI 各版本的元数据仍指向 `github.com/cislunarspace/CODE-core`，与仓库现状已经不符。

项目所有者决定不再开源，今后只做内部发行。两件事要分开：PyPI 撤回达不到预期，它只影响今后的分发，已经下载的 wheel 与 sdist 仍按发布时的 Apache-2.0 授权合法存在，源码副本也留在镜像站与本地缓存里。这一点决定了撤回只能停止新的公开发布，不能收回已经公开的副本。

平台侧的事实：Jihulab 项目自带 Python 包仓库（`/api/v4/projects/<id>/packages/pypi`），实测 basic auth 可用（`simple/` 根返回 200），包里不存在的名字由实例转发到 pypi.org，因此装本项目不必再配第二个索引。ADR 0064 记录的 basic auth 失效只发生在 generic 仓库，不影响这一条。组内 runner 只有 `local`（docker，amd64）与 `windows`，没有 arm64。PyPI 只有网页端可删，没有删除 API。

## 决策

1. 撤回并归档 PyPI 项目：删除全部 release 文件，随后归档项目。归档保留 `e2m2e` 名称并禁止任何新上传，比整项目删除安全，后者会释放名称供他人注册。操作由项目所有者在 PyPI 网页端完成，同时撤销该项目的 API token。
2. 内部发行目标为项目级 PyPI 包仓库 `https://jihulab.com/api/v4/projects/383769/packages/pypi`，安装方经 `/packages/pypi/simple` 加令牌 basic auth 拉取，匿名不可读。
3. 只发 wheel，不发 sdist。源码留在私有仓库，内部使用者没有 sdist 需求，少一条源码外流通道。
4. 平台矩阵收敛为 linux x86_64 与 windows x86_64。aarch64 停发，组内没有 arm64 runner，需要时在 arm64 机器上本地构建补发。
5. 许可证改为内部专有：`LICENSE` 换成内部使用条款，`pyproject.toml` 与 `Cargo.toml` 的 `license` 改为 `LicenseRef-Proprietary`，workspace 加 `publish = false` 防止 crate 误发 crates.io。2026-11-04 之前发布的版本仍按其发布时的 Apache-2.0 授权，`LICENSE` 与文档显式写明这一点。
6. 补上 ADR 0064 决策 5 留待的发版流水线：CI 放行 `vX.Y.Z` tag，`release-version` 校验 tag、`pyproject.toml` 与 `Cargo.toml` 三处版本一致，两个构建作业分别产出 linux 与 windows wheel，`publish-internal` 汇总后用 `CI_JOB_TOKEN` 上传。本地补发用 `make dist` 与 `make publish`，令牌走 `JIHULAB_TOKEN`。
7. 依赖与资产不动：Python 依赖继续来自公开 PyPI，`cislunarspace/e2m2e-assets` 继续公开。后者是 `pyproject.toml` 里 calcephpy 直链依赖的解析来源，uv 与 pip 的直链下载不支持自定义请求头，私有化会让全新检出不可用。资产内容是公共星历数据与第三方预编译 wheel，不含本仓源码。
8. 文档同步：README 与 `docs/install.rst` 的安装节改为内部仓库加令牌，许可证节改写，新增 `docs/release.rst` 承载发版流程、平台矩阵与手工补发。ADR 0064 决策 5 的临时手工流程据此结束。

## 备选

- 用 generic 包仓库分发 wheel，附下载脚本：调用方拿不到可解析的索引，依赖要自己拼，每次升级手拉文件。本实例 generic 仓库的 basic auth 也不可用，twine 上传走不通，只能逐文件 curl，维护成本高于收益。
- 删除整个 PyPI 项目：释放 `e2m2e` 名称，其他人可以注册同名包，出现混淆或供应链风险。
- 只 yank 不删：解析器默认跳过，但文件仍可直链下载，达不到撤回目的。
- 保留 sdist 到内部仓库：没有调用方需要，且把源码打进一个可被下载的包，与不发 sdist 的判断相反。
- 把资产项目一并转私有：calcephpy 直链依赖会失效，全新检出与 `make dev` 都要人工配凭据，收益只是形式上的完全私有。

## 后果

- PyPI 上的 `e2m2e` 断链：新环境 `pip install e2m2e` 找不到候选版本。已安装环境不受影响。
- 5.9.11 及更早版本的 Apache-2.0 副本不可收回，镜像站、wheel 缓存与既有安装继续存在。撤回只保证今后不再有新的公开发布。
- Linux wheel 的 glibc 下限从 2.28 升到 2.35。构建机是 Debian 12 容器（glibc 2.36），maturin 按生成的 wheel 实际引用的最高 glibc 符号版本打标，首个内部版本 v5.9.12 因此得到 `manylinux_2_35_x86_64`。下限由依赖集里最高的符号需求决定，换基础镜像或增加依赖都会改变标签。glibc 2.35 的 Ubuntu 22.04 可装，glibc 2.28 到 2.34 的系统（Debian 11、RHEL 8、Ubuntu 20.04）装不上，需要改用 manylinux_2_28 镜像源重建。
- aarch64 没有 wheel，该架构的调用方只能源码构建。
- PyPI 项目归档后不可再上传。若将来恢复公开分发，需要新开 ADR 并先解除归档。
- 内部仓库的可用性依赖 Jihulab 账号：令牌轮换、部署令牌权限变更都会影响安装方，README 与 `docs/release.rst` 的安装命令因此以令牌环境变量为前提。

## 执行清单（项目所有者，PyPI 网页端）

1. 登录 PyPI，进入项目 Settings 的 Releases 与各版本管理页，删除全部 46 个版本的文件。
2. 在项目 Settings 底部的 Project archival 一节归档项目。
3. 撤销该项目的 API token，并确认没有残留的 GitHub trusted publisher 配置。

PyPI 没有删除 API，以上三步无法脚本化。删除不可恢复，同一个版本号的文件删除后不能重新上传。

## 执行结果（2026-11-04）

项目所有者已在 PyPI 网页端完成撤回：46 个版本（3.1.11 至 5.9.11）的 release 全部删除，项目归档，相关 API token 撤销。

回查方式与结果：

- `https://pypi.org/pypi/e2m2e/json` 返回 404，JSON 索引已无任何版本。
- `https://pypi.org/simple/e2m2e/` 返回 200，`pypi:project-status` 为 `archived`，文件列表为空，说明归档生效且没有残留文件。
- 项目名仍归本账号所有，归档状态禁止新上传。

至此公开面清零。内部发行从下一个 tag 起生效，`5.9.11` 在内部仓库也没有 wheel，首个内部版本从 `v5.9.12` 或其后续版本开始。

## 修订记录

- 2026-11-14：决策 6 的发版版本校验由 tag、`pyproject.toml`、`Cargo.toml` 三处扩展到含 `Cargo.lock` 的四处，构建命令带 `--locked`，见 ADR 0072。
- 2026-11-14：决策 6 的作业集增加 `rust-test-linux`（Linux 上的 `cargo test --workspace --locked`）与 `verify-wheel-linux`（在干净虚拟环境安装 Linux wheel，依赖按 `uv.lock` 导出的清单安装，校验版本、ABI、工具面并调用一次不依赖内核的工具），新增 `verify` stage，`publish-internal` 依赖该校验作业。Python 全量测试仍由本地 `make test` 承担，见 ADR 0021 修订与 #899。
- 2026-11-23：项目级 PyPI 包仓库随仓库迁到自建 GitLab（gitlab.cislunarspace.cn），索引地址与令牌变量变更见 ADR 0078。
- 2026-12-09：决策 4 恢复 aarch64。组内登记 arm64 runner（arm64-ci，libvirt/QEMU TCG 模拟的 aarch64 虚拟机，Ubuntu 26.04，docker 执行器，标签 arm64，jihulab 侧同名注册随源项目归档不再领取作业），tag 流水线新增 rust-test-linux-arm64、build-wheel-linux-arm64 与 verify-wheel-linux-arm64，publish-internal 汇总 linux x86_64、linux aarch64 与 windows x86_64 三种 wheel 后统一上传。依赖与资产侧在恢复前已就位：calcephpy 的 aarch64 wheel 与平台 marker 在 pyproject.toml，CSPICE 的 aarch64 编译包在资产项目 cspice/v1。后果节“aarch64 没有 wheel，该架构的调用方只能源码构建”自此不再成立。arm64-ci 用 TCG 软件模拟，比原生慢约 10 到 20 倍，相关作业的 timeout 因此放宽。
- 2026-12-12：决策 6 的作业面按 ADR 0084 重构：`release-version` 改为 `release-validate` 并扩到含 `uv.lock` 的五处版本与 `docs/releases/<tag>.md`，新增 `smoke-release` 与证据目录，`publish-internal` 改为人工确认后由 `ci/release/publish.py` 上传并创建或更新 Release，门禁由 `.pre` 单点核对改为每个必需作业自行核对。发行渠道、平台矩阵与包仓库地址不变。
- 2026-12-12：决策 4 再次停发 aarch64，撤回 2026-12-09 的修订。arm64-ci 是 libvirt/QEMU TCG 全模拟的虚拟机，比原生慢约 10 到 20 倍，发版关键路径由它的测试、构建与校验三段决定。平台矩阵回到 linux x86_64 与 windows x86_64，tag 流水线撤掉 rust-test-linux-arm64、build-wheel-linux-arm64 与 verify-wheel-linux-arm64，publish-internal 只汇总两种 wheel。需要 aarch64 wheel 时在 arm64 机器上本地构建补发，与决策 4 的原始做法一致。依赖与资产侧的 aarch64 支持不变：calcephpy 的 aarch64 wheel 与平台 marker 留在 pyproject.toml，CSPICE 的 aarch64 编译包留在 cspice/v1。
