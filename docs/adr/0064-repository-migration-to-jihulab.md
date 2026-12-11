# ADR 0064: 仓库迁移 Jihulab，资产与 CI 脱离 GitHub

**状态**：已采纳（已实施）
**日期**：2026-11-03
**相关 issue**：#853
**相关**：ADR 0046（贡献流程，状态流水线经本篇修订）、ADR 0047（分发包，决策 4 的资产分发位置经本篇修订）、ADR 0057（cspice-rs 依赖）

## 背景

仓库自 GitHub `cislunarspace/CODE-core` 迁移到 Jihulab `cislunarspace/e2m2e`（私有），issue 与 MR 随迁移保留原编号。迁移暴露三处硬依赖：GitHub Release 托管的二进制资产（CSPICE 编译包、SPICE 内核、calcephpy 预编译 wheel、CR3BP 基线 zip）、GitHub Actions 五个工作流、GitHub Project 的七态工作状态面板。GitHub 仓库转私有后，Release 直链匿名 404，`pyproject.toml` 里 calcephpy wheel 的 URL 对全新检出已经不可解析。LFS 对象迁移初期在 Jihulab 侧缺失也证明双托管状态不可长期维持。决定完全脱离 GitHub：功能性引用归零，旧仓库不再作为任何构建、下载或跟踪的输入。

Jihulab 平台的两个事实约束方案：generic 包仓库的文件列表 API 与 basic auth 在本实例不可用（PAT 与部署令牌的 basic auth 均返回 404，只有 `PRIVATE-TOKEN`、`Job-Token`、`Deploy-Token` 请求头可用）。Web 端 `/-/packages` 路径要求登录，API 路径 `api/v4/projects/<ref>/packages/generic/...` 对公开项目匿名可用。

## 决策

1. 二进制资产全部放入公开资产项目 `cislunarspace/e2m2e-assets` 的 generic 包仓库：`cspice/v1`、`kernels/v1`、`calcephpy/v1`、`data-baseline/5.9.0`。资产项目公开的原因：calcephpy wheel 是 `pyproject.toml` 的直链依赖，uv 与 pip 的直链下载只支持匿名或 basic auth，而本实例的包仓库只认 token 头。基线 zip 与内核的调用方（PyPI 用户）没有仓库凭据。资产本身均可公开再分发（NAIF 公共数据、自构建 wheel、自有数据集）。ADR 0047 决策 4 的 Release 分发位置按本条修订。
2. `scripts/download_cspice.py` 与 `scripts/download_kernels.py` 改指向资产项目，鉴权可选：`JIHULAB_TOKEN` 或 `CI_JOB_TOKEN` 存在时带对应请求头，匿名是主路径。kernels 脚本因包文件列表 API 不可用改为内置冻结清单（文件名加大小，下载后按清单校验）。
3. calcephpy 5.0.1 的 cp313 win_amd64 wheel 在迁移窗口已从 GitHub Release 删除，从 uv 缓存的解包目录按 RECORD 逐文件校验后重打包为同内容 wheel 上传，`uv.lock` 按包仓库新 URL 重锁。该 wheel 的 zip 字节与原始构建输出不同，内容逐文件一致。
4. `cspice-rs` 与 `cspice-rs-sys` 的 git 依赖切到 Jihulab 镜像 `https://jihulab.com/cislunarspace/cspice-rs`，tag v0.1.1 的 peeled commit 与 GitHub 原地址逐位一致（cb743de9）。
5. CI 用 `.gitlab-ci.yml` 重建四个作业：`lint` 与 `typecheck`（Linux 容器）、`rust-test-windows`（组内 Windows runner）、`pages`（Sphinx 零告警，部署 Jihulab Pages `https://e2m2e-629edf.pages.jihulab.net`）。`.github/` 整体删除，issue 与 MR 模板迁至 `.gitlab/issue_templates/` 与 `.gitlab/merge_request_templates/`。tag 触发的 wheel 构建与发布流水线（原 release.yml、calcephpy-wheel.yml、cspice-aarch64-build.yml）本轮不迁移，发版前以本地构建补位，后续单独另开工作项。
6. GitHub Project 的七态工作状态由 `status::*` scoped labels 承载（GitLab 同前缀互斥、打新顶旧、看板自动分列），优先级用 `priority::P0` 到 `priority::P3`，原 Start Date 字段取消，需要时间锚点用 issue 的 due date。ADR 0046 的 Project 流水线决策按本篇修订，分诊标签与 type、kind、area 体系不变。
7. issue 操作约定收敛到 `glab` CLI，`docs/agents/issue-tracker.md` 按此重写。GitLab 的 issue 与 MR 各有独立 iid 序列。迁移保留了 GitHub 编号，历史 CHANGELOG 与 `.out-of-scope/` 的纯编号引用不需换算。已发布 CHANGELOG 条目与历史 ADR 中的 github.com 链接属于历史事实，不改写。

## 后果

- 调用方从 GitHub Release 下载基线 zip 或内核的旧链接不再受支持，README 安装节与 `docs/install.rst` 指向包仓库。
- 在线文档站 URL 变更为 `https://e2m2e-629edf.pages.jihulab.net`，旧 GitHub Pages 地址失效。
- 全新检出在无任何 Jihulab 凭据的环境即可 `uv sync --group dev --no-install-project`（wheel 匿名）与 `make setup`（资产匿名），可用性优于迁移前的私有 GitHub Release 状态。
- 发版流程在 wheel 构建流水线补齐前是手工流程，接受这一临时成本换取平台切换一步到位。

## 修订（2026-11-04，ADR 0065）：发版流水线与发布渠道

决策 5 留待的 tag 触发的发版流水线已由 ADR 0065 补齐，同时不再向 PyPI 公开发布：wheel 经 GitLab CI 构建后上传到项目级 PyPI 包仓库，只发 linux x86_64 与 windows x86_64，不发 sdist，仓库许可证同期改为内部专有。后果节末条描述的临时手工流程随之结束。

## 修订（2026-11-23，ADR 0078）：平台迁移

本 ADR 的平台选择由 ADR 0078 取代，决策 1 的资产项目留在极狐只读且地址不变，ADR 0065 决策 2 的 wheel 包仓库地址随之换主机。本 ADR 决策 2 的 `CI_JOB_TOKEN` 鉴权通道随之删除，只保留 `JIHULAB_TOKEN`，因为本仓 CI 的 job token 属于自建实例，对极狐无效。

## 修订（2026-11-26，#943）：内核包升到 v2

内核包由 `kernels/v1` 升到 `kernels/v2`。v2 是 v1 的文件集加上 INPOP21a 的 spice 格式历表对（主文件与时间星历），供 `GCRSEBCRSSystem` 使用，`scripts/download_kernels.py` 的内置清单按 v2 登记。v1 冻结保留，既有调用方与既有内核目录不受影响。`cspice/v1`、`calcephpy/v1` 与 `data-baseline/<版本>` 不变，资产项目仍在极狐。
