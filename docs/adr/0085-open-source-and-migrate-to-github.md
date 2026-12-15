# ADR 0085: 开源并迁回 GitHub，恢复公开 PyPI 发行

**状态**：已采纳（已实施：许可证、元数据、CI、协作配置与文档已改，PyPI 解归档与仓库设置由项目所有者完成）
**日期**：2026-12-14
**相关**：ADR 0064（迁到极狐）、ADR 0065（内部发行与专有许可，本篇取代其决策 2、3、5）、ADR 0078（自建 GitLab，本篇取代其平台选择）、ADR 0084（CI 作业面，作业面随本篇改为 GitHub Actions）、ADR 0046（贡献流程，标签与状态机制随本篇修订）

## 背景

仓库在 2026-11-03 迁到极狐、2026-11-23 迁到自建 GitLab，同期撤回 PyPI 公开发布并把许可证换成内部专有（ADR 0065）。项目所有者现在决定重新开源，并把协作与发行迁回 GitHub。原 GitHub 仓库 `ouyangjiahong26/e2m2e` 仍在，为 2026-11-02 的私有快照。

迁移面有四条硬约束：

- `crates/e2m2e-levelset` 派生自 Ian M. Mitchell 的 ToolboxLS，按 ACM 非商业许可授权。`e2m2e-integrators` 静态链接该 crate，因此每个 wheel 都含非商业代码。以 Apache-2.0 覆盖整个仓库会与该条款冲突。
- PyPI 上的 `e2m2e` 已被项目所有者归档（ADR 0065 执行结果），46 个版本的文件已删除，恢复公开发布须先在网页端解归档。
- 二进制资产留在极狐的公开项目 `cislunarspace/e2m2e-assets`（CSPICE 编译包、SPICE 内核、calcephpy 预编译 wheel、基线数据），`cspice-rs` 的 git 依赖也在极狐的公开项目。两者匿名可读，迁移源码仓库不需要动它们。
- GitHub 没有 GitLab 的 scoped label，也没有审批触发的 api 流水线。现有 `BOT_GATED_CI` 与 `scripts/check_bot_approval.py` 依赖 GitLab 的 MR 语义，不能照搬。

## 决策

1. 许可证改为 Apache License 2.0，范围与例外写在 `LICENSE` 顶部。`crates/e2m2e-levelset` 与含其编译输出的 wheel 单独受 ACM 非商业条款约束，`NOTICE`、`README` 与 crate 的 `Cargo.toml` 注释同步写明。2026-11-04 之前发布的版本不追溯变更。`pyproject.toml` 与 `Cargo.toml` 的 `license` 改为 `Apache-2.0`，保留 `license-files` 里的 `LICENSE-ToolboxLS`。
2. 代码与协作记录迁回 GitHub 仓库 `ouyangjiahong26/e2m2e`，默认分支 `master`，推送完整历史（1475 个提交）。极狐项目与自建 GitLab 项目归档只读，不再推送。
3. 恢复公开发行：PyPI 解归档后，由 tag 工作流经 Trusted Publishing 上传 wheel，同一组文件附在 GitHub Release 上。仍只发 wheel，不发 sdist。平台矩阵保持 linux x86_64 与 windows x86_64。
4. CI 改为 GitHub Actions，作业面照 `ouyangjiahong26/mathtype-rs` 的形状：`review-gate.yml` 在 bot 批准当前 head 后派发 `ci.yml`，`.github/actions/require-bot-approval` 在每个必需作业里核对派发 head，`report-checks` 把八个必需作业的结果写成提交状态，`.github/rulesets/main.json` 按这些状态要求合并。评审的判定逻辑移到 `ci/bot-review.sh`，读 GitHub 的 reviews 接口，不再读 GitLab 的 notes 与 approvals。
5. Linux wheel 仍在 Debian 12 容器内构建，保持 glibc 2.35 下限。Windows 与 Linux 测试改用 GitHub 托管运行器，不再依赖组内机器。`rust-test-windows` 不再按改动面裁剪。
6. 文档站暂不对外发布。构建保留：`make docs` 用于本地预览，`docs-check` 作为派发运行上的构建门禁，防止页面破损进主分支。内网站点的 rsync 部署链删除，`scripts/deploy_docs.sh` 不再入库，GitHub Pages 也已撤下，VuePress 的 `base` 保持 `/`。
7. 协作配置迁到 `.github/`：五套 issue 模板改用 front matter 的 `labels` 字段自动打标，PR 模板取原 MR 模板的四节，`CODEOWNERS` 与规则集一并入库。issue 操作收敛到 `gh` CLI。工作状态由 GitHub Project 的 `Status` 字段承载，`status::*` 与 `priority::*` scoped label 废止。
8. 资产与依赖不动：`pyproject.toml` 的 calcephpy 直链、`scripts/download_cspice.py` 与 `scripts/download_kernels.py` 的资产地址、`Cargo.toml` 的 cspice-rs git 依赖与 `uv.lock` 均保持指向极狐的公开项目。

## 备选

- 公开仓剔除 levelset 与 HJB，只开源其余部分。法律边界最干净，代价是公开版失去 HJB 能力，验证与测试也要分叉。项目所有者选择保留能力，用范围声明与例外条款处理。
- 整体改用源码可见的非商业许可。法律面最省事，但那样就不是开源，与本次目标相反。
- 先重写水平集内核再开源。最终能给出真正的 OSI 自由软件，周期最长。
- 只发 GitHub Release 不恢复 PyPI。少一步解归档，代价是安装要写直链，外部用户拿不到依赖解析。
- CI 仍推送到自建 GitLab 运行。改动最小，但外部贡献者在 PR 页面看不到检查结论，规则集也无从强制。
- 新开仓库不带历史。放弃 1475 个提交的追溯与既有 issue 编号。

## 后果

- 许可证面：仓库整体声明 Apache-2.0，但 levelset 例外使 wheel 不属于 OSI 意义上的自由软件。需要商业授权的使用者要替换该 crate 或单独取得 ToolboxLS 授权。这是本决策已知且被接受的限制，写在 `LICENSE`、`NOTICE` 与 `README` 三处。
- 平台面：CI 从自建 runner 改为 GitHub 托管，构建环境不再由自己维护，代价是依赖 GitHub 的可用性与额度。aarch64 仍不发 wheel。
- 协作面：工作状态需要在 GitHub 新建 Project 并把 `Status` 字段调成七态；极狐与自建 GitLab 上的既有讨论只读保留。合并判据从维护者人工确认改为规则集强制八个提交状态。
- 发行面：内部使用者原来的 `UV_INDEX_URL` 与 `GITLAB_TOKEN` 安装方式失效，改用 `uv pip install e2m2e`。自建 GitLab 包仓库既有的三个版本保持可下载，不再新增。
- 安全面：仓库转为公开后历史全部可见。迁移前扫描 1475 个提交未发现 PAT 类密钥，单文件最大 19 MB（SPICE 内核），符合 GitHub 的限制。
- 需要项目所有者完成的网页端操作：PyPI 解归档、PyPI Trusted Publisher 登记（仓库 `ouyangjiahong26/e2m2e`，工作流 `ci.yml`，环境 `release`）、GitHub 仓库转公开、按规则集文件配置 Rules、建 `release` 环境并设必需审批人、建 Project 与 `Status` 字段。

## 修订记录

- 2026-12-14：决策 4 的必需检查从八个减到七个，`rust-test-windows` 改为只在标签上运行。Windows 作业没有 `target` 缓存，每次都是冷启动的全量编译，放在 PR 上会拖慢每一轮反馈；PR 阶段的 Rust 代码由 Linux 上的同一组测试覆盖，Windows 专有路径由标签构建与发布前的人工核对承担。
- 2026-12-14：决策 6 改为不发布文档站。迁移时先误改为 GitHub Pages，随后按维护者意见改回 `e2m2e.cislunarspace.cn` 的 rsync 部署，最终决定撤掉整条发布链：现有样式不满意，暂不维护站点，只保留本地构建与 `docs-check` 门禁。GitHub Pages 与内网部署作业都删除。
- 2026-12-15（ADR 0088）：决策 1 中关于 `crates/e2m2e-levelset` 的 ACM 非商业例外、`LICENSE-ToolboxLS` 随 wheel 分发与“wheel 不属于 OSI 意义上的自由软件”的后果自本次发布起不再适用。HJB 与水平集工具链迁到独立研究仓库 e2m2e-hjb，e2m2e 的 wheel 回到纯 Apache-2.0。含该 crate 的 5.8.2 至 5.13.0 版本按其发布时的声明授权，不追溯变更。背景中“公开仓剔除 levelset 与 HJB”的备选至此成为决策，其余决策不变。
- 2026-12-15（#885）：根 `NOTICE` 补全主仓库仍在使用的第三方组件声明，覆盖 CSPICE Toolkit、Lambert 求解器、`cspice-rs` 与 `cspice-rs-sys`、`dace-rs` 与 DACE 及其附带第三方声明、`r2s2`、`calcephpy`、运行时直接依赖、可选 extra 与 Rust workspace 直接依赖，逐项写明许可证、版权或署名、来源与获取方式。`LICENSE` 与 `pyproject.toml` 的 `license`、`license-files` 保持 Apache-2.0 与 `["LICENSE", "NOTICE"]`。新增只用标准库离线运行的 `scripts/check_licenses.py`，接入 `make check` 与 CI 的 `gates` 作业，正反例测试在 `tests/_meta`。`r2s2` 与 `calcephpy` 保持硬依赖，是否改为可选 extra 留给 #875。
