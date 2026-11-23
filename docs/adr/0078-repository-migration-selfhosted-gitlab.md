# ADR 0078: 仓库迁移到自建 GitLab

**状态**：已采纳（已实现）
**日期**：2026-11-23
**相关 issue**：无单独 issue，迁移按维护者计划实施
**相关**：ADR 0064（迁移到 Jihulab，本 ADR 取代其平台选择）、ADR 0065（内部发行，包仓库随迁移换主机）、ADR 0077（文档站，Pages 作业改为 build-docs）

## 背景

e2m2e 自 ADR 0064 起托管在极狐 GitLab（jihulab.com），issue、MR、CI、Release 与项目级 PyPI 包仓库都在该实例。组织已有一个自建 GitLab CE（gitlab.cislunarspace.cn），CODE 与本仓一起迁移，invoice-manager 已先行迁移完毕。

本仓有两个公开依赖项目在极狐：`cislunarspace/e2m2e-assets` 提供 calcephpy 预编译 wheel、SPICE 内核与 CR3BP 基线数据的 generic 包，`cislunarspace/cspice-rs` 提供 Cargo git 依赖。目标组为私有，这两个项目无法保持匿名可下载，因此不迁移。

## 决策

1. **代码与协作记录迁到自建实例**。目标项目 `cislunarspace/e2m2e` 为私有，新建项目 id 7，issue、MR、标签、里程碑、Release、保护分支与合并门槛随项目导出导入，计数与源端一致。源项目在全部验证通过后归档，不再推送。
2. **两个依赖项目不迁移**。`cislunarspace/e2m2e-assets` 与 `cislunarspace/cspice-rs` 继续在极狐公开只读。`pyproject.toml` 的 12 条 calcephpy 直链、`Cargo.toml` 与 `Cargo.lock` 的 cspice-rs git 依赖保持不变，`uv.lock` 不动。
3. **实例不启用 GitLab Pages**。`pages` 作业改名为 `build-docs`，在 master 上产出 `public/` 产物，`deploy-docs` 的 `needs` 从 `pages` 改为 `build-docs`，内部文档站 `e2m2e.cislunarspace.cn` 的 rsync 部署不变。合并请求上的 `docs-check` 门禁不变。
4. **包仓库随项目重建**。3 个 PyPI 版本（5.9.12、5.9.13、5.10.0）从源端下载后上传到新项目的 PyPI 包仓库，安装文档与 `Makefile` 的仓库地址换到新主机，令牌变量改为 `GITLAB_TOKEN`。
5. **凭据与 runner**。部署令牌在新实例重建：`code-ci-e2m2e`（CODE 读取本仓 PyPI）与 `shixiong-install`（安装方使用），均为 `read_package_registry`。组级 runner `local-docker-group`（tag `local`）与 `win-ci-vm`（tag `windows`，虚拟机 win-ci）登记到目标组。CI/CD 变量按原值重建，四个 protected 变量（`E2M2E_DOCS_*`）保持 protected 与 file 类型。
6. **文档与仓库内地址换新主机**。项目主页、仓库、Issues、CI 徽章、clone 地址、PyPI 索引、Full Changelog 比较地址与 wayfinding 的 `target_project_id` 换成新实例与新项目 id。指向 `e2m2e-assets`、`cspice-rs`、`dace-rs` 的引用保持不变。历史 ADR 与 CHANGELOG 里的旧地址保留。
7. **Webhook 重建**。`https://cislunarspace.cn/webhook/gitlab` 的 push 与 MR 事件在新项目重建，无 secret，开启 SSL 校验。

## 考虑的替代方案

- **一并迁移两个公开依赖项目**。需要把目标组改为 public 才能保留匿名下载，与组织私有策略冲突；calcephpy 直链、Cargo 依赖与两份锁文件都要改。只读留在极狐的成本更低。
- **迁移后启用 Pages**。需要通配 DNS、证书与 `pages_external_url`，而内部文档站已由 rsync 覆盖读者需求，多一套发布面没有收益。
- **保留 `JIHULAB_TOKEN` 变量名**。它在新实例上指向的令牌完全无效，保留旧名只会误导安装方，迁一次改齐。

## 后果

- 正面：协作、CI 与包仓库回到自建实例，令牌与 runner 由自己管理；文档站部署链路少一个 Pages 依赖。
- 代价：开发机与安装方需要更新 `~/.netrc`、`glab` 登录主机与令牌；Release 的 Full Changelog 地址换域。
- 风险：极狐侧项目归档后不可推送，只读保留；`e2m2e-assets` 与 `cspice-rs` 仍依赖极狐可用性，日后若迁移需另行决策。
