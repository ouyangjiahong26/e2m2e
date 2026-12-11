# Issue tracker: 自建 GitLab

本仓库的 issue 和任务要求存放在自建 GitLab（gitlab.cislunarspace.cn）Issues 中，项目为 `cislunarspace/e2m2e`。所有操作使用 `glab` CLI（须已 `glab auth login --hostname gitlab.cislunarspace.cn`）。代码、issue、MR、CI 与 Release 都在自建实例上。二进制资产仍在极狐的公开资产项目 `cislunarspace/e2m2e-assets`，`cspice-rs` 的 git 依赖仍在极狐的公开项目，两者只读保留（ADR 0078）。

## 约定

- **创建 issue**：`glab issue create -R cislunarspace/e2m2e --title "..." --description "..."`。多行正文用 `--description "$(cat <<'EOF' ... EOF)"`。正文套用 `.gitlab/issue_templates/` 下对应模板时，开头的 `/label` quick action 会自动打 `type/*` 标签。不套模板时用 `--label "type/<类型>"` 显式打标。
- **AI 贡献标记**：AI 提交的 issue 与 MR 标题以 `[AI Generated][<类型>]` 开头。类型标签、`[BREAKING]` 的加法与各处的分类约定见 `CONTRIBUTING.md` 的标签体系统一表，本文件不重复枚举。提交标题不加这个标记，评论不写署名。
- **读取 issue**：`glab issue view <iid> -R cislunarspace/e2m2e --comments`。
- **列出 issue**：`glab api "projects/cislunarspace%2Fe2m2e/issues?state=opened&per_page=100"`（state 取 `opened` / `closed` / `all`，输出即 JSON，不依赖 glab 版本）。
- **评论 issue**：`glab issue comment <iid> -R cislunarspace/e2m2e -m "..."`。
- **添加 / 移除标签**：`glab issue update <iid> -R cislunarspace/e2m2e --label "ready-for-agent"` / `--unlabel "needs-triage"`。替换 scoped 状态标签时一次调用里同时给新值，如 `--label "status::ready"`。
- **关闭 / 重开**：先 `glab issue comment <iid> -R cislunarspace/e2m2e -m "结论评论"`，再 `glab issue close <iid> -R cislunarspace/e2m2e`。重开 `glab issue reopen <iid>`，并把状态标签重置为 `status::inbox`。

从 `git remote -v` 推导仓库，`glab` 在 clone 内运行时自动识别。脚本化场景仍建议显式 `-R cislunarspace/e2m2e`。

GitLab 的 issue 与 MR 各有独立的 iid 序列，`#42` 与 `!42` 不是同一编号。查 MR 用 `glab mr view 42`，查 issue 用 `glab issue view 42`。迁移自 GitHub 的存量编号在两边一致（GitHub #N 对应 issue iid N），历史 CHANGELOG 与 `.out-of-scope/` 里的纯编号引用不需换算。

## Merge request 作为分诊渠道

**MR 作为请求渠道：否。**

若仓库改为接受外部贡献，MR 与 issue 走相同的标签和状态，使用 `glab mr` 等价命令：

- **读取 MR**：`glab mr view <iid> -R cislunarspace/e2m2e --comments`，`glab mr diff <iid>` 看 diff。
- **列出待分诊的外部 MR**：`glab api "projects/cislunarspace%2Fe2m2e/merge_requests?state=opened&per_page=100"`，按作者与仓库成员关系人工过滤。
- **评论 / 打标签 / 关闭**：`glab mr comment`、`glab mr update --label` / `--unlabel`、`glab mr close`。

## MR 评审 bot 约定

MR 由用户名为 `cislunarspace-bot` 的评审 bot 评审。它的结论是一条评论，第一行非空内容是 `## 结论`，标题行之后的第一行非空内容是摘要行，通过时写 `可以合并。`，阻塞时写 `改掉 N 条<分项>后可合并。`，分项按阻塞项与应改项分别计数，例如 `改掉 1 条阻塞、1 条应改后可合并。`，只有一类时写 `改掉 2 条阻塞后可合并。` 或 `改掉 1 条应改后可合并。`。逐条意见另按条目发出讨论，前缀为 `阻塞项`、`应改项` 或 `建议`。正确性、安全与接口约定类缺陷用 `阻塞项`，约定、缺测试与回归类用 `应改项`，两类都阻塞合并，`建议` 不阻塞。讨论内容不参与结论判定。bot 另外提交审批记录，审批状态从 MR 的审批接口读取。

评审状态的数据来源：

- 结论：`merge_requests/<iid>/notes` 中 bot 发布的非系统评论，标题行是正文第一行非空内容，判定词取标题行之后的第一行非空内容。
- 审批：`merge_requests/<iid>/approvals` 的 `approvals_required`、`approvals_left`。
- MR 关联流水线：`merge_requests/<iid>` 的 `head_pipeline.status`，不按分支查 `pipelines?ref=`。
- 未解决会话：`merge_requests/<iid>/discussions` 中任一可解决评论未解决的会话数。
- CI 触发：MR 检查默认由 bot 批准当前 head 后创建的 `api` 流水线启动。`BOT_GATED_CI` 关闭时才回到 `merge_request_event`。

`merge-pr` 的 `scripts/mr-status.js` 与 `scripts/mr-wait.js` 用四个取值判定结论，缺任一项时状态脚本的 `bot_config_complete` 为 false，结论记为 null，由调用方读新增评论原文判断。

| 参数 | 取值 |
| --- | --- |
| `--bot` | `cislunarspace-bot` |
| `--conclusion-heading` | `## 结论` |
| `--mergeable` | `可以合并` |
| `--blocking` | `改掉` |

匹配规则：

- 标题行按整行相等比较。评论取第一行非空内容并去掉首尾空白，与给定的标题行相同才算结论，作者不是 bot 的评论不计，多条结论取最新一条。
- 判定词只对摘要行做子串匹配，评论其余部分不参与。正文或逐条讨论里出现 `改掉` 或 `可以合并` 不改变结论。
- 阻塞词先于可合并词判断。每条阻塞结论的摘要行都以 `改掉` 开头并含 `可以合并`，通过结论只写 `可以合并。`，顺序反过来会把阻塞判成可合并。

### 批准后启动 CI

bot 对当前 head 给出可合并结论并提交审批后，调用 `POST /projects/cislunarspace%2Fe2m2e/pipeline`，`ref` 取 MR 源分支，变量为 `MR_IID`、`HEAD_SHA` 与 `BOT_APPROVED=true`。只有 robomp 的 `ROBOMP_PIPELINE_ON_APPROVE_REPOS` 含 `cislunarspace/e2m2e` 时才执行。

CI 的 `verify-approval` 作业读 `merge_requests/<iid>`、`merge_requests/<iid>/approvals`、`merge_requests/<iid>/notes` 与 `repository/commits/<sha>`，要求 MR 打开、非草稿、head 等于流水线 SHA、源分支一致、bot 在审批人名单，且 bot 的最新结论评论为可合并并晚于 head 提交时间。`BOT_GATED_CI` 项目变量为 `true` 时 `.gitlab-ci.yml` 不再接受 `merge_request_event`，只接受 bot 创建的 `api` 流水线。令牌优先用 `BOT_GATE_TOKEN`（`read_api` 范围），未设置时用 `CI_JOB_TOKEN`。

## 合并约定

合并方式：`squash`。`/merge-pr` 与 `/issue-pipeline` 先取调用参数，没给时读本行，两者都没有就用 `squash`。改合并方式时同时改这里。

MR 合并时源分支的提交压成一条。平台设置为 `merge_method=merge`、`squash_option=default_off`、`remove_source_branch_after_merge=true`、`only_allow_merge_if_all_discussions_are_resolved=true`、`only_allow_merge_if_pipeline_succeeds=false`，squash 在每次合并时显式启用。master 上的合并记录有两种形状。多数 MR 留下一条 `Merge branch '<源分支>' into 'master'` 合并提交，其下是一条 squash 提交。有的合并提交标题直接改写成本节约定的 squash 标题，其下是标题按缺省值生成的 squash 提交。核对历史时取标题带 conventional commits 前缀与关联 issue 编号的那条提交，它在多数 MR 上是 squash 提交，在改写过合并提交标题的 MR 上是合并提交。

squash 提交标题用 conventional commits 的单行格式，形如 `docs(agents): 补评审 bot 约定与合并约定（#940）`，末尾用全角括号附关联 issue 编号，标题不使用破折号。标题之外写 body 时按 `CONTRIBUTING.md` 的正文写作约定。GitLab 缺省的 squash 提交信息取 MR 标题，MR 标题以 `[类型]` 意图标签开头，AI 提交时最前面还有 `[AI Generated]`，都不符合本节约定的标题格式。合并时要在 squash 提交信息里显式改写，不能沿用 MR 标题。

## 当技能说“发布到 issue tracker”时

创建一个 GitLab issue。

## 当技能说“获取相关工单”时

运行 `glab issue view <iid> -R cislunarspace/e2m2e --comments`。

## 工作状态：scoped labels

工作状态由 issue 上的 scoped label 承载，不再使用外部项目面板。同一前缀的 scoped label 在 GitLab 内互斥，打上新值自动取代旧值，看板按标签自动分列，无需维护面板 ID。

- 状态标签（前缀 `status::`）与流转：

  | 标签 | 含义 |
  | --- | --- |
  | `status::inbox` | 新到，待分诊。重开的 issue 回到这里 |
  | `status::backlog` | 已确认，未排期 |
  | `status::ready` | 已排期，可开工 |
  | `status::in-progress` | 实现中 |
  | `status::in-review` | 等 MR 评审 |
  | `status::done` | 完成，issue 随之关闭 |
  | `status::no-action` | 不处理，issue 随之关闭 |

- `status::done` 与 `status::no-action` 是终态，分别对应正常关闭与不处理关闭。关闭动作本身即记录，不需要额外的关闭原因字段。
- 优先级标签（前缀 `priority::`）：`priority::P0` 到 `priority::P3`，可不设。
- 原 GitHub Project 的 Start Date 字段取消。需要时间锚点时用 GitLab issue 的 due date。
- `ready-for-agent`、`ready-for-human`、`needs-triage`、`needs-info` 分诊标签继续使用，记录一项工作交给谁、卡在谁那里。`status::ready` 表达可开工，`ready-for-agent` 表达由 agent 开工，二者并存不冲突。

## 发布说明

GitLab Release 的 notes 无论由流水线自动生成还是随 Release 手动填写，都不能直接作为发布说明，Agent 必须重写发布说明，写法遵循 `CONTRIBUTING.md` 的正文写作约定。现状是 tag 触发的流水线只构建 wheel 并上传到项目级 PyPI 包仓库（ADR 0065），Release 与发行说明仍由维护者按 `docs/release.rst` 手工创建：

1. **受众是升级到本版本的调用方**。他们最关心三件事：有什么新能力、升级会不会破坏现有代码、坏了改哪里。开头一段交代版本主题并指路。小标题用英文，取 `CONTRIBUTING.md` 标签体系统一表的发布说明小标题列，`BREAKING` 置最前，其后依次 `FEAT`、`FIX`、`CLEANUP`、`DOC`、`TEST`，用到的才出现。各节的取舍：`FEAT` 收新增与有意改变行为，`FIX` 收修复，`CLEANUP` 收不改行为的整理与依赖构建更新，`DOC`、`TEST` 各收文档与测试。破坏性变更只进 `BREAKING`，不在 `FEAT` 或 `CLEANUP` 里重复。
2. **中英双语，一个正文里两块**。版本节头之后先写中文块，以粗体行 `**中文**` 起始，空行后 `---`，再空行，以粗体行 `**English**` 起始写英文块。kind 小标题在两个语言块内各写一次，语言名用粗体行而不是标题，小标题只留给 kind。两块覆盖同一组事实与条目，一一对应，数值、符号名与引用完全一致。英文用简明书面英语，术语照抄 CHANGELOG 的英文写法，不是逐字直译但不得增删事实。
3. **发布说明是 CHANGELOG 对应节的提炼稿，不是逐字照搬**。CHANGELOG 条目为留底而写、允许长。发布说明去粗取精，把同一主题的多条归并叙述，`BREAKING` 节逐条给出旧路径到新路径的迁移写法。事实以 CHANGELOG 为准，不虚构、不改数值。
4. **条目末尾附编号**：issue 号照抄 CHANGELOG 条目段尾的既有引用，MR 号从 Release 的自动 MR 列表按内容对应取得。写法为条目末尾一个括号内按数字升序列出 ADR 引用与编号，例如 `(ADR 0054, #725, !762)`。无法确证对应关系的条目宁缺 MR 号、不得猜，中英两块同一组编号。GitLab 的 MR 编号用 `!` 前缀与 issue 的 `#` 区分。
5. 节尾追加空行、`---`、空行与 `**Full Changelog**: https://gitlab.cislunarspace.cn/cislunarspace/e2m2e/-/compare/<上一版本>...<本版本>`。
6. 写回用 API：`glab api "projects/cislunarspace%2Fe2m2e/releases/<tag>" --method PUT -f description="$(cat <file>)"`（glab 1.128 的 release 子命令没有 edit），写回后核验远端 body 与稿件一致。

禁止把 MR 列表、commit 列表或自动生成 notes 当作最终发布说明。发布说明过长（读者读不完）与遗漏破坏性变更（升级者遇到问题）同为不合格。

Release 的二进制资产（wheel、CSPICE 包、SPICE 内核、catalog 基线 zip）放在公开资产项目 `cislunarspace/e2m2e-assets` 的 generic 包仓库（ADR 0064）：`kernels/v2`、`cspice/v1`、`calcephpy/v1`、`data-baseline/<版本>`。匿名下载经 API 路径 `https://jihulab.com/api/v4/projects/cislunarspace%2Fe2m2e-assets/packages/generic/<包>/<版本>/<文件>`，Web 端 `/-/packages` 路径须登录，脚本一律走 API 路径。

## Wayfinding 操作

被 `/wayfinder` 使用。**地图**是一个 issue，其下挂**子** issue 作为工单。

- **地图**：一个带 `wayfinder:map` 标签的 issue，承载 Notes / Decisions-so-far / Fog 正文。`glab issue create -R cislunarspace/e2m2e --label wayfinder:map`。
- **子工单**：一个 issue，链接到地图的正文 task list，并在子工单正文顶部放 `Part of #<地图iid>`。标签：`wayfinder:<type>`（`research` / `prototype` / `grilling` / `task`）。一旦被认领，工单指派给驱动的 dev。
- **阻塞**：GitLab 原生 issue 关系。加边：`glab api "projects/cislunarspace%2Fe2m2e/issues/<被阻塞iid>/links" --method POST -f target_project_id=7 -f target_issue_iid=<阻塞方iid> -f link_type=is_blocked_by`（`target_project_id` 是 e2m2e 的数字项目 id，本实例不接受 `target_iid` 或路径形式的项目标识）。查边：`glab api "projects/cislunarspace%2Fe2m2e/issues/<iid>/links"`，返回条目里 `link_type` 为 `is_blocked_by` 的对端是阻塞方，`state` 为 `opened` 即未解除。
- **前沿查询**：列出地图正文 task list 中未关闭的子工单，丢弃有未关闭阻塞方（`links` 里 `is_blocked_by` 对端 `opened`，或正文 `Blocked by: #<n>` 行指向未关闭 issue）或有 assignee 的。按地图中的顺序，第一个胜出。
- **认领**：`glab issue update <iid> -R cislunarspace/e2m2e --assignee @me`：会话的第一次写操作。
- **解决**：`glab issue comment <iid> -R cislunarspace/e2m2e -m "<answer>"`，然后 `glab issue close <iid>`，然后在地图的 Decisions-so-far 中追加一条上下文指针（gist + 链接）。

## 预览环境

`qa-loop` 与 `issue-pipeline` 从这里取产品验证的地址。本仓库没有按 MR 的预览部署，URL 模板、读取命令、健康检查与构建标识均未配置。

没有预览环境时，`qa-loop` 无法完成验证，`issue-pipeline` 遇到需要产品验证的改动会停在停止点 6，由人验证。
