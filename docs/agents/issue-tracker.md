# Issue tracker: GitHub

本仓库的 issue 与任务要求存放在 GitHub，仓库为 `ouyangjiahong26/e2m2e`，所有
操作使用 `gh` CLI（须先 `gh auth login`）。代码、issue、PR、CI 与 Release 都在
GitHub。二进制资产仍在极狐的公开资产项目 `cislunarspace/e2m2e-assets`，
`cspice-rs` 的 git 依赖仍在极狐的公开项目，两者只读保留（ADR 0078、ADR 0085）。

## 约定

- 创建 issue：`gh issue create -R ouyangjiahong26/e2m2e --title "..." --body-file <文件>`。
  多行正文先写进临时文件，避开 shell 引号问题。套用 `.github/ISSUE_TEMPLATE/` 下
  的模板时，模板的 `labels` 字段在创建时自动打 `type/*` 标签。不套模板时用
  `--label "type/<类型>"` 显式打标。
- AI 贡献标记：AI 提交的 issue 与 PR 标题以 `[AI Generated][<类型>]` 开头。类型
  标签、`[BREAKING]` 的加法与各处的分类约定见 `CONTRIBUTING.md` 的标签体系
  统一表，本文件不重复枚举。提交标题不加这个标记，评论不写署名。
- 读取 issue：`gh issue view <编号> -R ouyangjiahong26/e2m2e --comments`。
- 列出 issue：`gh issue list -R ouyangjiahong26/e2m2e --state open --limit 200 --json number,title,labels`。
- 评论 issue：`gh issue comment <编号> -R ouyangjiahong26/e2m2e --body-file <文件>`。
- 添加与移除标签：`gh issue edit <编号> -R ouyangjiahong26/e2m2e --add-label "ready-for-agent"`，
  移除用 `--remove-label`。GitHub 没有互斥的 scoped label，状态标签由下面的
  Projects 承载，不靠标签互斥。
- 关闭与重开：先 `gh issue comment` 写结论评论，再 `gh issue close <编号> -R ouyangjiahong26/e2m2e --reason completed`
  或 `--reason "not planned"`。重开用 `gh issue reopen <编号>`。

从 `git remote -v` 推导仓库，`gh` 在 clone 内运行时自动识别。脚本化场景仍建议
显式写 `-R ouyangjiahong26/e2m2e`。

GitHub 的 issue 与 PR 共用一套编号序列。`#42` 既可能是 issue 也可能是 PR，
`gh issue view 42` 查不到 PR，`gh pr view 42` 查不到 issue。迁移自极狐的编号
不是连续对应的，引用旧编号时以 CHANGELOG 段落里的 issue 号为准。

## PR 作为分诊渠道

PR 作为请求渠道：是。外部 PR 与 issue 走相同的标签与状态，用 `gh pr` 等价命令：

- 读取 PR：`gh pr view <编号> -R ouyangjiahong26/e2m2e --comments`，看 diff 用 `gh pr diff <编号>`。
- 列出待分诊的外部 PR：`gh pr list -R ouyangjiahong26/e2m2e --state open --json number,author,title`，
  按作者与仓库成员关系人工过滤。
- 评论、打标签、关闭：`gh pr comment`、`gh pr edit --add-label`、`gh pr close`。

## PR 评审 bot 约定

PR 由用户名为 `cislunarspace-bot` 的评审 bot 评审。它提交一条 GitHub review，
状态取 `APPROVED` 或 `CHANGES_REQUESTED`，另发一条结论评论，第一行非空内容是
`## 结论`，标题行之后的第一行非空内容是摘要行，通过时写 `可以合并。`，阻塞时
写 `改掉 N 条<分项>后可合并。`，分项按阻塞项与应改项分别计数，例如
`改掉 1 条阻塞、1 条应改后可合并。`，只有一类时写 `改掉 2 条阻塞后可合并。` 或
`改掉 1 条应改后可合并。`。逐条意见按条目写在线程里，前缀为 `阻塞项`、
`应改项` 或 `建议`。正确性、安全与接口约定类缺陷用 `阻塞项`，约定、缺测试与
回归类用 `应改项`，两类都阻塞合并，`建议` 不阻塞。线程回复不参与结论判定。

判定以 review 为准，不以评论时间为准，原因是评论不带 head 绑定，review 带
`commit_id`。规则：

- 只认 bot 用户名下的 review，`commit_id` 等于 PR 当前 head。
- 评审线程里的回复是正文为空的 `COMMENTED` review，不带结论，判定时略去。
- 其余 review 不论正文都算数，按提交顺序取最后一条，状态为 `APPROVED` 才算批准。
  后出现的 `CHANGES_REQUESTED` 或 `DISMISSED` 压过先前的批准。

判定脚本是 `ci/bot-review.sh`，CI 门禁与 `docs/agents/pr-status.sh` 都调用它：

```bash
bash ci/bot-review.sh --pr <PR 编号> --head <head SHA> [--body] [--repo 所有者/仓库] [--bot 用户名]
bash ci/bot-review.sh --self-test
```

`--body` 输出最后一条算数的 review 的正文。没有算数的 review 时输出为空。
`--self-test` 用替身 `gh` 跑正反样例，不访问 GitHub。

## 批准后启动 CI

`.github/workflows/review-gate.yml` 监听 `pull_request_review`，只接受
`cislunarspace-bot` 对当前 head 的 `APPROVED`。它检出被批准的提交，用
`ci/bot-review.sh` 确认最后一条算数的 review 仍是 `APPROVED` 且 head 未移动，
再用 `gh workflow run ci.yml` 在 PR head 分支上派发检查。push 不启动 CI。

`ci.yml` 的 `workflow_dispatch` 接收 `pr_number` 与 `head_sha`。每个必需作业在
checkout 之后调用 `.github/actions/require-bot-approval`，核对派发的 head 与当前
head 一致、bot 对 `head_sha` 的最后一条算数 review 为 `APPROVED`。不一致或未批准
时该作业失败。

派发运行的作业检查不进入 PR 的检查列表，也不满足规则集的必需检查。
`report-checks` 在运行结束后为 `fmt`、`clippy`、`ruff`、`gates`、`tests-meta`、
`typecheck`、`docs-check` 写同名提交状态，规则集按这七个上下文判定合并。Windows
上的 Rust 测试只在标签上运行，不参与 PR 门禁。清单在 `.github/rulesets/main.json` 与 `ci.yml` 的 `report-checks`
两处，由 `tests/_meta` 核对一致。

## 合并约定

合并方式：squash。`/merge-pr` 与 `/issue-pipeline` 先取调用参数，没给时读本行，
两者都没有就用 squash。

`master` 由规则集 `.github/rulesets/main.json` 保护：禁止删除、禁止强推、要求
线性历史、要求 PR 且一个批准、要求代码所有者批准、要求会话全部解决、只允许
squash 合并，并要求上面七个必需检查通过。规则集由仓库管理员在 Settings 的
Rules 页面按该文件配置，改文件之后同步线上。

squash 提交标题用 conventional commits 的单行格式，形如
`docs(agents): 补发布与合并约定（#1012）`，末尾用全角括号附关联编号，标题不
使用破折号。标题之外写 body 时按 `CONTRIBUTING.md` 的正文写作约定。GitHub 缺省
的 squash 提交信息取 PR 标题，PR 标题以 `[类型]` 意图标签开头，AI 提交时最前面
还有 `[AI Generated]`，都不符合本节约定的标题格式。合并时要在 squash 提交信息
里显式改写，不能沿用 PR 标题。

## 当技能说“发布到 issue tracker”时

创建一个 GitHub issue。

## 当技能说“获取相关工单”时

运行 `gh issue view <编号> -R ouyangjiahong26/e2m2e --comments`。

## 工作状态

工作状态由绑定本仓库的 GitHub Project 承载，看板字段 `Status` 取七态，
与 issue 的开合自动对应：

| 状态 | 含义 |
| --- | --- |
| `Inbox` | 新到，待分诊。重开的 issue 回到这里 |
| `Backlog` | 已确认，未排期 |
| `Ready` | 已排期，可开工 |
| `In progress` | 实现中 |
| `In review` | 等 PR 评审 |
| `Done` | 完成，issue 随之关闭 |
| `No action` | 不处理，issue 随之关闭 |

`Done` 与 `No action` 是终态，分别对应 `completed` 与 `not planned` 两种关闭
原因。优先级用 `Priority` 字段的 `P0` 到 `P3`，可不设。需要时间锚点时用 issue
的 due date。

`ready-for-agent`、`ready-for-human`、`needs-triage`、`needs-info` 分诊标签继续
使用，记录一项工作交给谁、卡在谁那里，与 `Status` 正交。`Status` 的 `Ready`
表达可开工，`ready-for-agent` 表达由 agent 开工，二者并存不冲突。

Project 未配置时以 issue 的开合与分诊标签为准，不因为没有看板而停在分诊。

## 发布说明

GitHub Release 的正文不能直接用自动生成的 notes，Agent 必须重写发布说明，写法
遵循 `CONTRIBUTING.md` 的正文写作约定。tag 触发的工作流会用
`docs/releases/<tag>.md` 创建或更新 Release 并读回核验正文逐字相同
（`ci/release/publish.py`），因此发版说明以仓库里的源文件为准：

1. 受众是升级到本版本的调用方。他们最关心三件事：有什么新能力、升级会不会
   破坏现有代码、坏了改哪里。开头一段交代版本主题并指路。小标题用英文，取
   `CONTRIBUTING.md` 标签体系统一表的发布说明小标题列，`BREAKING` 置最前，
   其后依次 `FEAT`、`FIX`、`CLEANUP`、`DOC`、`TEST`，用到的才出现。破坏性
   变更只进 `BREAKING`，不在其他节重复。
2. 中英双语，一个正文里两块。版本节头之后先写中文块，以粗体行 `**中文**` 起始，
   空行后 `---`，再空行，以粗体行 `**English**` 起始写英文块。kind 小标题在两个
   语言块内各写一次，语言名用粗体行而不是标题。两块覆盖同一组事实与条目，
   一一对应，数值、符号名与引用完全一致。
3. 发布说明是 CHANGELOG 对应节的提炼稿，不是逐字照搬。事实以 CHANGELOG 为准，
   不虚构、不改数值。
4. 条目末尾附编号：issue 号照抄 CHANGELOG 条目段尾的既有引用，PR 号按内容对应
   取得，写法为条目末尾一个括号内按数字升序列出 ADR 引用与编号，例如
   `(ADR 0054, #725, #762)`。无法确证对应关系的条目宁缺 PR 号、不得猜。
5. 节尾追加空行、`---`、空行与
   `**Full Changelog**: https://github.com/ouyangjiahong26/e2m2e/compare/<上一版本>...<本版本>`。

起草时复制 `docs/releases/TEMPLATE.md` 改名为 `vX.Y.Z.md`，不要把模板文件当作正文上传。

禁止把 PR 列表、commit 列表或自动生成的 notes 当作最终发布说明。

Release 附 wheel，公开 PyPI 上也发布同一组 wheel。二进制资产（CSPICE 包、SPICE
内核、calcephpy 预编译 wheel、catalog 基线 zip）仍在公开资产项目
`cislunarspace/e2m2e-assets` 的 generic 包仓库（ADR 0064）：`kernels/v2`、
`cspice/v1`、`calcephpy/v1`、`data-baseline/<版本>`。匿名下载经 API 路径
`https://jihulab.com/api/v4/projects/cislunarspace%2Fe2m2e-assets/packages/generic/<包>/<版本>/<文件>`。

## Wayfinding 操作

被 `/wayfinder` 使用。地图是一个 issue，其下挂子 issue 作为工单。

- 地图：一个带 `wayfinder:map` 标签的 issue，承载 Notes、Decisions-so-far 与 Fog
  三段正文。`gh issue create -R ouyangjiahong26/e2m2e --label wayfinder:map`。
- 子工单：一个 issue，链接到地图正文的 task list，并在正文顶部放
  `Part of #<地图编号>`。标签 `wayfinder:<type>`，取 `research`、`prototype`、
  `grilling` 或 `task`。认领后指派给驱动的开发者。
- 阻塞：GitHub 的 issue 依赖关系。加边用
  `gh api graphql -f query='mutation { addBlockedBy(input: {issueId: "<子issue节点ID>", blockingIssueId: "<阻塞方节点ID>"}) { issue { id } } }'`。
  节点 ID 由 `gh issue view <编号> --json id --jq .id` 取得。查边用
  `gh issue view <编号> --json issues` 之外的方式读依赖，或用 graphql 的
  `blockedBy` 字段。依赖关系不可用时，在地图正文写 `Blocked by: #<编号>` 行，
  以文本为准。
- 前沿查询：列出地图正文 task list 中未关闭的子工单，丢弃有未关闭阻塞方或有
  指派人的。按地图中的顺序，第一个胜出。
- 认领：`gh issue edit <编号> -R ouyangjiahong26/e2m2e --add-assignee @me`，
  这是会话的第一次写操作。
- 解决：`gh issue comment <编号> -R ouyangjiahong26/e2m2e --body-file <文件>`，
  然后 `gh issue close <编号>`，然后在地图的 Decisions-so-far 中追加一条上下文
  指针，写结论摘要与链接。

## 预览环境

`qa-loop` 与 `issue-pipeline` 从这里取产品验证的地址。本仓库没有按 PR 的预览
部署，URL 模板、读取命令、健康检查与构建标识均未配置。

没有预览环境时，`qa-loop` 无法完成验证，`issue-pipeline` 遇到需要产品验证的
改动会停在停止点 6，由人验证。
