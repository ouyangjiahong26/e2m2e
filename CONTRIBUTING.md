# 贡献指南

感谢关注 e2m2e。本仓库接受贡献：报告 Bug、提出功能建议、改进文档与测试、提交代码，都欢迎。

参与前请读完本指南：它说明 Issue 怎么提、MR 怎么交、贡献如何被分类和推进。技术讨论就事论事，对事不对人。仓库是专有项目，贡献以仓库的许可授权（内部专有，见 `LICENSE`），提交即表示你同意按该许可把贡献授权给项目所有者。AI 生成的 Issue 与 MR，标题最前面加 `[AI Generated]` 标记（位于类型标签之前）。提交标题不加这个标记，评论也不写署名。未正确标记的不予受理，不开展进一步工作和实施。

## 提 Issue

提之前先搜索现有 Issue，避免重复。Issue 分五类，各有一套模板，按要提交的内容选择：

| 类型 | 用途 |
|---|---|
| Bug | 记录现有预期行为失效的问题 |
| Feature | 新增功能或有意改变可观察行为 |
| Idea | 尚未承诺实施但有行动可能的想法 |
| Research | 形成结论、证据或决策的工作 |
| Task | 明确的非 Feature、非 Bug 工作 |

写法上有两条约定：

- 标题以类型标签开头，后接一句行动或结果句。Issue 用 `[FEAT]` / `[BUG]` / `[IDEA]` / `[RESEARCH]` / `[TASK]`（与所选模板对应），MR 用意图标签，取标签体系一节统一表中的标题标签列。改动破坏既有调用方时，在类型标签之后加 `[BREAKING]`。优先级、状态等其余元信息不进标题，由 `status::*` 与 `priority::*` 标签承载。标题要让人扫读清单时就知道这条 Issue 要做什么。
- 正文完整叙述，写给不了解这条改动来龙去脉的协作者。要回答哪些问题、怎么行文，见下文[正文写作约定](#正文写作约定)一节。开单模板给出了固定的小标题，并在开头用 `/label` quick action 自动打上 `type/*` 标签。细节不收进折叠区，人写的文字都放在正文可见区。

使用问题、想法探讨与一般性讨论开 `type/idea` 的 Issue 并在正文说明只想讨论，不占用 Bug 类 Issue。维护者会尽快给 Issue 归型并排入状态标签。需要补充信息时会打上 `needs-info` 标签。

## 提 Merge Request

1. 先开 Issue。修复与功能类 MR 必须关联一个同仓库 Issue，在描述中写 `Closes #NN`（合并即自动关闭对应 Issue），仅关联不关闭写 `Related to #NN`。纯文档小修可不挂。
2. 建分支，分支名建议 `fix/<简述>` 或 `feat/<简述>`。
3. 本地验证 `make test` 与 `make check` 通过。新增或改变行为要有对应测试。
4. 开 MR 指向 `master`。标题带意图标签（见标题约定），正文按模板给出的固定小标题与[正文写作约定](#正文写作约定)完整填写。一个 MR 只做一件事。commit message 用 conventional commits 单行格式（如 `fix(catalog): 修正……`），标题不使用破折号。
5. CI 的 `fmt`、`clippy`、`ruff`、`gates`、`tests-meta`、`typecheck` 与 `docs-check` 必须通过。`gates` 是结构门禁脚本，`tests-meta` 是 `tests/_meta` 架构门禁，本地等价命令是 `make check`。`docs-check` 在合并请求上做文档构建（VuePress 加参考层生成），与 master 的 `build-docs` 作业共用同一套构建命令。`rust-test-windows` 只在 Rust 输入变化时运行，运行后必须通过，tag 管道始终运行该作业。tag 管道还会在 Linux 上跑 `cargo test --workspace`，并对构建出的 Linux wheel 做干净环境安装与导入校验，发版前另需在本地通过 `make test`。MR 提交后由评审 bot `cislunarspace-bot` 评审，它按条目给出阻塞项、应改项与建议，给出一条结论评论，并提交审批记录。CI 通过、结论为可以合并、所有讨论解决后，由维护者复核 diff 与评论并合并，合并方式见 `docs/agents/issue-tracker.md` 的合并约定。
6. 正文达到上述要求后再等待合并。评审按写作约定核对正文是否回答完整、行文是否可读，缺项的 MR 由作者在合并前补正。


## 正文写作约定

Issue、MR、评论、commit message 和 CHANGELOG 都是写给协作者读的，不是写给程序或作者自己读的。默认读者了解本仓库所在的领域，但不了解这条改动的来龙去脉。读者应该只读正文就能明白发生了什么、为什么、自己接下来能做什么。

正文要回答一组固定的问题，而不是堆砌参数和决策名。MR 正文用四个小标题。关联 issue 写 `Closes #NN` 或 `Related to #NN`，纯文档小修不挂 issue 时同模板删掉本节。Summary 回答这个改动解决什么问题、为什么值得做、为什么采用这个方案、否决过哪些替代做法、实际改了什么。Evidence 回答怎么验证的，跑了哪些命令和测试，结果是什么，给出改动前后的对照。Merge Danger 回答能否低成本回退，撤销代价高或不可逆的部分逐项点名，影响落在哪些调用方与结果文件上。改动脉络与关键文件的指路并入 Summary，不另起小节。

Bug 正文按背景、复现、证据、影响、建议方向回答。Feature 正文按背景、期望、边界回答。Idea、Research、Task 按模板给出的小标题回答，任务类还要写清需要先定下来的选择。

模板按类型给出固定小标题，在每个小标题下回答，不必把提问句子抄进正文。模板中标注可删的小节没有内容时删掉。

同一篇文档内语言一致，作者按篇自选中文或英文。行文用平实的陈述句，一段话说完一个完整的意思，段落之间按逻辑承接。照模板的小标题写，不另起标题，每个小标题下写成连贯段落，不写一句话一条的碎片。内容本身就短时，直说其事，不要在开头预告要说什么，也不要在结尾总结说过什么。

不用生活化比喻，也不用另造的工程行话。技术关系直接写出来，概念按 `GLOSSARY.md` 的术语用词，不用日常动作或物品作比喻，例如把“记账”写成“簿记”或“坐标变换”。说量怎么定义、文件、实现与计算步骤时用既定名称。这一条由机器门禁 `scripts/check_doc_style.py` 按词表逐词匹配，词表收生活化比喻、管理与流程语汇和术语表“避免”行里明确弃用的写法，词表与准入规则在 `scripts/doc_style_terms.json`，命中即 `make check` 失败。

少用特殊符号。反引号只用于需要逐字精确的东西，比如符号名、命令、文件路径和代码片段。不用加粗或引号做叙述性强调。括号只保留真正插入语的一处，不连续嵌套，需要展开的意思写成从句。术语第一次出现时用一句话解释，不靠引号或加粗标注。

细节不收进折叠区。人写的文字全部放在正文可见区。折叠区只用于原始机器输出，比如长日志、命令输出和大段数据表。

commit message 标题保持 conventional commits 的单行格式。标题之外写 body 时，body 必须是完整段落，讲清楚做了什么和为什么，不用条目罗列。改动很小时可以只有标题。

AI 生成的评论遵守同样的行文约束。篇幅按内容需要，短事短说。完整性指的是逻辑完整，不是字数。

CHANGELOG 条目保留现有的条目形状：一条变化一个条目，粗体短标题加冒号，随后用完整的句子把变化、动因、边界和用法讲成连贯叙述。参数与符号名按上文的符号边界使用反引号，需要展开的意思用从句而不是嵌套括号。Issue 与 ADR 引用保持在段尾。分节取上文标签体系统一表里的 CHANGELOG 分节列，按改动的主导意图归组，破坏性变更单独放进 `BREAKING` 分节、不在其他分节重复。不写版本导语。已发布条目与其分节是不可变历史，保持写成时的原样。`Unreleased` 节里旧风格的存量条目，在最近一次发布前统一按本约定回改。

这些约定由评审把关：评审者按问题集核对 MR 正文是否回答完整，按行文约束提出修改意见。存量 open MR 与 Issue 不因本约定回改，但 open MR 在合并前由作者补正。写作约定里只有用词一项有机器检查，它按中文词表匹配生活化比喻、管理与流程语汇和术语表弃用的写法，英文正文不受这一项约束，其余约定没有机器检查。标题标签、关联 Issue 等原有硬性规则仍按原方式执行。

## 轨道数据的复用

轨道计算成功的结果是可复用的资产，不按一次性计算处理。调用方应优先复用已经算出的周期轨道、族成员与环面，通过参数化入口、采样与目录或记录机制取用，不重复计算同一对象。

实现侧要为复用留出入口。返回结果用普通 Python 与 numpy 对象，字段显式、可序列化，不把结果绑在进程内的隐藏状态上。需要跨会话或跨机器复用时，先看现有轨道库与基线分发包是否覆盖，再决定新增记录或分发形态。

具体的目录记录格式与分发方式另开 issue 或 ADR 决定。拟周期星历记录的边界见 `.out-of-scope/invariant-torus-qpit.md`。

## 标签体系

标签回答两个独立的问题：改动是什么意图（`kind/*`），实质影响哪个领域（`area/*`）。打标是维护者的职责，贡献者不必操心。

每个 MR 恰好一个 `kind/*` 标签，记录主导意图（顺带的测试或文档不改变主导意图）。这一套分类贯穿 MR 标签、标题标签、commit 前缀、CHANGELOG 分节与发布说明小标题，各处取用同一张表，不另立词汇：

| kind 标签 | 标题标签 | commit 前缀 | CHANGELOG 分节 | 发布说明小标题 | 含义 |
|---|---|---|---|---|---|
| `kind/feature` | `[FEAT]` | `feat` | `FEAT` | `FEAT` | 新增或有意改变行为 |
| `kind/bug-fix` | `[FIX]` | `fix` | `FIX` | `FIX` | 修正错误行为 |
| `kind/cleanup` | `[REFACTOR]`、`[CHORE]`、`[STYLE]` | `refactor`、`chore`、`style`、`build`、`ci` | `CLEANUP` | `CLEANUP` | 不改行为地维护或简化实现与流程 |
| `kind/doc` | `[DOCS]` | `docs` | `DOC` | `DOC` | 文档为主要意图 |
| `kind/testing` | `[TEST]` | `test` | `TEST` | `TEST` | 只动测试或测试基建，不改产品行为 |

破坏性变更是正交属性，不是独立的一种 kind。它描述改动对既有调用方的影响，任何 kind 都可能带。标注一律用 `[BREAKING]`，写在 MR 标题的类型标签之后。CHANGELOG 与发布说明里放进 `BREAKING` 分节（发布说明的小标题用大写 `BREAKING`），不在其他分节重复列。

依赖与构建更新没有单独的标题标签。标题写 `[CHORE]`，commit 前缀用 `build` 或 `ci`，CHANGELOG 与发布说明并入 `CLEANUP` 分节，条目里写明具体依赖或构建环节。

`area/*` 每个 MR 至少一个，命名实质影响的持久领域：`area/api`（接口层）、`area/algorithm`（算法编排）、`area/numerical`（Rust 数值层）、`area/catalog`（轨道库）、`area/mcp`、`area/cli`、`area/data`（星历、常数、数据资产）、`area/tools`（日志、可视化辅助）、`area/mbse`、`area/docs`、`area/infra`（构建、CI、发布、脚本）。

领域清单是开放的。现有描述确实盖不住新的持久领域时，维护者新建 `area/<kebab-case>`，不为单个 MR、临时事项或个人建域。

Issue 不用 kind 标签。GitLab 没有原生类型字段，分类由 `type/bug`、`type/feature`、`type/idea`、`type/research`、`type/task` 记录。五套模板（`.gitlab/issue_templates/`）文件开头的 `/label` quick action 在创建时自动打上对应标签，提交者没有打标权限或没有用模板时，由维护者补打。`area/*` 对 Issue 可选。`ready-for-agent`、`ready-for-human`、`needs-triage`、`needs-info` 是分诊标签，记录一项工作交给谁、卡在谁那里，与两轴标签正交。

## 状态流水线

所有 Issue 的推进状态由 `status::*` scoped label 承载（互斥，打新值自动取代旧值），看板按标签自动分列：

| 标签 | 含义 |
|---|---|
| `status::inbox` | 新到，待分诊。重开的 issue 回到这里 |
| `status::backlog` | 已确认，未排期 |
| `status::ready` | 已排期，可开工 |
| `status::in-progress` | 实现中 |
| `status::in-review` | 等 MR 评审 |
| `status::done` | 完成，issue 随之关闭 |
| `status::no-action` | 不处理，issue 随之关闭 |

状态与 Issue 开合自动对应：`status::done` 与 `status::no-action` 是终态，issue 随状态关闭，重开的 Issue 回到 `status::inbox`。优先级由 `priority::P0` 到 `priority::P3` 承载，可不设。需要时间锚点时用 issue 的 due date。操作约定（`glab` 命令）见 `docs/agents/issue-tracker.md`。
