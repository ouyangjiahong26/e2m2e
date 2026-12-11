# Triage Labels

技能以标准分诊角色来表述：两个分类角色与五个状态角色。本文件把这些角色映射到本仓库 issue tracker 中实际使用的标签字符串。

分类角色由 `type/*` 轴承载，仓库不另设 `enhancement` 标签：

| 本技能集内的标签 | 本 tracker 中的标签 | 含义         |
| ---------------- | ------------------- | ------------ |
| `bug`            | `type/bug`          | 有东西坏了   |
| `enhancement`    | `type/feature`      | 新功能或改进 |

`type/idea`、`type/research`、`type/task` 是分类轴的任务型取值，本身已表达分类，分诊时保持原 `type/*` 不变。每个分诊过的 issue 恰好带一个 `type/*` 标签即满足分类角色要求，与 `CONTRIBUTING.md` 标签体系一节的约定一致。

状态角色：
| 本技能集内的标签   | 本 tracker 中的标签  | 含义                               |
| ------------------ | -------------------- | ---------------------------------- |
| `needs-triage`     | `needs-triage`       | 维护者需要评估此 issue             |
| `needs-info`       | `needs-info`         | 等待报告者补充更多信息             |
| `ready-for-agent`  | `ready-for-agent`    | 任务要求完整，AFK agent 可直接开始 |
| `ready-for-human`  | `ready-for-human`    | 需要人工实现                       |
| `wontfix`          | `wontfix`            | 不予处理                           |

当技能提到某个角色时（如“打上 AFK 就绪的分诊标签”），使用上表中对应的标签字符串。

## 评审 bot 的改动类型标签

`cislunarspace-bot` 在评审开始时按改动类型给 MR 打 `kind/*` 标签。策略为 `cislunarspace` 时用到的取值如下，缺失时 bot 在打标这一步报错：

| 标签 | 适用改动 |
| --- | --- |
| `kind/feature` | 新增能力或有意改变行为 |
| `kind/bug-fix` | 修复缺陷 |
| `kind/doc` | 文档为主要意图 |
| `kind/testing` | 只动测试或测试基建 |
| `kind/cleanup` | 不改行为的整理与流程维护 |

上表五个标签都已存在于仓库。`area/*` 由维护者按改动所在层补打，bot 用到的取值同样须存在。ADR 0046 的 2026-12-02 修订废止了 `kind/dependency`，依赖与构建更新用 `kind/cleanup` 与 `[CHORE]` 标题，不要再创建该标签。

## 本仓库现状

- 状态角色的五个标签已在自建 GitLab 仓库中存在，无需新建。标签颜色、描述由维护者维护，本文件只固定字符串。
- `type/*` 承载分类轴，`kind/*` 只用于 MR 的主导意图，`area/*` 表达所属层。分诊标签只记录一项工作交给谁、卡在谁那里，与上述标签正交。每个分诊过的 issue 恰好带一个 `type/*` 标签和一个状态角色，领域标签按需附加。
- `wontfix` 的拒绝记录写入 `.out-of-scope/` 知识库。已实现而非被拒绝的请求不写入该目录。
