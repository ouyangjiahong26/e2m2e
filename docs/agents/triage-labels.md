# Triage Labels

技能以标准分诊角色来表述：两个分类角色与五个状态角色。本文件把这些角色映射到本仓库 issue tracker 中实际使用的标签字符串。

分类角色由 `type/*` 轴承载，仓库不另设 `enhancement` 标签：

| 本技能集内的标签 | 本 tracker 中的标签 | 含义         |
| ---------------- | ------------------- | ------------ |
| `bug`            | `type/bug`          | 有东西坏了   |
| `enhancement`    | `type/feature`      | 新功能或改进 |

`type/idea`、`type/research`、`type/task` 是分类轴的任务型取值，本身已表达分类，分诊时保持原 `type/*` 不变。每个分诊过的 issue 恰好带一个 `type/*` 标签即满足分类角色要求，与 `CONTRIBUTING.md` 标签体系一节的口径一致。

状态角色：
| 本技能集内的标签   | 本 tracker 中的标签  | 含义                               |
| ------------------ | -------------------- | ---------------------------------- |
| `needs-triage`     | `needs-triage`       | 维护者需要评估此 issue             |
| `needs-info`       | `needs-info`         | 等待报告者补充更多信息             |
| `ready-for-agent`  | `ready-for-agent`    | 任务要求完整，AFK agent 可直接开始 |
| `ready-for-human`  | `ready-for-human`    | 需要人工实现                       |
| `wontfix`          | `wontfix`            | 不予处理                           |

当技能提到某个角色时（如“打上 AFK 就绪的分诊标签”），使用上表中对应的标签字符串。

## 本仓库现状

- 上表五个标签已在自建 GitLab 仓库中存在，无需新建。标签颜色、描述由维护者维护，本文件只固定字符串。
- `type/*` 承载分类轴，`kind/*` 只用于 MR 的主导意图，`area/*` 表达所属层；分诊标签只记录一项工作交给谁、卡在谁那里，与上述标签正交。每个分诊过的 issue 恰好带一个 `type/*` 标签和一个状态角色，领域标签按需附加。
- `wontfix` 的拒绝记录写入 `.out-of-scope/` 知识库；已实现而非被拒绝的请求不写入该目录。
