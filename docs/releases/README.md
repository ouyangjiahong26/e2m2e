# 发版说明

本目录存放每个版本的发布说明源文件，文件名是 tag，例如 v5.12.1.md。CI 原样
把它上传为 GitLab Release 的正文，不再由维护者手工拼接到 Release 里。tag
流水线的 release-validate 作业要求对应文件存在且非空，正文与源文件逐字相同是
发布收尾的判定条件之一。

## 什么时候写

发版前与改版本号、更新 CHANGELOG 一起提交：

1. 把 CHANGELOG.md 里对应版本小节整理成发布说明，写入 v<版本>.md。
2. 与版本号改动、CHANGELOG 改动放进同一次提交，随合并进入 master。
3. 打 tag 并推送，流水线跑 release-validate 与 smoke-release，维护者核对冒烟
   证据后手动执行 publish-internal。

## 写法

读者是升级到本版本的调用方。他们关心三件事：有什么新能力、升级会不会破坏
现有代码、坏了改哪里。开头一段交代版本主题并指路，小标题只用 kind，取
CONTRIBUTING.md 标签体系统一表的发布说明小标题列，BREAKING 置最前，其后依次
FEAT、FIX、CLEANUP、DOC、TEST，用到的才出现。

正文是一个文件里的两块，中文在前，英文在后：

- 版本节头之后以粗体行 **中文** 起始，空行后一行 ---，再空行，以粗体行
  **English** 起始写英文块。
- kind 小标题在两个语言块内各写一次，语言名用粗体行而不是标题。
- 两块覆盖同一组事实与条目，一一对应，数值、符号名与编号完全一致。

条目写法：

- 发布说明是 CHANGELOG 对应节的提炼稿，不是逐字照搬。同一主题的多条归并叙述，
  BREAKING 逐条给出旧路径到新路径的迁移写法。
- 事实以 CHANGELOG 为准，不虚构、不改数值。研究记录只作对照，不写成已验证的
  oracle。
- 条目末尾附编号，括号内按数字升序列出 ADR 引用与编号，例如
  (ADR 0065, #1005, !1033)。issue 号照抄 CHANGELOG 条目段尾的既有引用，MR 号
  从 Release 的自动 MR 列表按内容对应取得。无法确证对应关系的条目宁缺 MR 号，
  不得猜。
- 节尾追加空行、一行 ---、空行与
  **Full Changelog**: https://gitlab.cislunarspace.cn/cislunarspace/e2m2e/-/compare/<上一版本>...<本版本>。

## 校验与发布

本地校验一个 tag 的输入是否齐备：

    python3 ci/release/validate.py --tag v5.12.1

dry-run 看发布收尾会做什么，不访问网络：

    python3 ci/release/publish.py --tag v5.12.1 --dry-run

撤回 Release（保留 Git tag 与已上传的 wheel）：

    python3 ci/release/publish.py --tag v5.12.1 --rollback
