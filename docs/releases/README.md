# 发版说明

本目录保存 GitHub Release 正文的源文件。文件名使用 tag，例如
`docs/releases/v5.13.0.md`。标签流水线会校验文件存在且非空，把正文原样写入
GitHub Release，并在发布后读回核验。`TEMPLATE.md` 只用于起草，不上传为 Release
正文。

## 起草流程

1. 根据 `CHANGELOG.md` 的对应版本小节整理事实。发布说明是面向升级者的提炼稿，
   不是自动生成的提交列表，也不是 CHANGELOG 的逐字复制。
2. 复制 `TEMPLATE.md`，改名为 `vX.Y.Z.md`。
3. 开头写版本主题和升级提示。升级者先要知道是否需要修改代码、配置或数据。
4. 英文块在前、中文块在后，两块都必需，写在同一个文件中，两个语言块的分类、条目和数字保持对应。
5. 分类按 `BREAKING`、`FEAT`、`FIX`、`CLEANUP`、`DOC`、`TEST` 排列，只保留实际
   使用的分类。依赖、构建和 CI 改动归入 `CLEANUP`。
6. 条目末尾保留 CHANGELOG 已有的 issue 和已确认的 PR 编号。无法确认的编号
   不要猜测。
7. 比较链接使用 GitHub：
   `https://github.com/ouyangjiahong26/e2m2e/compare/<上一版本>...<当前版本>`。

## 校验

本地校验一个版本的输入是否齐备：

```bash
python3 ci/release/validate.py --tag v5.13.0
```

只读源文件、不联网的检查：

```bash
python3 ci/release/publish.py --release --dry-run --tag v5.13.0
```

判定 PyPI 上的上传计划，先在 `dist/` 备好 wheel，`--dry-run` 跳过网络：

```bash
python3 ci/release/publish.py --plan --dry-run --tag v5.13.0 --dist dist
```

用源文件写回 Release 正文并读回核验。Actions 里 `GITHUB_TOKEN` 与 `GITHUB_REPOSITORY` 自带，本机运行要先导出令牌并给出仓库：

```bash
export GH_TOKEN=$(gh auth token)
python3 ci/release/publish.py --release --tag v5.13.0 --repo ouyangjiahong26/e2m2e
```

发布前，维护者核对 `smoke-release` 生成的证据目录，再手动批准 `publish` 作业。
发布脚本只更新目标 tag 对应的 Release 和 wheel，不修改 tag。
