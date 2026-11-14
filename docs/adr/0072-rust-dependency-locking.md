# ADR 0072: Rust 依赖锁定，提交 Cargo.lock 并固定构建链路

**状态**：已采纳（已实现，#900）
**日期**：2026-11-14
**相关 issue**：#900（母单 #881 第七条）
**相关**：ADR 0057（cspice-rs git 依赖，其按 tag 固定的写法经本 ADR 修订）、ADR 0065（内部发行不发 sdist，其发版版本校验经本 ADR 扩展到四处）、ADR 0022（物理常量单一来源的同类取舍）

## 背景

`.gitignore` 曾以库项目惯例排除 `Cargo.lock`，理由写的是构建以 `pyproject.toml` 与 `uv.lock` 为准。这两条都不成立。`uv.lock` 只锁 Python 依赖，不锁任何 crate。根 `Cargo.toml` 声明 `publish = false`，产物是随 wheel 分发的二进制扩展，下游不解析本仓库的 Rust 依赖，库项目不提交锁文件的惯例不适用。

后果是发版不可复现。workspace 依赖写成范围（`rayon = "1.10"`、`nalgebra = "0.35"`、`dace-rs = "0.2"`、`pyo3 = "0.24"`），两个发版作业直接执行 `maturin build --release`，同一 tag 重跑流水线或 Linux 与 Windows 之间可能解析到不同的 crate 小版本，数值类 crate 的升级不经评审进入发行物。本地解析已把 `rayon` 定到 1.12.0，与声明下限差两个小版本。两个 git 依赖 `cspice-rs` 与 `cspice-rs-sys` 按 `tag = "v0.1.1"` 固定，tag 可以被重新指向，没有锁文件时构建不会察觉。CI 的 Rust 缓存键只取 `Cargo.toml`（`lint` 与 `build-wheel-linux`），依赖漂移不使缓存失效。

## 决策

1. **提交 `Cargo.lock`**。锁文件是 Rust 依赖解析的唯一事实来源，`.gitignore` 的对应条目与过期注释删除。
2. **解析依赖的命令一律带 `--locked`**。范围是 `cargo test`、`cargo clippy`、`maturin develop`、`maturin build`，见 `Makefile` 与 `.gitlab-ci.yml`。`cargo fmt` 不解析依赖，不加该参数。锁文件缺失或与清单不一致时命令非零退出，不静默重新解析。
3. **git 依赖按提交固定**。`cspice-rs` 与 `cspice-rs-sys` 从 `tag` 改为 `rev`，取 v0.1.1 指向的提交 `cb743de9f1f82735dc3dae22c929b1e9b9f0efec`。锁文件本来就会记录实际提交，改 rev 把这条约束前移到清单，读清单即可知道构建使用的是哪个提交。
4. **版本变更与锁文件同提交**。`scripts/check_release_version.py` 核对 tag、`pyproject.toml`、`Cargo.toml` 的 workspace 版本与 `Cargo.lock` 里各 workspace 成员的版本。它接入 `make check` 与 CI 的 `lint` 作业，tag 管道由 `release-version` 作业带 tag 再核对一次。改版本号漏更新锁文件会在本地与合并前暴露，而不是在发版时由 `--locked` 构建失败。
5. **构建工具版本同样固定**。Windows 发版作业从 `uv.lock` 读取 maturin 版本并以精确版本安装，Linux 作业与本地环境本来就用 `uv.lock` 记录的版本。
6. **缓存键与触发面跟随锁文件**。`lint` 与 `build-wheel-linux` 的缓存键文件列表加入 `Cargo.lock`。`.rust-inputs` 里的 `Cargo.lock` 由注释说明的将来项变为实际生效项。

## 考虑过的替代方案

- 保持不入库，写 ADR 记录理由。依赖漂移与缓存键不稳仍然存在，且工作量只比入库少一份锁文件，没有换来任何保证。
- 只把 git 依赖改成 rev，不提交锁文件。只固定了 2 个 crate，89 个 crates.io 包仍然按范围解析。
- 在 `Cargo.toml` 里给每个 crate 写精确版本。传递依赖仍然不受控，且每次升级要改多处，维护成本高于一份自动生成的锁文件。
- 用 `cargo vendor` 或私有 registry 镜像。改动范围大得多，需要把第三方源码入库或另建服务，对复现性的收益与锁文件相同。

## 后果

- 正面：同一 tag 在任意时间、任意平台解析到同一组 crate，发版 wheel 的数值依赖可追溯。缓存键随依赖变化失效。git 依赖的提交不可变。
- 负面：依赖升级需要显式提交锁文件变更，依赖类 MR 会带上传递依赖的 diff。改 workspace 版本后必须运行 `cargo update --workspace`，否则 `--locked` 构建失败。`--locked` 也会让本地 `make dev` 在锁文件过期时报错，而不是自动修好。
- 风险控制：版本漏更由 `scripts/check_release_version.py` 在 `make check`、CI `lint` 与 tag 管道三处拦截。升级流程写入 `docs/release.rst` 与根 `Cargo.toml` 的注释。

## 修订记录

- 2026-11-14：首次记录。
