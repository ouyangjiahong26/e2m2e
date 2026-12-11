# 安装

e2m2e 有三种装法：只用发行版、从源码开发、在 Windows 上开发。装完用本页末尾的检查命令确认扩展与内核都可用。

## 只用发行版

e2m2e 不发 sdist，wheel 在项目级 PyPI 包仓库，匿名不可读。安装需要自建 GitLab 实例（gitlab.cislunarspace.cn）的访问令牌（个人访问令牌或部署令牌均可）。

```bash
export GITLAB_TOKEN=<令牌>
export UV_INDEX_URL="https://token:${GITLAB_TOKEN}@gitlab.cislunarspace.cn/api/v4/projects/cislunarspace%2Fe2m2e/packages/pypi/simple"
uv pip install e2m2e
```

`UV_INDEX_URL` 对同一个 shell 里的后续安装都生效。依赖里的 numpy、scipy 由该实例转发到公开 PyPI，不需要另配索引。

要用 MCP 服务端时追加可选依赖：

```bash
uv pip install "e2m2e[mcp]"
```

## 准备 SPICE 内核

星历内核不随包分发。默认内核在公开资产项目 `cislunarspace/e2m2e-assets` 的 `kernels/v2` 包里，匿名可下载：

```bash
export SPICE_KERNEL_DIR="$HOME/e2m2e-kernels"
export ASSETS="https://jihulab.com/api/v4/projects/cislunarspace%2Fe2m2e-assets/packages/generic/kernels/v2"
mkdir -p "$SPICE_KERNEL_DIR"
for f in de440s.bsp pck00010.tpc naif0012.tls earth_latest_high_prec.bpc \
         SPICEEarthPredictedKernel.bpc SPICELunaCurrentKernel.bpc \
         SPICELunaFrameKernel.tf inpop21a_TDB_m100_p100_spice.bsp \
         inpop21a_TDB_m100_p100_spice_time.bsp; do
  curl -fL "$ASSETS/$f" -o "$SPICE_KERNEL_DIR/$f"
done
```

包内还有 `de421.bsp`、`de430.bsp`、`de421.cmt`、`naif0011.tls`，按所用星历的需要再补。`inpop21a` 那两份是带时间星历的历表对，门面的 `ephemeris_path` 只收单个历表，经门面调用 `gcrs_to_ebcrs` 要用 `de440t.bsp` 这类单文件历表，历表对只能在算法层按列表传给 `GCRSEBCRSSystem`。`de440t.bsp` 不在资产包内，需要时自行从 JPL（`https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440t.bsp`）下载。

从源码开发时这一步由 `make dev` 完成，内核落在仓库根 `kernels/`，不用设变量。

::: tip 不需要内核的场景
纯 CR3BP 的族生成、轨道分类与分区分析不读星历。涉及星历的设计、传播、保持与坐标转换需要内核。
:::

## 从源码开发

```bash
git clone https://gitlab.cislunarspace.cn/cislunarspace/e2m2e.git
cd e2m2e
make dev
```

`make dev` 一次完成四件事：同步 Python 依赖、拉取 CSPICE 编译包、拉取 SPICE 内核（幂等）、用 maturin 以 debug 模式构建并安装 Rust 扩展 `e2m2e._integrators`。

性能基准或长期预报场景用 `make dev-release`，扩展以 `--release` 构建。

前置工具：

- CSPICE 编译包：`make cspice` 运行 `scripts/download_cspice.py` 下载预编译包。不要从 NAIF 官网手动下载。
- `LIBCLANG_PATH`：Rust 绑定生成需要 libclang，Makefile 自动探测并导出。
- 内核：`make kernels` 单独拉取，或 `make setup` 一次完成 CSPICE 与内核。

::: warning 不要直接运行 uv sync
`uv sync` 会触发 editable Rust 扩展构建并与 `make dev` 重复。手工执行命令时统一用 `uv run --no-sync`。
:::

## Windows

Windows 默认没有 `make`，用 Scoop 安装：

```powershell
Set-ExecutionPolicy RemoteSigned -Scope CurrentUser
irm get.scoop.sh | iex
scoop install make
```

两个注意点：

- 解释器不是 `python` 时用 `make PYTHON=python` 覆盖。
- mypy 与 pytest 一律经 `python -m` 调用，避免 uv 垫片路径问题。

## 环境变量

`Facade` 的运行时配置由 `e2m2e.api.config.Config` 承载，缺省从环境变量读取。

| 变量 | 含义 |
| --- | --- |
| `SPICE_KERNEL_DIR` | SPICE 内核目录，缺省仓库根 `kernels/` |
| `E2M2E_CATALOG_DIR` | 轨道库目录。未设置时库操作报 `CATALOG_NOT_CONFIGURED`，且不自动建目录 |
| `E2M2E_CATALOG_ENABLED` | 任务结果是否自动入库，`1`、`true` 或 `yes` 打开，缺省关闭 |

不进 `Config` 的并行开关：

| 变量 | 含义 |
| --- | --- |
| `E2M2E_WSB_PARALLEL` | 弱稳定边界搜索的多线程开关 |
| `E2M2E_LOW_ENERGY_PARALLEL` | 低能转移搜索的多线程开关 |
| `E2M2E_SEARCH_PARALLEL` | 多段架构搜索的多线程开关 |
| `RAYON_NUM_THREADS` | Rust Rayon 线程数 |

## 装完自检

三步都通过再往下走：

```bash
# 1. 命令可用
e2m2e valid-ranges

# 2. Python 包与工具面可用
python -c "from e2m2e.api import Facade, tool_inventory; print(len(tool_inventory(Facade())))"

# 3. 内核与 Rust 扩展可用（需要内核目录）
python -c "from e2m2e.api import Facade; r = Facade().design_orbit(orbit_type='halo', collinear_point=2, amplitude=30000.0, duration=604800.0); print(r.status.name, r.cause.name)"
```

第三条输出 `CONVERGED NONE` 表示设计计算流程、星历内核与 Rust 扩展都正常。

## 常见安装问题

| 现象 | 原因 | 处理 |
| --- | --- | --- |
| `RustExtensionUnavailableError` | `e2m2e._integrators` 缺失或 ABI 版本不一致 | 源码环境执行 `make dev`，发行版重装同版本 wheel |
| 报错列出缺失的内核文件与目录 | `SPICE_KERNEL_DIR` 未设或文件不全 | 按上一节补齐内核文件 |
| `CATALOG_NOT_CONFIGURED` | 库操作没有配目录 | 设 `E2M2E_CATALOG_DIR`，或在 `Config` 里给 `catalog_dir` |
| 装包时 401 或 404 | 索引地址里的令牌无效 | 重新生成自建 GitLab 实例令牌，确认变量已导出 |

下一步：[五分钟设计出第一条轨道](/guide/quickstart.html)。
