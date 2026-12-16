# 安装

e2m2e 是一个地月空间工具集，承载地月空间各类任务所需的算法。e2m2e 有三种装法：只用发行版、从源码开发、在 Windows 上开发。装完用本页末尾的检查命令确认扩展与内核都可用。

## 只用发行版

e2m2e 不发 sdist，wheel 发布在公开 PyPI：

```bash
uv pip install e2m2e
```

支持 linux x86_64 与 windows x86_64。Linux wheel 要求 glibc 2.35 及以上（Ubuntu 22.04、Debian 12 起）。依赖里的 numpy、scipy 从公开 PyPI 安装。

要用 MCP 服务端时追加可选依赖：

```bash
uv pip install "e2m2e[mcp]"
```

## 准备 SPICE 内核（必做）

星历内核是必装数据，不随包分发。受支持的使用方式须先准备内核。默认内核在 `cislunarspace/e2m2e-assets` 的 `kernels/v2` 包里，匿名可下载。资产托管在极狐，与源码仓库所在平台无关：

```bash
export SPICE_KERNEL_DIR="$HOME/e2m2e-kernels"
export ASSETS="https://jihulab.com/api/v4/projects/cislunarspace%2Fe2m2e-assets/packages/generic/kernels/v2"
mkdir -p "$SPICE_KERNEL_DIR"
for f in de421.bsp de421.cmt de430.bsp de440s.bsp earth_latest_high_prec.bpc \
         inpop21a_TDB_m100_p100_spice.bsp inpop21a_TDB_m100_p100_spice_time.bsp \
         naif0011.tls naif0012.tls pck00010.tpc SPICEEarthPredictedKernel.bpc \
         SPICELunaCurrentKernel.bpc SPICELunaFrameKernel.tf; do
  curl -fL "$ASSETS/$f" -o "$SPICE_KERNEL_DIR/$f"
done
```

包内文件全部下载完成才算内核准备完毕。`inpop21a` 那两份是带时间星历的历表对，`TimeFrameSystem` 的 `ephemeris_path` 只收单个历表，经公开接口调用 `gcrs_to_ebcrs` 要用 `de440t.bsp` 这类单文件历表，历表对只能在算法层按列表传给 `GCRSEBCRSSystem`。`de440t.bsp` 不在资产包内，需要时自行从 JPL（`https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440t.bsp`）下载。

从源码开发时这一步由 `make dev` 完成，内核落在仓库根 `kernels/`，不用设变量。`make dev` 与 `make kernels` 下载缺失文件并校验大小，下载失败或校验不符时命令中止，不会继续后续构建。

::: tip 内核按需加载
必须下载并配置内核，但不会在导入模块或构造 `TimeFrameSystem`、`Catalog` 时预加载全部 `.bsp`。内核在首次需要星历的计算中按需加载，因此准备内核不会拖慢程序启动。
:::

## 从源码开发

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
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

公开任务入口与接口类的运行时配置由 `e2m2e.api.config.Config` 承载，缺省从环境变量读取。

| 变量 | 含义 |
| --- | --- |
| `SPICE_KERNEL_DIR` | SPICE 内核目录，缺省仓库根 `kernels/` |
| `E2M2E_CATALOG_DIR` | 轨道库目录。未设置时库操作报 `CATALOG_NOT_CONFIGURED`，且不自动建目录 |
| `E2M2E_CATALOG_ENABLED` | 任务结果是否自动入库，`1`、`true` 或 `yes` 打开，缺省关闭 |

不进 `Config` 的并行开关：

| 变量 | 含义 |
| --- | --- |
| `E2M2E_WSB_PARALLEL` | 弱稳定边界搜索的多线程开关 |
| `RAYON_NUM_THREADS` | Rust Rayon 线程数 |

## 装完自检

三步都通过再往下走：

```bash
# 1. 命令可用
e2m2e valid-ranges

# 2. Python 包与工具面可用
python -c "from e2m2e.api import default_tool_providers, tool_inventory; print(len(tool_inventory(default_tool_providers())))"

# 3. 内核、Rust 扩展与设计计算流程可用（必须先准备内核）
python -c "from e2m2e.api import DesignOrbitRequest, design_orbit; r = design_orbit(DesignOrbitRequest.model_validate({'kind': 'orbit_design', 'shape': {'orbit_type': 'halo', 'collinear_point': 2, 'amplitude': 30000.0}, 'window': {'duration': 604800.0}})); print(r.members[0].orbit.status.name, r.members[0].orbit.cause.name)"
```

第三条输出 `CONVERGED NONE` 表示设计计算流程、星历内核与 Rust 扩展都正常。

## 常见安装问题

| 现象 | 原因 | 处理 |
| --- | --- | --- |
| `RustExtensionUnavailableError` | `e2m2e._integrators` 缺失或 ABI 版本不一致 | 源码环境执行 `make dev`，发行版重装同版本 wheel |
| 报错列出缺失的内核文件与目录 | `SPICE_KERNEL_DIR` 未设或文件不全 | 按上一节补齐内核文件 |
| `CATALOG_NOT_CONFIGURED` | 库操作没有配目录 | 设 `E2M2E_CATALOG_DIR`，或在 `Config` 里给 `catalog_dir` |
| 装包时 404 | 平台或 Python 版本没有对应 wheel | 确认是 linux x86_64 或 windows x86_64，glibc 不低于 2.35 |

下一步：[五分钟设计出第一条轨道](/guide/quickstart.html)。
