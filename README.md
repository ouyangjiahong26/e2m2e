# e2m2e: Earth to Moon, Moon to Earth

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/banner-dark.png">
    <img src="assets/banner.png" alt="e2m2e: Earth to Moon, Moon to Earth" width="100%">
  </picture>
</p>

[English](README_en.md) | [简体中文](README.md) | [繁體中文](README_zh-TW.md) | [日本語](README_ja.md) | [한국어](README_ko.md) | [Русский](README_ru.md) | [Français](README_fr.md) | [Deutsch](README_de.md) | [Español](README_es.md) | [Português](README_pt.md) | [العربية](README_ar.md)

[![License](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](LICENSE)
[![Python Version](https://img.shields.io/badge/python-3.10%2B-blue)](https://www.python.org/)
[![CI](https://github.com/ouyangjiahong26/e2m2e/actions/workflows/ci.yml/badge.svg)](https://github.com/ouyangjiahong26/e2m2e/actions/workflows/ci.yml)
[![Rust: 1.98.0](https://img.shields.io/badge/rust-1.98.0-orange.svg)](https://www.rust-lang.org/)
[![cislunarspace.cn](https://img.shields.io/badge/cislunarspace.cn-%E5%9C%B0%E6%9C%88%E7%A9%BA%E9%97%B4%E5%85%A5%E9%97%A8%E6%8C%87%E5%8D%97-16213e)](https://cislunarspace.cn)

e2m2e 是地月空间算法工具集，覆盖 CR3BP 任务轨道与轨道族、星历传播、转移设计、轨道保持、时空坐标转换、轨道库和地月空间分区分析。数值密集路径由 Rust 与 PyO3 扩展 `e2m2e._integrators` 承担，Python 侧负责问题构造、算法编排和接口边界。

调用方可以在进程内用 `from e2m2e.api import Facade` 直接调用，也可以用 `e2m2e <工具名>` 走 CLI，或经 `e2m2e mcp-serve` 在 MCP 客户端里使用同一套工具。GUI 通过 `e2m2e serve-stdio` 的 sidecar 协议接入。四条调用链共用同一份工具清单。工具名与参数模型以 `tool_inventory(Facade())` 为准，MCP schema 和 CLI 参数都从请求模型生成。各调用链的配置见[调用方式](#调用方式)。

补概念背景可以看同作者维护的中文知识库[地月空间入门指南](https://cislunarspace.cn)。站点从空间范围与环境特征讲起，依次进入轨道族与转移设计，另收一份中英对照的[术语词典](https://cislunarspace.cn/glossary/)。

## 安装

wheel 发布在公开 PyPI，只发 wheel 不发 sdist：

```bash
uv pip install e2m2e
```

支持的平台是 linux x86_64 与 windows x86_64，Linux wheel 要求 glibc 2.35 及以上。发版流程与平台矩阵见仓库内 [docs/release.rst](docs/release.rst)。

从源码开发：

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` 同步 Python 依赖，下载 CSPICE 与星历内核，并用 maturin 构建 Rust 扩展。

<details>
  <summary>Windows 安装 make</summary>
  Windows 默认不提供 `make`。可使用 [Scoop](https://scoop.sh/) 安装，在 PowerShell 中依次执行：

  ```powershell
  Set-ExecutionPolicy RemoteSigned -Scope CurrentUser
  irm get.scoop.sh | iex
  scoop install make
  ```
</details>

SPICE 星历内核不随包分发，默认内核在 [cislunarspace/e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) 的 `kernels/v2` 包中，匿名可下载。资产继续托管在极狐，源码仓库迁到 GitHub 不改变资产地址。`make dev` 会自动下载到 `kernels/`。装发行版后，从该包仓库下载所需内核文件到任意目录，再用 `SPICE_KERNEL_DIR` 指向该目录。纯 CR3BP 的族生成与分区分析不需要内核，涉及星历的设计、传播与坐标转换需要。

## 快速开始

设计一条地月 L2 Halo 轨道。振幅 30000 km，预报 7 天：

```python
from e2m2e.api import Facade

facade = Facade()

result = facade.design_orbit(
    orbit_type="halo",
    collinear_point=2,
    amplitude=30000.0,
    epoch=[2024, 1, 1, 0, 0, 0.0],
    duration=7.0 * 86400.0,
)

print(result.status, result.orbit_type)
print(result.initial_state)
```

`design_orbit` 返回 `DesignOrbitResponse`。`status` 是收敛状态，`initial_state` 是历元 GCRS 惯性系状态，单位 km、km/s，取星历修正后的首节点。`states` 与 `times` 才是无量纲会合系参考轨道。`ephemeris` 是标称星历数据，含 GCRS 位置、速度与会合系字段。需要更长弧段时增大 `duration`。这个例子需要 SPICE 内核，获取方式见安装一节。

## 能力范围

e2m2e 对外提供一套工具，按职责分给三个类：任务级入口 `Facade`、轨道库 `Catalog`、分区分析 `Spatiography`。进程内 API、CLI、MCP 与 GUI sidecar 共用这份工具面。以下按类介绍，完整清单与参数以 `tool_inventory(Facade())` 为准。

### 任务级工具（Facade）

- `design_orbit`：任务轨道设计。`orbit_type` 覆盖 `dro`、`direct_prograde_orbit`、`low_lunar_orbit`、`nrho`、`halo`、`lyapunov`、`lissajous`、`axial`、`vertical`、`resonant_orbit`、`elliptical_lunar_frozen_orbit`，以及 L4、L5 三角平动点的 `l4`、`l5` 与其 `short_period_orbit`、`long_period_orbit`、`horseshoe` 细分，另有近地三类 `low_earth_orbit`、`medium_earth_orbit`、`highly_elliptical_orbit`。含微分修正、多重打靶与延拓，整个流程从 CR3BP 初猜经星历修正到高精度预报。L4/L5 的 `l4`、`l5` 是三频李萨如，面内振幅按均分约定拆给短周期与长周期两个模态，面内振幅包络 `l4` 为 (0, 100000] km、`l5` 为 (0, 95000] km，示例见 `examples/main_triangular_lissajous.py`。
- `control_orbit`：轨道保持蒙特卡洛仿真。支持特征点、目标点严格、目标点宽松三种控制律，以及测定轨与推力误差仿真、角动量管理（姿态发动机联合控制）。名义轨道可由轨道库记录或星历对象接入，接口只保证 `NominalOrbit` 等间距状态表。Floquet 模态基础解集与投影因子的预计算不在本仓库范围内，原因见 [.out-of-scope/nominal-orbit-floquet-precompute.md](.out-of-scope/nominal-orbit-floquet-precompute.md)。
- `transfer_design`：转移轨道设计，覆盖脉冲、低能量、低推力和网格搜索四类方法。脉冲类含 Lambert 求解与 porkchop 扫描、Lawden 主矢量多脉冲优化、霍曼直接转移。低能量类含月球引力辅助、弱稳定边界弹道捕获、不变流形与庞加莱截面拼接。低推力类用 Q-law 初猜加打靶或配点。网格搜索加非线性规划的两步法在 Rust 侧用 Rayon 并行。
- `mission_architecture_search`：行星际多借力链（MGA）网格搜索。每个转移段（leg）用 Lambert 求解，借力点按无动力飞越等模与近心点约束筛选，再用日心 Tisserand 参数诊断，返回前 N 个候选。
- `low_thrust_preliminary`：低推力转移预设计。用 Sims-Flanagan 多段中冲量直接法构造 NLP，SLSQP 求解并给出全解析雅可比。后端分二体 conic 与星历 n 体两档。
- `orbit_propagation`：轨道预报。Rust 积分内核支持状态转移矩阵传播与终端事件检测。
- `spacetime_transform`：时空坐标转换。支持 J2000、ITRF93（SPICE 高精度）、IAU 2006、GMAT 兼容的原生 ITRF，以及 VNB、LVLH 动态坐标轴。还支持 TDT+GCRS 与 TDB+EBCRS 的时空联合转换，后端为 r2s2，含相对论项。
- `valid_ranges`：查询 `design_orbit` 与族生成在各条件下的合法参数区间和离散选项。值域随包版本冻结。

### 轨道库（Catalog）

轨道库以 `records/*.json + *.npz` 为事实来源，`catalog.db` 只是可重建索引。

- `orbit_family_generation`：轨道族生成，覆盖 `halo`、`nrho`、`axial`、`lyapunov`、`vertical`、`lissajous`、`short_period_orbit`、`long_period_orbit`、`horseshoe`、`dro`、`direct_prograde_orbit`、`low_lunar_orbit`、`resonant_orbit` 以及周期倍化的 `figure_eight`、`ring`。`lissajous` 在 L4/L5 上固定面外振幅、扫描面内振幅，包络 (0, 40000] km。库开启时逐成员入库，可按 `family_id` 整族取回，随仓库附带的基线数据为 `baseline-lissajous-l4` 与 `baseline-lissajous-l5`，族生成的振幅包络与基线导入见文档站“任务轨道全流程”页的 L4/L5 小节。
- `catalog_query`：多维过滤查询，返回摘要列表。
- `catalog_get`：按 `record_id` 取完整记录，含数组段与请求快照。
- `catalog_tag`：写入教学标签，整体替换原有标签。
- `catalog_export`：把查询子集打包导出，导出包可直接作为库打开。
- `catalog_terminology`：返回分类学标签图例、`orbit_family` 闭值集与 `transfer_type` 闭值集，无参数。
- `catalog_delete`：按 `record_id` 删除记录，不可撤销。
- `catalog_sweep`：参数空间批量扫描入库，支持 Jacobi 能量窗口以及振幅、近月点高度网格。月心族 `direct_prograde_orbit` 不带平动点维度。

### 分区分析（Spatiography）

- `spatiography_scales`：分区解析尺度计算。
- `spatiography_classify`：五区分类。
- `spatiography_interval_classify`：带不确定度的区间化五区分类，输出可能区域与确定区域双标签。
- `spatiography_boundaries`：分区边界几何。
- `spatiography_resonance_atlas`：共振图集。
- `spatiography_dynamical_map`：六域两层宿命图。

### 数值内核与 SPICE

这一层供全部工具共用。

- Rust 积分器内核：单步 RK（PD45、PD78、RK89）、Adams 多步、Störmer–Cowell 二阶积分。支持状态转移矩阵传播与事件检测，事件语义含 terminal 与 direction。
- 动力学模型：CR3BP（快速设计）、星历 N 体（SPICE，精确外推）、含太阳解析摄动的 BCR4BP，以及三者之间的转换。
- 高精度力模型：点质量与第三体引力、球谐重力场（含固体潮）、ECOM 9 系数光压、大气阻力、太阳光压、连续推力。
- SPICE 星历与时间管理：内核加载、UTC、TDB、TAI 时间尺度、天体状态与帧旋转查询。

## 调用方式

进程内调用见快速开始。CLI 的每个工具对应一个子命令，工具名的下划线转连字符，例如 `e2m2e design-orbit --help`。

MCP 需要安装可选依赖：

```bash
uv pip install "e2m2e[mcp]"
```

在 MCP 客户端的 `mcpServers` 配置中注册服务器，下面是一个例子。`command` 指向安装了 e2m2e 的环境里的 `e2m2e` 可执行文件。`cwd` 指向仓库根时，服务器可以找到 `kernels/` 下的星历内核。内核在别处时，用 `env` 设置 `SPICE_KERNEL_DIR`。

```json
{
  "mcpServers": {
    "e2m2e": {
      "command": "/path/to/venv/bin/e2m2e",
      "args": ["mcp-serve"],
      "cwd": "/path/to/e2m2e"
    }
  }
}
```

配置完成后，可以在客户端用自然语言发起任务，例如：

> 设计一条 L2 南族 NRHO，近月点高度 3000 km。

## 文档

文档按任务组织，从安装、第一条轨道到设计、传播、保持、转移、轨道库、分区、坐标与排错逐页展开，参考层由 `scripts/gen_docs.py` 从源码 docstring 与字段描述生成。站点暂不对外发布，本地构建后在 `public/` 预览：

```bash
make docs
```

`make docs` 用 `docs/package-lock.json` 固定的 Node 依赖构建，生成的站点文件在 `public/`。文档构建不需要安装项目本体、Rust 或 SPICE，CI 的 `docs-check` 在 PR 上跑同一套命令。

设计决策记录见 [docs/adr/](docs/adr/)，ADR 0043 起以中文书写，更早条目为英文历史存档。接口字段的权威描述在请求与响应模型的字段描述中，CLI `--help` 与 MCP schema 与之同源。

### 相关站点

<a href="https://cislunarspace.cn"><picture><source media="(prefers-color-scheme: dark)" srcset="assets/cislunarspace-dark.png"><img src="assets/cislunarspace.png" alt="cislunarspace.cn" width="120"></picture></a>

[地月空间入门指南](https://cislunarspace.cn) 收录地月空间的概念、轨道族与工程实践，词条按中英对照整理。

## 仓库导读

这一节按一次 `design_orbit` 调用说明请求依次经过的模块，供读源码时定位文件。各层职责与依赖方向见 [AGENTS.md](AGENTS.md) 的 Architecture & Data Flow 一节。

`Facade.design_orbit` 位于 `e2m2e/api/facade.py`，先用 `e2m2e/api/models/design.py` 的请求模型校验参数并补默认值，再进入 `e2m2e/algorithm/design/design_orbit.py` 按 `orbit_type` 分派。以 CR3BP 族为例，`e2m2e/algorithm/family/orbits` 选族并给出初猜，`e2m2e/algorithm/dynamics` 构造会合系动力学与平动点，`e2m2e/algorithm/coordinate/synodic_j2000.py` 把打靶节点转到 J2000，`e2m2e/algorithm/forces` 按摄动开关组装力模型。Halo、NRHO 等不稳定族走分段打靶，DRO 等稳定轨道走多重打靶，修正方法由请求模型按族规范化。

打靶与积分经 `e2m2e/integrators.py` 进入 Rust 扩展，实现位于 `crates/e2m2e-integrators`，力模型与状态转移矩阵在 `crates/e2m2e-forces`。常数来自 `e2m2e/data/constants/constants.toml`，星历来自 `e2m2e/data/kernels` 加载的 SPICE 内核，打靶期间使用预采样缓存表。结果回到接口层组装为 `DesignOrbitResponse`。开启轨道库时，`e2m2e/api/catalog_ingest.py` 的 `build_design_record` 构造记录，`Facade.design_orbit` 经 `Catalog.auto_ingest` 入库，记录写入 `catalog_dir`（`Config` 或 `E2M2E_CATALOG_DIR`）指定的目录，未配置时报 `CATALOG_NOT_CONFIGURED`。

## 开发与验证

开发环境用 `make dev` 构建。交互式探索或性能基准可用 `make dev-release`。

```bash
make test    # Rust workspace 与 Python 全量测试
make check   # 格式、lint、类型与架构门禁
```

## 贡献

见 [CONTRIBUTING.md](CONTRIBUTING.md)。Issue 与 PR 的模板、标签、状态流水线和正文写作约定都在那里。

## 引用

如果 e2m2e 对你的研究有帮助，请引用：

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Transfer Orbit Design Library},
  author = {ouyangjiahong},
  email = {ouyangjiahong22@nudt.edu.cn},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

## 许可证

Apache License 2.0，条款见 [LICENSE](LICENSE)。例外是 `crates/e2m2e-levelset`：它派生自 ToolboxLS，按 ACM 非商业许可授权，含该 crate 编译输出的 wheel 同样受该条款约束。第三方组件按其各自许可证授权，声明见 [NOTICE](NOTICE)。2026-11-04 之前发布的 3.1.11 至 5.9.11 版本仍按发布时的 Apache 2.0 授权。
