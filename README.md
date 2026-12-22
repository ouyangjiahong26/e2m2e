# e2m2e：Earth to Moon, Moon to Earth

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/banner-dark.png">
    <img src="assets/banner.png" alt="e2m2e：Earth to Moon, Moon to Earth" width="100%">
  </picture>
</p>

[English](README_en.md) | [简体中文](README.md) | [繁體中文](README_zh-TW.md) | [日本語](README_ja.md) | [한국어](README_ko.md) | [Русский](README_ru.md) | [Français](README_fr.md) | [Deutsch](README_de.md) | [Español](README_es.md) | [Português](README_pt.md) | [العربية](README_ar.md)

[![License](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](LICENSE)
[![Python Version](https://img.shields.io/badge/python-3.10%2B-blue)](https://www.python.org/)
[![CI](https://github.com/ouyangjiahong26/e2m2e/actions/workflows/ci.yml/badge.svg)](https://github.com/ouyangjiahong26/e2m2e/actions/workflows/ci.yml)
[![Rust: 1.98.0](https://img.shields.io/badge/rust-1.98.0-orange.svg)](https://www.rust-lang.org/)
[![cislunarspace.cn](https://img.shields.io/badge/cislunarspace.cn-%E5%9C%B0%E6%9C%88%E7%A9%BA%E9%97%B4%E5%85%A5%E9%97%A8%E6%8C%87%E5%8D%97-16213e)](https://cislunarspace.cn)

e2m2e 是一个地月空间工具集，承载地月空间各类任务所需的算法。只要任务发生在地月空间，所需算法和能力都可以在 e2m2e 中找到并按任务组合，并以稳定、高保真的方式实现。

公开入口按任务与能力独立组织：轨道设计使用 `design_orbit`，轨道传播使用 `orbit_propagation`，轨道保持使用 `control_orbit`，时空转换使用 `TimeFrameSystem`，轨道库使用 `Catalog`。同一套工具也可以通过 CLI、MCP 或 GUI sidecar 使用。四种入口共享工具清单和请求模型，因此参数说明不需要分别维护。

## 适用范围

适合需要在 Python 程序、命令行或 MCP 客户端中调用地月空间任务算法的开发者。主要能力包括：

- CR3BP 轨道设计和轨道族生成，包括 Halo、NRHO、DRO、Lyapunov、Lissajous、低月轨和近地轨道等类型。
- 星历修正、轨道传播、状态转移矩阵、事件检测和高保真力模型。
- 地月与地心转移设计，覆盖 Lambert、霍曼、月借力、弱稳定边界、圆锥曲线拼接与连续小推力。
- 轨道保持仿真、时空坐标转换和轨道 catalog。

地月空间分区分析、HJB 与水平集工具链、行星际借力与低推力预设计分别由独立仓库 [e2m2e-spatiography](https://github.com/ouyangjiahong26/e2m2e-spatiography)、[e2m2e-hjb](https://github.com/ouyangjiahong26/e2m2e-hjb) 与 [e2m2e-interplanetary](https://github.com/ouyangjiahong26/e2m2e-interplanetary) 维护。

e2m2e 的受支持使用方式要求先按安装指南准备 SPICE 内核。

## 安装

发行版只提供 wheel，不提供 sdist。公开 PyPI 安装：

```bash
uv pip install e2m2e
```

当前公开 wheel 支持 linux x86_64 和 windows x86_64。Linux wheel 要求 glibc 2.35 或更高版本，并使用 Python 3.10 的 abi3 接口覆盖 Python 3.10 至 3.13。平台矩阵和发版流程见 [docs/release.rst](docs/release.rst)。

SPICE 内核不随 wheel 分发。首次使用前必须从 [e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) 下载内核并设置：

```bash
export SPICE_KERNEL_DIR=/path/to/kernels
```

从源码开发：

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` 会准备 Python 依赖、CSPICE、必装的 SPICE 内核和 Rust 扩展，内核下载失败时命令中止。Windows 用户需要先安装 `make`，例如使用 Scoop：

```powershell
scoop install make
```

## 快速开始

下面的调用设计一条地月 L2 Halo 轨道，并传播 7 天：

```python
from e2m2e.api import DesignOrbitRequest, design_orbit

result = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "orbit_design",
            "shape": {
                "orbit_type": "halo",
                "collinear_point": 2,
                "amplitude": 30000.0,
            },
            "window": {
                "epoch": [2024, 1, 1, 0, 0, 0.0],
                "duration": 7.0 * 86400.0,
            },
        }
    )
)

orbit = result.members[0].orbit
print(orbit.status)
print(orbit.initial_state)
```

`initial_state` 是星历修正后的历元 GCRS 状态，单位为 km 和 km/s。完整响应模型、参数范围和失败状态见文档站参考页。

## 按任务选择工具

| 任务 | 入口 |
| --- | --- |
| 设计单条轨道 | `design_orbit` |
| 生成、扫描和查询轨道族 | `design_orbit`、`Catalog.catalog_query` |
| 轨道传播 | `orbit_propagation` |
| 转移设计 | `design_orbit` |
| 多体轨迹优化 | `optimize_trajectory` |
| 轨道保持 | `control_orbit` |
| 坐标和时空转换 | `TimeFrameSystem` |

完整工具清单由 `tool_inventory(default_tool_providers())` 生成，不要在调用方复制一份固定清单。工具的请求模型同时生成 CLI 帮助和 MCP schema。

## 调用方式

### Python API

```python
from e2m2e.api import valid_ranges

result = valid_ranges()
print(result.status.name)
```

### CLI

工具名中的下划线改为连字符：

```bash
e2m2e design-orbit --help
e2m2e orbit-propagation --help
```

### MCP

安装 MCP 可选依赖：

```bash
uv pip install "e2m2e[mcp]"
e2m2e mcp-serve
```

把 `e2m2e mcp-serve` 注册为 MCP 客户端的 stdio server 即可。长任务由独立 worker 进程运行，取消时终止该进程。

### GUI sidecar

需要 stdio sidecar 时运行：

```bash
e2m2e serve-stdio
```

sidecar 与 MCP、CLI 使用相同的工具元数据和文本信封。大数组使用仓库统一的 `E2M2` 帧格式传输。

## 文档与源码

文档站按任务组织，覆盖安装、轨道设计、传播、转移、轨道库、坐标转换和排错：

```bash
make docs
```

架构约定见 [docs/conventions.md](docs/conventions.md)，术语见 [GLOSSARY.md](GLOSSARY.md)。源码阅读可以从 [仓库导读](docs/guide/concepts.md) 开始。

仓库中的分层关系是：`e2m2e/data/` 提供常数和内核数据，Rust crates 承担数值路径，`e2m2e/algorithm/` 编排领域问题，`e2m2e/api/` 提供调用边界。

## 开发与验证

```bash
make dev
make test-python
make test-rust
make check
```

不要裸跑 `uv sync`。项目约定的 Python 命令使用 `uv run --no-sync`。开发命令、测试标记和架构门禁见 [AGENTS.md](AGENTS.md)。

## 贡献、发布和许可证

贡献流程见 [CONTRIBUTING.md](CONTRIBUTING.md)。发布说明源文件和后续模板见 [docs/releases/](docs/releases/)。

许可证为 Apache License 2.0，条款见 [LICENSE](LICENSE)。第三方组件见 [NOTICE](NOTICE)。

如果 e2m2e 对你的研究有帮助，请引用：

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Cislunar Toolset},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

概念背景可参考同作者维护的[地月空间入门指南](https://cislunarspace.cn)。
