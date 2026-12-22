# e2m2e：Earth to Moon, Moon to Earth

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
[![cislunarspace.cn](https://img.shields.io/badge/cislunarspace.cn-%E5%9C%B0%E6%9C%88%E7%A9%BA%E9%96%93%E5%85%A5%E9%96%80%E6%8C%87%E5%8D%97-16213e)](https://cislunarspace.cn)

e2m2e 是一個地月空間工具集，承載地月空間各類任務所需的演算法。只要任務發生在地月空間，所需演算法和能力都可以在 e2m2e 中找到並按任務組合，並以穩定、高保真的方式實現。

公開入口按任務與能力獨立組織：軌道設計使用 `design_orbit`，軌道傳播使用 `orbit_propagation`，軌道維持使用 `control_orbit`，時空轉換使用 `TimeFrameSystem`，軌道庫使用 `Catalog`。同一套工具也可以透過 CLI、MCP 或 GUI sidecar 使用。四種入口共用工具清單和請求模型，因此參數說明不需要分別維護。

## 適用範圍

適合需要在 Python 程式、命令列或 MCP 用戶端中呼叫地月空間任務演算法的開發者。主要能力包括：

- CR3BP 軌道設計和軌道族生成，包括 Halo、NRHO、DRO、Lyapunov、Lissajous、低月軌和近地軌道等類型。
- 星曆修正、軌道傳播、狀態轉移矩陣、事件偵測和高保真力模型。
- 地月與地心轉移設計，涵蓋 Lambert、霍曼、月借力、弱穩定邊界、圓錐曲線拼接與連續小推力。
- 軌道維持模擬、時空座標轉換和軌道 catalog。

地月空間分區分析、HJB 與水平集工具鏈、行星際借力與低推力預設計分別由獨立倉庫 [e2m2e-spatiography](https://github.com/ouyangjiahong26/e2m2e-spatiography)、[e2m2e-hjb](https://github.com/ouyangjiahong26/e2m2e-hjb) 與 [e2m2e-interplanetary](https://github.com/ouyangjiahong26/e2m2e-interplanetary) 維護。

e2m2e 的受支援使用方式要求先按安裝指南準備 SPICE 核心。

## 安裝

發行版只提供 wheel，不提供 sdist。公開 PyPI 安裝：

```bash
uv pip install e2m2e
```

目前公開 wheel 支援 linux x86_64 和 windows x86_64。Linux wheel 要求 glibc 2.35 或更高版本，並使用 Python 3.10 的 abi3 介面涵蓋 Python 3.10 至 3.13。平台矩陣和發版流程見 [docs/release.rst](docs/release.rst)。

SPICE 核心不隨 wheel 散布。首次使用前必須從 [e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) 下載核心並設定：

```bash
export SPICE_KERNEL_DIR=/path/to/kernels
```

從原始碼開發：

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` 會準備 Python 相依套件、CSPICE、必裝的 SPICE 核心和 Rust 擴充，核心下載失敗時命令會中止。Windows 使用者需要先安裝 `make`，例如使用 Scoop：

```powershell
scoop install make
```

## 快速開始

下面的呼叫設計一條地月 L2 Halo 軌道，並傳播 7 天：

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

`initial_state` 是星曆修正後的歷元 GCRS 狀態，單位為 km 和 km/s。完整回應模型、參數範圍和失敗狀態見文件站參考頁。

## 依任務選擇工具

| 任務 | 入口 |
| --- | --- |
| 設計單條軌道 | `design_orbit` |
| 生成、掃描和查詢軌道族 | `design_orbit`、`Catalog.catalog_query` |
| 軌道傳播 | `orbit_propagation` |
| 轉移設計 | `design_orbit` |
| 多體軌跡最佳化 | `optimize_trajectory` |
| 軌道維持 | `control_orbit` |
| 座標和時空轉換 | `TimeFrameSystem` |

完整工具清單由 `tool_inventory(default_tool_providers())` 生成，不要在呼叫端複製一份固定清單。工具的請求模型同時生成 CLI 說明和 MCP schema。

## 呼叫方式

### Python API

```python
from e2m2e.api import valid_ranges

result = valid_ranges()
print(result.status.name)
```

### CLI

工具名中的底線改為連字號：

```bash
e2m2e design-orbit --help
e2m2e orbit-propagation --help
```

### MCP

安裝 MCP 選用相依套件：

```bash
uv pip install "e2m2e[mcp]"
e2m2e mcp-serve
```

把 `e2m2e mcp-serve` 註冊為 MCP 用戶端的 stdio 伺服器即可。長任務由獨立 worker 行程執行，取消時終止該行程。

### GUI sidecar

需要 stdio sidecar 時執行：

```bash
e2m2e serve-stdio
```

sidecar 與 MCP、CLI 使用相同的工具中繼資料和文字信封。大陣列使用倉庫統一的 `E2M2` 幀格式傳輸。

## 文件與原始碼

文件站依任務組織，涵蓋安裝、軌道設計、傳播、轉移、軌道庫、座標轉換和疑難排解：

```bash
make docs
```

架構約定見 [docs/conventions.md](docs/conventions.md)，術語見 [GLOSSARY.md](GLOSSARY.md)。原始碼閱讀可以從 [倉庫導讀](docs/guide/concepts.md) 開始。

倉庫中的分層關係是：`e2m2e/data/` 提供常數和核心資料，Rust crates 承擔數值路徑，`e2m2e/algorithm/` 編排領域問題，`e2m2e/api/` 提供呼叫邊界。

## 開發與驗證

```bash
make dev
make test-python
make test-rust
make check
```

不要直接執行 `uv sync`。專案約定的 Python 命令使用 `uv run --no-sync`。開發命令、測試標記和架構門檻見 [AGENTS.md](AGENTS.md)。

## 貢獻、發布和授權

貢獻流程見 [CONTRIBUTING.md](CONTRIBUTING.md)。發布說明的來源檔案和後續範本見 [docs/releases/](docs/releases/)。

授權為 Apache License 2.0，條款見 [LICENSE](LICENSE)。第三方元件見 [NOTICE](NOTICE)。

如果 e2m2e 對你的研究有幫助，請引用：

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Cislunar Toolset},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

概念背景可參考同作者維護的[地月空間入門指南](https://cislunarspace.cn)。
