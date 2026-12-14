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

e2m2e 是一個地月空間演算法工具集。它把 Python 的任務編排、Rust 的數值計算和 SPICE 星曆資料接在同一套介面上，用於軌道設計、傳播、轉移、軌道維持、座標轉換、軌道庫和地月空間分區分析。

主要呼叫入口是 `Facade`。同一套工具也可以透過 CLI、MCP 或 GUI sidecar 使用。四種入口共用工具清單和請求模型，因此參數說明不需要分別維護。

## 適用範圍

適合需要在 Python 程式、命令列或 MCP 用戶端中呼叫地月軌道演算法的開發者。主要能力包括：

- CR3BP 軌道設計和軌道族生成，包括 Halo、NRHO、DRO、Lyapunov、Lissajous、低月軌和近地軌道等類型。
- 星曆修正、軌道傳播、狀態轉移矩陣、事件偵測和高保真力模型。
- Lambert、低能量轉移、低推力預設計、MGA 網格搜尋和轉移鏈精化。
- 軌道維持模擬、時空座標轉換、軌道 catalog 和地月空間分區分析。

e2m2e 的所有公開能力都要求先準備 SPICE 核心，不提供免核心的使用方式。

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
from e2m2e.api import Facade

result = Facade().design_orbit(
    orbit_type="halo",
    collinear_point=2,
    amplitude=30000.0,
    epoch=[2024, 1, 1, 0, 0, 0.0],
    duration=7.0 * 86400.0,
)

print(result.status)
print(result.initial_state)
```

`initial_state` 是星曆修正後的歷元 GCRS 狀態，單位為 km 和 km/s。完整回應模型、參數範圍和失敗狀態見文件站參考頁。

## 依任務選擇工具

| 任務 | 入口 |
| --- | --- |
| 設計單條軌道 | `Facade.design_orbit` |
| 生成和查詢軌道族 | `Catalog.orbit_family_generation`、`Catalog.catalog_query` |
| 軌道傳播 | `Facade.orbit_propagation` |
| 轉移設計 | `Facade.transfer_design`、`Facade.low_thrust_preliminary` |
| 軌道維持 | `Facade.control_orbit` |
| 座標和時空轉換 | `Facade.spacetime_transform` |
| 地月空間分區 | `Spatiography` |

完整工具清單由 `tool_inventory(Facade())` 生成，不要在呼叫端複製一份固定清單。工具的請求模型同時生成 CLI 說明和 MCP schema。

## 呼叫方式

### Python API

```python
from e2m2e.api import Facade

facade = Facade()
result = facade.valid_ranges()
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

文件站依任務組織，涵蓋安裝、軌道設計、傳播、轉移、軌道庫、分區、座標轉換和疑難排解：

```bash
make docs
```

架構決策見 [docs/adr/](docs/adr/)，術語見 [GLOSSARY.md](GLOSSARY.md)。原始碼閱讀可以從 [倉庫導讀](docs/guide/concepts.md) 開始。

倉庫中的分層關係是：`e2m2e/data/` 提供常數和核心資料，Rust crates 承擔數值路徑，`e2m2e/algorithm/` 編排領域問題，`e2m2e/api/` 提供呼叫邊界。`e2m2e/mbse/` 是獨立的系統工程模型子系統。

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

授權為 Apache License 2.0，條款見 [LICENSE](LICENSE)。`crates/e2m2e-levelset` 及其編譯輸出另受其中聲明的 ACM 非商業授權約束，第三方元件見 [NOTICE](NOTICE)。

如果 e2m2e 對你的研究有幫助，請引用：

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Transfer Orbit Design Library},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

概念背景可參考同作者維護的[地月空間入門指南](https://cislunarspace.cn)。
