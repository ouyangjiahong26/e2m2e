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

e2m2e 是地月空間演算法工具集，涵蓋 CR3BP 任務軌道與軌道族、星曆傳播、轉移設計、軌道保持、時空座標轉換、軌道庫與地月空間分區分析。數值密集的路徑由 Rust 與 PyO3 擴充 `e2m2e._integrators` 承擔，Python 側負責問題建構、演算法編排與介面邊界。

呼叫方可以在行程內用 `from e2m2e.api import Facade` 直接呼叫，也可以用 `e2m2e <工具名>` 走 CLI，或經 `e2m2e mcp-serve` 在 MCP 用戶端裡使用同一套工具。GUI 透過 `e2m2e serve-stdio` 的 sidecar 協定接入。四條呼叫鏈共用同一份工具清單。工具名與參數模型以 `tool_inventory(Facade())` 為準，MCP schema 與 CLI 參數都從請求模型產生。各呼叫鏈的設定見[呼叫方式](#呼叫方式)。

補概念背景可以看同作者維護的中文知識庫[地月空間入門指南](https://cislunarspace.cn)。網站從空間範圍與環境特徵講起，依序進入軌道族與轉移設計，另收一份中英對照的[術語詞典](https://cislunarspace.cn/glossary/)。

## 安裝

wheel 發佈在公開 PyPI，只發 wheel 不發 sdist：

```bash
uv pip install e2m2e
```

支援的平台是 linux x86_64 與 windows x86_64，Linux wheel 要求 glibc 2.35 以上。發版流程與平台矩陣見倉庫內 [docs/release.rst](docs/release.rst)。

從原始碼開發：

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` 同步 Python 相依套件，下載 CSPICE 與星曆核心，並用 maturin 建置 Rust 擴充。

<details>
  <summary>Windows 安裝 make</summary>
  Windows 預設不提供 `make`。可使用 [Scoop](https://scoop.sh/) 安裝，在 PowerShell 中依序執行：

  ```powershell
  Set-ExecutionPolicy RemoteSigned -Scope CurrentUser
  irm get.scoop.sh | iex
  scoop install make
  ```
</details>

SPICE 星曆核心不隨套件散佈，預設核心在 [cislunarspace/e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) 的 `kernels/v2` 套件中，匿名可下載。資產繼續託管在極狐，原始碼倉庫遷到 GitHub 不改變資產位址。`make dev` 會自動下載到 `kernels/`。安裝發行版後，從該套件倉庫下載所需核心檔到任意目錄，再用 `SPICE_KERNEL_DIR` 指向該目錄。純 CR3BP 的族產生與分區分析不需要核心，涉及星曆的設計、傳播與座標轉換需要。

## 快速開始

設計一條地月 L2 Halo 軌道。振幅 30000 km，預報 7 天：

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

`design_orbit` 回傳 `DesignOrbitResponse`。`status` 是收斂狀態，`initial_state` 是曆元 GCRS 慣性系狀態，單位 km、km/s，取星曆修正後的首節點。`states` 與 `times` 才是無因次會合系參考軌道。`ephemeris` 是標稱星曆資料，含 GCRS 位置、速度與會合系欄位。需要更長弧段時增大 `duration`。這個例子需要 SPICE 核心，取得方式見安裝一節。

## 能力範圍

e2m2e 對外提供一套工具，按職責分給三個類別：任務級入口 `Facade`、軌道庫 `Catalog`、分區分析 `Spatiography`。行程內 API、CLI、MCP 與 GUI sidecar 共用這份工具面。以下按類別介紹，完整清單與參數以 `tool_inventory(Facade())` 為準。

### 任務級工具（Facade）

- `design_orbit`：任務軌道設計。`orbit_type` 涵蓋 `dro`、`direct_prograde_orbit`、`low_lunar_orbit`、`nrho`、`halo`、`lyapunov`、`lissajous`、`axial`、`vertical`、`resonant_orbit`、`elliptical_lunar_frozen_orbit`，以及 L4、L5 三角平動點的 `l4`、`l5` 與其 `short_period_orbit`、`long_period_orbit`、`horseshoe` 細分，另有近地三類 `low_earth_orbit`、`medium_earth_orbit`、`highly_elliptical_orbit`。含微分修正、多重打靶與延續，整個流程從 CR3BP 初猜經星曆修正到高精度預報。L4/L5 的 `l4`、`l5` 是三頻李薩如軌道，面內振幅按均分約定拆給短週期與長週期兩個模態，面內振幅包絡 `l4` 為 (0, 100000] km、`l5` 為 (0, 95000] km，範例見 `examples/main_triangular_lissajous.py`。
- `control_orbit`：軌道保持蒙地卡羅模擬。支援特徵點、目標點嚴格、目標點寬鬆三種控制律，以及定軌與推力誤差模擬、角動量管理（姿態發動機聯合控制）。標稱軌道可由軌道庫紀錄或星曆物件接入，介面只保證 `NominalOrbit` 等間距狀態表。Floquet 模態基礎解集與投影因子的預先計算不在本倉庫範圍內，原因見 [.out-of-scope/nominal-orbit-floquet-precompute.md](.out-of-scope/nominal-orbit-floquet-precompute.md)。
- `transfer_design`：轉移軌道設計，涵蓋脈衝、低能量、低推力與網格搜尋四類方法。脈衝類含 Lambert 求解與 porkchop 掃描、Lawden 主向量多脈衝最佳化、霍曼直接轉移。低能量類含月球重力輔助、弱穩定邊界彈道捕獲、不變流形與龐加萊截面拼接。低推力類用 Q-law 初猜加打靶或配點。網格搜尋加非線性規劃的兩步法在 Rust 側用 Rayon 平行。
- `mission_architecture_search`：行星際多借力鏈（MGA）網格搜尋。每個轉移段（leg）用 Lambert 求解，借力點按無動力飛越等模與近心點約束篩選，再用日心 Tisserand 參數診斷，回傳前 N 個候選。
- `low_thrust_preliminary`：低推力轉移預設計。用 Sims-Flanagan 多段中衝量直接法建構 NLP，SLSQP 求解並給出全解析雅可比。後端分二體 conic 與星曆 n 體兩檔。
- `orbit_propagation`：軌道預報。Rust 積分核心支援狀態轉移矩陣傳播與終端事件偵測。
- `spacetime_transform`：時空座標轉換。支援 J2000、ITRF93（SPICE 高精度）、IAU 2006、GMAT 相容的原生 ITRF，以及 VNB、LVLH 動態座標軸。還支援 TDT+GCRS 與 TDB+EBCRS 的時空聯合轉換，後端為 r2s2，含相對論項。
- `valid_ranges`：查詢 `design_orbit` 與族產生在各條件下的合法參數區間與離散選項。值域隨套件版本凍結。

### 軌道庫（Catalog）

軌道庫以 `records/*.json + *.npz` 為事實來源，`catalog.db` 只是可重建索引。

- `orbit_family_generation`：軌道族產生，涵蓋 `halo`、`nrho`、`axial`、`lyapunov`、`vertical`、`lissajous`、`short_period_orbit`、`long_period_orbit`、`horseshoe`、`dro`、`direct_prograde_orbit`、`low_lunar_orbit`、`resonant_orbit` 以及週期倍化的 `figure_eight`、`ring`。`lissajous` 在 L4/L5 上固定面外振幅、掃描面內振幅，包絡 (0, 40000] km。庫開啟時逐成員入庫，可按 `family_id` 整族取回，隨倉庫附帶的基線資料為 `baseline-lissajous-l4` 與 `baseline-lissajous-l5`，族產生的振幅包絡與基線匯入見文件站任務軌道全流程頁的 L4/L5 小節。
- `catalog_query`：多維過濾查詢，回傳摘要清單。
- `catalog_get`：按 `record_id` 取完整紀錄，含陣列段與請求快照。
- `catalog_tag`：寫入教學標籤，整體取代原有標籤。
- `catalog_export`：把查詢子集打包匯出，匯出包可直接作為庫開啟。
- `catalog_terminology`：回傳分類標籤圖例、`orbit_family` 閉值集與 `transfer_type` 閉值集，無參數。
- `catalog_delete`：按 `record_id` 刪除紀錄，不可復原。
- `catalog_sweep`：參數空間批次掃描入庫，支援 Jacobi 能量視窗以及振幅、近月點高度網格。月心族 `direct_prograde_orbit` 不帶平動點維度。

### 分區分析（Spatiography）

- `spatiography_scales`：分區解析尺度計算。
- `spatiography_classify`：五區分類。
- `spatiography_interval_classify`：帶不確定度的區間化五區分類，輸出可能區域與確定區域雙標籤。
- `spatiography_boundaries`：分區邊界幾何。
- `spatiography_resonance_atlas`：共振圖集。
- `spatiography_dynamical_map`：六域兩層宿命圖。

### 數值核心與 SPICE

這一層供全部工具共用。

- Rust 積分器核心：單步 RK（PD45、PD78、RK89）、Adams 多步、Störmer-Cowell 二階積分。支援狀態轉移矩陣傳播與事件偵測，事件語意含 terminal 與 direction。
- 動力學模型：CR3BP（快速設計）、星曆 N 體（SPICE，精確外推）、含太陽解析攝動的 BCR4BP，以及三者之間的轉換。
- 高精度力模型：點質量與第三體重力、球諧重力場（含固體潮）、ECOM 9 係數光壓、大氣阻力、太陽光壓、連續推力。
- SPICE 星曆與時間管理：核心載入、UTC、TDB、TAI 時間尺度、天體狀態與座標框架旋轉查詢。

## 呼叫方式

行程內呼叫見快速開始。CLI 的每個工具對應一個子命令，工具名的底線轉連字號，例如 `e2m2e design-orbit --help`。

MCP 需要安裝選用相依套件：

```bash
uv pip install "e2m2e[mcp]"
```

在 MCP 用戶端的 `mcpServers` 設定中註冊伺服器，下面是一個例子。`command` 指向安裝了 e2m2e 的環境裡的 `e2m2e` 執行檔。`cwd` 指向倉庫根時，伺服器可以找到 `kernels/` 下的星曆核心。核心在別處時，用 `env` 設定 `SPICE_KERNEL_DIR`。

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

設定完成後，可以在用戶端用自然語言發起任務，例如：

> 設計一條南族 L2 NRHO，近月點高度 3000 km。

## 文件

文件按任務組織，從安裝、第一條軌道到設計、傳播、保持、轉移、軌道庫、分區、座標與排錯逐頁展開，參考層由 `scripts/gen_docs.py` 從原始碼 docstring 與欄位描述產生。網站暫不對外發佈，本機建置後在 `public/` 預覽：

```bash
make docs
```

`make docs` 用 `docs/package-lock.json` 固定的 Node 相依套件建置，產生的網站檔在 `public/`。文件建置不需要安裝專案本體、Rust 或 SPICE，CI 的 `docs-check` 在 PR 上跑同一套命令。

設計決策紀錄見 [docs/adr/](docs/adr/)，ADR 0043 起以中文書寫，更早條目為英文歷史存檔。介面欄位的權威描述在請求與回應模型的欄位描述中，CLI `--help` 與 MCP schema 與之同源。

### 相關網站

<a href="https://cislunarspace.cn"><picture><source media="(prefers-color-scheme: dark)" srcset="assets/cislunarspace-dark.png"><img src="assets/cislunarspace.png" alt="cislunarspace.cn" width="120"></picture></a>

[地月空間入門指南](https://cislunarspace.cn) 收錄地月空間的概念、軌道族與工程實踐，詞條按中英對照整理。

## 倉庫導讀

這一節按一次 `design_orbit` 呼叫說明請求依序經過的模組，供讀原始碼時定位檔案。各層職責與相依方向見 [AGENTS.md](AGENTS.md) 的 Architecture & Data Flow 一節。

`Facade.design_orbit` 位於 `e2m2e/api/facade.py`，先用 `e2m2e/api/models/design.py` 的請求模型驗證參數並補預設值，再進入 `e2m2e/algorithm/design/design_orbit.py` 按 `orbit_type` 分派。以 CR3BP 族為例，`e2m2e/algorithm/family/orbits` 選族並給出初猜，`e2m2e/algorithm/dynamics` 建構會合系動力學與平動點，`e2m2e/algorithm/coordinate/synodic_j2000.py` 把打靶節點轉到 J2000，`e2m2e/algorithm/forces` 按攝動開關組裝力模型。Halo、NRHO 等不穩定族走分段打靶，DRO 等穩定軌道走多重打靶，修正方法由請求模型按族正規化。

打靶與積分經 `e2m2e/integrators.py` 進入 Rust 擴充，實作位於 `crates/e2m2e-integrators`，力模型與狀態轉移矩陣在 `crates/e2m2e-forces`。常數來自 `e2m2e/data/constants/constants.toml`，星曆來自 `e2m2e/data/kernels` 載入的 SPICE 核心，打靶期間使用預取樣快取表。結果回到介面層組裝為 `DesignOrbitResponse`。開啟軌道庫時，`e2m2e/api/catalog_ingest.py` 的 `build_design_record` 建構紀錄，`Facade.design_orbit` 經 `Catalog.auto_ingest` 入庫，紀錄寫入 `catalog_dir`（`Config` 或 `E2M2E_CATALOG_DIR`）指定的目錄，未設定時報 `CATALOG_NOT_CONFIGURED`。

## 開發與驗證

開發環境用 `make dev` 建置。互動式探索或效能基準可用 `make dev-release`。

```bash
make test    # Rust workspace 與 Python 全量測試
make check   # 格式、lint、型別與架構檢核
```

## 貢獻

見 [CONTRIBUTING.md](CONTRIBUTING.md)。Issue 與 PR 的範本、標籤、狀態流程與正文寫作約定都在那裡。

## 引用

如果 e2m2e 對你的研究有幫助，請引用：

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

## 授權

Apache License 2.0，條款見 [LICENSE](LICENSE)。例外是 `crates/e2m2e-levelset`：它衍生自 ToolboxLS，按 ACM 非商業授權，含該 crate 編譯輸出的 wheel 同樣受該條款約束。第三方元件按其各自授權，聲明見 [NOTICE](NOTICE)。2026-11-04 之前發佈的 3.1.11 至 5.9.11 版本仍按發佈時的 Apache 2.0 授權。
