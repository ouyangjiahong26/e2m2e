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
[![cislunarspace.cn](https://img.shields.io/badge/cislunarspace.cn-%E3%82%AC%E3%82%A4%E3%83%89-16213e)](https://cislunarspace.cn)

e2m2e はシスルナ空間のアルゴリズムツールキットです。CR3BP のミッション軌道と軌道ファミリ、エフェメリス伝播、トランスファ設計、軌道維持、時空座標変換、軌道カタログ、シスルナ空間の領域解析を扱います。数値計算の多い経路は PyO3 で構築した Rust 拡張 `e2m2e._integrators` が担い、Python 側は問題の構築、アルゴリズムの編成、インタフェース境界を担当します。

呼び出し側はプロセス内で `from e2m2e.api import Facade` を直接使うか、`e2m2e <ツール名>` で CLI を使うか、`e2m2e mcp-serve` 経由で MCP クライアントから同じツール群を使えます。GUI は `e2m2e serve-stdio` の sidecar プロトコルで接続します。四つの呼び出し経路は同じツール一覧を共有します。ツール名と引数モデルは `tool_inventory(Facade())` が正であり、MCP スキーマと CLI 引数はどちらもリクエストモデルから生成されます。呼び出し経路ごとの設定は[呼び出し方法](#呼び出し方法)にあります。

着手前に背景を補うには、同じ作者が維持する中国語の知識ベース[シスルナ空間入門ガイド](https://cislunarspace.cn)を参照してください。空間の範囲と環境の特徴から始まり、軌道ファミリとトランスファ設計へ進み、中国語と英語の対訳[用語辞典](https://cislunarspace.cn/glossary/)も収録しています。

## インストール

wheel は公開 PyPI に公開しており、wheel のみで sdist は配布しません。

```bash
uv pip install e2m2e
```

対応プラットフォームは linux x86_64 と windows x86_64 で、Linux の wheel は glibc 2.35 以上を要求します。リリース手順とプラットフォームの対応表は [docs/release.rst](docs/release.rst) にあります。

ソースからの開発:

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` は Python の依存関係を同期し、CSPICE とエフェメリスカーネルを取得し、maturin で Rust 拡張をビルドします。

<details>
  <summary>Windows で make を導入する</summary>
  Windows は既定で `make` を提供しません。[Scoop](https://scoop.sh/) で導入でき、PowerShell で順に実行します。

  ```powershell
  Set-ExecutionPolicy RemoteSigned -Scope CurrentUser
  irm get.scoop.sh | iex
  scoop install make
  ```
</details>

SPICE のエフェメリスカーネルはパッケージに同梱しません。既定のカーネルは [cislunarspace/e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) の `kernels/v2` パッケージにあり、匿名で取得できます。アセットは引き続き Jihulab に置かれ、ソースリポジトリを GitHub へ移してもアセットのアドレスは変わりません。`make dev` は `kernels/` へ自動取得します。リリース版を導入した場合は、必要なカーネルファイルをそのパッケージレジストリから任意のディレクトリへ取得し、`SPICE_KERNEL_DIR` でそのディレクトリを指します。純粋な CR3BP のファミリ生成と領域解析にカーネルは不要で、エフェメリスを使う設計、伝播、座標変換には必要です。

## クイックスタート

シスルナ空間の L2 Halo 軌道を設計します。振幅 30000 km、7 日間の伝播です。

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

`design_orbit` は `DesignOrbitResponse` を返します。`status` は収束状態、`initial_state` は元期の GCRS 慣性系状態で、単位は km と km/s であり、エフェメリス補正後の最初のノードを取ります。`states` と `times` は無次元の会合座標系の参照軌道です。`ephemeris` は公称エフェメリスデータで、GCRS の位置、速度、会合座標系の各フィールドを含みます。長い弧が必要なときは `duration` を増やします。この例には SPICE カーネルが必要で、取得方法はインストールの節にあります。

## 提供範囲

e2m2e は一つのツール群を三つのクラスに分けて提供します。ミッション級の入口 `Facade`、軌道カタログ `Catalog`、領域解析 `Spatiography` です。プロセス内 API、CLI、MCP、GUI sidecar はこのツール群を共有します。以下ではクラスごとに説明し、完全な一覧と引数は `tool_inventory(Facade())` が正です。

### ミッション級ツール（Facade）

- `design_orbit`: ミッション軌道の設計。`orbit_type` は `dro`、`direct_prograde_orbit`、`low_lunar_orbit`、`nrho`、`halo`、`lyapunov`、`lissajous`、`axial`、`vertical`、`resonant_orbit`、`elliptical_lunar_frozen_orbit` を扱い、L4 と L5 の三角平衡点については `l4`、`l5` とその `short_period_orbit`、`long_period_orbit`、`horseshoe` の細分を含み、さらに地球近傍の三種 `low_earth_orbit`、`medium_earth_orbit`、`highly_elliptical_orbit` を含みます。微分修正、多重打撃法、継続法を備え、CR3BP の初期推定からエフェメリス補正を経て高精度伝播までを一つの流れで処理します。L4 と L5 の `l4`、`l5` は三周波リサージュ軌道で、面内振幅を均等配分の約束で短周期と長周期の二つのモードに分けます。面内振幅の包絡は `l4` が (0, 100000] km、`l5` が (0, 95000] km です。例は `examples/main_triangular_lissajous.py` にあります。
- `control_orbit`: 軌道維持のモンテカルロシミュレーション。特徴点、目標点厳密、目標点緩和の三つの制御則に加え、軌道決定と推力誤差のシミュレーション、姿勢スラスタを組み合わせた角運動量管理を扱います。公称軌道はカタログの記録かエフェメリスオブジェクトから接続でき、インタフェースは `NominalOrbit` のような等間隔の状態表だけを要求します。Floquet モードの基礎解系と射影因子の事前計算は本リポジトリの範囲外で、理由は [.out-of-scope/nominal-orbit-floquet-precompute.md](.out-of-scope/nominal-orbit-floquet-precompute.md) にあります。
- `transfer_design`: トランスファ軌道の設計で、インパルス、低エネルギー、低推力、グリッド探索の四種類を扱います。インパルス類には Lambert 解法と porkchop 走査、Lawden 主ベクトルによる多インパルス最適化、直接ホーマン遷移が含まれます。低エネルギー類には月重力アシスト、弱安定境界の弾道捕捉、不変多様体とポアンカレ断面の接続が含まれます。低推力類は Q-law の初期推定に打撃法か配点法を組み合わせます。グリッド探索と非線形計画の二段構えは Rust 側で Rayon により並列実行します。
- `mission_architecture_search`: 惑星間の多重重力アシスト（MGA）グリッド探索。各レグは Lambert で解き、アシスト点は無推力フライバイの等モジュラス条件と近点制約でふるい分け、太陽中心の Tisserand パラメータで診断し、上位 N 件の候補を返します。
- `low_thrust_preliminary`: 低推力トランスファの予備設計。Sims-Flanagan の多段中間インパルス直接法で NLP を構築し、SLSQP で解いて全解析ヤコビアンを与えます。後端は二体 conic とエフェメリス n 体の二段階です。
- `orbit_propagation`: 軌道伝播。Rust の積分カーネルが状態遷移行列の伝播と終端イベント検出を支えます。
- `spacetime_transform`: 時空座標変換。J2000、ITRF93（SPICE の高精度版）、IAU 2006、GMAT 互換の独自 ITRF、VNB と LVLH の動的座標軸を扱います。TDT+GCRS と TDB+EBCRS の時空同時変換も r2s2 後端で扱い、相対論項を含みます。
- `valid_ranges`: `design_orbit` とファミリ生成について、条件ごとの有効な引数範囲と離散選択肢を返します。値域はパッケージの版ごとに固定されます。

### 軌道カタログ（Catalog）

軌道カタログは `records/*.json + *.npz` を情報源とし、`catalog.db` は再構築できる索引にすぎません。

- `orbit_family_generation`: 軌道ファミリの生成で、`halo`、`nrho`、`axial`、`lyapunov`、`vertical`、`lissajous`、`short_period_orbit`、`long_period_orbit`、`horseshoe`、`dro`、`direct_prograde_orbit`、`low_lunar_orbit`、`resonant_orbit`、周期倍化の `figure_eight` と `ring` を扱います。`lissajous` は L4 と L5 で面外振幅を固定し、面内振幅を (0, 40000] km の包絡で走査します。カタログを有効にするとメンバーごとに登録し、`family_id` でファミリ全体を取り出せます。リポジトリに同梱する基準データは `baseline-lissajous-l4` と `baseline-lissajous-l5` で、ファミリ生成の振幅包絡と基準データの取り込みはドキュメントサイトのミッション軌道全工程ページの L4/L5 小節にあります。
- `catalog_query`: 多次元の絞り込み検索で、要約一覧を返します。
- `catalog_get`: `record_id` で完全な記録を取得し、配列区間とリクエストのスナップショットを含みます。
- `catalog_tag`: 教育用ラベルを書き込み、既存のラベルを丸ごと置き換えます。
- `catalog_export`: 検索結果の部分集合をまとめて書き出し、書き出したパッケージはそのままカタログとして開けます。
- `catalog_terminology`: 分類ラベルの凡例、`orbit_family` と `transfer_type` の閉値集合を返します。引数はありません。
- `catalog_delete`: `record_id` で記録を削除します。取り消せません。
- `catalog_sweep`: 引数空間を一括走査して登録し、Jacobi エネルギー窓、振幅と近月点高度のグリッドを扱います。月中心のファミリ `direct_prograde_orbit` には平衡点の次元がありません。

### 領域解析（Spatiography）

- `spatiography_scales`: 領域の解析スケールを計算します。
- `spatiography_classify`: 五領域の分類。
- `spatiography_interval_classify`: 不確かさを持つ区間化された五領域分類で、可能領域と確定領域の二つのラベルを返します。
- `spatiography_boundaries`: 領域境界の幾何。
- `spatiography_resonance_atlas`: 共鳴アトラス。
- `spatiography_dynamical_map`: 六領域二層の運命図。

### 数値カーネルと SPICE

この層は全ツールが共有します。

- Rust の積分カーネル: 一段 RK（PD45、PD78、RK89）、Adams 多段法、Störmer-Cowell の二次積分。状態遷移行列の伝播とイベント検出を支え、イベントの意味は terminal と direction を含みます。
- 力学モデル: 高速設計向けの CR3BP、SPICE による高精度外挿のエフェメリス N 体、太陽の解析摂動を含む BCR4BP、および三者間の変換。
- 高精度の力モデル: 質点と第三体の重力、固体潮を含む球面調和重力場、ECOM 9 係数の太陽輻射圧、大気抵抗、太陽輻射圧、連続推力。
- SPICE のエフェメリスと時刻管理: カーネルの読み込み、UTC、TDB、TAI の時間尺度、天体状態と座標系回転の照会。

## 呼び出し方法

プロセス内の呼び出しはクイックスタートを参照してください。CLI では各ツールが一つのサブコマンドに対応し、ツール名のアンダースコアはハイフンになります。例えば `e2m2e design-orbit --help` です。

MCP には任意依存が必要です。

```bash
uv pip install "e2m2e[mcp]"
```

MCP クライアントの `mcpServers` 設定にサーバーを登録します。以下は一例です。`command` は e2m2e を導入した環境の `e2m2e` 実行ファイルを指します。`cwd` をリポジトリのルートにすると、サーバーは `kernels/` のエフェメリスカーネルを見つけられます。カーネルが別の場所にある場合は `env` で `SPICE_KERNEL_DIR` を設定します。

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

設定が済むと、クライアントから自然言語で作業を依頼できます。例えば次のとおりです。

> L2 の南側 NRHO を設計してください。近月点高度は 3000 km です。

## ドキュメント

ドキュメントは作業単位で構成し、インストールと最初の軌道から設計、伝播、保持、トランスファ、カタログ、領域、座標、トラブルシューティングへ 1 ページずつ進みます。リファレンス層は `scripts/gen_docs.py` がソースの docstring とフィールド記述から生成します。サイトは現時点で公開しておらず、ローカルでビルドして `public/` で確認します。

```bash
make docs
```

`make docs` は `docs/package-lock.json` で固定した Node 依存でビルドし、生成物を `public/` に置きます。ドキュメントのビルドにプロジェクト本体、Rust、SPICE の導入は不要で、CI の `docs-check` が PR ごとに同じコマンドを実行します。

設計判断の記録は [docs/adr/](docs/adr/) にあります。ADR 0043 以降は中国語で書き、それ以前の項目は英語の履歴資料です。インタフェースのフィールドの正はリクエストモデルとレスポンスモデルのフィールド記述にあり、CLI の `--help` と MCP スキーマは同じ出所から生成されます。

### 関連サイト

<a href="https://cislunarspace.cn"><picture><source media="(prefers-color-scheme: dark)" srcset="assets/cislunarspace-dark.png"><img src="assets/cislunarspace.png" alt="cislunarspace.cn" width="120"></picture></a>

[シスルナ空間入門ガイド](https://cislunarspace.cn) はシスルナ空間の概念、軌道ファミリ、実務を収録し、項目を中国語と英語の対訳で整理しています。

## リポジトリの案内

この節では `design_orbit` の 1 回の呼び出しが通るモジュールを順に示し、ソースを読むときの手がかりにします。層ごとの責務と依存の向きは [AGENTS.md](AGENTS.md) の Architecture & Data Flow の節にあります。

`Facade.design_orbit` は `e2m2e/api/facade.py` にあり、まず `e2m2e/api/models/design.py` のリクエストモデルで引数を検証して既定値を補い、次に `e2m2e/algorithm/design/design_orbit.py` へ入り `orbit_type` で分岐します。CR3BP のファミリを例にすると、`e2m2e/algorithm/family/orbits` がファミリを選んで初期推定を与え、`e2m2e/algorithm/dynamics` が会合座標系の力学と平衡点を構築し、`e2m2e/algorithm/coordinate/synodic_j2000.py` が打撃法のノードを J2000 へ回転し、`e2m2e/algorithm/forces` が摂動の切り替えに従って力モデルを組み立てます。Halo や NRHO のような不安定なファミリは区間打撃法、DRO のような安定軌道は多重打撃法を使い、修正手法はリクエストモデルがファミリごとに正規化します。

打撃法と積分は `e2m2e/integrators.py` から Rust 拡張へ入り、実装は `crates/e2m2e-integrators` にあり、力モデルと状態遷移行列は `crates/e2m2e-forces` にあります。定数は `e2m2e/data/constants/constants.toml` から、エフェメリスは `e2m2e/data/kernels` が読み込む SPICE カーネルから取り、打撃法の間は事前サンプリング表を使います。結果はインタフェース層に戻り `DesignOrbitResponse` に組み立てられます。カタログを有効にすると `e2m2e/api/catalog_ingest.py` の `build_design_record` が記録を作り、`Facade.design_orbit` が `Catalog.auto_ingest` 経由で登録し、記録は `catalog_dir`（`Config` か `E2M2E_CATALOG_DIR`）が指すディレクトリへ書かれます。未設定なら `CATALOG_NOT_CONFIGURED` を報告します。

## 開発と検証

開発環境は `make dev` で構築します。対話的な調査や性能の基準取りには `make dev-release` を使います。

```bash
make test    # Rust ワークスペースと Python の全テスト
make check   # 整形、lint、型、アーキテクチャの検査
```

## コントリビューション

[CONTRIBUTING.md](CONTRIBUTING.md) を参照してください。Issue と PR のテンプレート、ラベル、状態の流れ、本文の書き方はすべてそこにあります。

## 引用

e2m2e が研究の役に立った場合は次のように引用してください。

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

## ライセンス

Apache License 2.0 で、条項は [LICENSE](LICENSE) にあります。例外は `crates/e2m2e-levelset` で、ToolboxLS から派生し ACM の非商用ライセンスで提供され、その crate のビルド出力を含む wheel も同じ条項に縛られます。第三者の構成要素はそれぞれのライセンスに従い、告知は [NOTICE](NOTICE) にあります。2026-11-04 より前に公開した 3.1.11 から 5.9.11 までの版は、公開時の Apache 2.0 のままです。
