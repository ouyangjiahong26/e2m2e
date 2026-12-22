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

e2m2e は、シスルナ空間のさまざまなタスクに必要なアルゴリズムを備えるシスルナ空間ツールセットです。シスルナ空間で行うタスクに必要なアルゴリズムと機能は、すべて e2m2e で見つけてタスクごとに組み合わせることができ、安定し、高い忠実度で実装されています。

公開入口はタスクと機能ごとに独立しています。軌道設計には `design_orbit`、軌道伝播には `orbit_propagation`、軌道維持には `control_orbit`、時空変換には `TimeFrameSystem`、軌道カタログには `Catalog` を使用します。同じツール群は CLI、MCP、GUI sidecar からも使えます。四つの入口は同じツール一覧とリクエストモデルを共有するため、引数の説明を別々に維持する必要はありません。

## 適用範囲

Python プログラム、コマンドライン、MCP クライアントからシスルナ空間のタスクに必要なアルゴリズムを呼び出す開発者を対象とします。主な機能は次のとおりです。

- CR3BP の軌道設計と軌道ファミリの生成。Halo、NRHO、DRO、Lyapunov、Lissajous、低月軌道、地球近傍軌道の各タイプを含みます。
- エフェメリス補正、軌道伝播、状態遷移行列、イベント検出、高精度の力モデル。
- シスルナおよび地心のトランスファ設計。Lambert、ホーマン、月重力アシスト、弱安定境界、パッチドコニック、連続低推力を扱います。
- 軌道維持のシミュレーション、時空座標変換、軌道カタログ。

シスルナ空間の区分分析、HJB とレベルセットのツールチェーン、惑星間の重力アシストと低推力予備設計は、それぞれ独立したリポジトリ [e2m2e-spatiography](https://github.com/ouyangjiahong26/e2m2e-spatiography)、[e2m2e-hjb](https://github.com/ouyangjiahong26/e2m2e-hjb)、[e2m2e-interplanetary](https://github.com/ouyangjiahong26/e2m2e-interplanetary) で維持されています。

e2m2e のサポート対象の利用方法では、インストールガイドに従って SPICE カーネルを先に用意する必要があります。

## インストール

リリースは wheel のみを提供し、sdist は配布しません。公開 PyPI からインストールします。

```bash
uv pip install e2m2e
```

現在の公開 wheel は linux x86_64 と windows x86_64 に対応します。Linux の wheel は glibc 2.35 以上を要求し、Python 3.10 の abi3 インタフェースで Python 3.10 から 3.13 までを覆います。プラットフォームの対応表とリリース手順は [docs/release.rst](docs/release.rst) にあります。

SPICE カーネルは wheel に同梱しません。初回利用前に [e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) から必ず取得し、次のように設定します。

```bash
export SPICE_KERNEL_DIR=/path/to/kernels
```

ソースから開発する場合は次のとおりです。

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` は Python の依存関係、CSPICE、必須の SPICE カーネル、Rust 拡張を準備します。カーネルの取得に失敗するとコマンドは中止します。Windows では `make` を先に導入します。例えば Scoop を使います。

```powershell
scoop install make
```

## クイックスタート

次の呼び出しはシスルナ空間の L2 Halo 軌道を設計し、7 日間伝播します。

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

`initial_state` は要求した元期におけるエフェメリス補正後の GCRS 状態で、単位は km と km/s です。応答モデルの全体、引数の範囲、失敗状態はドキュメントサイトのリファレンスページにあります。

## タスク別のツール選択

| タスク | 入口 |
| --- | --- |
| 単一軌道の設計 | `design_orbit` |
| 軌道ファミリの生成、走査、照会 | `design_orbit`、`Catalog.catalog_query` |
| 軌道伝播 | `orbit_propagation` |
| トランスファ設計 | `design_orbit` |
| 多体軌道最適化 | `optimize_trajectory` |
| 軌道維持 | `control_orbit` |
| 座標と時空の変換 | `TimeFrameSystem` |

完全なツール一覧は `tool_inventory(default_tool_providers())` が生成します。呼び出し側で固定の一覧を複製しないでください。ツールのリクエストモデルは CLI のヘルプと MCP スキーマの両方を生成します。

## 呼び出し方法

### Python API

```python
from e2m2e.api import valid_ranges

result = valid_ranges()
print(result.status.name)
```

### CLI

ツール名のアンダースコアはハイフンになります。

```bash
e2m2e design-orbit --help
e2m2e orbit-propagation --help
```

### MCP

MCP の任意依存をインストールします。

```bash
uv pip install "e2m2e[mcp]"
e2m2e mcp-serve
```

`e2m2e mcp-serve` を MCP クライアントの stdio サーバーとして登録します。長いタスクは独立した worker プロセスで実行し、取り消すときはそのプロセスを終了します。

### GUI sidecar

stdio sidecar が必要なときは次のコマンドを実行します。

```bash
e2m2e serve-stdio
```

sidecar は MCP と CLI と同じツールメタデータとテキストエンベロープを使います。大きな配列はリポジトリ共通の `E2M2` フレーム形式で転送します。

## ドキュメントとソース配置

ドキュメントサイトはタスク単位で構成し、インストール、軌道設計、伝播、トランスファ、軌道カタログ、座標変換、トラブルシューティングを扱います。

```bash
make docs
```

アーキテクチャ規約は [docs/conventions.md](docs/conventions.md)、用語は [GLOSSARY.md](GLOSSARY.md) にあります。ソースを読み始めるには[リポジトリの案内](docs/guide/concepts.md)が役立ちます。

リポジトリの層は次のとおりです。`e2m2e/data/` が定数とカーネルデータを提供し、Rust の crate が数値計算の経路を担い、`e2m2e/algorithm/` が領域の問題を編成し、`e2m2e/api/` が呼び出し境界を定めます。

## 開発と検証

```bash
make dev
make test-python
make test-rust
make check
```

`uv sync` をそのまま実行しないでください。プロジェクトの Python コマンドは `uv run --no-sync` を使います。開発コマンド、テストのマーカー、アーキテクチャの検査は [AGENTS.md](AGENTS.md) にあります。

## コントリビューション、リリース、ライセンス

貢献の手順は [CONTRIBUTING.md](CONTRIBUTING.md) にあります。リリースノートのソースファイルと今後のテンプレートは [docs/releases/](docs/releases/) にあります。

ライセンスは Apache License 2.0 で、条項は [LICENSE](LICENSE) にあります。第三者の構成要素は [NOTICE](NOTICE) にあります。

e2m2e が研究の役に立った場合は次のように引用してください。

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Cislunar Toolset},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

概念の背景には、同じ作者が維持する[シスルナ空間入門ガイド](https://cislunarspace.cn)を参照してください。
