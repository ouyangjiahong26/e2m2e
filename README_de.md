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
[![cislunarspace.cn](https://img.shields.io/badge/cislunarspace.cn-Leitfaden-16213e)](https://cislunarspace.cn)

e2m2e ist ein Algorithmus-Werkzeugkasten für den zislunaren Raum. Er führt die Aufgabensteuerung in Python, die numerische Berechnung in Rust und die Ephemeridendaten von SPICE hinter einer Schnittstelle zusammen, für Bahnauslegung, Propagation, Transfers, Bahnregelung, Koordinatentransformationen, den Orbitkatalog und die Bereichsanalyse des zislunaren Raums.

Der Haupteinstieg ist `Facade`. Dieselben Werkzeuge stehen über CLI, MCP und GUI-Sidecar bereit. Alle vier Einstiege teilen eine Werkzeugliste und einen Satz Anforderungsmodelle, daher werden die Parameterbeschreibungen nicht getrennt gepflegt.

## Einsatzbereich

Für Entwickler, die Algorithmen für zislunare Bahnen aus einem Python-Programm, der Kommandozeile oder einem MCP-Client brauchen. Die wichtigsten Fähigkeiten:

- Bahnauslegung und Erzeugung von Bahnfamilien in CR3BP, einschließlich Halo, NRHO, DRO, Lyapunov, Lissajous, niedrigen Mondbahnen und erdnahen Bahntypen.
- Ephemeridenkorrektur, Bahnpropagation, Zustandsübergangsmatrizen, Ereigniserkennung und Kraftmodelle hoher Genauigkeit.
- Lambert, Transfers mit niedriger Energie, Vorentwurf mit niedrigem Schub, MGA-Gitternetzsuche und Verfeinerung von Transferketten.
- Simulation der Bahnregelung, Raum-Zeit-Koordinatentransformationen, Orbitkatalog und Bereichsanalyse des zislunaren Raums.

Alle öffentlichen Funktionen von e2m2e setzen vorab installierte SPICE-Kernel voraus. Es gibt keinen Betrieb ohne Kernel.

## Installation

Veröffentlicht werden nur Wheels, kein sdist. Installation vom öffentlichen PyPI:

```bash
uv pip install e2m2e
```

Die aktuellen öffentlichen Wheels unterstützen linux x86_64 und windows x86_64. Linux-Wheels verlangen glibc 2.35 oder neuer und nutzen die abi3-Schnittstelle von Python 3.10 für Python 3.10 bis 3.13. Plattformmatrix und Freigabeverfahren stehen in [docs/release.rst](docs/release.rst).

SPICE-Kernel sind nicht im Wheel enthalten. Sie müssen die Kernel vor der ersten Nutzung aus [e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) herunterladen und setzen:

```bash
export SPICE_KERNEL_DIR=/path/to/kernels
```

Entwicklung aus dem Quellcode:

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` bereitet Python-Abhängigkeiten, CSPICE, die erforderlichen SPICE-Kernel und die Rust-Erweiterung vor. Scheitert der Kernel-Download, bricht der Befehl ab. Unter Windows braucht es `make`, etwa aus Scoop:

```powershell
scoop install make
```

## Schnellstart

Der folgende Aufruf legt eine zislunare Halo-Bahn bei L2 aus und propagiert sie über 7 Tage:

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

`initial_state` ist der ephemeridenkorrigierte GCRS-Zustand zur angeforderten Epoche, in km und km/s. Die Referenzseiten der Dokumentationsseite beschreiben das vollständige Antwortmodell, die zulässigen Bereiche und die Fehlerzustände.

## Werkzeug nach Aufgabe wählen

| Aufgabe | Einstieg |
| --- | --- |
| Eine Bahn auslegen | `Facade.design_orbit` |
| Bahnfamilien erzeugen und abfragen | `Catalog.orbit_family_generation`, `Catalog.catalog_query` |
| Eine Bahn propagieren | `Facade.orbit_propagation` |
| Einen Transfer auslegen | `Facade.transfer_design`, `Facade.low_thrust_preliminary` |
| Bahnregelung simulieren | `Facade.control_orbit` |
| Koordinaten und Zeit transformieren | `Facade.spacetime_transform` |
| Zislunare Bereiche analysieren | `Spatiography` |

Die vollständige Werkzeugliste erzeugt `tool_inventory(Facade())`. Aufrufer sollen keine zweite feste Liste pflegen. Dieselben Anforderungsmodelle erzeugen die CLI-Hilfe und das MCP-Schema.

## Werkzeuge aufrufen

### Python API

```python
from e2m2e.api import Facade

facade = Facade()
result = facade.valid_ranges()
```

### CLI

Unterstriche in Werkzeugnamen werden zu Bindestrichen:

```bash
e2m2e design-orbit --help
e2m2e orbit-propagation --help
```

### MCP

Installieren Sie die optionalen MCP-Abhängigkeiten:

```bash
uv pip install "e2m2e[mcp]"
e2m2e mcp-serve
```

Registrieren Sie `e2m2e mcp-serve` als stdio-Server im MCP-Client. Lange Aufgaben laufen in einem eigenen Worker-Prozess und werden durch Beenden dieses Prozesses abgebrochen.

### GUI sidecar

Für das stdio-Sidecar führen Sie aus:

```bash
e2m2e serve-stdio
```

Sidecar, MCP und CLI nutzen dieselben Werkzeugmetadaten und denselben textuellen Umschlag. Große Arrays laufen im gemeinsamen `E2M2`-Rahmenformat des Repositorys.

## Dokumentation und Quellaufbau

Die Dokumentationsseite ist nach Aufgaben gegliedert und behandelt Installation, Bahnauslegung, Propagation, Transfers, Kataloge, Bereichsanalyse, Koordinatentransformationen und Fehlersuche:

```bash
make docs
```

Architekturentscheidungen stehen in [docs/adr/](docs/adr/), Fachbegriffe in [GLOSSARY.md](GLOSSARY.md). Für den Einstieg in den Quellcode eignet sich die [Repository-Tour](docs/guide/concepts.md).

Die Schichten sind: `e2m2e/data/` liefert Konstanten und Kernel-Daten, die Rust-Crates tragen die numerischen Pfade, `e2m2e/algorithm/` orchestriert Fachprobleme und `e2m2e/api/` bildet die Aufrufergrenze. `e2m2e/mbse/` ist ein eigenständiges Teilsystem für Systemmodellierung.

## Entwicklung und Prüfungen

```bash
make dev
make test-python
make test-rust
make check
```

Führen Sie `uv sync` nicht ohne Optionen aus. Die Python-Befehle des Projekts nutzen `uv run --no-sync`. Entwicklungsbefehle, Testmarker und Architekturprüfungen stehen in [AGENTS.md](AGENTS.md).

## Beiträge, Veröffentlichungen und Lizenz

Die Beitragsregeln stehen in [CONTRIBUTING.md](CONTRIBUTING.md). Quellen der Versionshinweise und die künftige Vorlage liegen in [docs/releases/](docs/releases/).

Das Projekt steht unter Apache License 2.0, die Bedingungen in [LICENSE](LICENSE). `crates/e2m2e-levelset` und seine Buildausgabe unterliegen zusätzlich der dort genannten nichtkommerziellen ACM-Lizenz. Hinweise zu Drittkomponenten stehen in [NOTICE](NOTICE).

Wenn e2m2e Ihre Forschung unterstützt, zitieren Sie es bitte:

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Transfer Orbit Design Library},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

Hintergrund bietet der [Leitfaden zum zislunaren Raum](https://cislunarspace.cn), den derselbe Autor pflegt.
