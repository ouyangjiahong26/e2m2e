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

e2m2e ist ein Werkzeugkasten für den zislunaren Raum, der die für Aufgaben im zislunaren Raum benötigten Algorithmen bereitstellt. Welche Aufgabe auch im zislunaren Raum ansteht, die dafür nötigen Algorithmen und Fähigkeiten sind in e2m2e zu finden und lassen sich aufgabenbezogen kombinieren, stabil und mit hoher Genauigkeit umgesetzt.

Die öffentliche API ist nach Aufgaben und Fähigkeiten gegliedert: `design_orbit` für die Orbitauslegung, `orbit_propagation` für die Propagation, `control_orbit` für die Bahnregelung, `TimeFrameSystem` für die Transformation von Zeit und Bezugssystem und `Catalog` für den Orbitkatalog. Dieselben Werkzeuge stehen über CLI, MCP und GUI-Sidecar bereit. Alle vier Einstiege teilen eine Werkzeugliste und einen Satz Anforderungsmodelle, daher werden die Parameterbeschreibungen nicht getrennt gepflegt.

## Einsatzbereich

Für Entwickler, die Algorithmen für Aufgaben im zislunaren Raum aus einem Python-Programm, der Kommandozeile oder einem MCP-Client brauchen. Die wichtigsten Fähigkeiten:

- Bahnauslegung und Erzeugung von Bahnfamilien in CR3BP, einschließlich Halo, NRHO, DRO, Lyapunov, Lissajous, niedrigen Mondbahnen und erdnahen Bahntypen.
- Ephemeridenkorrektur, Bahnpropagation, Zustandsübergangsmatrizen, Ereigniserkennung und Kraftmodelle hoher Genauigkeit.
- Transferauslegung im zislunaren und geozentrischen Raum: Lambert, Hohmann, Mond-Schwerkraftunterstützung, schwach stabile Grenze, Patched-Conic und kontinuierlicher Niedrigschub.
- Simulation der Bahnregelung, Raum-Zeit-Koordinatentransformationen und Orbitkatalog.

Die Partitionierungsanalyse des zislunaren Raums, die HJB- und Level-Set-Toolchain sowie interplanetare Schwerkraftunterstützungen und die Vorauslegung mit Niedrigschub werden in getrennten Repositorys gepflegt: [e2m2e-spatiography](https://github.com/ouyangjiahong26/e2m2e-spatiography), [e2m2e-hjb](https://github.com/ouyangjiahong26/e2m2e-hjb) und [e2m2e-interplanetary](https://github.com/ouyangjiahong26/e2m2e-interplanetary).

Die unterstützte Nutzung von e2m2e setzt voraus, dass Sie die SPICE-Kernel gemäß dem Installationsleitfaden vorbereiten.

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

`initial_state` ist der ephemeridenkorrigierte GCRS-Zustand zur angeforderten Epoche, in km und km/s. Die Referenzseiten der Dokumentationsseite beschreiben das vollständige Antwortmodell, die zulässigen Bereiche und die Fehlerzustände.

## Werkzeug nach Aufgabe wählen

| Aufgabe | Einstieg |
| --- | --- |
| Eine Bahn auslegen | `design_orbit` |
| Bahnfamilien erzeugen, durchsuchen und abfragen | `design_orbit`, `Catalog.catalog_query` |
| Eine Bahn propagieren | `orbit_propagation` |
| Einen Transfer auslegen | `design_orbit` |
| Mehrkörper-Trajektorienoptimierung | `optimize_trajectory` |
| Bahnregelung simulieren | `control_orbit` |
| Koordinaten und Zeit transformieren | `TimeFrameSystem` |

Die vollständige Werkzeugliste erzeugt `tool_inventory(default_tool_providers())`. Aufrufer sollen keine zweite feste Liste pflegen. Dieselben Anforderungsmodelle erzeugen die CLI-Hilfe und das MCP-Schema.

## Werkzeuge aufrufen

### Python API

```python
from e2m2e.api import valid_ranges

result = valid_ranges()
print(result.status.name)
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

Die Dokumentationsseite ist nach Aufgaben gegliedert und behandelt Installation, Bahnauslegung, Propagation, Transfers, Kataloge, Koordinatentransformationen und Fehlersuche:

```bash
make docs
```

Architekturkonventionen stehen in [docs/conventions.md](docs/conventions.md), Fachbegriffe in [GLOSSARY.md](GLOSSARY.md). Für den Einstieg in den Quellcode eignet sich die [Repository-Tour](docs/guide/concepts.md).

Die Schichten sind: `e2m2e/data/` liefert Konstanten und Kernel-Daten, die Rust-Crates tragen die numerischen Pfade, `e2m2e/algorithm/` orchestriert Fachprobleme und `e2m2e/api/` bildet die Aufrufergrenze.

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

Das Projekt steht unter Apache License 2.0, die Bedingungen in [LICENSE](LICENSE). Hinweise zu Drittkomponenten stehen in [NOTICE](NOTICE).

Wenn e2m2e Ihre Forschung unterstützt, zitieren Sie es bitte:

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Cislunar Toolset},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

Hintergrund bietet der [Leitfaden zum zislunaren Raum](https://cislunarspace.cn), den derselbe Autor pflegt.
