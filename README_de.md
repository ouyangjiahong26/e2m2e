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

e2m2e ist ein Algorithmus-Werkzeugkasten für den zislunaren Raum. Er deckt CR3BP-Missionsbahnen und Bahnfamilien, Ephemeridenpropagation, Transferauslegung, Bahnregelung, Raum-Zeit-Koordinatentransformationen, den Orbitkatalog und die Bereichsanalyse des zislunaren Raums ab. Rechenintensive Pfade trägt die Rust-Erweiterung `e2m2e._integrators`, die mit PyO3 gebaut wird, während die Python-Seite Probleme aufbaut, Algorithmen orchestriert und die Schnittstellengrenze festlegt.

Aufrufer arbeiten im Prozess mit `from e2m2e.api import Facade`, nutzen die CLI mit `e2m2e <Werkzeugname>` oder erreichen dieselben Werkzeuge aus einem MCP-Client über `e2m2e mcp-serve`. Eine grafische Oberfläche verbindet sich über das Sidecar-Protokoll von `e2m2e serve-stdio`. Alle vier Aufrufketten teilen eine Werkzeugliste. Werkzeugnamen und Parametermodelle stammen aus `tool_inventory(Facade())`, und sowohl das MCP-Schema als auch die CLI-Argumente werden aus den Anforderungsmodellen erzeugt. Die Konfiguration der einzelnen Aufrufketten steht in [Werkzeuge aufrufen](#werkzeuge-aufrufen).

Für den Hintergrund vor dem Einstieg lohnt die chinesische Wissensbasis [Leitfaden zum zislunaren Raum](https://cislunarspace.cn), die derselbe Autor pflegt. Sie beginnt bei der Ausdehnung des Raums und den Umgebungsbedingungen, geht zu Bahnfamilien und Transferauslegung über und enthält ein zweisprachiges chinesisch-englisches [Glossar](https://cislunarspace.cn/glossary/).

## Installation

Wheels erscheinen auf dem öffentlichen PyPI. Es werden nur Wheels veröffentlicht, kein sdist:

```bash
uv pip install e2m2e
```

Unterstützt werden linux x86_64 und windows x86_64, und Linux-Wheels verlangen glibc 2.35 oder neuer. Freigabeverfahren und Plattformmatrix stehen in [docs/release.rst](docs/release.rst).

Entwicklung aus dem Quellcode:

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` synchronisiert die Python-Abhängigkeiten, lädt CSPICE und die Ephemeridenkerne herunter und baut die Rust-Erweiterung mit maturin.

<details>
  <summary>make unter Windows installieren</summary>
  Windows bringt `make` nicht mit. Installieren Sie es in PowerShell mit [Scoop](https://scoop.sh/):

  ```powershell
  Set-ExecutionPolicy RemoteSigned -Scope CurrentUser
  irm get.scoop.sh | iex
  scoop install make
  ```
</details>

SPICE-Ephemeridenkerne werden nicht mit dem Paket verteilt. Die Standardkerne liegen im Paket `kernels/v2` von [cislunarspace/e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) und sind anonym abrufbar. Die Assets bleiben bei Jihulab, der Umzug des Quellcode-Repositorys zu GitHub ändert ihre Adresse nicht. `make dev` lädt sie nach `kernels/`. Nach der Installation einer Freigabe laden Sie die benötigten Kernessdateien aus dieser Paketregistrierung in ein beliebiges Verzeichnis und zeigen mit `SPICE_KERNEL_DIR` darauf. Reine CR3BP-Familiengenerierung und Bereichsanalyse brauchen keine Kerne, wohl aber Auslegung, Propagation und Koordinatentransformation mit Ephemeriden.

## Schnellstart

Wir legen eine Halo-Bahn um L2 im zislunaren Raum aus. Amplitude 30000 km, Propagation über 7 Tage:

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

`design_orbit` liefert `DesignOrbitResponse`. `status` ist der Konvergenzzustand, und `initial_state` ist der GCRS-Trägheitszustand zur Epoche in km und km/s, genommen am ersten Knoten nach der Ephemeridenkorrektur. `states` und `times` enthalten die dimensionslose Referenzbahn im synodischen System. `ephemeris` enthält die nominalen Ephemeridendaten mit GCRS-Position, Geschwindigkeit und synodischen Feldern. Für einen längeren Bogen erhöhen Sie `duration`. Dieses Beispiel braucht die SPICE-Kerne, der Bezug steht im Abschnitt zur Installation.

## Umfang des Werkzeugkastens

e2m2e bietet eine Werkzeugfläche, nach Zuständigkeit auf drei Klassen verteilt: der Missionseinstieg `Facade`, der Orbitkatalog `Catalog` und die Bereichsanalyse `Spatiography`. Prozess-API, CLI, MCP und das Sidecar der grafischen Oberfläche teilen diese Fläche. Die Abschnitte unten beschreiben die Klassen, die vollständige Liste und ihre Parameter stammen aus `tool_inventory(Facade())`.

### Werkzeuge auf Missionsebene (Facade)

- `design_orbit`: Missionsbahnen auslegen. `orbit_type` umfasst `dro`, `direct_prograde_orbit`, `low_lunar_orbit`, `nrho`, `halo`, `lyapunov`, `lissajous`, `axial`, `vertical`, `resonant_orbit`, `elliptical_lunar_frozen_orbit`, die triangulären Librationspunkte L4 und L5 mit `l4` und `l5` sowie deren Unterteilungen `short_period_orbit`, `long_period_orbit`, `horseshoe`, und außerdem die drei erdnahen Typen `low_earth_orbit`, `medium_earth_orbit`, `highly_elliptical_orbit`. Die Kette umfasst differentielle Korrektur, Mehrfachschuss und Fortsetzung, von der CR3BP-Anfangsschätzung über die Ephemeridenkorrektur bis zur hochgenauen Propagation. `l4` und `l5` sind dreifrequente Lissajous-Bahnen, deren In-Plane-Amplitude nach der Gleichanteil-Konvention auf eine kurzperiodische und eine langperiodische Mode aufgeteilt wird. Die Einhüllende der In-Plane-Amplitude ist (0, 100000] km für `l4` und (0, 95000] km für `l5`. Ein Beispiel steht in `examples/main_triangular_lissajous.py`.
- `control_orbit`: Monte-Carlo-Simulation der Bahnregelung. Unterstützt werden drei Regelgesetze (Merkmalspunkt, strenger Zielpunkt, weicher Zielpunkt) sowie die Simulation von Bahnbestimmungs- und Schubfehlern und die Drehimpulsverwaltung mit gemeinsamer Steuerung der Lageregelungstriebwerke. Die Nominalbahn kann aus einem Katalogdatensatz oder einem Ephemeridenobjekt kommen, die Schnittstelle verlangt nur eine äquidistante Zustandstabelle wie `NominalOrbit`. Die Vorausberechnung der Fundamentalsysteme der Floquet-Moden und der Projektionsfaktoren liegt außerhalb dieses Repositorys, der Grund steht in [.out-of-scope/nominal-orbit-floquet-precompute.md](.out-of-scope/nominal-orbit-floquet-precompute.md).
- `transfer_design`: Transferauslegung mit impulsiven Verfahren, Verfahren niedriger Energie, Niedrigschubverfahren und Gittersuche. Zu den impulsiven Verfahren gehören Lambert-Lösungen mit Porkchop-Scans, Mehrfachimpulsoptimierung mit dem Hauptvektor nach Lawden und direkte Hohmann-Transfers. Zu den Verfahren niedriger Energie gehören Mond-Gravitationsassistenz, ballistischer Einfang an der Grenze schwacher Stabilität sowie die Verkettung invarianter Mannigfaltigkeiten und Poincaré-Schnitte. Die Niedrigschubverfahren nutzen eine Q-law-Anfangsschätzung mit Schuss- oder Kollokationsverfahren. Das zweistufige Verfahren aus Gittersuche und nichtlinearer Programmierung läuft auf der Rust-Seite parallel mit Rayon.
- `mission_architecture_search`: Gittersuche interplanetarer Ketten mit mehreren Gravitationsassistenzmanövern (MGA). Jedes Segment wird mit Lambert gelöst, Assistenzpunkte werden über die Gleichmodulbedingung des antriebslosen Vorbeiflugs und Perizentrumsbedingungen gefiltert, danach werden die Kandidaten mit dem heliozentrischen Tisserand-Parameter bewertet. Die ersten N Kandidaten werden zurückgegeben.
- `low_thrust_preliminary`: Vorentwurf von Niedrigschubtransfers. Ein direktes Verfahren nach Sims-Flanagan mit segmentierten mittleren Impulsen baut das nichtlineare Programm auf, SLSQP löst es und liefert eine vollständig analytische Jacobi-Matrix. Der Rechenkern bietet eine konische Zweikörperstufe und eine ephemeridenbasierte n-Körperstufe.
- `orbit_propagation`: Bahnpropagation. Der Rust-Integrationskern unterstützt die Propagation der Zustandsübergangsmatrix und die Erkennung terminaler Ereignisse.
- `spacetime_transform`: Raum-Zeit-Koordinatentransformationen. Unterstützt werden J2000, ITRF93 (hochgenau mit SPICE), IAU 2006, ein GMAT-kompatibles eigenes ITRF sowie die dynamischen Achsen VNB und LVLH. Ebenso werden gekoppelte Transformationen für TDT+GCRS und TDB+EBCRS auf dem r2s2-Kern unterstützt, relativistische Terme eingeschlossen.
- `valid_ranges`: zulässige Parameterbereiche und diskrete Optionen von `design_orbit` und der Familiengenerierung unter den jeweiligen Bedingungen. Die Wertebereiche sind je Paketversion festgeschrieben.

### Orbitkatalog (Catalog)

Der Katalog nimmt `records/*.json + *.npz` als Quelle der Wahrheit, `catalog.db` ist nur ein wiederaufbaubarer Index.

- `orbit_family_generation`: Familiengenerierung für `halo`, `nrho`, `axial`, `lyapunov`, `vertical`, `lissajous`, `short_period_orbit`, `long_period_orbit`, `horseshoe`, `dro`, `direct_prograde_orbit`, `low_lunar_orbit`, `resonant_orbit` sowie die periodenverdoppelnden Familien `figure_eight` und `ring`. Für `lissajous` auf L4 und L5 wird die Außer-Ebene-Amplitude festgehalten und die In-Ebene-Amplitude über eine Einhüllende von (0, 40000] km gefahren. Bei aktivem Katalog werden die Mitglieder einzeln aufgenommen, und eine ganze Familie lässt sich über `family_id` abrufen. Die mitgelieferten Basisdaten sind `baseline-lissajous-l4` und `baseline-lissajous-l5`, die Amplitudeneinhüllende der Familiengenerierung und der Import der Basisdaten sind im L4/L5-Unterabschnitt der Seite zum vollständigen Ablauf der Missionsbahnen auf der Dokumentationsseite beschrieben.
- `catalog_query`: mehrdimensionale gefilterte Abfrage mit zusammenfassender Liste.
- `catalog_get`: vollständiger Datensatz über `record_id`, einschließlich Arrayabschnitten und Momentaufnahme der Anfrage.
- `catalog_tag`: Lehretiketten schreiben und die vorhandenen Etiketten vollständig ersetzen.
- `catalog_export`: eine Abfrage-Teilmenge packen und exportieren, das Exportpaket lässt sich direkt als Katalog öffnen.
- `catalog_terminology`: Legende der Taxonomieetiketten und geschlossene Wertemengen von `orbit_family` und `transfer_type`, ohne Argumente.
- `catalog_delete`: Datensatz über `record_id` löschen, nicht umkehrbar.
- `catalog_sweep`: Parameterraum in Stapeln durchlaufen und aufnehmen, mit Jacobi-Energiefenster und Gittern für Amplitude und Periselenhöhe. Die mondzentrierte Familie `direct_prograde_orbit` hat keine Librationspunktdimension.

### Bereichsanalyse (Spatiography)

- `spatiography_scales`: analytische Berechnung der Bereichsskalen.
- `spatiography_classify`: Klassifikation in fünf Bereiche.
- `spatiography_interval_classify`: intervallbasierte Klassifikation in fünf Bereiche mit Unsicherheit, mit Kennzeichnung eines möglichen und eines sicheren Bereichs.
- `spatiography_boundaries`: Geometrie der Bereichsgrenzen.
- `spatiography_resonance_atlas`: Resonanzatlas.
- `spatiography_dynamical_map`: Schicksalskarte mit sechs Domänen und zwei Ebenen.

### Numerische Kerne und SPICE

Diese Schicht nutzen alle Werkzeuge gemeinsam.

- Rust-Integrationskerne: einschrittige Runge-Kutta-Verfahren (PD45, PD78, RK89), Adams-Mehrschrittverfahren und der Störmer-Cowell-Integrator zweiter Ordnung. Propagation der Zustandsübergangsmatrix und Ereigniserkennung werden unterstützt, die Ereignissemantik umfasst terminal und direction.
- Dynamikmodelle: CR3BP für schnelle Auslegung, Ephemeriden-N-Körper unter SPICE für genaue Extrapolation, BCR4BP mit analytischer Sonnenstörung und Übergänge zwischen den drei Modellen.
- Hochgenaue Kraftmodelle: Punktmassen- und Drittkörpergravitation, Kugelflächenfunktions-Schwerefeld mit Erdmodellkörpergezeiten, Solarstrahlungsdruck mit 9 ECOM-Koeffizienten, Luftwiderstand, Solarstrahlungsdruck und kontinuierlicher Schub.
- SPICE-Ephemeriden und Zeitverwaltung: Laden von Kernen, Zeitskalen UTC, TDB und TAI, Abfragen von Körperzuständen und Rahmendrehungen.

## Werkzeuge aufrufen

Prozessinterne Aufrufe stehen im Schnellstart. In der CLI entspricht jedem Werkzeug ein Unterbefehl, wobei Unterstriche im Werkzeugnamen zu Bindestrichen werden, zum Beispiel `e2m2e design-orbit --help`.

MCP braucht eine optionale Abhängigkeit:

```bash
uv pip install "e2m2e[mcp]"
```

Tragen Sie den Server in der `mcpServers`-Konfiguration Ihres MCP-Clients ein, wie im folgenden Beispiel. `command` zeigt auf die ausführbare Datei `e2m2e` in der Umgebung, in der e2m2e installiert ist. Zeigt `cwd` auf die Wurzel des Repositorys, findet der Server die Ephemeridenkerne unter `kernels/`. Liegen die Kerne anderswo, setzen Sie `SPICE_KERNEL_DIR` in `env`.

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

Nach der Konfiguration lassen sich Aufgaben im Client in natürlicher Sprache starten, zum Beispiel:

> Lege eine südliche NRHO um L2 aus, Periselenhöhe 3000 km.

## Dokumentation

Die Dokumentation ist nach Aufgaben gegliedert und führt Seite für Seite von der Installation und der ersten Bahn über Auslegung, Propagation, Regelung, Transfer, Katalog, Bereiche und Koordinaten bis zur Fehlersuche. Die Referenzschicht erzeugt `scripts/gen_docs.py` aus den Docstrings des Quellcodes und den Feldbeschreibungen. Die Seite wird derzeit nicht veröffentlicht, bauen Sie sie lokal und sehen Sie in `public/` nach:

```bash
make docs
```

`make docs` baut mit den in `docs/package-lock.json` festgeschriebenen Node-Abhängigkeiten und schreibt die Dateien der Seite nach `public/`. Der Build der Dokumentation braucht weder das Projekt selbst noch Rust oder SPICE, und der CI-Job `docs-check` führt bei jeder PR dieselben Befehle aus.

Entwurfsentscheidungen stehen in [docs/adr/](docs/adr/). Ab ADR 0043 sind sie auf Chinesisch verfasst, frühere Einträge sind englische Archivdokumente. Maßgeblich für Schnittstellenfelder sind die Feldbeschreibungen in den Anforderungs- und Antwortmodellen, und `--help` der CLI sowie das MCP-Schema stammen aus derselben Quelle.

### Verwandte Seiten

<a href="https://cislunarspace.cn"><picture><source media="(prefers-color-scheme: dark)" srcset="assets/cislunarspace-dark.png"><img src="assets/cislunarspace.png" alt="cislunarspace.cn" width="120"></picture></a>

Der [Leitfaden zum zislunaren Raum](https://cislunarspace.cn) sammelt Begriffe, Bahnfamilien und Ingenieurpraxis des zislunaren Raums und ordnet die Einträge chinesisch und englisch.

## Rundgang durch das Repository

Dieser Abschnitt verfolgt einen `design_orbit`-Aufruf durch die berührten Module, damit sich Dateien beim Lesen des Quellcodes finden lassen. Zuständigkeiten der Schichten und Abhängigkeitsrichtungen stehen im Abschnitt Architecture & Data Flow von [AGENTS.md](AGENTS.md).

`Facade.design_orbit` liegt in `e2m2e/api/facade.py`. Er prüft zuerst die Parameter, ergänzt Vorgaben mit dem Anforderungsmodell aus `e2m2e/api/models/design.py`, geht dann in `e2m2e/algorithm/design/design_orbit.py` und verzweigt nach `orbit_type`. Am Beispiel einer CR3BP-Familie wählt `e2m2e/algorithm/family/orbits` die Familie und liefert die Anfangsschätzung, `e2m2e/algorithm/dynamics` baut die synodische Dynamik und die Librationspunkte auf, `e2m2e/algorithm/coordinate/synodic_j2000.py` dreht die Schussknoten nach J2000, und `e2m2e/algorithm/forces` setzt das Kraftmodell aus den Störungsschaltern zusammen. Instabile Familien wie Halo und NRHO nutzen Segment-Schussverfahren, stabile Bahnen wie DRO das Mehrfachschussverfahren, und das Anforderungsmodell normiert die Korrekturmethode je Familie.

Schussverfahren und Integration gelangen über `e2m2e/integrators.py` in die Rust-Erweiterung, die Implementierung liegt in `crates/e2m2e-integrators`, Kraftmodelle und Zustandsübergangsmatrizen in `crates/e2m2e-forces`. Konstanten kommen aus `e2m2e/data/constants/constants.toml`, Ephemeriden aus den von `e2m2e/data/kernels` geladenen SPICE-Kernen, und während des Schussverfahrens dienen vorab berechnete Abtasttabellen. Die Ergebnisse kehren in die Schnittstellenschicht zurück und werden zu `DesignOrbitResponse` zusammengesetzt. Bei aktivem Katalog baut `build_design_record` aus `e2m2e/api/catalog_ingest.py` den Datensatz, `Facade.design_orbit` nimmt ihn über `Catalog.auto_ingest` auf, und der Datensatz wird in das Verzeichnis geschrieben, das `catalog_dir` (`Config` oder `E2M2E_CATALOG_DIR`) angibt. Ist es nicht gesetzt, meldet der Aufruf `CATALOG_NOT_CONFIGURED`.

## Entwicklung und Prüfungen

Die Entwicklungsumgebung entsteht mit `make dev`. Für interaktive Erkundung oder Leistungsmessungen dient `make dev-release`.

```bash
make test    # Rust-Workspace und vollständige Python-Tests
make check   # Formatierung, Lint, Typen und Architekturprüfungen
```

## Mitwirken

Siehe [CONTRIBUTING.md](CONTRIBUTING.md). Issue- und PR-Vorlagen, Etiketten, der Statusablauf und die Regeln für den Fließtext stehen dort.

## Zitation

Wenn e2m2e Ihrer Forschung hilft, zitieren Sie bitte:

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

## Lizenz

Apache License 2.0, Bedingungen in [LICENSE](LICENSE). Die Ausnahme ist `crates/e2m2e-levelset`: es stammt von ToolboxLS ab, steht unter der nichtkommerziellen ACM-Lizenz, und Wheels mit seinem kompilierten Anteil unterliegen denselben Bedingungen. Drittanbieter-Komponenten stehen unter ihren eigenen Lizenzen, die Erklärung steht in [NOTICE](NOTICE). Die vor dem 2026-11-04 veröffentlichten Versionen 3.1.11 bis 5.9.11 bleiben unter der Apache-2.0-Lizenz ihrer Veröffentlichung.
