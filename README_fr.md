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
[![cislunarspace.cn](https://img.shields.io/badge/cislunarspace.cn-guide-16213e)](https://cislunarspace.cn)

e2m2e est une boîte à outils pour l’espace cislunaire qui regroupe les algorithmes nécessaires aux différentes tâches de cet espace. Quelle que soit la tâche menée dans l’espace cislunaire, les algorithmes et capacités requis se trouvent dans e2m2e et se combinent par tâche, mis en œuvre de manière stable et à haute fidélité.

L’API publique est organisée par tâche et par capacité : `design_orbit` pour la conception d’orbite, `orbit_propagation` pour la propagation, `control_orbit` pour le maintien à poste, `TimeFrameSystem` pour la conversion du temps et des repères, et `Catalog` pour le catalogue d’orbites. Les mêmes outils sont disponibles par la CLI, MCP et le sidecar GUI. Les quatre points d’entrée partagent un seul inventaire d’outils et un seul jeu de modèles de requête, si bien que la documentation des paramètres n’est pas maintenue séparément.

## Champ d’application

Destiné aux développeurs qui ont besoin d’algorithmes pour les tâches de l’espace cislunaire depuis un programme Python, une ligne de commande ou un client MCP. Les capacités principales comprennent :

- Conception d’orbites CR3BP et génération de familles d’orbites, y compris les types Halo, NRHO, DRO, Lyapunov, Lissajous, orbites lunaires basses et orbites proches de la Terre.
- Correction par éphémérides, propagation d’orbites, matrices de transition d’état, détection d’événements et modèles de forces de haute fidélité.
- Conception de transferts cislunaires et géocentriques : Lambert, Hohmann, assistance gravitationnelle lunaire, frontière de faible stabilité, coniques raccordées et poussée faible continue.
- Simulation du maintien à poste, transformations de coordonnées spatio-temporelles et catalogue d’orbites.

L’analyse des partitions de l’espace cislunaire, la chaîne d’outils HJB et ensembles de niveau, ainsi que les assistances gravitationnelles interplanétaires et la préconception à faible poussée sont maintenues dans des dépôts séparés : [e2m2e-spatiography](https://github.com/ouyangjiahong26/e2m2e-spatiography), [e2m2e-hjb](https://github.com/ouyangjiahong26/e2m2e-hjb) et [e2m2e-interplanetary](https://github.com/ouyangjiahong26/e2m2e-interplanetary).

L’utilisation prise en charge d’e2m2e exige de préparer les noyaux SPICE comme indiqué dans le guide d’installation.

## Installation

Les versions publiées fournissent uniquement des wheels, pas de sdist. Installation depuis le PyPI public :

```bash
uv pip install e2m2e
```

Les wheels publiques actuelles prennent en charge linux x86_64 et windows x86_64. Les wheels Linux exigent glibc 2.35 ou plus récent et utilisent l’interface abi3 de Python 3.10 pour couvrir Python 3.10 à 3.13. La matrice de plateformes et le processus de publication sont dans [docs/release.rst](docs/release.rst).

Les noyaux SPICE ne sont pas inclus dans la wheel. Vous devez les télécharger depuis [e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) avant la première utilisation et définir :

```bash
export SPICE_KERNEL_DIR=/path/to/kernels
```

Pour développer depuis les sources :

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` prépare les dépendances Python, CSPICE, les noyaux SPICE obligatoires et l’extension Rust. Il s’arrête si le téléchargement des noyaux échoue. Sous Windows, `make` est nécessaire, par exemple avec Scoop :

```powershell
scoop install make
```

## Démarrage rapide

L’appel suivant conçoit une orbite Halo cislunaire à L2 et la propage sur 7 jours :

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

`initial_state` est l’état GCRS corrigé par éphémérides à l’époque demandée, en km et km/s. Les pages de référence du site de documentation décrivent le modèle de réponse complet, les plages admissibles et les états d’échec.

## Choisir un outil selon la tâche

| Tâche | Point d’entrée |
| --- | --- |
| Concevoir une orbite | `design_orbit` |
| Générer, balayer et interroger des familles d’orbites | `design_orbit`, `Catalog.catalog_query` |
| Propager une orbite | `orbit_propagation` |
| Concevoir un transfert | `design_orbit` |
| Optimisation de trajectoire multi-corps | `optimize_trajectory` |
| Simuler le maintien à poste | `control_orbit` |
| Transformer coordonnées et temps | `TimeFrameSystem` |

L’inventaire complet des outils est produit par `tool_inventory(default_tool_providers())`. L’appelant ne doit pas tenir une seconde liste figée. Les modèles de requête produisent à la fois l’aide de la CLI et le schéma MCP.

## Appeler la boîte à outils

### Python API

```python
from e2m2e.api import valid_ranges

result = valid_ranges()
print(result.status.name)
```

### CLI

Les traits de soulignement des noms d’outils deviennent des traits d’union :

```bash
e2m2e design-orbit --help
e2m2e orbit-propagation --help
```

### MCP

Installez les dépendances MCP optionnelles :

```bash
uv pip install "e2m2e[mcp]"
e2m2e mcp-serve
```

Déclarez `e2m2e mcp-serve` comme serveur stdio dans votre client MCP. Les tâches longues s’exécutent dans un processus worker séparé et s’annulent en terminant ce processus.

### GUI sidecar

Pour lancer le sidecar stdio :

```bash
e2m2e serve-stdio
```

Le sidecar, MCP et la CLI utilisent les mêmes métadonnées d’outils et la même enveloppe textuelle. Les grands tableaux passent par le format de trame `E2M2` commun au dépôt.

## Documentation et organisation des sources

Le site de documentation est organisé par tâche et couvre l’installation, la conception d’orbites, la propagation, les transferts, les catalogues, les transformations de coordonnées et le dépannage :

```bash
make docs
```

Les conventions d’architecture sont dans [docs/conventions.md](docs/conventions.md), les termes du domaine dans [GLOSSARY.md](GLOSSARY.md). La [visite du dépôt](docs/guide/concepts.md) est un bon point de départ pour lire les sources.

Les couches sont les suivantes : `e2m2e/data/` fournit les constantes et les données de noyaux, les crates Rust portent les chemins numériques, `e2m2e/algorithm/` orchestre les problèmes du domaine et `e2m2e/api/` définit la frontière d’appel.

## Développement et vérifications

```bash
make dev
make test-python
make test-rust
make check
```

Ne lancez pas `uv sync` seul. Les commandes Python du projet utilisent `uv run --no-sync`. Les commandes de développement, les marqueurs de test et les contrôles d’architecture sont décrits dans [AGENTS.md](AGENTS.md).

## Contribution, publications et licence

Les règles de contribution sont dans [CONTRIBUTING.md](CONTRIBUTING.md). Les sources des notes de version et le futur modèle sont dans [docs/releases/](docs/releases/).

Le projet est sous Apache License 2.0, dont les termes sont dans [LICENSE](LICENSE). Les composants tiers sont dans [NOTICE](NOTICE).

Si e2m2e aide vos recherches, citez-le :

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Cislunar Toolset},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

Pour le contexte, voyez le [Guide de l’espace cislunaire](https://cislunarspace.cn) tenu par le même auteur.
