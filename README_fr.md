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

e2m2e est une boîte à outils d'algorithmes pour l'espace cislunaire. Elle couvre les orbites de mission et les familles d'orbites CR3BP, la propagation éphéméride, la conception de transferts, le maintien à poste, les transformations de coordonnées spatio-temporelles, le catalogue d'orbites et l'analyse des régions de l'espace cislunaire. Les chemins numériquement intensifs sont portés par l'extension Rust `e2m2e._integrators` construite avec PyO3, tandis que le côté Python construit les problèmes, orchestre les algorithmes et définit la frontière d'interface.

Un appelant peut travailler en processus avec `from e2m2e.api import Facade`, utiliser la CLI avec `e2m2e <nom d'outil>`, ou atteindre les mêmes outils depuis un client MCP avec `e2m2e mcp-serve`. Une interface graphique se connecte par le protocole sidecar de `e2m2e serve-stdio`. Les quatre chaînes d'appel partagent une seule liste d'outils. Les noms d'outils et les modèles de paramètres viennent de `tool_inventory(Facade())`, et le schéma MCP comme les arguments de la CLI sont générés à partir des modèles de requête. La configuration de chaque chaîne d'appel est décrite dans [Appeler la boîte à outils](#appeler-la-boîte-à-outils).

Pour acquérir le contexte avant de commencer, lisez la base de connaissances en chinois [Guide de l'espace cislunaire](https://cislunarspace.cn) tenue par le même auteur. Elle part de l'étendue de l'espace et de ses contraintes d'environnement, passe aux familles d'orbites et à la conception de transferts, et contient un [glossaire](https://cislunarspace.cn/glossary/) bilingue chinois-anglais.

## Installation

Les wheels sont publiées sur PyPI public. Seules les wheels sont publiées, pas de sdist :

```bash
uv pip install e2m2e
```

Les plateformes prises en charge sont linux x86_64 et windows x86_64, et les wheels Linux exigent glibc 2.35 ou plus récent. Le processus de publication et la matrice de plateformes sont dans [docs/release.rst](docs/release.rst).

Développement depuis les sources :

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` synchronise les dépendances Python, télécharge CSPICE et les noyaux d'éphémérides, et construit l'extension Rust avec maturin.

<details>
  <summary>Installer make sous Windows</summary>
  Windows ne fournit pas `make` par défaut. Installez-le avec [Scoop](https://scoop.sh/) dans PowerShell :

  ```powershell
  Set-ExecutionPolicy RemoteSigned -Scope CurrentUser
  irm get.scoop.sh | iex
  scoop install make
  ```
</details>

Les noyaux d'éphémérides SPICE ne sont pas distribués avec le paquet. Les noyaux par défaut se trouvent dans le paquet `kernels/v2` de [cislunarspace/e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) et se téléchargent anonymement. Les ressources restent hébergées sur Jihulab, le déplacement du dépôt source vers GitHub ne change pas leur adresse. `make dev` les télécharge dans `kernels/`. Après avoir installé une version publiée, téléchargez les fichiers de noyaux nécessaires depuis ce registre de paquets dans un répertoire quelconque et pointez `SPICE_KERNEL_DIR` dessus. La génération de familles et l'analyse de régions en CR3BP pur ne demandent aucun noyau, contrairement à la conception, la propagation et les transformations de coordonnées avec éphémérides.

## Démarrage rapide

Concevons une orbite Halo autour de L2 dans l'espace cislunaire. Amplitude 30000 km, propagation sur 7 jours :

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

`design_orbit` renvoie `DesignOrbitResponse`. `status` est l'état de convergence, et `initial_state` est l'état inertiel GCRS à l'époque en km et km/s, pris au premier nœud après la correction d'éphéméride. `states` et `times` portent l'orbite de référence non dimensionnelle dans le repère synodique. `ephemeris` porte les données d'éphéméride nominales, avec position et vitesse GCRS et champs synodiques. Augmentez `duration` pour un arc plus long. Cet exemple exige les noyaux SPICE, voir la section d'installation.

## Étendue de la boîte à outils

e2m2e expose une surface d'outils répartie par responsabilité en trois classes : l'entrée de niveau mission `Facade`, le catalogue d'orbites `Catalog` et l'analyse de régions `Spatiography`. L'API en processus, la CLI, MCP et le sidecar graphique partagent cette surface. Les sections ci-dessous décrivent chaque classe, la liste complète et ses paramètres viennent de `tool_inventory(Facade())`.

### Outils de niveau mission (Facade)

- `design_orbit` : conception d'orbites de mission. `orbit_type` couvre `dro`, `direct_prograde_orbit`, `low_lunar_orbit`, `nrho`, `halo`, `lyapunov`, `lissajous`, `axial`, `vertical`, `resonant_orbit`, `elliptical_lunar_frozen_orbit`, les points de libration triangulaires L4 et L5 avec `l4` et `l5` et leurs subdivisions `short_period_orbit`, `long_period_orbit`, `horseshoe`, ainsi que les trois types proches de la Terre `low_earth_orbit`, `medium_earth_orbit`, `highly_elliptical_orbit`. La chaîne couvre la correction différentielle, le tir multiple et la continuation, depuis l'estimation initiale CR3BP jusqu'à la propagation de haute précision en passant par la correction d'éphéméride. `l4` et `l5` sont des orbites de Lissajous à trois fréquences dont l'amplitude dans le plan est répartie entre un mode courte période et un mode longue période par la convention de partage égal. L'enveloppe d'amplitude dans le plan vaut (0, 100000] km pour `l4` et (0, 95000] km pour `l5`. Un exemple se trouve dans `examples/main_triangular_lissajous.py`.
- `control_orbit` : simulation Monte-Carlo de maintien à poste. Elle prend en charge trois lois de commande (point caractéristique, point cible strict, point cible relâché) ainsi que la simulation d'erreurs de détermination d'orbite et de poussée et la gestion du moment cinétique par commande conjointe des propulseurs d'attitude. L'orbite nominale peut venir d'un enregistrement du catalogue ou d'un objet éphéméride, et l'interface ne demande qu'une table d'états régulièrement espacés du type `NominalOrbit`. Le précalcul de la base de solutions des modes de Floquet et des facteurs de projection sort du périmètre de ce dépôt, la raison est dans [.out-of-scope/nominal-orbit-floquet-precompute.md](.out-of-scope/nominal-orbit-floquet-precompute.md).
- `transfer_design` : conception de transferts couvrant les méthodes impulsionnelles, basse énergie, faible poussée et recherche sur grille. Les méthodes impulsionnelles incluent la résolution de Lambert avec balayage porkchop, l'optimisation multi-impulsions par vecteur primaire de Lawden et le transfert direct de Hohmann. Les méthodes basse énergie incluent l'assistance gravitationnelle lunaire, la capture balistique à frontière de stabilité faible, et le raccordement de variétés invariantes et de sections de Poincaré. Les méthodes à faible poussée utilisent une estimation initiale Q-law avec tir ou collocation. La méthode en deux étapes, recherche sur grille puis programmation non linéaire, s'exécute en parallèle côté Rust avec Rayon.
- `mission_architecture_search` : recherche sur grille de chaînes interplanétaires à assists gravitationnels multiples (MGA). Chaque segment est résolu par Lambert, les points d'assistance sont filtrés par la condition de module égal en survol balistique et par les contraintes de péricentre, puis les candidats sont diagnostiqués par le paramètre de Tisserand héliocentrique. Les N premiers candidats sont renvoyés.
- `low_thrust_preliminary` : préconception de transfert à faible poussée. Une méthode directe de Sims-Flanagan à impulsions intermédiaires segmentées construit le problème non linéaire, SLSQP le résout et fournit un jacobien entièrement analytique. Le moteur propose un étage conique à deux corps et un étage n corps éphéméride.
- `orbit_propagation` : propagation d'orbites. Le noyau d'intégration Rust prend en charge la propagation de la matrice de transition d'état et la détection d'événements terminaux.
- `spacetime_transform` : transformations de coordonnées spatio-temporelles. Elle prend en charge J2000, ITRF93 (haute précision SPICE), IAU 2006, un ITRF natif compatible GMAT, et les axes dynamiques VNB et LVLH. Elle prend aussi en charge les transformations couplées TDT+GCRS et TDB+EBCRS sur le moteur r2s2, termes relativistes inclus.
- `valid_ranges` : plages légales de paramètres et options discrètes de `design_orbit` et de la génération de familles selon les conditions. Les ensembles de valeurs sont figés par version du paquet.

### Catalogue d'orbites (Catalog)

Le catalogue prend `records/*.json + *.npz` comme source de vérité. `catalog.db` n'est qu'un index reconstructible.

- `orbit_family_generation` : génération de familles d'orbites couvrant `halo`, `nrho`, `axial`, `lyapunov`, `vertical`, `lissajous`, `short_period_orbit`, `long_period_orbit`, `horseshoe`, `dro`, `direct_prograde_orbit`, `low_lunar_orbit`, `resonant_orbit` ainsi que les familles à doublement de période `figure_eight` et `ring`. Pour `lissajous` sur L4 et L5, elle fixe l'amplitude hors plan et balaie l'amplitude dans le plan sur une enveloppe de (0, 40000] km. Catalogue activé, les membres sont versés un par un et une famille entière se récupère par `family_id`. Les données de référence livrées avec le dépôt sont `baseline-lissajous-l4` et `baseline-lissajous-l5`. L'enveloppe d'amplitude de la génération de familles et l'import des données de référence sont décrits dans la sous-section L4/L5 de la page du parcours complet des orbites de mission sur le site de documentation.
- `catalog_query` : requête filtrée multidimensionnelle renvoyant une liste de résumés.
- `catalog_get` : enregistrement complet par `record_id`, segments de tableaux et instantané de requête inclus.
- `catalog_tag` : écriture d'étiquettes pédagogiques, en remplaçant globalement les étiquettes existantes.
- `catalog_export` : empaquetage et export d'un sous-ensemble de requête. L'archive exportée s'ouvre directement comme catalogue.
- `catalog_terminology` : légende des étiquettes de taxonomie et ensembles fermés de `orbit_family` et `transfer_type`, sans argument.
- `catalog_delete` : suppression d'un enregistrement par `record_id`, irréversible.
- `catalog_sweep` : balayage par lots de l'espace des paramètres vers le catalogue, avec fenêtre d'énergie de Jacobi et grilles d'amplitude et d'altitude de périsélène. La famille sélénocentrique `direct_prograde_orbit` n'a pas de dimension de point de libration.

### Analyse de régions (Spatiography)

- `spatiography_scales` : calcul analytique des échelles de région.
- `spatiography_classify` : classification en cinq régions.
- `spatiography_interval_classify` : classification en cinq régions sous forme d'intervalles avec incertitude, renvoyant une étiquette de région possible et une de région certaine.
- `spatiography_boundaries` : géométrie des frontières de région.
- `spatiography_resonance_atlas` : atlas des résonances.
- `spatiography_dynamical_map` : carte de destin à deux niveaux et six domaines.

### Noyaux numériques et SPICE

Cette couche est partagée par tous les outils.

- Noyaux d'intégration Rust : Runge-Kutta à pas simple (PD45, PD78, RK89), Adams multi-pas et intégrateur du second ordre de Störmer-Cowell. La propagation de la matrice de transition d'état et la détection d'événements sont prises en charge, et la sémantique d'événement inclut terminal et direction.
- Modèles dynamiques : CR3BP pour la conception rapide, N corps éphéméride sous SPICE pour l'extrapolation précise, BCR4BP avec perturbation solaire analytique, et conversion entre les trois.
- Modèles de forces de haute précision : gravité de masses ponctuelles et de corps tiers, champ de gravité en harmoniques sphériques avec marée solide, pression de radiation solaire à 9 coefficients ECOM, traînée atmosphérique, pression de radiation solaire et poussée continue.
- Éphémérides et temps SPICE : chargement des noyaux, échelles de temps UTC, TDB et TAI, requêtes d'état de corps et de rotation de repère.

## Appeler la boîte à outils

Pour les appels en processus, voir le démarrage rapide. Chaque outil de la CLI correspond à une sous-commande, les soulignés du nom d'outil devenant des tirets, par exemple `e2m2e design-orbit --help`.

MCP demande une dépendance optionnelle :

```bash
uv pip install "e2m2e[mcp]"
```

Déclarez le serveur dans la configuration `mcpServers` de votre client MCP, comme dans l'exemple ci-dessous. `command` pointe vers l'exécutable `e2m2e` de l'environnement où e2m2e est installé. Quand `cwd` pointe vers la racine du dépôt, le serveur trouve les noyaux d'éphémérides sous `kernels/`. Quand les noyaux sont ailleurs, réglez `SPICE_KERNEL_DIR` dans `env`.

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

Une fois configuré, vous pouvez lancer des tâches en langage naturel depuis le client, par exemple :

> Conçois une NRHO sud autour de L2, altitude de périsélène 3000 km.

## Documentation

La documentation est organisée par tâche et progresse page par page de l'installation et de la première orbite vers la conception, la propagation, le maintien, les transferts, le catalogue, les régions, les coordonnées et le dépannage. La couche de référence est générée par `scripts/gen_docs.py` à partir des docstrings du code source et des descriptions de champs. Le site n'est pas publié pour l'instant, construisez-le localement et ouvrez `public/` :

```bash
make docs
```

`make docs` construit avec les dépendances Node figées par `docs/package-lock.json` et écrit les fichiers du site dans `public/`. La construction de la documentation ne demande ni installation du projet, ni Rust, ni SPICE, et la tâche `docs-check` de la CI exécute les mêmes commandes à chaque PR.

Les décisions de conception sont consignées dans [docs/adr/](docs/adr/). Depuis l'ADR 0043 elles sont rédigées en chinois, les entrées antérieures forment des archives historiques en anglais. Les descriptions de référence des champs d'interface sont les descriptions de champs des modèles de requête et de réponse, et le `--help` de la CLI comme le schéma MCP viennent de la même source.

### Sites associés

<a href="https://cislunarspace.cn"><picture><source media="(prefers-color-scheme: dark)" srcset="assets/cislunarspace-dark.png"><img src="assets/cislunarspace.png" alt="cislunarspace.cn" width="120"></picture></a>

Le [Guide de l'espace cislunaire](https://cislunarspace.cn) rassemble les concepts, les familles d'orbites et la pratique d'ingénierie de l'espace cislunaire, avec des entrées organisées en chinois et en anglais.

## Parcours du dépôt

Cette section suit un appel `design_orbit` à travers les modules qu'il traverse, pour aider à localiser les fichiers pendant la lecture du code. Les responsabilités des couches et les directions de dépendance sont dans la section Architecture & Data Flow de [AGENTS.md](AGENTS.md).

`Facade.design_orbit` est dans `e2m2e/api/facade.py`. Il valide d'abord les paramètres et complète les valeurs par défaut avec le modèle de requête de `e2m2e/api/models/design.py`, puis entre dans `e2m2e/algorithm/design/design_orbit.py` et aiguille sur `orbit_type`. En prenant une famille CR3BP comme exemple, `e2m2e/algorithm/family/orbits` choisit la famille et fournit l'estimation initiale, `e2m2e/algorithm/dynamics` construit la dynamique synodique et les points de libration, `e2m2e/algorithm/coordinate/synodic_j2000.py` tourne les nœuds de tir vers J2000, et `e2m2e/algorithm/forces` assemble le modèle de forces selon les commutateurs de perturbation. Les familles instables comme Halo et NRHO utilisent le tir par segments, les orbites stables comme DRO le tir multiple, et le modèle de requête normalise la méthode de correction par famille.

Le tir et l'intégration entrent dans l'extension Rust par `e2m2e/integrators.py`, l'implémentation est dans `crates/e2m2e-integrators`, les modèles de forces et les matrices de transition d'état dans `crates/e2m2e-forces`. Les constantes viennent de `e2m2e/data/constants/constants.toml`, les éphémérides des noyaux SPICE chargés par `e2m2e/data/kernels`, et des tables d'échantillonnage précalculées servent pendant le tir. Les résultats reviennent à la couche d'interface et sont assemblés en `DesignOrbitResponse`. Catalogue activé, `build_design_record` de `e2m2e/api/catalog_ingest.py` construit l'enregistrement, `Facade.design_orbit` le verse par `Catalog.auto_ingest`, et l'enregistrement est écrit dans le répertoire indiqué par `catalog_dir` (`Config` ou `E2M2E_CATALOG_DIR`). S'il n'est pas défini, l'appel signale `CATALOG_NOT_CONFIGURED`.

## Développement et vérifications

L'environnement de développement se construit avec `make dev`. Utilisez `make dev-release` pour l'exploration interactive ou les mesures de performance.

```bash
make test    # espace de travail Rust et tests Python complets
make check   # formatage, lint, types et contrôles d'architecture
```

## Contribution

Voir [CONTRIBUTING.md](CONTRIBUTING.md). Les modèles d'issue et de PR, les étiquettes, le circuit des états et les conventions de rédaction du corps y sont réunis.

## Citation

Si e2m2e aide vos recherches, merci de citer :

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

## Licence

Apache License 2.0, conditions dans [LICENSE](LICENSE). L'exception est `crates/e2m2e-levelset` : il dérive de ToolboxLS, est distribué sous licence non commerciale ACM, et les wheels contenant sa sortie compilée sont soumises aux mêmes conditions. Les composants tiers suivent leurs propres licences, déclaration dans [NOTICE](NOTICE). Les versions 3.1.11 à 5.9.11 publiées avant le 2026-11-04 restent sous la licence Apache 2.0 de leur publication.
