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

e2m2e is a cislunar algorithm toolkit covering CR3BP mission orbits and orbit families, ephemeris propagation, transfer design, station keeping, spacetime coordinate transforms, the orbit catalog, and cislunar region analysis. The numerically intensive paths run in the Rust extension `e2m2e._integrators` built with PyO3. Python builds the problems, orchestrates the algorithms, and defines the interface boundary.

Callers can import in process with `from e2m2e.api import Facade`, use the CLI with `e2m2e <tool name>`, or reach the same tools from an MCP client with `e2m2e mcp-serve`. A GUI connects through the sidecar protocol of `e2m2e serve-stdio`. All four call chains share one tool list. Tool names and parameter models come from `tool_inventory(Facade())`, and both the MCP schema and the CLI arguments are generated from the request models. Configuration for each call chain is in [Calling the toolkit](#calling-the-toolkit).

For background before you start, read the Chinese knowledge base [Cislunar Space Guide](https://cislunarspace.cn) maintained by the same author. It starts from the extent of cislunar space and its environment, moves on to orbit families and transfer design, and includes a Chinese-English [glossary](https://cislunarspace.cn/glossary/).

## Installation

Wheels are published to public PyPI. Only wheels are published, no sdist:

```bash
uv pip install e2m2e
```

Supported platforms are linux x86_64 and windows x86_64, and Linux wheels require glibc 2.35 or newer. The release process and the platform matrix are in [docs/release.rst](docs/release.rst).

To develop from source:

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` syncs the Python dependencies, downloads CSPICE and the ephemeris kernels, and builds the Rust extension with maturin.

<details>
  <summary>Installing make on Windows</summary>
  Windows does not provide `make` by default. Install it with [Scoop](https://scoop.sh/) from PowerShell:

  ```powershell
  Set-ExecutionPolicy RemoteSigned -Scope CurrentUser
  irm get.scoop.sh | iex
  scoop install make
  ```
</details>

SPICE ephemeris kernels are not distributed with the package. The default kernels live in the `kernels/v2` package of [cislunarspace/e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) and can be downloaded anonymously. The assets stay on Jihulab. Moving the source repository to GitHub does not change the asset address. `make dev` downloads them into `kernels/`. After installing a release, download the kernel files you need from that package registry into any directory and point `SPICE_KERNEL_DIR` at that directory. Pure CR3BP family generation and region analysis need no kernels. Ephemeris-based design, propagation, and coordinate transforms do.

## Quick start

Design a cislunar L2 halo orbit with an amplitude of 30000 km and a 7 day propagation:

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

`design_orbit` returns `DesignOrbitResponse`. `status` is the convergence state, and `initial_state` is the epoch GCRS inertial state in km and km/s, taken at the first node after the ephemeris correction. `states` and `times` hold the non-dimensional synodic reference orbit. `ephemeris` holds the nominal ephemeris data, with GCRS position, velocity, and synodic fields. Increase `duration` for a longer arc. This example needs the SPICE kernels. See the installation section.

## What the toolkit covers

e2m2e exposes one tool surface split by responsibility across three classes: the mission-level entry `Facade`, the orbit catalog `Catalog`, and the region analysis `Spatiography`. The in-process API, the CLI, MCP, and the GUI sidecar share that surface. The sections below describe each class. The full list and its parameters come from `tool_inventory(Facade())`.

### Mission-level tools (Facade)

- `design_orbit`: mission orbit design. `orbit_type` covers `dro`, `direct_prograde_orbit`, `low_lunar_orbit`, `nrho`, `halo`, `lyapunov`, `lissajous`, `axial`, `vertical`, `resonant_orbit`, `elliptical_lunar_frozen_orbit`, the L4 and L5 triangular libration point types `l4` and `l5` with their `short_period_orbit`, `long_period_orbit`, and `horseshoe` subdivisions, and the three near-Earth types `low_earth_orbit`, `medium_earth_orbit`, and `highly_elliptical_orbit`. The pipeline covers differential correction, multiple shooting, and continuation, from the CR3BP initial guess through the ephemeris correction to high-precision propagation. `l4` and `l5` are three-frequency Lissajous orbits whose in-plane amplitude is split between a short-period and a long-period mode by the equal-share convention. The in-plane amplitude envelope is (0, 100000] km for `l4` and (0, 95000] km for `l5`. An example is in `examples/main_triangular_lissajous.py`.
- `control_orbit`: station keeping Monte Carlo simulation. It supports three control laws (feature point, strict target point, relaxed target point) together with orbit determination and thrust error simulation and angular momentum management through combined attitude thruster control. The nominal orbit can come from a catalog record or an ephemeris object, and the interface only requires an evenly spaced state table such as `NominalOrbit`. Precomputing the Floquet modal fundamental solution set and projection factors is out of scope for this repository. The reason is in [.out-of-scope/nominal-orbit-floquet-precompute.md](.out-of-scope/nominal-orbit-floquet-precompute.md).
- `transfer_design`: transfer design covering impulsive, low-energy, low-thrust, and grid search methods. The impulsive methods include Lambert solves with porkchop scans, Lawden primer vector multi-impulse optimization, and direct Hohmann transfers. The low-energy methods include lunar gravity assists, weak stability boundary ballistic capture, and invariant manifold and Poincare section patching. The low-thrust methods use a Q-law initial guess with shooting or collocation. The two-step grid search plus nonlinear programming method runs in parallel on the Rust side with Rayon.
- `mission_architecture_search`: interplanetary multiple gravity assist (MGA) grid search. Each leg is solved with Lambert, gravity assist points are filtered by the zero-propellant flyby equal-modulus condition and periapsis constraints, and candidates are diagnosed with the heliocentric Tisserand parameter. The first N candidates are returned.
- `low_thrust_preliminary`: low-thrust transfer preliminary design. A Sims-Flanagan multi-segment mid-impulse direct method builds the NLP, SLSQP solves it with a fully analytic Jacobian, and the backend offers a two-body conic tier and an ephemeris n-body tier.
- `orbit_propagation`: orbit propagation. The Rust integrator kernel supports state transition matrix propagation and terminal event detection.
- `spacetime_transform`: spacetime coordinate transforms. It supports J2000, ITRF93 (SPICE high precision), IAU 2006, a GMAT-compatible native ITRF, and the VNB and LVLH dynamic axes. It also supports joint spacetime transforms for TDT+GCRS and TDB+EBCRS on the r2s2 backend, including relativistic terms.
- `valid_ranges`: legal parameter ranges and discrete options of `design_orbit` and family generation under each condition. Value sets are frozen per package version.

### Orbit catalog (Catalog)

The catalog takes `records/*.json + *.npz` as its source of truth. `catalog.db` is only a rebuildable index.

- `orbit_family_generation`: orbit family generation covering `halo`, `nrho`, `axial`, `lyapunov`, `vertical`, `lissajous`, `short_period_orbit`, `long_period_orbit`, `horseshoe`, `dro`, `direct_prograde_orbit`, `low_lunar_orbit`, `resonant_orbit`, and the period-doubling `figure_eight` and `ring`. For `lissajous` on L4 and L5 it fixes the out-of-plane amplitude and scans the in-plane amplitude over an envelope of (0, 40000] km. With the catalog enabled, members are ingested one by one and a whole family can be retrieved by `family_id`. The baseline data shipped with the repository are `baseline-lissajous-l4` and `baseline-lissajous-l5`. The family generation amplitude envelope and the baseline import are described in the L4/L5 subsection of the mission orbit workflow page on the documentation site.
- `catalog_query`: multi-dimensional filtered query returning a summary list.
- `catalog_get`: full record by `record_id`, including array segments and the request snapshot.
- `catalog_tag`: write teaching labels, replacing the existing labels as a whole.
- `catalog_export`: package and export a query subset. The export opens directly as a catalog.
- `catalog_terminology`: taxonomy label legend plus the closed value sets of `orbit_family` and `transfer_type`, with no arguments.
- `catalog_delete`: delete a record by `record_id`, irreversible.
- `catalog_sweep`: batch parameter space sweep into the catalog, supporting a Jacobi energy window and amplitude and periapsis altitude grids. The lunar-centred family `direct_prograde_orbit` has no libration point dimension.

### Region analysis (Spatiography)

- `spatiography_scales`: analytical region scale computation.
- `spatiography_classify`: five-region classification.
- `spatiography_interval_classify`: interval five-region classification with uncertainty, returning both a possible region label and a definite region label.
- `spatiography_boundaries`: region boundary geometry.
- `spatiography_resonance_atlas`: resonance atlas.
- `spatiography_dynamical_map`: six-domain two-layer fate map.

### Numerical kernels and SPICE

This layer is shared by all tools.

- Rust integrator kernels: single-step RK (PD45, PD78, RK89), Adams multistep, and the Stormer-Cowell second-order integrator. State transition matrix propagation and event detection are supported, and event semantics include terminal and direction.
- Dynamical models: CR3BP for fast design, ephemeris N-body with SPICE for precise extrapolation, BCR4BP with analytic solar perturbation, and conversion among the three.
- High-precision force models: point mass and third-body gravity, spherical harmonic gravity fields including solid tides, the ECOM 9-coefficient solar radiation pressure, atmospheric drag, solar radiation pressure, and continuous thrust.
- SPICE ephemeris and time management: kernel loading, the UTC, TDB, and TAI time scales, and body state and frame rotation queries.

## Calling the toolkit

For in-process calls see the quick start. Each CLI tool maps to one subcommand with underscores turned into hyphens, for example `e2m2e design-orbit --help`.

MCP needs an optional dependency:

```bash
uv pip install "e2m2e[mcp]"
```

Register the server in the `mcpServers` configuration of your MCP client, as in the example below. `command` points at the `e2m2e` executable in the environment where e2m2e is installed. When `cwd` points at the repository root, the server finds the ephemeris kernels under `kernels/`. When the kernels live elsewhere, set `SPICE_KERNEL_DIR` in `env`.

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

Once configured, you can start tasks in natural language from the client, for example:

> Design a southern L2 NRHO with a 3000 km periapsis altitude.

## Documentation

The documentation is organized by task, walking page by page from installation and the first orbit through design, propagation, station keeping, transfer, the catalog, regions, coordinates, and troubleshooting. The reference layer is generated by `scripts/gen_docs.py` from source docstrings and field descriptions. The site is not published for now, so build it locally and preview it in `public/`:

```bash
make docs
```

`make docs` builds with the Node dependencies pinned by `docs/package-lock.json` and writes the site files to `public/`. Building the docs needs no project install, Rust, or SPICE, and the CI `docs-check` job runs the same commands on every PR.

Design decision records are in [docs/adr/](docs/adr/). From ADR 0043 onward they are written in Chinese. Earlier entries are English historical archives. The authoritative descriptions of interface fields are the field descriptions in the request and response models, and CLI `--help` and the MCP schema come from the same source.

### Related sites

<a href="https://cislunarspace.cn"><picture><source media="(prefers-color-scheme: dark)" srcset="assets/cislunarspace-dark.png"><img src="assets/cislunarspace.png" alt="cislunarspace.cn" width="120"></picture></a>

The [Cislunar Space Guide](https://cislunarspace.cn) collects the concepts, orbit families, and engineering practice of cislunar space, with entries organized in Chinese and English.

## Repository tour

This section follows one `design_orbit` call through the modules it touches, to help you locate files while reading the source. Layer responsibilities and dependency directions are in the Architecture & Data Flow section of [AGENTS.md](AGENTS.md).

`Facade.design_orbit` is in `e2m2e/api/facade.py`. It first validates the parameters and fills defaults with the request model in `e2m2e/api/models/design.py`, then enters `e2m2e/algorithm/design/design_orbit.py` and dispatches on `orbit_type`. Taking a CR3BP family as an example, `e2m2e/algorithm/family/orbits` selects the family and provides the initial guess, `e2m2e/algorithm/dynamics` builds the synodic dynamics and the libration points, `e2m2e/algorithm/coordinate/synodic_j2000.py` rotates the shooting nodes to J2000, and `e2m2e/algorithm/forces` assembles the force model from the perturbation switches. Unstable families such as Halo and NRHO use segment shooting, stable orbits such as DRO use multiple shooting, and the request model normalizes the correction method per family.

Shooting and integration enter the Rust extension through `e2m2e/integrators.py`, implemented in `crates/e2m2e-integrators`, with force models and state transition matrices in `crates/e2m2e-forces`. Constants come from `e2m2e/data/constants/constants.toml`, ephemerides come from the SPICE kernels loaded by `e2m2e/data/kernels`, and precomputed sampling tables are used during shooting. Results return to the interface layer and are assembled into `DesignOrbitResponse`. With the catalog enabled, `build_design_record` in `e2m2e/api/catalog_ingest.py` builds the record, `Facade.design_orbit` ingests it through `Catalog.auto_ingest`, and the record is written into the directory given by `catalog_dir` (`Config` or `E2M2E_CATALOG_DIR`). When that is unset, the call reports `CATALOG_NOT_CONFIGURED`.

## Development and checks

Build the development environment with `make dev`. Use `make dev-release` for interactive exploration or performance work.

```bash
make test    # Rust workspace and full Python tests
make check   # formatting, lint, types, and architecture gates
```

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). Issue and PR templates, labels, the status pipeline, and the conventions for writing body text are all there.

## Citation

If e2m2e helps your research, please cite:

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

## License

Apache License 2.0, see [LICENSE](LICENSE) for the terms. The exception is `crates/e2m2e-levelset`: it derives from ToolboxLS, is licensed under the ACM non-commercial license, and wheels containing its compiled output are bound by those terms as well. Third-party components are licensed under their own terms, see [NOTICE](NOTICE). Versions 3.1.11 through 5.9.11 released before 2026-11-04 stay under the Apache 2.0 license they were published with.
