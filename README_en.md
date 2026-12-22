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

e2m2e is a cislunar toolset that hosts the algorithms needed for tasks in cislunar space. Whenever a task takes place in cislunar space, the algorithms and capabilities it needs can be found in e2m2e and combined by task, implemented in a stable and high-fidelity way.

The public API is organized by task and capability: use `design_orbit` for orbit design, `orbit_propagation` for propagation, `control_orbit` for station keeping, `TimeFrameSystem` for time and frame conversion, and `Catalog` for the orbit catalog. The same tools are available through the CLI, MCP, and GUI sidecar. All four entry points share one tool inventory and one set of request models, so parameter documentation is not maintained separately.

## Scope

e2m2e is intended for developers who need algorithms for cislunar space tasks from Python, a command line, or an MCP client. Its main capabilities include:

- CR3BP orbit design and family generation, including Halo, NRHO, DRO, Lyapunov, Lissajous, low-lunar, and near-Earth orbit types.
- Ephemeris correction, propagation, state transition matrices, event detection, and high-fidelity force models.
- Cislunar and geocentric transfer design, covering Lambert, Hohmann, lunar gravity assist, weak stability boundary, patched conic, and continuous low thrust.
- Station-keeping simulation, spacetime coordinate transforms, and orbit catalogs.

Cislunar partition analysis, the HJB and level-set toolchain, and interplanetary gravity assists and low-thrust preliminary design are maintained in separate repositories: [e2m2e-spatiography](https://github.com/ouyangjiahong26/e2m2e-spatiography), [e2m2e-hjb](https://github.com/ouyangjiahong26/e2m2e-hjb), and [e2m2e-interplanetary](https://github.com/ouyangjiahong26/e2m2e-interplanetary).

Supported use of e2m2e requires preparing SPICE kernels as described in the installation guide.

## Installation

Releases provide wheels only, not an sdist. Install from public PyPI:

```bash
uv pip install e2m2e
```

Current public wheels support linux x86_64 and windows x86_64. Linux wheels require glibc 2.35 or newer and use the Python 3.10 abi3 interface across Python 3.10 through 3.13. See [docs/release.rst](docs/release.rst) for the platform matrix and release process.

SPICE kernels are not bundled with the wheel. You must download them from [e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) before first use and set:

```bash
export SPICE_KERNEL_DIR=/path/to/kernels
```

For source development:

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` prepares Python dependencies, CSPICE, the required SPICE kernels, and the Rust extension. It stops if the kernel download fails. Windows users need `make`, for example from Scoop:

```powershell
scoop install make
```

## Quick start

The following call designs a cislunar L2 Halo orbit and propagates it for 7 days:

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

`initial_state` is the ephemeris-corrected GCRS state at the requested epoch, in km and km/s. The documentation reference pages describe the full response model, valid ranges, and failure states.

## Choose a tool by task

| Task | Entry point |
| --- | --- |
| Design one orbit | `design_orbit` |
| Generate, scan, and query orbit families | `design_orbit`, `Catalog.catalog_query` |
| Propagate an orbit | `orbit_propagation` |
| Design a transfer | `design_orbit` |
| Multi-body trajectory optimization | `optimize_trajectory` |
| Simulate station keeping | `control_orbit` |
| Transform coordinates and time | `TimeFrameSystem` |

The complete tool inventory is generated by `tool_inventory(default_tool_providers())`. Callers should not maintain a second fixed list. The same request models generate CLI help and MCP schemas.

## Calling the toolkit

### Python API

```python
from e2m2e.api import valid_ranges

result = valid_ranges()
print(result.status.name)
```

### CLI

Underscores in tool names become hyphens:

```bash
e2m2e design-orbit --help
e2m2e orbit-propagation --help
```

### MCP

Install the optional MCP dependencies:

```bash
uv pip install "e2m2e[mcp]"
e2m2e mcp-serve
```

Register `e2m2e mcp-serve` as an stdio server in your MCP client. Long-running tools run in a separate worker process and are cancelled by terminating that process.

### GUI sidecar

Start the stdio sidecar with:

```bash
e2m2e serve-stdio
```

The sidecar, MCP, and CLI use the same tool metadata and text envelope. Large arrays use the repository's shared `E2M2` frame format.

## Documentation and source layout

The documentation site is organized by task and covers installation, orbit design, propagation, transfers, catalogs, coordinate transforms, and troubleshooting:

```bash
make docs
```

Architecture conventions are in [docs/conventions.md](docs/conventions.md), domain terms are in [GLOSSARY.md](GLOSSARY.md), and the [repository tour](docs/guide/concepts.md) is a good starting point for reading the source.

The layers are: `e2m2e/data/` provides constants and kernel data, the Rust crates provide numerical paths, `e2m2e/algorithm/` orchestrates domain problems, and `e2m2e/api/` defines the caller boundary.

## Development and checks

```bash
make dev
make test-python
make test-rust
make check
```

Do not run bare `uv sync`. Project commands use `uv run --no-sync`. Development commands, test markers, and architecture gates are documented in [AGENTS.md](AGENTS.md).

## Contributing, releases, and license

See [CONTRIBUTING.md](CONTRIBUTING.md) for contribution rules. Release sources and the future release template are in [docs/releases/](docs/releases/).

The project is licensed under Apache License 2.0; see [LICENSE](LICENSE). Third-party notices are in [NOTICE](NOTICE).

If e2m2e supports your research, please cite it:

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Cislunar Toolset},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

For background, see the [Cislunar Space Guide](https://cislunarspace.cn) maintained by the same author.
