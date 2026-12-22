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
[![cislunarspace.cn](https://img.shields.io/badge/cislunarspace.cn-gu%C3%ADa-16213e)](https://cislunarspace.cn)

e2m2e es un conjunto de herramientas para el espacio cislunar que reúne los algoritmos necesarios para las distintas tareas en el espacio cislunar. Cualquiera que sea la tarea que se realice en el espacio cislunar, los algoritmos y capacidades necesarios se encuentran en e2m2e y se combinan por tarea, implementados de forma estable y de alta fidelidad.

La API pública se organiza por tarea y capacidad: `design_orbit` para el diseño de órbitas, `orbit_propagation` para la propagación, `control_orbit` para el mantenimiento orbital, `TimeFrameSystem` para la conversión de tiempo y marcos de referencia y `Catalog` para el catálogo de órbitas. Las mismas herramientas están disponibles desde la CLI, MCP y el sidecar GUI. Las cuatro entradas comparten un único inventario de herramientas y un único conjunto de modelos de petición, por lo que la documentación de los parámetros no se mantiene por separado.

## Alcance

Está dirigido a desarrolladores que necesitan algoritmos para tareas en el espacio cislunar desde un programa Python, la línea de comandos o un cliente MCP. Sus capacidades principales son:

- Diseño de órbitas CR3BP y generación de familias de órbitas, incluidos los tipos Halo, NRHO, DRO, Lyapunov, Lissajous, órbitas lunares bajas y órbitas cercanas a la Tierra.
- Corrección con efemérides, propagación de órbitas, matrices de transición de estado, detección de eventos y modelos de fuerzas de alta fidelidad.
- Diseño de transferencias cislunares y geocéntricas: Lambert, Hohmann, asistencia gravitatoria lunar, límite de baja estabilidad, cónicas empalmadas y empuje bajo continuo.
- Simulación del mantenimiento orbital, transformaciones de coordenadas espacio-temporales y catálogo de órbitas.

El análisis de particiones del espacio cislunar, la cadena de herramientas HJB y conjuntos de nivel, y las asistencias gravitatorias interplanetarias y el prediseño de bajo empuje se mantienen en repositorios independientes: [e2m2e-spatiography](https://github.com/ouyangjiahong26/e2m2e-spatiography), [e2m2e-hjb](https://github.com/ouyangjiahong26/e2m2e-hjb) y [e2m2e-interplanetary](https://github.com/ouyangjiahong26/e2m2e-interplanetary).

El uso compatible de e2m2e exige preparar antes los núcleos SPICE según la guía de instalación.

## Instalación

Las versiones publicadas solo ofrecen wheels, no sdist. Instalación desde el PyPI público:

```bash
uv pip install e2m2e
```

Las wheels públicas actuales admiten linux x86_64 y windows x86_64. Las wheels de Linux exigen glibc 2.35 o superior y usan la interfaz abi3 de Python 3.10 para cubrir Python 3.10 hasta 3.13. La matriz de plataformas y el proceso de publicación están en [docs/release.rst](docs/release.rst).

Los núcleos SPICE no se incluyen en la wheel. Debe descargarlos desde [e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) antes del primer uso y definir:

```bash
export SPICE_KERNEL_DIR=/path/to/kernels
```

Para desarrollar desde el código fuente:

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` prepara las dependencias de Python, CSPICE, los núcleos SPICE obligatorios y la extensión Rust. Si falla la descarga de núcleos, el comando se detiene. En Windows hace falta `make`, por ejemplo con Scoop:

```powershell
scoop install make
```

## Inicio rápido

La siguiente llamada diseña una órbita Halo cislunar en L2 y la propaga durante 7 días:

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

`initial_state` es el estado GCRS corregido con efemérides en la época solicitada, en km y km/s. Las páginas de referencia del sitio de documentación describen el modelo de respuesta completo, los rangos válidos y los estados de fallo.

## Elegir una herramienta por tarea

| Tarea | Entrada |
| --- | --- |
| Diseñar una órbita | `design_orbit` |
| Generar, explorar y consultar familias de órbitas | `design_orbit`, `Catalog.catalog_query` |
| Propagar una órbita | `orbit_propagation` |
| Diseñar una transferencia | `design_orbit` |
| Optimización de trayectoria multicuerpo | `optimize_trajectory` |
| Simular el mantenimiento orbital | `control_orbit` |
| Transformar coordenadas y tiempo | `TimeFrameSystem` |

El inventario completo de herramientas lo genera `tool_inventory(default_tool_providers())`. Quien llama no debe mantener una segunda lista fija. Los mismos modelos de petición generan la ayuda de la CLI y el esquema MCP.

## Cómo llamar

### Python API

```python
from e2m2e.api import valid_ranges

result = valid_ranges()
print(result.status.name)
```

### CLI

Los guiones bajos de los nombres de herramienta pasan a guiones:

```bash
e2m2e design-orbit --help
e2m2e orbit-propagation --help
```

### MCP

Instale las dependencias opcionales de MCP:

```bash
uv pip install "e2m2e[mcp]"
e2m2e mcp-serve
```

Registre `e2m2e mcp-serve` como servidor stdio en su cliente MCP. Las tareas largas se ejecutan en un proceso worker aparte y se cancelan terminando ese proceso.

### GUI sidecar

Para el sidecar stdio ejecute:

```bash
e2m2e serve-stdio
```

El sidecar, MCP y la CLI usan los mismos metadatos de herramientas y el mismo sobre de texto. Los arreglos grandes se transmiten con el formato de trama `E2M2` común al repositorio.

## Documentación y organización del código

El sitio de documentación está organizado por tareas y cubre la instalación, el diseño de órbitas, la propagación, las transferencias, los catálogos, las transformaciones de coordenadas y la resolución de problemas:

```bash
make docs
```

Las convenciones de arquitectura están en [docs/conventions.md](docs/conventions.md) y los términos del dominio en [GLOSSARY.md](GLOSSARY.md). El [recorrido del repositorio](docs/guide/concepts.md) es un buen punto de partida para leer el código.

Las capas son: `e2m2e/data/` aporta constantes y datos de núcleos, los crates de Rust aportan las rutas numéricas, `e2m2e/algorithm/` orquesta los problemas del dominio y `e2m2e/api/` define la frontera de llamada.

## Desarrollo y verificaciones

```bash
make dev
make test-python
make test-rust
make check
```

No ejecute `uv sync` a secas. Los comandos de Python del proyecto usan `uv run --no-sync`. Los comandos de desarrollo, los marcadores de prueba y las comprobaciones de arquitectura están en [AGENTS.md](AGENTS.md).

## Contribución, publicaciones y licencia

Las reglas de contribución están en [CONTRIBUTING.md](CONTRIBUTING.md). Las fuentes de las notas de versión y la plantilla futura están en [docs/releases/](docs/releases/).

El proyecto usa Apache License 2.0, cuyos términos están en [LICENSE](LICENSE). Los componentes de terceros están en [NOTICE](NOTICE).

Si e2m2e ayuda a su investigación, cítelo:

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Cislunar Toolset},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

Para el contexto, véase la [Guía del espacio cislunar](https://cislunarspace.cn), mantenida por el mismo autor.
