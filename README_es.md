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

e2m2e es un conjunto de algoritmos para el espacio cislunar. Cubre órbitas de misión y familias de órbitas CR3BP, propagación con efemérides, diseño de transferencias, mantenimiento orbital, transformaciones de coordenadas espacio-temporales, el catálogo de órbitas y el análisis de regiones del espacio cislunar. Las rutas de cálculo intensivo las ejecuta la extensión Rust `e2m2e._integrators` construida con PyO3, mientras que el lado Python construye los problemas, organiza los algoritmos y define la frontera de la interfaz.

Quien llama puede trabajar en proceso con `from e2m2e.api import Facade`, usar la CLI con `e2m2e <nombre de herramienta>` o llegar a las mismas herramientas desde un cliente MCP con `e2m2e mcp-serve`. Una interfaz gráfica se conecta mediante el protocolo sidecar de `e2m2e serve-stdio`. Las cuatro cadenas de llamada comparten una sola lista de herramientas. Los nombres de herramienta y los modelos de parámetros provienen de `tool_inventory(Facade())`, y tanto el esquema MCP como los argumentos de la CLI se generan a partir de los modelos de petición. La configuración de cada cadena de llamada está en [Cómo llamar](#cómo-llamar).

Para adquirir contexto antes de empezar, véase la base de conocimiento en chino [Guía del espacio cislunar](https://cislunarspace.cn), mantenida por el mismo autor. Empieza por la extensión del espacio y sus condiciones ambientales, continúa con las familias de órbitas y el diseño de transferencias, e incluye un [glosario](https://cislunarspace.cn/glossary/) bilingüe chino-inglés.

## Instalación

Las wheels se publican en PyPI público. Solo se publican wheels, no se publica sdist:

```bash
uv pip install e2m2e
```

Las plataformas admitidas son linux x86_64 y windows x86_64, y las wheels de Linux exigen glibc 2.35 o superior. El proceso de publicación y la matriz de plataformas están en [docs/release.rst](docs/release.rst).

Desarrollo desde el código fuente:

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` sincroniza las dependencias de Python, descarga CSPICE y los núcleos de efemérides, y construye la extensión Rust con maturin.

<details>
  <summary>Instalar make en Windows</summary>
  Windows no incluye `make` por defecto. Instálelo con [Scoop](https://scoop.sh/) en PowerShell:

  ```powershell
  Set-ExecutionPolicy RemoteSigned -Scope CurrentUser
  irm get.scoop.sh | iex
  scoop install make
  ```
</details>

Los núcleos de efemérides SPICE no se distribuyen con el paquete. Los núcleos por defecto están en el paquete `kernels/v2` de [cislunarspace/e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) y se descargan de forma anónima. Los recursos siguen alojados en Jihulab, y trasladar el repositorio de código a GitHub no cambia su dirección. `make dev` los descarga en `kernels/`. Tras instalar una versión publicada, descargue los archivos de núcleo necesarios desde ese registro de paquetes a cualquier directorio y apunte `SPICE_KERNEL_DIR` a ese directorio. La generación de familias y el análisis de regiones en CR3BP puro no necesitan núcleos, mientras que el diseño, la propagación y las transformaciones de coordenadas con efemérides sí.

## Inicio rápido

Diseñemos una órbita Halo alrededor de L2 en el espacio cislunar. Amplitud 30000 km, propagación de 7 días:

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

`design_orbit` devuelve `DesignOrbitResponse`. `status` es el estado de convergencia e `initial_state` es el estado inercial GCRS en la época, en km y km/s, tomado en el primer nodo tras la corrección de efemérides. `states` y `times` contienen la órbita de referencia adimensional en el sistema sinódico. `ephemeris` contiene los datos de efemérides nominales, con posición y velocidad GCRS y campos sinódicos. Aumente `duration` para un arco más largo. Este ejemplo necesita los núcleos SPICE, véase la sección de instalación.

## Alcance del conjunto

e2m2e expone una superficie de herramientas repartida por responsabilidad en tres clases: la entrada de nivel de misión `Facade`, el catálogo de órbitas `Catalog` y el análisis de regiones `Spatiography`. La API en proceso, la CLI, MCP y el sidecar gráfico comparten esa superficie. Las secciones siguientes describen cada clase, la lista completa y sus parámetros provienen de `tool_inventory(Facade())`.

### Herramientas de nivel de misión (Facade)

- `design_orbit`: diseño de órbitas de misión. `orbit_type` cubre `dro`, `direct_prograde_orbit`, `low_lunar_orbit`, `nrho`, `halo`, `lyapunov`, `lissajous`, `axial`, `vertical`, `resonant_orbit`, `elliptical_lunar_frozen_orbit`, los puntos de libración triangulares L4 y L5 con `l4` y `l5` y sus subdivisiones `short_period_orbit`, `long_period_orbit`, `horseshoe`, y los tres tipos cercanos a la Tierra `low_earth_orbit`, `medium_earth_orbit`, `highly_elliptical_orbit`. La cadena abarca corrección diferencial, tiro múltiple y continuación, desde la estimación inicial CR3BP pasando por la corrección de efemérides hasta la propagación de alta precisión. `l4` y `l5` son órbitas de Lissajous de tres frecuencias cuya amplitud en el plano se reparte entre un modo de periodo corto y otro de periodo largo según la convención de reparto igual. La envolvente de amplitud en el plano es (0, 100000] km para `l4` y (0, 95000] km para `l5`. Hay un ejemplo en `examples/main_triangular_lissajous.py`.
- `control_orbit`: simulación Monte Carlo de mantenimiento orbital. Admite tres leyes de control (punto característico, punto objetivo estricto, punto objetivo relajado) junto con simulación de errores de determinación de órbita y empuje y gestión del momento angular con control conjunto de propulsores de actitud. La órbita nominal puede venir de un registro del catálogo o de un objeto de efemérides, y la interfaz solo exige una tabla de estados equidistantes como `NominalOrbit`. El precálculo del conjunto fundamental de soluciones de los modos de Floquet y de los factores de proyección queda fuera del alcance de este repositorio, el motivo está en [.out-of-scope/nominal-orbit-floquet-precompute.md](.out-of-scope/nominal-orbit-floquet-precompute.md).
- `transfer_design`: diseño de transferencias con métodos impulsivos, de baja energía, de bajo empuje y de búsqueda en rejilla. Los impulsivos incluyen resolución de Lambert con barrido porkchop, optimización multiimpulso con el vector primario de Lawden y transferencia directa de Hohmann. Los de baja energía incluyen asistencia gravitatoria lunar, captura balística en la frontera de estabilidad débil y unión de variedades invariantes y secciones de Poincaré. Los de bajo empuje usan una estimación inicial Q-law con tiro o colocación. El método en dos pasos de búsqueda en rejilla más programación no lineal se ejecuta en paralelo en el lado Rust con Rayon.
- `mission_architecture_search`: búsqueda en rejilla de cadenas interplanetarias con múltiples asistencias gravitatorias (MGA). Cada tramo se resuelve con Lambert, los puntos de asistencia se filtran por la condición de módulo igual del sobrevuelo sin propulsión y las restricciones de pericentro, y los candidatos se diagnostican con el parámetro de Tisserand heliocéntrico. Se devuelven los N primeros candidatos.
- `low_thrust_preliminary`: prediseño de transferencias de bajo empuje. Un método directo de Sims-Flanagan con impulsos intermedios segmentados construye el problema no lineal, SLSQP lo resuelve y aporta un jacobiano totalmente analítico. El motor ofrece un nivel cónico de dos cuerpos y otro de n cuerpos con efemérides.
- `orbit_propagation`: propagación de órbitas. El núcleo de integración en Rust admite la propagación de la matriz de transición de estado y la detección de eventos terminales.
- `spacetime_transform`: transformaciones de coordenadas espacio-temporales. Admite J2000, ITRF93 (alta precisión de SPICE), IAU 2006, un ITRF nativo compatible con GMAT y los ejes dinámicos VNB y LVLH. También admite transformaciones conjuntas TDT+GCRS y TDB+EBCRS sobre el motor r2s2, con términos relativistas.
- `valid_ranges`: rangos legales de parámetros y opciones discretas de `design_orbit` y de la generación de familias en cada condición. Los conjuntos de valores se fijan por versión del paquete.

### Catálogo de órbitas (Catalog)

El catálogo toma `records/*.json + *.npz` como fuente de verdad. `catalog.db` es solo un índice reconstruible.

- `orbit_family_generation`: generación de familias de órbitas que cubre `halo`, `nrho`, `axial`, `lyapunov`, `vertical`, `lissajous`, `short_period_orbit`, `long_period_orbit`, `horseshoe`, `dro`, `direct_prograde_orbit`, `low_lunar_orbit`, `resonant_orbit` y las familias con duplicación de periodo `figure_eight` y `ring`. Para `lissajous` en L4 y L5 fija la amplitud fuera del plano y barre la amplitud en el plano con una envolvente de (0, 40000] km. Con el catálogo activado, los miembros se ingresan uno a uno y una familia completa se recupera por `family_id`. Los datos de referencia que acompañan al repositorio son `baseline-lissajous-l4` y `baseline-lissajous-l5`. La envolvente de amplitud de la generación de familias y la importación de los datos de referencia se describen en la subsección L4/L5 de la página del recorrido completo de órbitas de misión del sitio de documentación.
- `catalog_query`: consulta filtrada multidimensional que devuelve una lista de resúmenes.
- `catalog_get`: registro completo por `record_id`, con segmentos de arreglos y la instantánea de la petición.
- `catalog_tag`: escritura de etiquetas didácticas, reemplazando por completo las etiquetas existentes.
- `catalog_export`: empaquetado y exportación de un subconjunto de consulta, el paquete exportado se abre directamente como catálogo.
- `catalog_terminology`: leyenda de etiquetas de taxonomía y conjuntos cerrados de valores de `orbit_family` y `transfer_type`, sin argumentos.
- `catalog_delete`: borrado de un registro por `record_id`, irreversible.
- `catalog_sweep`: barrido por lotes del espacio de parámetros hacia el catálogo, con ventana de energía de Jacobi y rejillas de amplitud y altitud de pericintión. La familia selenocéntrica `direct_prograde_orbit` no tiene dimensión de punto de libración.

### Análisis de regiones (Spatiography)

- `spatiography_scales`: cálculo analítico de escalas de región.
- `spatiography_classify`: clasificación en cinco regiones.
- `spatiography_interval_classify`: clasificación en cinco regiones por intervalos con incertidumbre, devolviendo una etiqueta de región posible y otra de región definida.
- `spatiography_boundaries`: geometría de las fronteras de región.
- `spatiography_resonance_atlas`: atlas de resonancias.
- `spatiography_dynamical_map`: mapa de destino de seis dominios y dos niveles.

### Núcleos numéricos y SPICE

Esta capa la comparten todas las herramientas.

- Núcleos de integración en Rust: Runge-Kutta de un paso (PD45, PD78, RK89), Adams multipaso e integrador de segundo orden de Störmer-Cowell. Se admiten la propagación de la matriz de transición de estado y la detección de eventos, y la semántica de eventos incluye terminal y direction.
- Modelos dinámicos: CR3BP para diseño rápido, N cuerpos con efemérides sobre SPICE para extrapolación precisa, BCR4BP con perturbación solar analítica y conversión entre los tres.
- Modelos de fuerza de alta precisión: gravedad de masas puntuales y de terceros cuerpos, campo gravitatorio en armónicos esféricos con marea sólida, presión de radiación solar de 9 coeficientes ECOM, resistencia atmosférica, presión de radiación solar y empuje continuo.
- Efemérides y gestión del tiempo con SPICE: carga de núcleos, escalas de tiempo UTC, TDB y TAI, y consultas de estado de cuerpos y rotación de marcos.

## Cómo llamar

Las llamadas en proceso están en el inicio rápido. En la CLI cada herramienta corresponde a un subcomando, con los guiones bajos del nombre convertidos en guiones, por ejemplo `e2m2e design-orbit --help`.

MCP necesita una dependencia opcional:

```bash
uv pip install "e2m2e[mcp]"
```

Registre el servidor en la configuración `mcpServers` de su cliente MCP, como en el ejemplo siguiente. `command` apunta al ejecutable `e2m2e` del entorno donde está instalado e2m2e. Cuando `cwd` apunta a la raíz del repositorio, el servidor encuentra los núcleos de efemérides en `kernels/`. Si los núcleos están en otro sitio, fije `SPICE_KERNEL_DIR` en `env`.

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

Una vez configurado, puede lanzar tareas en lenguaje natural desde el cliente, por ejemplo:

> Diseña una NRHO sur alrededor de L2 con altitud de pericintión de 3000 km.

## Documentación

La documentación está organizada por tareas y avanza página a página desde la instalación y la primera órbita hasta diseño, propagación, mantenimiento, transferencias, catálogo, regiones, coordenadas y resolución de problemas. La capa de referencia la genera `scripts/gen_docs.py` a partir de los docstring del código y las descripciones de campos. El sitio no se publica por ahora, construílo localmente y revisalo en `public/`:

```bash
make docs
```

`make docs` construye con las dependencias de Node fijadas por `docs/package-lock.json` y escribe los archivos del sitio en `public/`. Construir la documentación no requiere instalar el proyecto, ni Rust, ni SPICE, y el job `docs-check` de CI ejecuta los mismos comandos en cada PR.

Las decisiones de diseño están en [docs/adr/](docs/adr/). Desde el ADR 0043 se escriben en chino, y las entradas anteriores son archivo histórico en inglés. Las descripciones autorizadas de los campos de interfaz son las descripciones de campo de los modelos de petición y respuesta, y el `--help` de la CLI y el esquema MCP provienen de la misma fuente.

### Sitios relacionados

<a href="https://cislunarspace.cn"><picture><source media="(prefers-color-scheme: dark)" srcset="assets/cislunarspace-dark.png"><img src="assets/cislunarspace.png" alt="cislunarspace.cn" width="120"></picture></a>

La [Guía del espacio cislunar](https://cislunarspace.cn) reúne los conceptos, las familias de órbitas y la práctica de ingeniería del espacio cislunar, con entradas organizadas en chino e inglés.

## Recorrido del repositorio

Esta sección sigue una llamada a `design_orbit` por los módulos que toca, para ayudar a localizar archivos al leer el código. Las responsabilidades de cada capa y las direcciones de dependencia están en la sección Architecture & Data Flow de [AGENTS.md](AGENTS.md).

`Facade.design_orbit` está en `e2m2e/api/facade.py`. Primero valida los parámetros y completa los valores por defecto con el modelo de petición de `e2m2e/api/models/design.py`, luego entra en `e2m2e/algorithm/design/design_orbit.py` y despacha según `orbit_type`. Tomando una familia CR3BP como ejemplo, `e2m2e/algorithm/family/orbits` elige la familia y aporta la estimación inicial, `e2m2e/algorithm/dynamics` construye la dinámica sinódica y los puntos de libración, `e2m2e/algorithm/coordinate/synodic_j2000.py` gira los nodos de tiro a J2000, y `e2m2e/algorithm/forces` ensambla el modelo de fuerzas según los interruptores de perturbación. Las familias inestables como Halo y NRHO usan tiro por segmentos, las órbitas estables como DRO usan tiro múltiple, y el modelo de petición normaliza el método de corrección por familia.

El tiro y la integración entran en la extensión Rust por `e2m2e/integrators.py`, la implementación está en `crates/e2m2e-integrators`, y los modelos de fuerza y las matrices de transición de estado en `crates/e2m2e-forces`. Las constantes vienen de `e2m2e/data/constants/constants.toml`, las efemérides de los núcleos SPICE que carga `e2m2e/data/kernels`, y durante el tiro se usan tablas de muestreo precalculadas. Los resultados vuelven a la capa de interfaz y se ensamblan en `DesignOrbitResponse`. Con el catálogo activado, `build_design_record` de `e2m2e/api/catalog_ingest.py` construye el registro, `Facade.design_orbit` lo ingresa mediante `Catalog.auto_ingest`, y el registro se escribe en el directorio que indica `catalog_dir` (`Config` o `E2M2E_CATALOG_DIR`). Si no está definido, la llamada informa `CATALOG_NOT_CONFIGURED`.

## Desarrollo y comprobaciones

El entorno de desarrollo se construye con `make dev`. Para exploración interactiva o mediciones de rendimiento use `make dev-release`.

```bash
make test    # espacio de trabajo Rust y pruebas completas de Python
make check   # formato, lint, tipos y comprobaciones de arquitectura
```

## Contribuir

Véase [CONTRIBUTING.md](CONTRIBUTING.md). Allí están las plantillas de issue y PR, las etiquetas, el flujo de estados y las convenciones de redacción del cuerpo.

## Citación

Si e2m2e ayuda a su investigación, cite:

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

## Licencia

Apache License 2.0, condiciones en [LICENSE](LICENSE). La excepción es `crates/e2m2e-levelset`: deriva de ToolboxLS, se distribuye bajo la licencia no comercial de ACM, y las wheels que contienen su salida compilada quedan sujetas a las mismas condiciones. Los componentes de terceros siguen sus propias licencias, la declaración está en [NOTICE](NOTICE). Las versiones 3.1.11 a 5.9.11 publicadas antes del 2026-11-04 siguen bajo la licencia Apache 2.0 de su publicación.
