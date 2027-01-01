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
[![cislunarspace.cn](https://img.shields.io/badge/cislunarspace.cn-%D1%80%D1%83%D0%BA%D0%BE%D0%B2%D0%BE%D0%B4%D1%81%D1%82%D0%B2%D0%BE-16213e)](https://cislunarspace.cn)

e2m2e — это набор инструментов для окололунного пространства, содержащий алгоритмы, необходимые для различных задач в окололунном пространстве. Для любой задачи в окололунном пространстве нужные алгоритмы и возможности можно найти в e2m2e и объединить по задаче, реализовав их стабильно и с высокой точностью.

## Область применения

Для разработчиков, которым нужны алгоритмы задач в окололунном пространстве из программы на Python. Основные возможности:

- Проектирование орбит CR3BP и генерация семейств орбит, включая Halo, NRHO, DRO, Lyapunov, Lissajous, низкие окололунные и околоземные типы орбит.
- Эфемеридная коррекция, прогнозирование орбит, матрицы перехода состояния, обнаружение событий и модели сил высокой точности.
- Проектирование перелётов в окололунном и околоземном пространстве: Ламберт, Гоман, гравитационный манёвр у Луны, слабо устойчивая граница, метод склейки конических сечений и непрерывная малая тяга.
- Моделирование удержания орбиты, преобразования пространственно-временных координат и каталог орбит.

Анализ разбиения окололунного пространства, инструментарий HJB и множества уровней, а также межпланетные гравитационные манёвры и предварительное проектирование с малой тягой поддерживаются в отдельных репозиториях: [e2m2e-spatiography](https://github.com/ouyangjiahong26/e2m2e-spatiography), [e2m2e-hjb](https://github.com/ouyangjiahong26/e2m2e-hjb), [e2m2e-interplanetary](https://github.com/ouyangjiahong26/e2m2e-interplanetary).

Поддерживаемое использование e2m2e требует заранее подготовить ядра SPICE по руководству по установке.

## Установка

В выпусках публикуются только колёса, sdist не выпускается. Установка с открытого PyPI:

```bash
uv pip install e2m2e
```

Текущие открытые колёса поддерживают linux x86_64 и windows x86_64. Колёса Linux требуют glibc 2.35 или новее и используют интерфейс abi3 Python 3.10 для версий с 3.10 по 3.13. Матрица платформ и порядок выпуска описаны в [docs/release.rst](docs/release.rst).

Ядра SPICE не входят в колесо. Перед первым использованием их необходимо загрузить из [e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) и задать переменную:

```bash
export SPICE_KERNEL_DIR=/path/to/kernels
```

Разработка из исходного кода:

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` готовит зависимости Python, CSPICE, обязательные ядра SPICE и расширение Rust. При ошибке загрузки ядер команда прерывается. В Windows нужен `make`, например из Scoop:

```powershell
scoop install make
```

## Быстрый старт

Следующий вызов проектирует окололунную орбиту Halo у точки L2 и прогнозирует её на 7 суток:

```python
from e2m2e.orbit import DesignOrbitRequest, design_orbit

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

`initial_state` это состояние GCRS на заданную эпоху после эфемеридной коррекции, в км и км/с. Полная модель ответа, допустимые диапазоны и состояния отказа описаны на справочных страницах сайта документации.

## Выбор инструмента по задаче

| Задача | Вход |
| --- | --- |
| Проектирование одной орбиты | `design_orbit` |
| Генерация, сканирование и запрос семейств орбит | `design_orbit`, `Catalog.catalog_query` |
| Прогнозирование орбиты | `orbit_propagation` |
| Проектирование перелёта | `design_orbit` |
| Оптимизация многотельной траектории | `optimize_trajectory` |
| Моделирование удержания орбиты | `control_orbit` |
| Преобразование координат и времени | `TimeFrameSystem` |

## Как вызывать

### Python API

```python
from e2m2e.orbit import DesignOrbitRequest, design_orbit

result = design_orbit(
    DesignOrbitRequest.model_validate(
        {"kind": "orbit_design", "orbit_type": "dro", "amplitude": 10000.0}
    )
)
print(result.members[0].orbit.status.name)
```

## Документация и структура исходного кода

Сайт документации организован по задачам и охватывает установку, проектирование орбит, прогнозирование, перелёты, каталог орбит, преобразования координат и поиск неисправностей:

```bash
make docs
```

Архитектурные соглашения записаны в [docs/conventions.md](docs/conventions.md), термины в [GLOSSARY.md](GLOSSARY.md). Начать чтение исходного кода удобно с [обзора репозитория](docs/guide/concepts.md).

Уровни репозитория таковы: `e2m2e/data/` даёт константы и данные ядер, крейты Rust несут численные пути, `e2m2e/algorithm/` организует предметные задачи, `e2m2e/orbit/`, `e2m2e/coordinate/` и `e2m2e/catalog/` задают границу вызова.

## Разработка и проверки

```bash
make dev
make test-python
make test-rust
make check
```

Не запускайте `uv sync` без опций. Команды проекта на Python используют `uv run --no-sync`. Команды разработки, маркеры тестов и архитектурные проверки описаны в [AGENTS.md](AGENTS.md).

## Участие, выпуски и лицензия

Порядок участия описан в [CONTRIBUTING.md](CONTRIBUTING.md). Исходные файлы заметок о выпуске и дальнейший шаблон лежат в [docs/releases/](docs/releases/).

Проект распространяется по Apache License 2.0, условия в [LICENSE](LICENSE). Сведения о сторонних компонентах в [NOTICE](NOTICE).

Если e2m2e помогает вашим исследованиям, процитируйте:

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Cislunar Toolset},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {1.0.0},
  year = {2026},
}
```

Для знакомства с основами обратитесь к [Руководству по окололунному пространству](https://cislunarspace.cn), которое ведёт тот же автор.
