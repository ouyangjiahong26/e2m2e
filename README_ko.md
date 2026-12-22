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
[![cislunarspace.cn](https://img.shields.io/badge/cislunarspace.cn-%EA%B0%80%EC%9D%B4%EB%93%9C-16213e)](https://cislunarspace.cn)

e2m2e는 시스루나 공간의 다양한 작업에 필요한 알고리즘을 담은 시스루나 공간 도구 모음입니다. 시스루나 공간에서 수행되는 작업이라면 필요한 알고리즘과 기능을 e2m2e에서 찾아 작업별로 조합할 수 있으며, 안정적이고 높은 충실도로 구현됩니다.

공개 진입점은 작업과 기능별로 독립적으로 구성됩니다. 궤도 설계에는 `design_orbit`, 궤도 전파에는 `orbit_propagation`, 궤도 유지에는 `control_orbit`, 시공간 변환에는 `TimeFrameSystem`, 궤도 카탈로그에는 `Catalog`를 사용합니다. 같은 도구는 CLI, MCP, GUI sidecar에서도 사용할 수 있습니다. 네 진입점은 하나의 도구 목록과 요청 모델을 공유하므로 인자 설명을 따로 유지하지 않습니다.

## 적용 범위

Python 프로그램, 명령줄, MCP 클라이언트에서 시스루나 공간 작업에 필요한 알고리즘을 호출해야 하는 개발자를 대상으로 합니다. 주요 기능은 다음과 같습니다.

- CR3BP 궤도 설계와 궤도 패밀리 생성. Halo, NRHO, DRO, Lyapunov, Lissajous, 저월 궤도, 지구 근접 궤도 유형을 포함합니다.
- 천체력 보정, 궤도 전파, 상태 전이 행렬, 이벤트 검출, 고정밀 힘 모델.
- 시스루나 및 지심 전이 설계. Lambert, 호만, 달 중력 도움, 약 안정 경계, 패치드 코닉, 연속 저추력을 다룹니다.
- 궤도 유지 시뮬레이션, 시공간 좌표 변환, 궤도 카탈로그.

시스루나 공간 구역 분석, HJB와 레벨셋 도구 체인, 행성간 중력 도움 및 저추력 예비 설계는 각각 별도 저장소 [e2m2e-spatiography](https://github.com/ouyangjiahong26/e2m2e-spatiography), [e2m2e-hjb](https://github.com/ouyangjiahong26/e2m2e-hjb), [e2m2e-interplanetary](https://github.com/ouyangjiahong26/e2m2e-interplanetary)에서 유지됩니다.

e2m2e의 지원되는 사용 방식은 설치 안내에 따라 SPICE 커널을 먼저 준비해야 합니다.

## 설치

배포판은 wheel만 제공하고 sdist는 제공하지 않습니다. 공개 PyPI에서 설치합니다.

```bash
uv pip install e2m2e
```

현재 공개 wheel은 linux x86_64와 windows x86_64를 지원합니다. Linux wheel은 glibc 2.35 이상을 요구하며 Python 3.10의 abi3 인터페이스로 Python 3.10부터 3.13까지를 포함합니다. 플랫폼 조합과 릴리스 절차는 [docs/release.rst](docs/release.rst)에 있습니다.

SPICE 커널은 wheel에 포함되지 않습니다. 처음 사용하기 전에 [e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets)에서 커널을 반드시 내려받고 다음과 같이 설정합니다.

```bash
export SPICE_KERNEL_DIR=/path/to/kernels
```

소스에서 개발하는 경우는 다음과 같습니다.

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev`는 Python 의존성, CSPICE, 필수 SPICE 커널, Rust 확장을 준비합니다. 커널 내려받기에 실패하면 명령이 중단됩니다. Windows 사용자는 `make`를 먼저 설치해야 하며, 예를 들어 Scoop을 씁니다.

```powershell
scoop install make
```

## 빠른 시작

다음 호출은 시스루나 공간의 L2 Halo 궤도를 설계하고 7일 동안 전파합니다.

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

`initial_state`는 요청한 시점에서 천체력 보정을 마친 GCRS 상태이며 단위는 km와 km/s입니다. 전체 응답 모델, 인자 범위, 실패 상태는 문서 사이트 참조 페이지에 있습니다.

## 작업별 도구 선택

| 작업 | 진입점 |
| --- | --- |
| 단일 궤도 설계 | `design_orbit` |
| 궤도 패밀리 생성, 스캔, 조회 | `design_orbit`, `Catalog.catalog_query` |
| 궤도 전파 | `orbit_propagation` |
| 전이 설계 | `design_orbit` |
| 다체 궤적 최적화 | `optimize_trajectory` |
| 궤도 유지 | `control_orbit` |
| 좌표와 시공간 변환 | `TimeFrameSystem` |

전체 도구 목록은 `tool_inventory(default_tool_providers())`가 생성합니다. 호출 측에서 고정 목록을 복제하지 않습니다. 도구의 요청 모델은 CLI 도움말과 MCP 스키마를 함께 생성합니다.

## 호출 방법

### Python API

```python
from e2m2e.api import valid_ranges

result = valid_ranges()
print(result.status.name)
```

### CLI

도구 이름의 밑줄은 하이픈으로 바뀝니다.

```bash
e2m2e design-orbit --help
e2m2e orbit-propagation --help
```

### MCP

MCP 선택 의존성을 설치합니다.

```bash
uv pip install "e2m2e[mcp]"
e2m2e mcp-serve
```

`e2m2e mcp-serve`를 MCP 클라이언트의 stdio 서버로 등록합니다. 긴 작업은 별도 worker 프로세스에서 실행하며 취소할 때 그 프로세스를 종료합니다.

### GUI sidecar

stdio sidecar가 필요하면 다음 명령을 실행합니다.

```bash
e2m2e serve-stdio
```

sidecar는 MCP, CLI와 같은 도구 메타데이터와 텍스트 봉투를 씁니다. 큰 배열은 저장소 공통의 `E2M2` 프레임 형식으로 전송합니다.

## 문서와 소스 구성

문서 사이트는 작업 단위로 구성하며 설치, 궤도 설계, 전파, 전이, 궤도 카탈로그, 좌표 변환, 문제 해결을 다룹니다.

```bash
make docs
```

아키텍처 규약은 [docs/conventions.md](docs/conventions.md)에, 용어는 [GLOSSARY.md](GLOSSARY.md)에 있습니다. 소스를 읽기 시작할 때는 [저장소 안내](docs/guide/concepts.md)가 도움이 됩니다.

저장소의 계층은 다음과 같습니다. `e2m2e/data/`가 상수와 커널 데이터를 제공하고, Rust crate가 수치 경로를 맡고, `e2m2e/algorithm/`이 영역 문제를 편성하고, `e2m2e/api/`가 호출 경계를 정합니다.

## 개발과 검증

```bash
make dev
make test-python
make test-rust
make check
```

`uv sync`를 그대로 실행하지 마십시오. 프로젝트의 Python 명령은 `uv run --no-sync`를 씁니다. 개발 명령, 테스트 표시, 아키텍처 검사는 [AGENTS.md](AGENTS.md)에 있습니다.

## 기여, 릴리스, 라이선스

기여 절차는 [CONTRIBUTING.md](CONTRIBUTING.md)에 있습니다. 릴리스 노트 원본 파일과 이후 템플릿은 [docs/releases/](docs/releases/)에 있습니다.

라이선스는 Apache License 2.0이며 조항은 [LICENSE](LICENSE)에 있습니다. 제3자 구성 요소는 [NOTICE](NOTICE)에 있습니다.

e2m2e가 연구에 도움이 되었다면 다음과 같이 인용해 주십시오.

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Cislunar Toolset},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

개념 배경은 같은 저자가 관리하는 [시스루나 공간 입문 안내서](https://cislunarspace.cn)를 참고하십시오.
