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

e2m2e는 시스루나 공간 알고리즘 도구 모음입니다. CR3BP 임무 궤도와 궤도 패밀리, 천체력 전파, 전이 설계, 궤도 유지, 시공간 좌표 변환, 궤도 카탈로그, 시스루나 공간 영역 분석을 다룹니다. 계산량이 많은 경로는 PyO3로 만든 Rust 확장 `e2m2e._integrators`가 맡고, Python 쪽은 문제 구성, 알고리즘 편성, 인터페이스 경계를 담당합니다.

호출자는 프로세스 안에서 `from e2m2e.api import Facade`로 바로 호출하거나, `e2m2e <도구 이름>`으로 CLI를 쓰거나, `e2m2e mcp-serve`를 통해 MCP 클라이언트에서 같은 도구 집합을 쓸 수 있습니다. GUI는 `e2m2e serve-stdio`의 sidecar 프로토콜로 연결합니다. 네 가지 호출 경로는 하나의 도구 목록을 공유합니다. 도구 이름과 인자 모델은 `tool_inventory(Facade())`가 기준이며, MCP 스키마와 CLI 인자는 모두 요청 모델에서 생성됩니다. 호출 경로별 설정은 [호출 방법](#호출-방법)에 있습니다.

착수 전에 배경을 보충하려면 같은 저자가 관리하는 중국어 지식 베이스인 [시스루나 공간 입문 안내서](https://cislunarspace.cn)를 보십시오. 공간의 범위와 환경 특성에서 시작해 궤도 패밀리와 전이 설계로 이어지며, 중국어와 영어 대역 [용어 사전](https://cislunarspace.cn/glossary/)도 함께 있습니다.

## 설치

wheel은 공개 PyPI에 배포하며 wheel만 배포하고 sdist는 배포하지 않습니다.

```bash
uv pip install e2m2e
```

지원 플랫폼은 linux x86_64와 windows x86_64이며, Linux wheel은 glibc 2.35 이상을 요구합니다. 배포 절차와 플랫폼 표는 [docs/release.rst](docs/release.rst)에 있습니다.

소스에서 개발하려면 다음과 같이 합니다.

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev`는 Python 의존성을 동기화하고 CSPICE와 천체력 커널을 내려받고 maturin으로 Rust 확장을 빌드합니다.

<details>
  <summary>Windows에서 make 설치</summary>
  Windows는 기본으로 `make`를 제공하지 않습니다. [Scoop](https://scoop.sh/)으로 설치할 수 있고, PowerShell에서 차례로 실행합니다.

  ```powershell
  Set-ExecutionPolicy RemoteSigned -Scope CurrentUser
  irm get.scoop.sh | iex
  scoop install make
  ```
</details>

SPICE 천체력 커널은 패키지에 포함되지 않습니다. 기본 커널은 [cislunarspace/e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets)의 `kernels/v2` 패키지에 있고 익명으로 내려받을 수 있습니다. 자산은 계속 Jihulab에 두며, 소스 저장소를 GitHub로 옮겨도 자산 주소는 바뀌지 않습니다. `make dev`가 `kernels/`로 자동으로 내려받습니다. 배포판을 설치한 뒤에는 필요한 커널 파일을 그 패키지 저장소에서 임의의 디렉터리로 내려받고 `SPICE_KERNEL_DIR`이 그 디렉터리를 가리키게 합니다. 순수 CR3BP 패밀리 생성과 영역 분석에는 커널이 필요 없고, 천체력을 쓰는 설계, 전파, 좌표 변환에는 필요합니다.

## 빠른 시작

시스루나 공간의 L2 Halo 궤도를 설계합니다. 진폭 30000 km, 7일 예보입니다.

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

`design_orbit`는 `DesignOrbitResponse`를 돌려줍니다. `status`는 수렴 상태이고, `initial_state`는 역원기 GCRS 관성계 상태로 단위는 km와 km/s이며 천체력 보정 후 첫 노드에서 취합니다. `states`와 `times`가 무차원 회합 좌표계 기준 궤도입니다. `ephemeris`는 공칭 천체력 데이터로 GCRS 위치, 속도, 회합 좌표계 필드를 담습니다. 더 긴 호가 필요하면 `duration`을 늘립니다. 이 예제에는 SPICE 커널이 필요하고 받는 방법은 설치 절에 있습니다.

## 제공 범위

e2m2e는 하나의 도구 집합을 세 클래스로 나누어 제공합니다. 임무 수준 진입점 `Facade`, 궤도 카탈로그 `Catalog`, 영역 분석 `Spatiography`입니다. 프로세스 내 API, CLI, MCP, GUI sidecar가 이 도구 집합을 공유합니다. 아래에서 클래스별로 설명하며 전체 목록과 인자는 `tool_inventory(Facade())`가 기준입니다.

### 임무 수준 도구(Facade)

- `design_orbit`: 임무 궤도 설계. `orbit_type`은 `dro`, `direct_prograde_orbit`, `low_lunar_orbit`, `nrho`, `halo`, `lyapunov`, `lissajous`, `axial`, `vertical`, `resonant_orbit`, `elliptical_lunar_frozen_orbit`을 다루고, L4와 L5 삼각 평형점은 `l4`, `l5`와 그 `short_period_orbit`, `long_period_orbit`, `horseshoe` 세분을 포함하며, 지구 근처 세 종류 `low_earth_orbit`, `medium_earth_orbit`, `highly_elliptical_orbit`도 포함합니다. 미분 보정, 다중 사격법, 연속법을 갖추어 CR3BP 초기 추정에서 천체력 보정을 거쳐 고정밀 예보까지 한 흐름으로 처리합니다. L4와 L5의 `l4`, `l5`는 삼주파 리사주 궤도로, 면내 진폭을 균등 분배 규약에 따라 단주기와 장주기 두 모드로 나눕니다. 면내 진폭 포락선은 `l4`가 (0, 100000] km, `l5`가 (0, 95000] km입니다. 예제는 `examples/main_triangular_lissajous.py`에 있습니다.
- `control_orbit`: 궤도 유지 몬테카를로 시뮬레이션. 특징점, 목표점 엄격, 목표점 완화의 세 제어 법칙과 함께 궤도 결정과 추력 오차 시뮬레이션, 자세 추력기를 결합한 각운동량 관리를 다룹니다. 공칭 궤도는 카탈로그 기록이나 천체력 객체에서 연결할 수 있고, 인터페이스는 `NominalOrbit` 같은 등간격 상태표만 요구합니다. Floquet 모드 기저 해 집합과 사영 인자의 사전 계산은 이 저장소의 범위 밖이며, 이유는 [.out-of-scope/nominal-orbit-floquet-precompute.md](.out-of-scope/nominal-orbit-floquet-precompute.md)에 있습니다.
- `transfer_design`: 전이 궤도 설계로 충격, 저에너지, 저추력, 격자 탐색 네 가지를 다룹니다. 충격 방식에는 Lambert 해법과 porkchop 스캔, Lawden 주벡터 다중 충격 최적화, 직접 호만 전이가 포함됩니다. 저에너지 방식에는 달 중력 도움, 약 안정 경계 탄도 포획, 불변 다양체와 푸앵카레 단면 연결이 포함됩니다. 저추력 방식은 Q-law 초기 추정에 사격법이나 배치법을 조합합니다. 격자 탐색과 비선형 계획의 2단계 방식은 Rust 쪽에서 Rayon으로 병렬 실행합니다.
- `mission_architecture_search`: 행성 간 다중 중력 도움(MGA) 격자 탐색. 각 구간(leg)은 Lambert로 풀고, 도움 지점은 무추력 플라이바이 등 모듈러스 조건과 근점 제약으로 걸러 내며, 태양 중심 Tisserand 매개변수로 진단해 상위 N개 후보를 돌려줍니다.
- `low_thrust_preliminary`: 저추력 전이 예비 설계. Sims-Flanagan 다단 중간 충격 직접법으로 NLP를 구성하고 SLSQP로 풀어 완전 해석 야코비안을 줍니다. 백엔드는 이체 conic과 천체력 n체 두 단계입니다.
- `orbit_propagation`: 궤도 예보. Rust 적분 커널이 상태 전이 행렬 전파와 종단 사건 검출을 지원합니다.
- `spacetime_transform`: 시공간 좌표 변환. J2000, ITRF93(SPICE 고정밀), IAU 2006, GMAT 호환 자체 ITRF, VNB와 LVLH 동적 좌표축을 다룹니다. TDT+GCRS와 TDB+EBCRS의 시공간 동시 변환도 r2s2 백엔드로 지원하며 상대론 항을 포함합니다.
- `valid_ranges`: `design_orbit`과 패밀리 생성의 조건별 유효 인자 범위와 이산 선택지를 조회합니다. 값 범위는 패키지 판마다 고정됩니다.

### 궤도 카탈로그(Catalog)

궤도 카탈로그는 `records/*.json + *.npz`를 정보원으로 삼고 `catalog.db`는 다시 만들 수 있는 색인일 뿐입니다.

- `orbit_family_generation`: 궤도 패밀리 생성으로 `halo`, `nrho`, `axial`, `lyapunov`, `vertical`, `lissajous`, `short_period_orbit`, `long_period_orbit`, `horseshoe`, `dro`, `direct_prograde_orbit`, `low_lunar_orbit`, `resonant_orbit`, 주기 배가의 `figure_eight`와 `ring`을 다룹니다. `lissajous`는 L4와 L5에서 면외 진폭을 고정하고 면내 진폭을 (0, 40000] km 포락선으로 훑습니다. 카탈로그를 켜면 구성원마다 등록하고 `family_id`로 패밀리 전체를 가져올 수 있습니다. 저장소에 함께 있는 기준 데이터는 `baseline-lissajous-l4`와 `baseline-lissajous-l5`이고, 패밀리 생성 진폭 포락선과 기준 데이터 가져오기는 문서 사이트 임무 궤도 전 과정 페이지의 L4/L5 소절에 있습니다.
- `catalog_query`: 다차원 필터 조회로 요약 목록을 돌려줍니다.
- `catalog_get`: `record_id`로 전체 기록을 가져오며 배열 구간과 요청 스냅숏을 포함합니다.
- `catalog_tag`: 교육용 라벨을 쓰고 기존 라벨을 통째로 바꿉니다.
- `catalog_export`: 조회 부분집합을 묶어 내보내며, 내보낸 패키지는 그대로 카탈로그로 열 수 있습니다.
- `catalog_terminology`: 분류 라벨 범례, `orbit_family`와 `transfer_type`의 닫힌 값 집합을 돌려줍니다. 인자는 없습니다.
- `catalog_delete`: `record_id`로 기록을 삭제하며 되돌릴 수 없습니다.
- `catalog_sweep`: 인자 공간을 일괄 훑어 등록하며 Jacobi 에너지 창과 진폭, 근월점 고도 격자를 지원합니다. 월심 패밀리 `direct_prograde_orbit`에는 평형점 차원이 없습니다.

### 영역 분석(Spatiography)

- `spatiography_scales`: 영역 해석 척도 계산.
- `spatiography_classify`: 다섯 영역 분류.
- `spatiography_interval_classify`: 불확실성을 가진 구간화 다섯 영역 분류로 가능 영역과 확정 영역 두 라벨을 냅니다.
- `spatiography_boundaries`: 영역 경계 기하.
- `spatiography_resonance_atlas`: 공명 지도.
- `spatiography_dynamical_map`: 여섯 영역 두 층 운명 지도.

### 수치 커널과 SPICE

이 층은 모든 도구가 공유합니다.

- Rust 적분 커널: 단일 단계 RK(PD45, PD78, RK89), Adams 다단계, Störmer-Cowell 2차 적분. 상태 전이 행렬 전파와 사건 검출을 지원하며 사건 의미는 terminal과 direction을 포함합니다.
- 역학 모델: 빠른 설계용 CR3BP, SPICE로 정밀 외삽하는 천체력 N체, 태양 해석 섭동을 포함한 BCR4BP, 그리고 세 가지 사이의 변환.
- 고정밀 힘 모델: 질점과 제3체 중력, 고체 조석을 포함한 구면 조화 중력장, ECOM 9계수 태양 복사압, 대기 항력, 태양 복사압, 연속 추력.
- SPICE 천체력과 시간 관리: 커널 적재, UTC, TDB, TAI 시간 척도, 천체 상태와 좌표계 회전 조회.

## 호출 방법

프로세스 내 호출은 빠른 시작을 보십시오. CLI에서 각 도구는 하위 명령 하나에 대응하고 도구 이름의 밑줄은 하이픈이 됩니다. 예를 들어 `e2m2e design-orbit --help`입니다.

MCP에는 선택 의존성이 필요합니다.

```bash
uv pip install "e2m2e[mcp]"
```

MCP 클라이언트의 `mcpServers` 설정에 서버를 등록합니다. 아래는 한 예입니다. `command`는 e2m2e를 설치한 환경의 `e2m2e` 실행 파일을 가리킵니다. `cwd`가 저장소 루트를 가리키면 서버가 `kernels/` 아래의 천체력 커널을 찾을 수 있습니다. 커널이 다른 곳에 있으면 `env`로 `SPICE_KERNEL_DIR`을 설정합니다.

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

설정이 끝나면 클라이언트에서 자연어로 작업을 시작할 수 있습니다. 예를 들면 다음과 같습니다.

> 근월점 고도 3000 km인 L2 남측 NRHO를 설계해 주세요.

## 문서

문서는 작업 단위로 구성하며 설치와 첫 궤도에서 시작해 설계, 전파, 유지, 전이, 카탈로그, 영역, 좌표, 문제 해결로 한 페이지씩 이어집니다. 참조 계층은 `scripts/gen_docs.py`가 소스 docstring과 필드 설명에서 생성합니다. 사이트는 아직 공개하지 않으며 로컬에서 빌드해 `public/`에서 확인합니다.

```bash
make docs
```

`make docs`는 `docs/package-lock.json`으로 고정한 Node 의존성으로 빌드하고 결과물을 `public/`에 둡니다. 문서 빌드에 프로젝트 본체, Rust, SPICE 설치가 필요하지 않으며 CI의 `docs-check`가 PR마다 같은 명령을 실행합니다.

설계 결정 기록은 [docs/adr/](docs/adr/)에 있습니다. ADR 0043부터는 중국어로 쓰고 그 이전 항목은 영어 역사 자료입니다. 인터페이스 필드의 기준은 요청 모델과 응답 모델의 필드 설명이고, CLI `--help`와 MCP 스키마는 같은 출처에서 생성됩니다.

### 관련 사이트

<a href="https://cislunarspace.cn"><picture><source media="(prefers-color-scheme: dark)" srcset="assets/cislunarspace-dark.png"><img src="assets/cislunarspace.png" alt="cislunarspace.cn" width="120"></picture></a>

[시스루나 공간 입문 안내서](https://cislunarspace.cn)는 시스루나 공간의 개념, 궤도 패밀리, 공학 실무를 모아 두었고 항목을 중국어와 영어 대역으로 정리합니다.

## 저장소 안내

이 절은 `design_orbit` 호출 한 번이 지나는 모듈을 차례로 보여 주어 소스를 읽을 때 파일을 찾는 데 도움을 줍니다. 계층별 책임과 의존 방향은 [AGENTS.md](AGENTS.md)의 Architecture & Data Flow 절에 있습니다.

`Facade.design_orbit`는 `e2m2e/api/facade.py`에 있고, 먼저 `e2m2e/api/models/design.py`의 요청 모델로 인자를 검증하고 기본값을 채운 뒤 `e2m2e/algorithm/design/design_orbit.py`로 들어가 `orbit_type`으로 분기합니다. CR3BP 패밀리를 예로 들면 `e2m2e/algorithm/family/orbits`가 패밀리를 고르고 초기 추정을 주며, `e2m2e/algorithm/dynamics`가 회합 좌표계 역학과 평형점을 구성하고, `e2m2e/algorithm/coordinate/synodic_j2000.py`가 사격 노드를 J2000으로 회전하며, `e2m2e/algorithm/forces`가 섭동 스위치에 따라 힘 모델을 조립합니다. Halo와 NRHO 같은 불안정 패밀리는 구간 사격법을, DRO 같은 안정 궤도는 다중 사격법을 쓰고, 보정 방법은 요청 모델이 패밀리별로 정규화합니다.

사격법과 적분은 `e2m2e/integrators.py`를 거쳐 Rust 확장으로 들어가고 구현은 `crates/e2m2e-integrators`에 있으며, 힘 모델과 상태 전이 행렬은 `crates/e2m2e-forces`에 있습니다. 상수는 `e2m2e/data/constants/constants.toml`에서, 천체력은 `e2m2e/data/kernels`가 읽는 SPICE 커널에서 오고, 사격 중에는 미리 표본화한 표를 씁니다. 결과는 인터페이스 계층으로 돌아와 `DesignOrbitResponse`로 조립됩니다. 카탈로그를 켜면 `e2m2e/api/catalog_ingest.py`의 `build_design_record`가 기록을 만들고 `Facade.design_orbit`가 `Catalog.auto_ingest`를 거쳐 등록하며, 기록은 `catalog_dir`(`Config` 또는 `E2M2E_CATALOG_DIR`)가 가리키는 디렉터리에 쓰입니다. 설정하지 않으면 `CATALOG_NOT_CONFIGURED`를 보고합니다.

## 개발과 검증

개발 환경은 `make dev`로 구성합니다. 대화형 탐색이나 성능 기준 측정에는 `make dev-release`를 씁니다.

```bash
make test    # Rust 워크스페이스와 Python 전체 테스트
make check   # 포맷, lint, 타입, 아키텍처 검사
```

## 기여

[CONTRIBUTING.md](CONTRIBUTING.md)를 보십시오. Issue와 PR 템플릿, 라벨, 상태 흐름, 본문 작성 규약이 모두 거기에 있습니다.

## 인용

e2m2e가 연구에 도움이 되었다면 다음과 같이 인용해 주십시오.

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

## 라이선스

Apache License 2.0이며 조항은 [LICENSE](LICENSE)에 있습니다. 예외는 `crates/e2m2e-levelset`으로, ToolboxLS에서 파생되어 ACM 비상업 라이선스로 제공되며 그 crate의 빌드 출력을 포함한 wheel도 같은 조항의 적용을 받습니다. 제3자 구성 요소는 각자의 라이선스를 따르고 고지는 [NOTICE](NOTICE)에 있습니다. 2026-11-04 이전에 공개한 3.1.11부터 5.9.11까지의 버전은 공개 당시의 Apache 2.0을 유지합니다.
