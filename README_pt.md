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
[![cislunarspace.cn](https://img.shields.io/badge/cislunarspace.cn-guia-16213e)](https://cislunarspace.cn)

e2m2e é um conjunto de ferramentas para o espaço cislunar que reúne os algoritmos necessários para as diversas tarefas no espaço cislunar. Seja qual for a tarefa realizada no espaço cislunar, os algoritmos e capacidades necessários estão em e2m2e e são combinados por tarefa, implementados de forma estável e de alta fidelidade.

A API pública é organizada por tarefa e capacidade: `design_orbit` para o projeto de órbitas, `orbit_propagation` para a propagação, `control_orbit` para a manutenção orbital, `TimeFrameSystem` para a conversão de tempo e referencial e `Catalog` para o catálogo de órbitas. As mesmas ferramentas estão disponíveis pela CLI, MCP e pelo sidecar GUI. As quatro entradas compartilham um único inventário de ferramentas e um único conjunto de modelos de requisição, portanto a documentação dos parâmetros não é mantida em separado.

## Escopo

Destinado a desenvolvedores que precisam de algoritmos para tarefas no espaço cislunar a partir de um programa Python, da linha de comando ou de um cliente MCP. As capacidades principais incluem:

- Projeto de órbitas CR3BP e geração de famílias de órbitas, incluindo os tipos Halo, NRHO, DRO, Lyapunov, Lissajous, órbitas lunares baixas e órbitas próximas da Terra.
- Correção com efemérides, propagação de órbitas, matrizes de transição de estado, detecção de eventos e modelos de forças de alta fidelidade.
- Projeto de transferências cislunares e geocêntricas: Lambert, Hohmann, assistência gravitacional lunar, limite de baixa estabilidade, cônicas coladas e baixo empuxo contínuo.
- Simulação da manutenção orbital, transformações de coordenadas espaço-temporais e catálogo de órbitas.

A análise de partições do espaço cislunar, a cadeia de ferramentas HJB e conjuntos de nível, e as assistências gravitacionais interplanetárias e o pré-projeto de baixo empuxo são mantidos em repositórios separados: [e2m2e-spatiography](https://github.com/ouyangjiahong26/e2m2e-spatiography), [e2m2e-hjb](https://github.com/ouyangjiahong26/e2m2e-hjb) e [e2m2e-interplanetary](https://github.com/ouyangjiahong26/e2m2e-interplanetary).

O uso suportado do e2m2e exige preparar antes os kernels SPICE conforme o guia de instalação.

## Instalação

As versões publicadas oferecem apenas wheels, não sdist. Instalação a partir do PyPI público:

```bash
uv pip install e2m2e
```

As wheels públicas atuais suportam linux x86_64 e windows x86_64. As wheels de Linux exigem glibc 2.35 ou mais recente e usam a interface abi3 do Python 3.10 para cobrir o Python 3.10 até 3.13. A matriz de plataformas e o processo de publicação estão em [docs/release.rst](docs/release.rst).

Os kernels SPICE não acompanham a wheel. Você deve baixá-los de [e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) antes do primeiro uso e definir:

```bash
export SPICE_KERNEL_DIR=/path/to/kernels
```

Para desenvolver a partir do código-fonte:

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` prepara as dependências de Python, o CSPICE, os kernels SPICE obrigatórios e a extensão Rust. O comando é interrompido se o download dos kernels falhar. No Windows é preciso ter `make`, por exemplo com Scoop:

```powershell
scoop install make
```

## Início rápido

A chamada a seguir projeta uma órbita Halo cislunar em L2 e a propaga por 7 dias:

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

`initial_state` é o estado GCRS corrigido por efemérides na época pedida, em km e km/s. As páginas de referência do site de documentação descrevem o modelo de resposta completo, as faixas válidas e os estados de falha.

## Escolher uma ferramenta por tarefa

| Tarefa | Entrada |
| --- | --- |
| Projetar uma órbita | `design_orbit` |
| Gerar, varrer e consultar famílias de órbitas | `design_orbit`, `Catalog.catalog_query` |
| Propagar uma órbita | `orbit_propagation` |
| Projetar uma transferência | `design_orbit` |
| Otimização de trajetória multicorpo | `optimize_trajectory` |
| Simular a manutenção orbital | `control_orbit` |
| Transformar coordenadas e tempo | `TimeFrameSystem` |

O inventário completo de ferramentas é gerado por `tool_inventory(default_tool_providers())`. Quem chama não deve manter uma segunda lista fixa. Os mesmos modelos de requisição geram a ajuda da CLI e o esquema MCP.

## Como chamar

### Python API

```python
from e2m2e.api import valid_ranges

result = valid_ranges()
print(result.status.name)
```

### CLI

Sublinhados nos nomes das ferramentas viram hífens:

```bash
e2m2e design-orbit --help
e2m2e orbit-propagation --help
```

### MCP

Instale as dependências opcionais de MCP:

```bash
uv pip install "e2m2e[mcp]"
e2m2e mcp-serve
```

Registre `e2m2e mcp-serve` como servidor stdio no seu cliente MCP. As tarefas longas rodam em um processo worker separado e são canceladas ao encerrar esse processo.

### GUI sidecar

Para o sidecar stdio execute:

```bash
e2m2e serve-stdio
```

O sidecar, o MCP e a CLI usam os mesmos metadados de ferramentas e o mesmo envelope de texto. Arranjos grandes são transmitidos no formato de quadro `E2M2` comum ao repositório.

## Documentação e organização do código

O site de documentação é organizado por tarefa e cobre instalação, projeto de órbitas, propagação, transferências, catálogos, transformações de coordenadas e solução de problemas:

```bash
make docs
```

As convenções de arquitetura estão em [docs/conventions.md](docs/conventions.md) e os termos do domínio em [GLOSSARY.md](GLOSSARY.md). O [passeio pelo repositório](docs/guide/concepts.md) é um bom ponto de partida para ler o código.

As camadas são: `e2m2e/data/` fornece constantes e dados de kernels, os crates Rust carregam os caminhos numéricos, `e2m2e/algorithm/` orquestra os problemas do domínio e `e2m2e/api/` define a fronteira de chamada.

## Desenvolvimento e verificações

```bash
make dev
make test-python
make test-rust
make check
```

Não execute `uv sync` sem opções. Os comandos Python do projeto usam `uv run --no-sync`. Os comandos de desenvolvimento, os marcadores de teste e as verificações de arquitetura estão em [AGENTS.md](AGENTS.md).

## Contribuição, publicações e licença

As regras de contribuição estão em [CONTRIBUTING.md](CONTRIBUTING.md). As fontes das notas de versão e o modelo futuro estão em [docs/releases/](docs/releases/).

O projeto usa a Apache License 2.0, cujos termos estão em [LICENSE](LICENSE). Os componentes de terceiros estão em [NOTICE](NOTICE).

Se o e2m2e ajudar sua pesquisa, cite-o:

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Cislunar Toolset},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

Para o contexto, veja o [Guia do espaço cislunar](https://cislunarspace.cn), mantido pelo mesmo autor.
