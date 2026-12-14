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

e2m2e é um conjunto de algoritmos para o espaço cislunar. Ele cobre órbitas de missão e famílias de órbitas CR3BP, propagação com efemérides, projeto de transferências, manutenção orbital, transformações de coordenadas espaço-temporais, o catálogo de órbitas e a análise de regiões do espaço cislunar. Os caminhos de cálculo intensivo são executados pela extensão Rust `e2m2e._integrators` construída com PyO3, enquanto o lado Python monta os problemas, organiza os algoritmos e define a fronteira da interface.

Quem chama pode trabalhar em processo com `from e2m2e.api import Facade`, usar a CLI com `e2m2e <nome da ferramenta>` ou alcançar as mesmas ferramentas em um cliente MCP com `e2m2e mcp-serve`. Uma interface gráfica se conecta pelo protocolo sidecar de `e2m2e serve-stdio`. As quatro cadeias de chamada compartilham uma única lista de ferramentas. Os nomes de ferramenta e os modelos de parâmetros vêm de `tool_inventory(Facade())`, e tanto o esquema MCP quanto os argumentos da CLI são gerados a partir dos modelos de requisição. A configuração de cada cadeia de chamada está em [Como chamar](#como-chamar).

Para obter contexto antes de começar, consulte a base de conhecimento em chinês [Guia do espaço cislunar](https://cislunarspace.cn), mantida pelo mesmo autor. Ela começa pela extensão do espaço e suas condições ambientais, avança para as famílias de órbitas e o projeto de transferências e inclui um [glossário](https://cislunarspace.cn/glossary/) bilíngue chinês-inglês.

## Instalação

As wheels são publicadas no PyPI público. Apenas wheels são publicadas, sem sdist:

```bash
uv pip install e2m2e
```

As plataformas suportadas são linux x86_64 e windows x86_64, e as wheels de Linux exigem glibc 2.35 ou mais recente. O processo de publicação e a matriz de plataformas estão em [docs/release.rst](docs/release.rst).

Desenvolvimento a partir do código-fonte:

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` sincroniza as dependências de Python, baixa o CSPICE e os núcleos de efemérides e compila a extensão Rust com maturin.

<details>
  <summary>Instalar make no Windows</summary>
  O Windows não traz `make` por padrão. Instale com [Scoop](https://scoop.sh/) no PowerShell:

  ```powershell
  Set-ExecutionPolicy RemoteSigned -Scope CurrentUser
  irm get.scoop.sh | iex
  scoop install make
  ```
</details>

Os núcleos de efemérides SPICE não são distribuídos com o pacote. Os núcleos padrão ficam no pacote `kernels/v2` de [cislunarspace/e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) e são baixados anonimamente. Os ativos continuam hospedados no Jihulab, e mover o repositório de código para o GitHub não altera o endereço dos ativos. `make dev` baixa os núcleos em `kernels/`. Depois de instalar uma versão publicada, baixe os arquivos de núcleo necessários desse registro de pacotes para qualquer diretório e aponte `SPICE_KERNEL_DIR` para ele. Geração de famílias e análise de regiões em CR3BP puro não precisam de núcleos, mas projeto, propagação e transformações de coordenadas com efemérides precisam.

## Início rápido

Vamos projetar uma órbita Halo em torno de L2 no espaço cislunar. Amplitude de 30000 km, propagação de 7 dias:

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

`design_orbit` devolve `DesignOrbitResponse`. `status` é o estado de convergência e `initial_state` é o estado inercial GCRS na época, em km e km/s, tomado no primeiro nó após a correção de efemérides. `states` e `times` contêm a órbita de referência adimensional no sistema sinódico. `ephemeris` contém os dados de efemérides nominais, com posição e velocidade GCRS e campos sinódicos. Aumente `duration` para um arco mais longo. Este exemplo precisa dos núcleos SPICE, veja a seção de instalação.

## Abrangência do conjunto

e2m2e expõe uma superfície de ferramentas dividida por responsabilidade em três classes: a entrada de nível de missão `Facade`, o catálogo de órbitas `Catalog` e a análise de regiões `Spatiography`. A API em processo, a CLI, o MCP e o sidecar gráfico compartilham essa superfície. As seções abaixo descrevem cada classe, e a lista completa com seus parâmetros vem de `tool_inventory(Facade())`.

### Ferramentas de nível de missão (Facade)

- `design_orbit`: projeto de órbitas de missão. `orbit_type` cobre `dro`, `direct_prograde_orbit`, `low_lunar_orbit`, `nrho`, `halo`, `lyapunov`, `lissajous`, `axial`, `vertical`, `resonant_orbit`, `elliptical_lunar_frozen_orbit`, os pontos de libração triangulares L4 e L5 com `l4` e `l5` e suas subdivisões `short_period_orbit`, `long_period_orbit`, `horseshoe`, além dos três tipos próximos da Terra `low_earth_orbit`, `medium_earth_orbit`, `highly_elliptical_orbit`. A cadeia abrange correção diferencial, tiro múltiplo e continuação, do palpite inicial CR3BP passando pela correção de efemérides até a propagação de alta precisão. `l4` e `l5` são órbitas de Lissajous de três frequências cuja amplitude no plano é dividida entre um modo de período curto e outro de período longo pela convenção de divisão igual. O envelope de amplitude no plano é (0, 100000] km para `l4` e (0, 95000] km para `l5`. Há um exemplo em `examples/main_triangular_lissajous.py`.
- `control_orbit`: simulação Monte Carlo de manutenção orbital. Ela suporta três leis de controle (ponto característico, ponto alvo estrito, ponto alvo relaxado), simulação de erros de determinação de órbita e de empuxo e gestão de momento angular com controle conjunto de propulsores de atitude. A órbita nominal pode vir de um registro do catálogo ou de um objeto de efemérides, e a interface exige apenas uma tabela de estados igualmente espaçados como `NominalOrbit`. O pré-cálculo do conjunto fundamental de soluções dos modos de Floquet e dos fatores de projeção está fora do escopo deste repositório, o motivo está em [.out-of-scope/nominal-orbit-floquet-precompute.md](.out-of-scope/nominal-orbit-floquet-precompute.md).
- `transfer_design`: projeto de transferências com métodos impulsivos, de baixa energia, de baixo empuxo e de busca em grade. Os impulsivos incluem solução de Lambert com varredura porkchop, otimização multi-impulso pelo vetor primário de Lawden e transferência direta de Hohmann. Os de baixa energia incluem auxílio gravitacional lunar, captura balística na fronteira de estabilidade fraca e união de variedades invariantes e seções de Poincaré. Os de baixo empuxo usam palpite inicial Q-law com tiro ou colocação. O método em duas etapas de busca em grade mais programação não linear roda em paralelo no lado Rust com Rayon.
- `mission_architecture_search`: busca em grade de cadeias interplanetárias com múltiplos auxílios gravitacionais (MGA). Cada trecho é resolvido por Lambert, os pontos de auxílio são filtrados pela condição de módulo igual do sobrevoo sem propulsão e pelas restrições de pericentro, e os candidatos são diagnosticados pelo parâmetro de Tisserand heliocêntrico. Os N primeiros candidatos são devolvidos.
- `low_thrust_preliminary`: pré-projeto de transferências de baixo empuxo. Um método direto de Sims-Flanagan com impulsos intermediários segmentados monta o problema não linear, o SLSQP resolve e fornece jacobiano totalmente analítico. O motor oferece um nível cônico de dois corpos e outro de n corpos com efemérides.
- `orbit_propagation`: propagação de órbitas. O núcleo de integração em Rust suporta propagação da matriz de transição de estado e detecção de eventos terminais.
- `spacetime_transform`: transformações de coordenadas espaço-temporais. Suporta J2000, ITRF93 (alta precisão do SPICE), IAU 2006, um ITRF nativo compatível com GMAT e os eixos dinâmicos VNB e LVLH. Também suporta transformações conjuntas TDT+GCRS e TDB+EBCRS no motor r2s2, com termos relativísticos.
- `valid_ranges`: faixas legais de parâmetros e opções discretas de `design_orbit` e da geração de famílias em cada condição. Os conjuntos de valores são fixados por versão do pacote.

### Catálogo de órbitas (Catalog)

O catálogo toma `records/*.json + *.npz` como fonte da verdade. `catalog.db` é apenas um índice reconstruível.

- `orbit_family_generation`: geração de famílias de órbitas cobrindo `halo`, `nrho`, `axial`, `lyapunov`, `vertical`, `lissajous`, `short_period_orbit`, `long_period_orbit`, `horseshoe`, `dro`, `direct_prograde_orbit`, `low_lunar_orbit`, `resonant_orbit` e as famílias com duplicação de período `figure_eight` e `ring`. Para `lissajous` em L4 e L5 fixa a amplitude fora do plano e varre a amplitude no plano com envelope de (0, 40000] km. Com o catálogo ativado, os membros entram um a um e uma família inteira é recuperada por `family_id`. Os dados de base que acompanham o repositório são `baseline-lissajous-l4` e `baseline-lissajous-l5`. O envelope de amplitude da geração de famílias e a importação dos dados de base estão descritos na subseção L4/L5 da página do percurso completo das órbitas de missão no site de documentação.
- `catalog_query`: consulta filtrada multidimensional que devolve uma lista de resumos.
- `catalog_get`: registro completo por `record_id`, com segmentos de arrays e o instantâneo da requisição.
- `catalog_tag`: gravação de rótulos didáticos, substituindo integralmente os rótulos existentes.
- `catalog_export`: empacotamento e exportação de um subconjunto de consulta, o pacote exportado abre diretamente como catálogo.
- `catalog_terminology`: legenda dos rótulos de taxonomia e conjuntos fechados de `orbit_family` e `transfer_type`, sem argumentos.
- `catalog_delete`: exclusão de um registro por `record_id`, irreversível.
- `catalog_sweep`: varredura em lote do espaço de parâmetros para o catálogo, com janela de energia de Jacobi e grades de amplitude e altitude de perilúnio. A família selenocêntrica `direct_prograde_orbit` não tem dimensão de ponto de libração.

### Análise de regiões (Spatiography)

- `spatiography_scales`: cálculo analítico das escalas de região.
- `spatiography_classify`: classificação em cinco regiões.
- `spatiography_interval_classify`: classificação em cinco regiões por intervalos com incerteza, devolvendo um rótulo de região possível e outro de região definida.
- `spatiography_boundaries`: geometria das fronteiras de região.
- `spatiography_resonance_atlas`: atlas de ressonâncias.
- `spatiography_dynamical_map`: mapa de destino de seis domínios e dois níveis.

### Núcleos numéricos e SPICE

Esta camada é compartilhada por todas as ferramentas.

- Núcleos de integração em Rust: Runge-Kutta de passo único (PD45, PD78, RK89), Adams multipasso e integrador de segunda ordem de Störmer-Cowell. Há suporte a propagação da matriz de transição de estado e detecção de eventos, e a semântica de eventos inclui terminal e direction.
- Modelos dinâmicos: CR3BP para projeto rápido, N corpos com efemérides sobre SPICE para extrapolação precisa, BCR4BP com perturbação solar analítica e conversão entre os três.
- Modelos de força de alta precisão: gravidade de massas pontuais e de terceiros corpos, campo gravitacional em harmônicos esféricos com maré sólida, pressão de radiação solar de 9 coeficientes ECOM, arrasto atmosférico, pressão de radiação solar e empuxo contínuo.
- Efemérides e gestão de tempo com SPICE: carregamento de núcleos, escalas de tempo UTC, TDB e TAI, e consultas de estado de corpos e rotação de referenciais.

## Como chamar

As chamadas em processo estão no início rápido. Na CLI cada ferramenta corresponde a um subcomando, com os sublinhados do nome convertidos em hífens, por exemplo `e2m2e design-orbit --help`.

O MCP precisa de uma dependência opcional:

```bash
uv pip install "e2m2e[mcp]"
```

Registre o servidor na configuração `mcpServers` do seu cliente MCP, como no exemplo abaixo. `command` aponta para o executável `e2m2e` do ambiente onde o e2m2e está instalado. Quando `cwd` aponta para a raiz do repositório, o servidor encontra os núcleos de efemérides em `kernels/`. Se os núcleos estiverem em outro lugar, defina `SPICE_KERNEL_DIR` em `env`.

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

Depois de configurar, você pode iniciar tarefas em linguagem natural no cliente, por exemplo:

> Projete uma NRHO sul em torno de L2 com altitude de perilúnio de 3000 km.

## Documentação

A documentação é organizada por tarefas e avança página a página desde a instalação e a primeira órbita até projeto, propagação, manutenção, transferências, catálogo, regiões, coordenadas e solução de problemas. A camada de referência é gerada por `scripts/gen_docs.py` a partir dos docstrings do código e das descrições de campos. O site não é publicado por enquanto, compile localmente e veja em `public/`:

```bash
make docs
```

`make docs` compila com as dependências de Node fixadas por `docs/package-lock.json` e grava os arquivos do site em `public/`. Compilar a documentação não exige instalar o projeto, nem Rust, nem SPICE, e o job `docs-check` da CI executa os mesmos comandos em cada PR.

As decisões de projeto estão em [docs/adr/](docs/adr/). A partir do ADR 0043 são escritas em chinês, e as entradas anteriores são arquivo histórico em inglês. As descrições autorizadas dos campos de interface são as descrições de campo dos modelos de requisição e resposta, e o `--help` da CLI e o esquema MCP vêm da mesma fonte.

### Sites relacionados

<a href="https://cislunarspace.cn"><picture><source media="(prefers-color-scheme: dark)" srcset="assets/cislunarspace-dark.png"><img src="assets/cislunarspace.png" alt="cislunarspace.cn" width="120"></picture></a>

O [Guia do espaço cislunar](https://cislunarspace.cn) reúne os conceitos, as famílias de órbitas e a prática de engenharia do espaço cislunar, com verbetes organizados em chinês e inglês.

## Percurso pelo repositório

Esta seção acompanha uma chamada a `design_orbit` pelos módulos que ela percorre, para ajudar a localizar arquivos na leitura do código. As responsabilidades das camadas e as direções de dependência estão na seção Architecture & Data Flow de [AGENTS.md](AGENTS.md).

`Facade.design_orbit` fica em `e2m2e/api/facade.py`. Ele primeiro valida os parâmetros e completa os padrões com o modelo de requisição de `e2m2e/api/models/design.py`, depois entra em `e2m2e/algorithm/design/design_orbit.py` e despacha por `orbit_type`. Tomando uma família CR3BP como exemplo, `e2m2e/algorithm/family/orbits` escolhe a família e fornece o palpite inicial, `e2m2e/algorithm/dynamics` monta a dinâmica sinódica e os pontos de libração, `e2m2e/algorithm/coordinate/synodic_j2000.py` gira os nós de tiro para J2000, e `e2m2e/algorithm/forces` monta o modelo de forças conforme as chaves de perturbação. Famílias instáveis como Halo e NRHO usam tiro por segmentos, órbitas estáveis como DRO usam tiro múltiplo, e o modelo de requisição normaliza o método de correção por família.

O tiro e a integração entram na extensão Rust por `e2m2e/integrators.py`, a implementação fica em `crates/e2m2e-integrators`, e os modelos de força e as matrizes de transição de estado em `crates/e2m2e-forces`. As constantes vêm de `e2m2e/data/constants/constants.toml`, as efemérides dos núcleos SPICE carregados por `e2m2e/data/kernels`, e durante o tiro são usadas tabelas de amostragem pré-calculadas. Os resultados voltam à camada de interface e são montados em `DesignOrbitResponse`. Com o catálogo ativado, `build_design_record` de `e2m2e/api/catalog_ingest.py` monta o registro, `Facade.design_orbit` o insere por `Catalog.auto_ingest`, e o registro é gravado no diretório indicado por `catalog_dir` (`Config` ou `E2M2E_CATALOG_DIR`). Se não estiver definido, a chamada informa `CATALOG_NOT_CONFIGURED`.

## Desenvolvimento e verificações

O ambiente de desenvolvimento é montado com `make dev`. Para exploração interativa ou medições de desempenho use `make dev-release`.

```bash
make test    # espaço de trabalho Rust e testes completos de Python
make check   # formatação, lint, tipos e verificações de arquitetura
```

## Contribuição

Veja [CONTRIBUTING.md](CONTRIBUTING.md). Os modelos de issue e PR, os rótulos, o fluxo de estados e as convenções de redação do corpo estão lá.

## Citação

Se o e2m2e ajudar sua pesquisa, cite:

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

## Licença

Apache License 2.0, condições em [LICENSE](LICENSE). A exceção é `crates/e2m2e-levelset`: ela deriva do ToolboxLS, é licenciada sob a licença não comercial da ACM, e as wheels que contêm sua saída compilada ficam sujeitas às mesmas condições. Componentes de terceiros seguem suas próprias licenças, a declaração está em [NOTICE](NOTICE). As versões 3.1.11 a 5.9.11 publicadas antes de 2026-11-04 permanecem sob a licença Apache 2.0 da publicação.
