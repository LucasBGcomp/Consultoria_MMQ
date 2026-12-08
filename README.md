# Consultoria MMQ — Previsão do fim de vida de baterias

![GNU Octave](https://img.shields.io/badge/GNU%20Octave-11.3.0-0790C0?logo=octave&logoColor=white)
![Dados](https://img.shields.io/badge/Dados-NASA-0B3D91?logo=nasa&logoColor=white)
![Licença](https://img.shields.io/badge/Licen%C3%A7a-MIT-green)

Projeto desenvolvido na disciplina de **Cálculo Numérico**, voltado à aplicação do Método dos Mínimos Quadrados (MMQ) na previsão do fim de vida de baterias de íons de lítio.

## Sobre o projeto

A equipe **Ohm & Gauss Analytics** atua em um cenário fictício de consultoria para a VoltaVerde Mobilidade S.A., empresa de mobilidade elétrica que precisa planejar a substituição das baterias de sua frota.

A partir de dados experimentais reais da NASA, o projeto investiga a degradação de células 18650 e utiliza métodos numéricos para estimar quando sua capacidade atingirá os limites de fim de vida.

A implementação contempla ajuste e comparação de modelos matemáticos, métodos de busca de raízes, interpolação polinomial, ajustes não lineares e avaliação da confiabilidade das previsões com históricos parciais.

**[Acessar o relatório técnico completo (PDF)](Relatorio/Relat%C3%B3rio_Consultoria.pdf)** — fundamentação matemática, metodologia, resultados, gráficos, discussões e conclusões do trabalho.

## Estrutura do repositório

```text
Consultoria_MMQ/
├── dados/
├── figuras/
├── Relatorio/
│   └── Relatório_Consultoria.pdf
├── resultados/
│   ├── convergencias_p0_pf.csv
│   └── convergencias_p0_pf.txt
├── scripts/
│   ├── tarefas/
│   │   ├── tarefa1.m
│   │   ├── tarefa2.m
│   │   ├── tarefa3.m
│   │   ├── tarefa4.m
│   │   ├── tarefa5.m
│   │   └── tarefa6.m
│   └── aprofundamentos/
│       ├── aprA1_1.m
│       ├── aprA1_2.m
│       └── aprA1_3.m
├── .gitattributes
├── .gitignore
├── LICENSE
├── MainScript.m
└── README.md
```

| Arquivo ou diretório | Finalidade |
| :--- | :--- |
| [`MainScript.m`](MainScript.m) | Ponto de entrada para execução do projeto. |
| [`dados/`](dados/) | Dados experimentais e arquivos CSV de capacidade das células B0005, B0006 e B0018. |
| [`scripts/tarefas/`](scripts/tarefas/) | Implementação das seis tarefas principais. |
| [`scripts/aprofundamentos/`](scripts/aprofundamentos/) | Implementação dos três estudos complementares. |
| [`figuras/`](figuras/) | Gráficos gerados pelos scripts. |
| [`resultados/`](resultados/) | Registros de convergência do modelo exponencial duplo. |
| [`Relatorio/`](Relatorio/) | Relatório técnico final. |

## Como executar

### Pré-requisitos

- [GNU Octave](https://octave.org/download) — versão utilizada no desenvolvimento: 11.3.0.
- Pacote [`optim`](https://gnu-octave.github.io/packages/optim/), utilizado no ajuste exponencial duplo.
- [Git](https://git-scm.com/downloads) (opcional, para clonar o repositório).

O código foi desenvolvido para GNU Octave e utiliza recursos específicos dessa linguagem. A compatibilidade direta com MATLAB não é garantida.

### 1. Obter o código

```bash
git clone https://github.com/LucasBGcomp/Consultoria_MMQ.git
cd Consultoria_MMQ
```

Também é possível baixar o projeto pelo botão **Code → Download ZIP** do GitHub.

### 2. Instalar a dependência

No console do GNU Octave, caso o pacote `optim` ainda não esteja instalado, execute:

```octave
pkg install -forge optim
```

Em seguida, carregue o pacote:

```octave
pkg load optim
```

### 3. Executar o script principal

Com o diretório de trabalho do GNU Octave na raiz do repositório, execute:

```octave
run('MainScript.m');
```

Alternativamente, pelo terminal na raiz do projeto:

```bash
octave --quiet MainScript.m
```

Mantenha os três arquivos `B0005_capacidade.csv`, `B0006_capacidade.csv` e `B0018_capacidade.csv` na pasta `dados/`. Os scripts compartilham variáveis e devem ser executados na sequência definida por `MainScript.m`.

Ao executar o projeto, os resultados numéricos são exibidos no console e os gráficos são exportados para `figuras/`. Os registros complementares de convergência estão disponíveis em `resultados/`.

## Fonte dos dados

Os dados utilizados são provenientes do **Battery Data Set**, de B. Saha e K. Goebel, disponibilizado pelo [NASA Prognostics Data Repository](https://www.nasa.gov/intelligent-systems-division/discovery-and-systems-health/pcoe/pcoe-data-set-repository/).

## Equipe

**Ohm & Gauss Analytics**

- André Moraes Rodrigues
- Lucas Espíndula Borges
- Lucas Gomes de Oliveira

**Disciplina:** Cálculo Numérico  
**Professor:** Rafael Figueiredo  
**Período:** novembro de 2026

## Licença

O código deste projeto está disponibilizado sob a licença MIT. Consulte o arquivo [`LICENSE`](LICENSE) para mais informações. Os dados de terceiros permanecem sujeitos aos respectivos termos de uso e atribuição.
