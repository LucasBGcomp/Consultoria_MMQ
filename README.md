# Previsão do fim de vida de baterias de íons de lítio

**Projeto 1 — Quando trocar as baterias? | Consultoria em Mínimos Quadrados**

![GNU Octave](https://img.shields.io/badge/GNU%20Octave-11.3.0-0790C0?logo=octave&logoColor=white)
![Método](https://img.shields.io/badge/Método-Mínimos%20Quadrados-2463A0)
![Dados](https://img.shields.io/badge/Dados-NASA-0B3D91?logo=nasa&logoColor=white)
![Projeto](https://img.shields.io/badge/Projeto-Cálculo%20Numérico-555555)

Modelagem matemática da degradação de células recarregáveis 18650, ajuste de curvas pelo Método dos Mínimos Quadrados (MMQ) e previsão do ciclo de fim de vida (FDV) a partir de históricos parciais de descarga.

O projeto foi desenvolvido na disciplina de **Cálculo Numérico**, sob orientação do professor **Rafael Figueiredo**, em novembro de 2026. A equipe assume o papel da consultoria **Ohm & Gauss Analytics**, contratada pela empresa fictícia **VoltaVerde Mobilidade S.A.** para subsidiar o planejamento da substituição de baterias de patinetes e motos elétricas. Os dados experimentais são reais e foram disponibilizados pela NASA.

> **Resultado principal:** entre os cinco modelos avaliados, o exponencial simples (M3) apresentou o menor RMSE de teste na célula B0005: **0,01771 Ah**. Nas seis comparações de fim de vida entre três células e dois critérios, o erro absoluto médio foi de **3,19 ciclos**, com erro percentual absoluto médio de **3,4%**.

## Sumário

- [Contexto e objetivos](#contexto-e-objetivos)
- [Base de dados](#base-de-dados)
- [Metodologia](#metodologia)
- [Estrutura do repositório](#estrutura-do-repositório)
- [Requisitos e execução](#requisitos-e-execução)
- [Tarefas e aprofundamentos](#tarefas-e-aprofundamentos)
- [Resultados](#resultados)
- [Figuras geradas](#figuras-geradas)
- [Recomendações e limitações](#recomendações-e-limitações)
- [Documentação](#documentação)
- [Equipe](#equipe)
- [Referências](#referências)
- [Licença e uso](#licença-e-uso)

## Contexto e objetivos

As células de íons de lítio perdem capacidade de armazenamento ao longo dos ciclos de carga e descarga. Conhecer essa tendência permite estimar quando uma bateria atingirá um limite de capacidade e planejar sua reposição.

O estudo responde a três perguntas da consultoria:

1. Qual modelo matemático descreve melhor a perda de capacidade da célula?
2. Em que ciclo é atingido o fim de vida, considerando dois critérios de capacidade residual?
3. Quão confiável é prever o fim de vida utilizando apenas os primeiros 70% dos ciclos?

Além dessas questões, o projeto compara métodos de busca de raízes, investiga os riscos da interpolação polinomial de grau elevado e avalia o efeito da linearização e da quantidade de dados disponíveis nas previsões.

## Base de dados

Os dados provêm do **Battery Data Set**, de B. Saha e K. Goebel, do [NASA Prognostics Data Repository](https://www.nasa.gov/intelligent-systems-division/discovery-and-systems-health/pcoe/pcoe-data-set-repository/), acessado pela equipe em **17/11/2026**.

Os ensaios de envelhecimento acelerado utilizam células comerciais de íons de lítio 18650, com capacidade nominal de 2 Ah. O estudo emprega exclusivamente a capacidade medida nos ciclos de descarga; os registros de carga e impedância não são usados nos ajustes.

| Célula | Ciclos de descarga | Capacidade inicial (Ah) | Capacidade final (Ah) | Finalidade |
| :--- | ---: | ---: | ---: | :--- |
| B0005 | 168 | 1,8565 | 1,3251 | Referência para ajuste e comparação dos modelos |
| B0006 | 168 | 2,0353 | 1,1857 | Comparação entre células |
| B0018 | 132 | 1,8550 | 1,3411 | Comparação entre células |

A célula B0007 não foi incluída porque seu ensaio terminou antes de atingir o limiar de 1,4 Ah.

### Variáveis e formato dos arquivos

- `k`: número sequencial do ciclo de descarga, começando em 1.
- `Q`: capacidade medida, em ampère-hora (Ah).
- `Q0`: capacidade observada no primeiro ciclo de cada célula.

Os CSVs utilizados pelos scripts contêm duas colunas numéricas (`k,Q`), **sem cabeçalho**, separadas por vírgula e com ponto decimal. Os arquivos esperados são `B0005_capacidade.csv`, `B0006_capacidade.csv` e `B0018_capacidade.csv`.

Os picos de regeneração foram mantidos na análise. Na B0005, foram identificados sete pontos pelo critério de aumento de capacidade superior a 1% de `Q0`. A única filtragem específica para o ajuste dos cinco modelos ocorre no M5: são usados somente pontos de treino com perda relativa positiva e `k > 1` (um ponto excluído na B0005).

### Separação temporal de treino e teste

A divisão é cronológica, sem embaralhamento, para simular a previsão de ciclos futuros:

| Célula | Treino (70%, arredondado) | Teste (restante) |
| :--- | :--- | :--- |
| B0005 | 1–118 | 119–168 |
| B0006 | 1–118 | 119–168 |
| B0018 | 1–92 | 93–132 |

A comparação dos cinco modelos utiliza a B0005. Na Tarefa 6, o ajuste exponencial é repetido separadamente para cada célula, usando os primeiros 70% dos respectivos ciclos, e a série observada completa permite localizar os limiares de FDV.

## Metodologia

### Ajuste pelo Método dos Mínimos Quadrados

O MMQ busca minimizar a soma dos quadrados dos resíduos entre as capacidades observadas e as estimadas:

$$
S_r = \sum_{i=1}^{n} (Q_i-\widehat{Q}_i)^2.
$$

Para modelos lineares nos parâmetros, monta-se a matriz de planejamento $A$ e resolve-se o sistema de equações normais:

$$
A^T A\,c = A^T Q.
$$

A Tarefa 2 compara essa solução com a resolução direta do sistema sobredeterminado no Octave (`A \ Q`), sem calcular explicitamente a inversa de matrizes.

### Modelos avaliados

| ID | Modelo | Equação | Ajuste |
| :---: | :--- | :--- | :--- |
| M1 | Linear | $Q(k)=c_1+c_2k$ | MMQ linear |
| M2 | Quadrático | $Q(k)=c_1+c_2k+c_3k^2$ | MMQ linear nos parâmetros |
| M3 | Exponencial simples | $Q(k)=ae^{bk}$ | Linearização de $\ln Q$ |
| M4 | Raiz quadrada | $Q(k)=c_1+c_2\sqrt{k}$ | MMQ linear nos parâmetros |
| M5 | Potência da perda | $Q(k)=Q_0(1-ak^z)$ | Linearização log-log da perda relativa |

Para M3, ajusta-se $\ln Q=\ln a+bk$. Para M5, define-se $F=1-Q/Q_0$ e ajusta-se $\ln F=\ln a+z\ln k$, respeitando o domínio do logaritmo.

### Métricas de avaliação

Os erros são avaliados na escala original da capacidade (Ah), mesmo quando o modelo é ajustado em escala logarítmica.

$$
\mathrm{RMSE}=\sqrt{\frac{1}{m}\sum_{i=1}^{m}(Q_i-\widehat Q_i)^2}
$$

$$
R^2=1-\frac{\sum_{i=1}^{n}(Q_i-\widehat Q_i)^2}{\sum_{i=1}^{n}(Q_i-\overline Q)^2}
$$

A seleção dos modelos considera RMSE de treino e teste, $R^2$ de treino, resíduos e comportamento na extrapolação. O desempenho no teste é central para a escolha do modelo preditivo.

### Critérios de fim de vida (FDV)

| Critério | Limiar | Interpretação |
| :--- | :--- | :--- |
| Interno da VoltaVerde | $Q_{FDV}=0{,}8Q_0$ | 80% da capacidade inicial efetivamente medida |
| Fornecedor/NASA | $Q_{FDV}=1{,}4\ \mathrm{Ah}$ | 70% da capacidade nominal de 2 Ah |

O ciclo observado é o primeiro índice em que a capacidade medida é menor ou igual ao limiar. O ciclo previsto é obtido resolvendo:

$$
f(k)=Q_{\mathrm{modelo}}(k)-Q_{FDV}=0.
$$

Os métodos da **bissecção** e de **Newton** são aplicados aos modelos M1 e M3 e conferidos com suas soluções analíticas:

$$
k^*_{M1}=\frac{Q_{FDV}-c_1}{c_2},\qquad k^*_{M3}=\frac{\ln(Q_{FDV}/a)}{b}.
$$

Utiliza-se a regra de parada relativa R2, com tolerância de $10^{-8}$ e até 100 iterações. A bissecção exige um intervalo inicial com mudança de sinal; Newton utiliza a derivada analítica do modelo e um chute inicial próximo da raiz.

### Interpolação e ajustes não lineares

- Interpolação de Newton por diferenças divididas: 12 pontos aproximadamente equidistantes da série completa de B0005, produzindo um polinômio de grau 11 avaliado até 115% do último ciclo.
- Gauss–Newton para M3: minimização direta dos resíduos na escala original (Ah), com tolerância de $10^{-10}$, a partir dos parâmetros obtidos por linearização.
- Gauss–Newton para o modelo exponencial duplo: ajuste de $Q(x)=ae^{bx}+ce^{dx}$ com $x=k/100$ e comparação com `leasqr`, do pacote `optim`.
- Sensibilidade temporal: repetição das previsões de M1 e M3 para o limiar de 1,4 Ah, usando frações iniciais de 40%, 50%, 60% e 70% da série B0005.

## Estrutura do repositório

A estrutura abaixo segue o Apêndice A do relatório final. Os PDFs e o README são apresentados na raiz como organização sugerida para publicação no GitHub.

```text
.
├── README.md
├── MainScript.m
├── Relatório_Consultoria.pdf
├── Projeto_MMQ_Consultoria.pdf
├── dados/
│   ├── B0005.mat
│   ├── B0006.mat
│   ├── B0018.mat
│   ├── B0005_capacidade.csv
│   ├── B0006_capacidade.csv
│   └── B0018_capacidade.csv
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
├── resultados/
│   └── convergencias_p0_pf.txt
└── figuras/                       # gráficos PNG
```

`MainScript.m` é o ponto de entrada que configura os caminhos, disponibiliza as funções auxiliares e chama as etapas em sequência. Os scripts compartilham variáveis no workspace; portanto, não foram projetados para ser executados isoladamente sem a preparação das etapas anteriores.

## Requisitos e execução

### Ambiente

| Componente | Requisito |
| :--- | :--- |
| GNU Octave | Versão de desenvolvimento: 11.3.0 |
| Pacote `optim` | Necessário para `leasqr` no aprofundamento A1.2 |
| Dados | Três arquivos CSV de capacidade no diretório `dados/` |
| Saída gráfica | Ambiente do Octave com suporte à exportação PNG |

O código utiliza sintaxe específica do GNU Octave, incluindo `printf`, `endfor`, `endif` e `pkg load`. A execução direta no MATLAB não é garantida.

### 1. Obter o projeto

No GitHub, use **Code → Download ZIP** e extraia o arquivo, ou clone o repositório com a URL disponível em **Code → HTTPS**:

```bash
git clone <URL_DO_REPOSITORIO>
cd <PASTA_DO_REPOSITORIO>
```

Substitua os marcadores entre `< >` pelos valores reais do repositório.

### 2. Instalar e verificar o pacote `optim`

Na janela de comandos do GNU Octave, verifique a versão e os pacotes instalados:

```octave
version
pkg list
```

Caso o pacote `optim` ainda não esteja instalado, execute:

```octave
pkg install -forge optim
```

A instalação pode exigir conexão com a internet, dependências adicionais ou ferramentas de compilação, dependendo do sistema. Em seguida:

```octave
pkg load optim
```

### 3. Conferir os dados

Os três arquivos CSV de capacidade utilizados no projeto devem estar em `dados/`: `B0005_capacidade.csv`, `B0006_capacidade.csv` e `B0018_capacidade.csv`. Os scripts leem diretamente esses arquivos. Confira a contagem de ciclos e as capacidades inicial e final com a tabela da seção [Base de dados](#base-de-dados).

### 4. Executar o projeto

Abra `MainScript.m` no editor do GNU Octave e utilize **Run**, ou execute a partir da raiz:

```octave
run('MainScript.m');
```

Também é possível iniciar a execução pelo terminal:

```bash
octave --quiet MainScript.m
```

Segundo o relatório, o script principal determina a raiz do projeto e configura os caminhos necessários. Se as pastas de saída não estiverem presentes, crie `figuras/` e `resultados/` antes de executar.

### 5. Consultar as saídas

- **Console:** equações normais, parâmetros ajustados, métricas, raízes, históricos de iteração, erros de previsão e resultados dos aprofundamentos.
- **`figuras/`:** gráficos PNG produzidos pelas tarefas e aprofundamentos.
- **`resultados/`:** registros de convergência, incluindo os testes de sensibilidade aos chutes iniciais do modelo exponencial duplo. O registro existente não deve ser presumido como regenerado automaticamente pelo script principal.

## Tarefas e aprofundamentos

### Tarefas realizadas

| Tarefa | Script | Descrição |
| :---: | :--- | :--- |
| 1 | [`tarefa1.m`](scripts/tarefas/tarefa1.m) | Carrega B0005, identifica regenerações e ciclos observados de FDV e gera o gráfico de capacidade. |
| 2 | [`tarefa2.m`](scripts/tarefas/tarefa2.m) | Monta as equações normais do modelo linear, resolve o sistema e compara com `A \ Q`. |
| 3 | [`tarefa3.m`](scripts/tarefas/tarefa3.m) | Ajusta M1 a M5, compara RMSE e R² e gera gráficos de curvas e resíduos. |
| 4 | [`tarefa4.m`](scripts/tarefas/tarefa4.m) | Calcula o FDV de M1 e M3 por bissecção, Newton e solução analítica. |
| 5 | [`tarefa5.m`](scripts/tarefas/tarefa5.m) | Compara o polinômio interpolador de Newton de grau 11 com o ajuste exponencial por MMQ. |
| 6 | [`tarefa6.m`](scripts/tarefas/tarefa6.m) | Ajusta M3 aos primeiros 70% dos ciclos de cada uma das três células, compara o FDV previsto com o observado na série completa e calcula as faixas intercelulares de previsão. |

### Aprofundamentos realizados

| ID | Script | Investigação |
| :---: | :--- | :--- |
| A1.1 | [`aprA1_1.m`](scripts/aprofundamentos/aprA1_1.m) | Viés da linearização de M3 e ajuste direto por Gauss–Newton. |
| A1.2 | [`aprA1_2.m`](scripts/aprofundamentos/aprA1_2.m) | Exponencial dupla, sensibilidade aos chutes iniciais e comparação com `leasqr`. |
| A1.3 | [`aprA1_3.m`](scripts/aprofundamentos/aprA1_3.m) | Erro de previsão em função da fração de histórico de treino. |

## Resultados

Os valores abaixo foram transcritos das tabelas e seções de resultados do relatório final. Não correspondem a uma nova execução do código.

### Comparação dos cinco modelos — B0005

| Modelo | Parâmetros ajustados (aprox.) | RMSE treino (Ah) | RMSE teste (Ah) | R² treino |
| :--- | :--- | ---: | ---: | ---: |
| M1 — Linear | c₁ = 1,909; c₂ = −0,004048 | 0,03135 | 0,03162 | 0,9509 |
| M2 — Quadrático | c₁ = 1,859; c₂ = −0,001576; c₃ = −2,077 × 10⁻⁵ | **0,02276** | 0,1634 | **0,9741** |
| **M3 — Exponencial** | a = 1,924; b = −0,002462 | 0,03525 | **0,01771** | 0,9378 |
| M4 — Raiz | c₁ = 2,044; c₂ = −0,05163 | 0,05386 | 0,0807 | 0,8549 |
| M5 — Potência da perda | a = 0,001012; z = 1,092 | 0,0522 | 0,0844 | 0,8637 |

O modelo quadrático obteve o melhor ajuste de treino, mas o pior desempenho fora dele. O modelo exponencial apresentou o menor erro no teste, seguido pelo linear. Assim, M3 foi selecionado como modelo principal de previsão e M1 como alternativa de apoio.

A equação de M3 para a célula B0005, com coeficientes arredondados, é:

$$
Q(k)\approx 1{,}924e^{-0{,}002462k}\ \mathrm{Ah}.
$$

### Fim de vida e convergência numérica — B0005

| Critério | Modelo | Ciclo observado | Ciclo previsto (solução analítica) | Iterações: bissecção / Newton |
| :--- | :--- | ---: | ---: | :---: |
| 80% de Q₀ | M1 | 101 | 104,67244405 | 20 / 2 |
| 80% de Q₀ | M3 | 101 | 105,17156686 | 20 / 3 |
| 1,4 Ah | M1 | 125 | 125,71709223 | 20 / 2 |
| 1,4 Ah | M3 | 125 | 129,16603289 | 20 / 3 |

Os métodos numéricos concordaram com as soluções analíticas, com diferenças inferiores a $10^{-6}$ ciclo nos casos estudados. Newton necessitou de menos iterações que a bissecção para os chutes adotados.

### Previsão de fim de vida entre células — modelo M3

| Célula | Critério | Limiar (Ah) | Observado (ciclo) | Previsto (ciclo) | Erro absoluto (ciclos) | Erro (%) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| B0005 | 80% de Q₀ | 1,485 | 101 | 105,17 | 4,17 | 4,1 |
| B0005 | 1,4 Ah | 1,400 | 125 | 129,17 | 4,17 | 3,3 |
| B0006 | 80% de Q₀ | 1,628 | 61 | 63,12 | 2,12 | 3,5 |
| B0006 | 1,4 Ah | 1,400 | 109 | 105,24 | 3,76 | 3,5 |
| B0018 | 80% de Q₀ | 1,484 | 75 | 78,30 | 3,30 | 4,4 |
| B0018 | 1,4 Ah | 1,400 | 97 | 98,59 | 1,59 | 1,6 |

| Indicador | Resultado |
| :--- | :--- |
| Erro absoluto médio | 3,19 ciclos |
| Erro percentual absoluto médio | 3,4% |
| Maior erro absoluto | 4,17 ciclos |
| Faixa prevista para 80% de Q₀ | 63,12–105,17 ciclos |
| Faixa prevista para 1,4 Ah | 98,59–129,17 ciclos |

As faixas são os mínimos e máximos das previsões das três células estudadas, **não intervalos estatísticos de confiança**. O limiar de 80% de Q₀ da B0005 já é atingido durante o treino; o limiar de 1,4 Ah é atingido no teste. Portanto, nem todas as comparações de FDV representam extrapolação para além da janela de treino.

### Interpolação versus MMQ

O interpolador de grau 11 passa pelos pontos selecionados, mas apresenta fortes oscilações perto das extremidades e divergência ao extrapolar. O ajuste exponencial descreve de forma mais estável a tendência geral de degradação. Por isso, o interpolador não foi escolhido para estimar o FDV.

### A1.1 — Efeito da linearização

| Métrica | M3 linearizado | M3 por Gauss–Newton |
| :--- | ---: | ---: |
| a (Ah) | 1,924 | 1,917 |
| b (ciclo⁻¹) | −0,002462 | −0,002395 |
| Soma dos quadrados dos resíduos (Ah²) | 0,1466 | 0,1449 |
| RMSE treino (Ah) | 0,03525 | 0,03505 |
| RMSE teste (Ah) | 0,01771 | 0,02106 |
| FDV em 80% de Q₀ (ciclo arredondado) | 105 | 107 |
| FDV em 1,4 Ah (ciclo arredondado) | 129 | 131 |

O ajuste direto convergiu em quatro iterações. A melhoria no erro de treino não se traduziu em melhoria no teste, e a previsão mudou apenas dois ciclos em cada critério. O relatório manteve M3 linearizado como solução operacional principal.

### A1.2 — Modelo exponencial duplo

Para a variável reescalada $x=k/100$, o ajuste padrão por Gauss–Newton resultou em:

| Parâmetro | Valor inicial | Valor ajustado |
| :---: | ---: | ---: |
| a | 1,9240965941 | 2,1296228070 |
| b | −0,2461826163 | −0,3510183813 |
| c | −0,0185648700 | −0,3142585014 |
| d | −2,0000000000 | −3,5514939225 |

O ajuste convergiu em 38 iterações, com soma dos quadrados dos resíduos de 0,0401309673 Ah² e RMSE de treino de 0,0184416090 Ah. A solução obtida com `leasqr` apresentou parâmetros praticamente iguais. O relatório registra 44 combinações iniciais detalhadas e 718 combinações convergentes no total; isso não garante convergência para chutes arbitrários nem superioridade preditiva fora do treino.

### A1.3 — Antecedência da previsão

A análise com janelas de 40%, 50%, 60% e 70% da série B0005 evidencia que a previsão de FDV em 1,4 Ah é sensível à quantidade de dados disponível.

| Fração de treino | Ciclos usados | Erro M1 (ciclos) | Erro M3 (ciclos) |
| :--- | ---: | ---: | ---: |
| 40% | 67 | ≈ 55 | ≈ 71 |
| 50% | 84 | — | — |
| 60% | 101 | ≈ 5 | ≈ 11 |
| 70% | 118 | ≈ 0,72 | ≈ 4,17 |

Os valores de 40% e 60% são aproximações descritas na Seção 5.5.3 do relatório; os de 70% decorrem da Tabela 2, por diferença em relação ao ciclo observado 125. O resultado de 50% está representado no gráfico, sem transcrição numérica exata no texto do relatório; pode ser obtido executando `aprA1_3.m` na sequência do projeto.

## Figuras geradas

Os scripts salvam os seguintes arquivos no diretório `figuras/`. As figuras permitem acompanhar a degradação, comparar os ajustes e analisar os erros de previsão.

| Arquivo | Conteúdo |
| :--- | :--- |
| [`tarefa1_dados.png`](figuras/tarefa1_dados.png) | Capacidade B0005, limiares de FDV, regenerações e separação treino/teste |
| [`tarefa3_curvas_ajustadas.png`](figuras/tarefa3_curvas_ajustadas.png) | Comparação das curvas M1 a M5 |
| [`tarefa3_residuos_treino.png`](figuras/tarefa3_residuos_treino.png) | Resíduos de treino dos dois melhores modelos |
| [`figura4_modelos_limiar_fdv.png`](figuras/figura4_modelos_limiar_fdv.png) | Modelos M1 e M3 e limiares de fim de vida |
| [`tarefa5_interpolacao.png`](figuras/tarefa5_interpolacao.png) | Interpolação polinomial versus MMQ |
| [`tarefa6_B0006.png`](figuras/tarefa6_B0006.png) | Dados, ajuste M3 e limiares de B0006 |
| [`tarefa6_B0018.png`](figuras/tarefa6_B0018.png) | Dados, ajuste M3 e limiares de B0018 |
| [`aprofundamento_A1_2_modelo_dupla_exp_B0005.png`](figuras/aprofundamento_A1_2_modelo_dupla_exp_B0005.png) | Ajuste exponencial duplo de B0005 |
| [`aprofundamento_A1_3_fracoes.png`](figuras/aprofundamento_A1_3_fracoes.png) | Erro de previsão por fração de treino |

### Visualização dos principais gráficos

As imagens abaixo são referenciadas por caminhos relativos. Para que apareçam no GitHub, mantenha os PNGs gerados na pasta `figuras/` do repositório.

<details>
<summary>Capacidade e limiares de fim de vida — B0005</summary>

![Dados de capacidade da célula B0005](figuras/tarefa1_dados.png)

</details>

<details>
<summary>Comparação dos cinco modelos e análise de resíduos</summary>

![Curvas ajustadas](figuras/tarefa3_curvas_ajustadas.png)

![Resíduos de treino](figuras/tarefa3_residuos_treino.png)

</details>

<details>
<summary>Interpolação polinomial e sensibilidade temporal da previsão</summary>

![Comparação entre interpolação e MMQ](figuras/tarefa5_interpolacao.png)

![Erro de previsão em função da fração de treino](figuras/aprofundamento_A1_3_fracoes.png)

</details>

## Recomendações e limitações

### Recomendações à empresa cliente

- Adotar o modelo exponencial M3 como previsão principal de degradação e M1 como apoio.
- Utilizar 80% de Q₀ como limiar preventivo de monitoramento e 1,4 Ah como referência de troca definitiva, considerando a variabilidade entre células.
- Consolidar decisões de compra de reposição quando houver histórico suficiente, conforme o estudo de janelas de 60% a 70% dos ciclos.
- Coletar dados reais da frota, testar novos lotes e acompanhar a resistência interna das células para aperfeiçoar as previsões.

### Limitações do estudo

- A análise considera apenas três células e não permite generalizar os resultados para toda uma frota.
- Os ensaios de laboratório não reproduzem todas as condições de uso real: temperatura, relevo, cargas parciais e correntes variáveis.
- A extrapolação pressupõe a continuidade da tendência observada no histórico.
- A fração de histórico é calculada retrospectivamente sobre a duração conhecida dos ensaios; em operação, o total futuro de ciclos ainda precisa ser estimado.
- Picos de regeneração e diferenças entre células podem deslocar o momento previsto de FDV.
- O resultado favorável de um modelo no treino não garante bom desempenho preditivo.

Este projeto possui finalidade acadêmica. As previsões não constituem certificação de segurança nem substituem procedimentos de manutenção, critérios do fabricante ou validação em condições reais de operação.

## Documentação

| Documento | Descrição |
| :--- | :--- |
| [Relatório_Consultoria.pdf](Relat%C3%B3rio_Consultoria.pdf) | Relatório técnico final, datado de 29/11/2026, contendo sumário executivo, metodologia, resultados, análise crítica, recomendações e instruções de execução (Apêndice A). |
| [Projeto_MMQ_Consultoria.pdf](Projeto_MMQ_Consultoria.pdf) | Documento de referência da atividade acadêmica de Cálculo Numérico (Projeto 1). |

Para reproduzir os resultados, consulte também a Seção 5 e o Apêndice A do relatório final.

## Equipe

**Ohm & Gauss Analytics — Consultoria em Mínimos Quadrados**

| Integrante | Responsabilidades |
| :--- | :--- |
| André Moraes Rodrigues | Tarefas 2 e 5; aprofundamento A1.3 |
| Lucas Espíndula Borges | Tarefas 1 e 3; aprofundamento A1.1 |
| Lucas Gomes de Oliveira | Tarefas 4 e 6; aprofundamento A1.2 |

**Disciplina:** Cálculo Numérico  
**Professor:** Rafael Figueiredo  
**Período do projeto:** 13 a 29 de novembro de 2026  
**Local e data do relatório:** Uberlândia — MG, 29 de novembro de 2026.

## Referências

- SAHA, B.; GOEBEL, K. *Battery Data Set*. NASA Ames Research Center, NASA Prognostics Data Repository. [Base de dados](https://www.nasa.gov/intelligent-systems-division/discovery-and-systems-health/pcoe/pcoe-data-set-repository/). Acesso pela equipe: 17 nov. 2026.
- HE, W.; WILLIARD, N.; OSTERMAN, M.; PECHT, M. Prognostics of lithium-ion batteries based on Dempster–Shafer theory and the Bayesian Monte Carlo method. *Journal of Power Sources*, v. 196, p. 10314–10321, 2011. Referência para o modelo exponencial duplo.
- SEVERSON, K. A. et al. Data-driven prediction of battery cycle life before capacity degradation. *Nature Energy*, v. 4, p. 383–391, 2019.
- GNU OCTAVE. [Using Octave](https://wiki.octave.org/Using_Octave). Acesso pela equipe: 17 nov. 2026.
- FIGUEIREDO, Rafael. *Consultoria em Mínimos Quadrados: matemática aplicada a tecnologia e inovação*. Instruções do projeto avaliativo de Cálculo Numérico, 2026. [Documento](Projeto_MMQ_Consultoria.pdf).
- OHM & GAUSS ANALYTICS. *Quando trocar as baterias? Modelagem matemática, ajuste por mínimos quadrados e previsão de fim de vida de células 18650*. Relatório técnico, Uberlândia, 2026. [Documento](Relat%C3%B3rio_Consultoria.pdf).

## Licença e uso

O material consultado não informa uma licença de software para o projeto. A equipe deve definir e incluir um arquivo `LICENSE` caso deseje estabelecer condições explícitas de reutilização do código. Os dados da NASA e os documentos de terceiros devem ser utilizados respeitando seus respectivos termos de uso e autoria.

---

Projeto acadêmico de Cálculo Numérico — Ohm & Gauss Analytics, 2026.
