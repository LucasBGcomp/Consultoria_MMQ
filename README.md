# Consultoria_MMQ

Projeto de análise numérica e previsão de fim de vida de células de bateria usando GNU Octave.

## Estrutura

- `MainScript.m`: ponto de entrada; configura os caminhos do projeto e executa as tarefas e aprofundamentos.
- `scripts/tarefas/`: scripts das Tarefas 1 a 6.
- `scripts/aprofundamentos/`: scripts A1.1, A1.2 e A1.3.
- `scripts/testes/`: scripts auxiliares de teste.
- `dados/`: arquivos `.mat` de origem, CSVs de capacidade usados pelos scripts e documentação do conjunto NASA.
- `resultados/`: resultados tabulares de convergência (`.csv` e `.txt`).
- `figuras/`: figuras geradas pelas tarefas e usadas pelo relatório.
- `Relatorio/`: fonte LaTeX e PDF do relatório.

## Execução

Abra o projeto no GNU Octave e execute `MainScript.m`. O script localiza a raiz do projeto pelo próprio caminho, adiciona as pastas de tarefas e aprofundamentos ao path e acessa os dados em `dados/`; portanto, não é necessário mover os arquivos nem ajustar manualmente o diretório de trabalho.

O aprofundamento A1.2 requer o pacote Octave `optim`.

