1;

% Q1 - O melhor modelo matemático que descreve a perda de capacidade da célula é modelo exponencial M3, pois ele possui um dos maiores índices de
%      se comparado aos demais modelos.

% Q2 -

% =====================================================================
% Tarefa 6 -- Previsto x Observado do fim de vida, modelo M3 (exponencial)
% Requer k, Q, k06, Q06, k18 e Q18 carregados no workspace.
% =====================================================================

l1 = dlmread(fullfile(MMQ_ROOT, "dados", "B0006_capacidade.csv"));
l2 = dlmread(fullfile(MMQ_ROOT, "dados", "B0018_capacidade.csv"));

k06 = l1(:,1);
Q06 = l1(:,2);

k18 = l2(:,1);
Q18 = l2(:,2);

frac_treino = 0.7;

cel_nome = {"B0005", "B0006", "B0018"};
cel_k = {k(:), k06(:), k18(:)};
cel_Q = {Q(:), Q06(:), Q18(:)};
crit_nome = {"0.8*Q0", "1.4 Ah"};

kobs = NaN(3, 2);
Qobs = NaN(3, 2);
Qlim = zeros(3, 2);
kprev = NaN(3, 2);
pM3 = NaN(3, 2);  % [a, b] de Q = a*exp(b*k)
ntr = zeros(3, 1);

for ic = 1:3
  kc = cel_k{ic};
  Qc = cel_Q{ic};

  ntr(ic) = round(frac_treino * length(kc));
  A = [ones(ntr(ic), 1), kc(1:ntr(ic))];

  coefln = A \ log(Qc(1:ntr(ic)));  % ln Q = ln a + b*k
  pM3(ic, :) = [exp(coefln(1)), coefln(2)];

  Qlim(ic, :) = [0.8 * Qc(1), 1.4];

  for j = 1:2
    idx = find(Qc <= Qlim(ic, j), 1, "first");
    if ~isempty(idx)
      kobs(ic, j) = kc(idx);
      Qobs(ic, j) = Qc(idx);
    endif

    if pM3(ic, 1) > 0 && pM3(ic, 2) ~= 0 && Qlim(ic, j) > 0
      kprev(ic, j) = log(Qlim(ic, j) / pM3(ic, 1)) / pM3(ic, 2);
    endif
  endfor
endfor

% ------------------------- Tabela -------------------------------------
printf("\n=== Ciclo de FDV, modelo M3: previsto x observado (treino = %d%% dos ciclos) ===\n", ...
       round(100 * frac_treino));
printf("%-6s | %-7s | %5s | %5s | %10s | %9s | %7s\n", ...
       "Cel.", "Crit.", "Q_fdv", "Obs", "M3 prev", "Erro", "Erro%");
printf("%s\n", repmat("-", 1, 66));

for ic = 1:3
  for j = 1:2
    e = abs(kprev(ic, j) - kobs(ic, j));
    erro_pct = 100 * e / abs(kobs(ic, j));
    printf("%-6s | %-7s | %5.3f | %5.0f | %10.2f | %+9.2f | %+6.1f%%\n", ...
           cel_nome{ic}, crit_nome{j}, Qlim(ic, j), kobs(ic, j), ...
           kprev(ic, j), e, erro_pct);
  endfor
endfor
printf("%s\n", repmat("-", 1, 66));

validos = isfinite(kprev) & isfinite(kobs) & (kobs ~= 0);
erros = abs(kprev(validos) - kobs(validos));
erros_pct = 100 * erros ./ abs(kobs(validos));
if isempty(erros)
  printf("Não há previsões e observações válidas para calcular os erros médios.\n\n");
else
  printf("Erro médio absoluto = %.2f ciclos | erro percentual médio = %.1f%%\n\n", ...
         mean(erros), mean(erros_pct));
endif

% Faixa intercelular: mínimo e máximo das previsões válidas para cada critério.
kprev_min = NaN(1, 2);
kprev_max = NaN(1, 2);
for j = 1:2
  previsoes_validas = kprev(isfinite(kprev(:, j)), j);
  if ~isempty(previsoes_validas)
    kprev_min(j) = min(previsoes_validas);
    kprev_max(j) = max(previsoes_validas);
  endif
endfor

printf("=== Faixa de incerteza intercelular M3 (treino = %d%%) ===\n", ...
       round(100 * frac_treino));
printf("%-10s | %s\n", "Critério", "Ciclo previsto (mín. -- máx.)");
printf("%s\n", repmat("-", 1, 48));
for j = 1:2
  if isfinite(kprev_min(j)) && isfinite(kprev_max(j))
    printf("%-10s | %.2f -- %.2f ciclos\n", ...
           crit_nome{j}, kprev_min(j), kprev_max(j));
  else
    printf("%-10s | Não foi possível calcular a faixa\n", crit_nome{j});
  endif
endfor
printf("\n");

% ------------------------- Gráficos (B0006 e B0018) -------------------
for ic = 2:3
  kc = cel_k{ic};
  Qc = cel_Q{ic};

  kp = linspace(min(kc), max(kc), 300);
  M3p = pM3(ic, 1) * exp(pM3(ic, 2) * kp);

  xl = [min(kc) - 5, max(kc) + 5];
  yl = [min([Qc; 1.4]) - 0.05, max(Qc) + 0.05];

  fig = figure('Color', 'w');
  hold on; grid on;

  plot(kc(1:ntr(ic)), Qc(1:ntr(ic)), 'bo', 'MarkerSize', 4, ...
       'DisplayName', 'Dados (treino)');
  if ntr(ic) < length(kc)
    plot(kc(ntr(ic)+1:end), Qc(ntr(ic)+1:end), 'co', 'MarkerSize', 4, ...
         'DisplayName', 'Dados (teste)');
  endif

  plot(kp, M3p, 'r-', 'LineWidth', 2, 'DisplayName', 'M3 exponencial');

  % Duas retas de fim de vida
  plot(xl, [Qlim(ic, 1), Qlim(ic, 1)], 'g-', 'LineWidth', 1.5, ...
       'DisplayName', sprintf('Q_{FDV} = 0,8 Q_0 = %.3f Ah', Qlim(ic, 1)));
  plot(xl, [1.4, 1.4], 'm-', 'LineWidth', 1.5, ...
       'DisplayName', 'Q_{FDV} = 1,4 Ah');

  xlim(xl);
  ylim(yl);
  xlabel('k (número do ciclo)');
  ylabel('Q (Ah)');
  title(sprintf('Bateria %s: dados, modelo M3 e limiares de fim de vida', cel_nome{ic}));
  legend('Location', 'northeast');
  hold off;

  print(fig, '-dpng', '-r200', ...
        fullfile(MMQ_ROOT, 'figuras', sprintf('tarefa6_%s.png', cel_nome{ic})));
endfor
