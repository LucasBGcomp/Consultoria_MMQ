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

  fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [100, 100, 960, 540]);
  set(fig, 'PaperUnits', 'inches', 'PaperSize', [12.8, 7.2], ...
      'PaperPositionMode', 'manual', 'PaperPosition', [0, 0, 12.8, 7.2]);
  hold on; grid on;

  plot(kc(1:ntr(ic)), Qc(1:ntr(ic)), 'bo', 'MarkerSize', 5, ...
       'DisplayName', 'Dados (treino)');
  if ntr(ic) < length(kc)
    plot(kc(ntr(ic)+1:end), Qc(ntr(ic)+1:end), 's', 'Color', [0.00, 0.50, 0.52], 'MarkerSize', 5, ...
         'DisplayName', 'Dados (teste)');
  endif

  plot(kp, M3p, 'r-', 'LineWidth', 2, 'DisplayName', 'M3 exponencial');

  % Duas retas de fim de vida
  plot(xl, [Qlim(ic, 1), Qlim(ic, 1)], '-', 'Color', [0.00, 0.55, 0.15], 'LineWidth', 1.5, ...
       'DisplayName', sprintf('Q_{FDV} = 0,8 Q_0 = %.3f Ah', Qlim(ic, 1)));
  plot(xl, [1.4, 1.4], 'm-', 'LineWidth', 1.5, ...
       'DisplayName', 'Q_{FDV} = 1,4 Ah');

  set(gca, 'Units', 'normalized', 'Position', [0.10, 0.20, 0.85, 0.72], ...
      'FontSize', 11, 'Box', 'on');
  xlabel('k (número do ciclo)', 'FontSize', 11);
  ylabel('Q (Ah)', 'FontSize', 11);
  title(sprintf('Bateria %s: dados, modelo M3 e limiares de fim de vida', cel_nome{ic}), ...
        'FontSize', 12, 'FontWeight', 'bold');
  % Folga nos quatro lados e legenda interna sem encobrir os dados.
  graf_ax = gca;
  set(graf_ax, 'Units', 'normalized');
  graf_linhas = findobj(graf_ax, 'Type', 'line');
  graf_xext = [Inf, -Inf]; graf_yext = [Inf, -Inf];
  for graf_j = 1:numel(graf_linhas)
      graf_x = get(graf_linhas(graf_j), 'XData'); graf_x = graf_x(:);
      graf_y = get(graf_linhas(graf_j), 'YData'); graf_y = graf_y(:);
      graf_ok = isfinite(graf_x) & isfinite(graf_y);
      if any(graf_ok)
          graf_xext = [min(graf_xext(1), min(graf_x(graf_ok))), max(graf_xext(2), max(graf_x(graf_ok)))];
          graf_yext = [min(graf_yext(1), min(graf_y(graf_ok))), max(graf_yext(2), max(graf_y(graf_ok)))];
      end
  end
  graf_dx = diff(graf_xext);
  if graf_dx == 0, graf_dx = max(1, abs(graf_xext(1))); end
  graf_xl = graf_xext + [-1, 1] * 0.04 * graf_dx;
  graf_dy = diff(graf_yext);
  if graf_dy == 0, graf_dy = max(1, abs(graf_yext(1))); end
  graf_yl = graf_yext + [-1, 1] * 0.06 * graf_dy;
  xlim(graf_ax, graf_xl); ylim(graf_ax, graf_yl);

  graf_leg = legend(graf_ax, 'Location', 'northeast', 'FontSize', 9.5, 'Box', 'on');
  set(graf_leg, 'Units', 'normalized', 'Orientation', 'vertical');
  graf_cantos = {'northeast', 'northwest', 'southeast', 'southwest'};
  graf_livre = false;
  for graf_c = 1:numel(graf_cantos)
      set(graf_leg, 'Location', graf_cantos{graf_c});
      drawnow;
      graf_ap = get(graf_ax, 'Position'); graf_lp = get(graf_leg, 'Position');
      % Retângulo da legenda em coordenadas dos dados, com folga para marcadores.
      graf_rx = graf_xl(1) + diff(graf_xl) * ...
          (([graf_lp(1), graf_lp(1)+graf_lp(3)]-graf_ap(1))/graf_ap(3) + [-0.025, 0.025]);
      graf_ry = graf_yl(1) + diff(graf_yl) * ...
          (([graf_lp(2), graf_lp(2)+graf_lp(4)]-graf_ap(2))/graf_ap(4) + [-0.035, 0.035]);
      graf_ocupa = false;
      for graf_j = 1:numel(graf_linhas)
          graf_x = get(graf_linhas(graf_j), 'XData'); graf_x = graf_x(:);
          graf_y = get(graf_linhas(graf_j), 'YData'); graf_y = graf_y(:);
          graf_ok = isfinite(graf_x) & isfinite(graf_y);
          graf_ocupa = any(graf_ok & graf_x >= graf_rx(1) & graf_x <= graf_rx(2) & ...
                                    graf_y >= graf_ry(1) & graf_y <= graf_ry(2));
          if ~graf_ocupa && numel(graf_x) > 1 && ~strcmp(get(graf_linhas(graf_j), 'LineStyle'), 'none')
              % Testa também os segmentos entre pontos (caixas envolventes conservadoras).
              graf_xa = graf_x(1:end-1); graf_xb = graf_x(2:end);
              graf_ya = graf_y(1:end-1); graf_yb = graf_y(2:end);
              graf_ocupa = any(graf_ok(1:end-1) & graf_ok(2:end) & ...
                  max(graf_xa, graf_xb) >= graf_rx(1) & min(graf_xa, graf_xb) <= graf_rx(2) & ...
                  max(graf_ya, graf_yb) >= graf_ry(1) & min(graf_ya, graf_yb) <= graf_ry(2));
          end
          if graf_ocupa, break; end
      end
      if ~graf_ocupa, graf_livre = true; break; end
  end
  if ~graf_livre
      set(graf_leg, 'Location', 'northeast');
      drawnow;
      graf_ap = get(graf_ax, 'Position'); graf_lp = get(graf_leg, 'Position');
      % Sem canto livre: cria uma faixa vazia acima de todas as curvas.
      graf_frac = (graf_lp(2) - graf_ap(2)) / graf_ap(4) - 0.035;
      graf_yl(2) = max(graf_yl(2), graf_yl(1) + ...
                       (graf_yext(2) - graf_yl(1) + 0.06 * graf_dy) / graf_frac);
      ylim(graf_ax, graf_yl);
  end
  hold off;

  annotation(fig, 'textbox', [0.10, 0.02, 0.85, 0.06], ...
      'String', sprintf('Figura %d: Capacidade, modelo M3 e limiares de fim de vida da bateria %s', ic + 4, cel_nome{ic}), ...
      'EdgeColor', 'none', 'FitBoxToText', 'off', ...
      'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
      'FontSize', 11, 'FontWeight', 'bold');
  drawnow;
  print(fig, '-dpng', '-r300', ...
        fullfile(MMQ_ROOT, 'figuras', sprintf('tarefa6_%s.png', cel_nome{ic})));
endfor
