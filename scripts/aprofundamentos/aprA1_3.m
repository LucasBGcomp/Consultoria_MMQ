1;

% Aprofundamento A1.3 -- Quão cedo dá para prever?
% Chamado por MainScript.m; usa o workspace do script chamador.

%idx_14Ah obtido na tarefa 1.d), momento em que Q <= 1,4Ah.
%k_obs_14Ah são os valores de k até Q <= 1,4Ah.

fracoes = [0.40, 0.50, 0.60, 0.70];
erro_mod1 = zeros(size(fracoes));
erro_mod2 = zeros(size(fracoes));

for i = 1:length(fracoes)
    % Define o corte dos dados de treino
    % Erro 12 corrigido: usar k_frac/Q_frac em vez de k_tr/Q_tr
    %   para não contaminar a partição global de 70% usada nas tarefas anteriores
    n_tr = round(fracoes(i) * n);
    k_frac = k(1:n_tr);
    Q_frac = Q(1:n_tr);

    % =========================================================
    % MODELO 1 -> M1 Linear
    A1 = [ones(n_tr, 1), k_frac];
    coef1 = A1 \ Q_frac;
    c1 = coef1(1);
    c2 = coef1(2);

    % Isolando k para Q = 1.4:
    k_prev1 = (1.4 - c1) / c2;
    erro_mod1(i) = abs(k_prev1 - k_obs_14Ah);   % Erro absoluto em ciclos

    % =========================================================
    % MODELO 2 -> M3 Exponencial
    A2 = [ones(n_tr, 1), k_frac];
    coef2 = A2 \ log(Q_frac);
    a = exp(coef2(1));
    b = coef2(2);

    % Isolando k para Q = 1.4:
    k_prev2 = log(1.4 / a) / b;
    erro_mod2(i) = abs(k_prev2 - k_obs_14Ah);   % Erro absoluto em ciclos
end

%Gráfico
fig_a13 = figure('Color', 'w', 'Units', 'pixels', 'Position', [100, 100, 960, 540]);
set(fig_a13, 'PaperUnits', 'inches', 'PaperSize', [12.8, 7.2], ...
    'PaperPositionMode', 'manual', 'PaperPosition', [0, 0, 12.8, 7.2]);
plot(fracoes * 100, erro_mod1, 'bo-', 'LineWidth', 2, 'MarkerSize', 7, ...
     'DisplayName', 'Modelo 1 (Linear)');
hold on;
plot(fracoes * 100, erro_mod2, 'rs--', 'LineWidth', 2, 'MarkerSize', 7, ...
     'DisplayName', 'Modelo 2 (Exponencial)');
hold off;

set(gca, 'Units', 'normalized', 'Position', [0.10, 0.20, 0.85, 0.72], ...
    'FontSize', 11, 'Box', 'on');
xlabel('Fração de dados usada no treino (%)', 'FontSize', 11);
ylabel('Erro absoluto de previsão (ciclos)', 'FontSize', 11);
title('Confiabilidade da Previsão de Fim de Vida (Critério 1,4 Ah)', ...
      'FontSize', 12, 'FontWeight', 'bold');
xticks([40 50 60 70]);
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
grid on;
annotation(fig_a13, 'textbox', [0.10, 0.02, 0.85, 0.06], ...
    'String', 'Figura 9: Erro de previsão de fim de vida em função da fração de dados de treino', ...
    'EdgeColor', 'none', 'FitBoxToText', 'off', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 11, 'FontWeight', 'bold');
drawnow;
print(fig_a13, '-dpng', '-r300', ...
      fullfile(MMQ_ROOT, 'figuras', 'aprofundamento_A1_3_fracoes.png'));
