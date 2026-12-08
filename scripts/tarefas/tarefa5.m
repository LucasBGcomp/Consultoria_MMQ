1;

% Tarefa 5 -- interpolação VS mínimos quadrados
% Chamado por MainScript.m; usa o workspace do script chamador.


% --- Etapa (a) Obtenção de 12 pontos igualmente espaçados
n = length(k);
idx = round(linspace(1, n , 12));
k_interp = k(idx);
Q_interp = Q(idx);

% --- Etapa (b) Polinômio interpolador de Newton de grau 11
m = 12;
D = zeros(m, m);        %matriz 12x12 preenchida com zeros
D(:, 1) = Q_interp;

for j = 2:m
    for i = 1:(m - j + 1)
        D(i, j) = (D(i + 1, j - 1) - D(i, j - 1)) / (k_interp(i + j - 1) - k_interp(i));
    end
end

coef = D(1, :);

% --- Etapa (c) Avaliação na malha fina e gráfico
k_malha = linspace(1, 1.15 * max(k), 1000);

P_malha = coef(1) * ones(size(k_malha));
prod_termo = ones(size(k_malha));

for j = 2:m
    prod_termo = prod_termo .* (k_malha - k_interp(j - 1));
    P_malha = P_malha + coef(j) * prod_termo;
end

Q_modelo = a3*exp(b3*k_malha);
fig5 = figure('Color', 'w', 'Units', 'pixels', 'Position', [100, 100, 960, 540]);
set(fig5, 'PaperUnits', 'inches', 'PaperSize', [12.8, 7.2], ...
    'PaperPositionMode', 'manual', 'PaperPosition', [0, 0, 12.8, 7.2]);
plot(k, Q, 'ko', 'MarkerSize', 5, 'DisplayName', 'Dados completos (B0005)');
hold on;
plot(k_interp, Q_interp, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6, 'DisplayName', '12 pontos interpolados');
plot(k_malha, P_malha, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Polinômio de Newton (grau 11)');
plot(k_malha, Q_modelo, '--', 'Color', [0.00, 0.55, 0.15], 'LineWidth', 2, 'DisplayName', 'Melhor modelo (Tarefa 3)');
hold off;

% Ajustes visuais do gráfico
set(gca, 'Units', 'normalized', 'Position', [0.10, 0.20, 0.85, 0.72], ...
    'FontSize', 11, 'Box', 'on');
xlabel('Ciclo de descarga (k)', 'FontSize', 11);
ylabel('Capacidade Q (Ah)', 'FontSize', 11);
title('Interpolação Polinomial vs. Mínimos Quadrados', 'FontSize', 12, 'FontWeight', 'bold');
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
% Preserva a janela de visualização da interpolação (fenômeno de Runge).
% A extrapolação pode divergir; não deixa essa escala ocultar os dados medidos.
graf_yl = [0.5, 2.5];
graf_yl = graf_yl + [-1, 1] * 0.06 * diff(graf_yl);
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
    % Sem canto livre: cria uma faixa vazia à direita, sem mudar a escala de Q.
    graf_frac = (graf_lp(1) - graf_ap(1)) / graf_ap(3) - 0.035;
    graf_xl(2) = max(graf_xl(2), graf_xl(1) + ...
                     (graf_xext(2) - graf_xl(1) + 0.04 * graf_dx) / graf_frac);
    xlim(graf_ax, graf_xl);
end
grid on;
annotation(fig5, 'textbox', [0.10, 0.02, 0.85, 0.06], ...
    'String', 'Figura 5: Comparação da interpolação polinomial com o modelo de mínimos quadrados', ...
    'EdgeColor', 'none', 'FitBoxToText', 'off', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 11, 'FontWeight', 'bold');
drawnow;
print(fig5, '-dpng', '-r300', fullfile(MMQ_ROOT, 'figuras', 'tarefa5_interpolacao.png'));


% --- Etapa (d) A interpolação não serve para prever o fim da vida porque ela decora valores, mas entorta a curva para companhar esses
%valores. As medições da bateria têm pequenas oscilações, e ao forçar que um polinômio de grau 11 passe exatamente por essas medições provoca
%causa grandes oscilações nas bordas, o chamado Fenômeno de Runge, gerando valores que distoam absurdamemte entre uma medição e outra.
%Além disso, para projetar medições futuras fora do intervalo testado, um polinômio de grau 11 explode para -infinito ou +infinito, gerando
%previsões fisicamente impossíveis. O MMQ faz o contrário, usa menos parâmetros para ignorar ruídos pontuais e calcula apenas a tendência
%média do desgaste da bateria, gerando uma previsão suave e confiável para ciclos futuros.
