1;

% Tarefa 3 -- modelos de ajuste
% Chamado por MainScript.m; usa o workspace do script chamador.


% 1. Reaproveita a divisão Treino/Teste da Tarefa 2 (nk_70 = 118)
k_tr = k_70;                Q_tr = Q_70;
k_te = k(nk_70+1:end);      Q_te = Q(nk_70+1:end);
k_plot = linspace(min(k), max(k), 400)';
um_tr = ones(size(k_tr));

% 2. Definição do Modelo M1 (Tarefa 2) e Ajuste dos Modelos M2 a M5
% M1: Linear (coeficientes 'c' já calculados na Tarefa 2) -> Q = c1 + c2*k
f_M1 = @(x) c(1) + c(2)*x;

% M2: Quadrático -> Q = c1 + c2*k + c3*k^2
p2 = [um_tr, k_tr, k_tr.^2] \ Q_tr;
f_M2 = @(x) p2(1) + p2(2)*x + p2(3)*(x.^2);

% M3: Exponencial -> Q = a * exp(b*k)
p3 = [um_tr, k_tr] \ log(Q_tr);
a3 = exp(p3(1)); b3 = p3(2);
f_M3 = @(x) a3 * exp(b3 * x);

% M4: Raiz -> Q = c1 + c2*sqrt(k)
p4 = [um_tr, sqrt(k_tr)] \ Q_tr;
f_M4 = @(x) p4(1) + p4(2)*sqrt(x);

% M5: Potência da perda -> 1 - Q/Q0 = a * k^z (apenas F > 0 e k > 1)
F_tr = 1 - Q_tr / Q0;
valid_M5 = (F_tr > 0) & (k_tr > 1);
fprintf('\n--- Filtro do Modelo M5 ---\n');
fprintf('Total treino: %d | Excluídos (F <= 0 ou k <= 1): %d | Utilizados: %d\n', ...
        nk_70, sum(~valid_M5), sum(valid_M5));

p5 = [ones(sum(valid_M5), 1), log(k_tr(valid_M5))] \ log(F_tr(valid_M5));
a5 = exp(p5(1)); z5 = p5(2);
f_M5 = @(x) Q0 * (1 - a5 * (x.^z5));

% 3. Avaliação na Escala Original (Ah) para os 5 modelos
modelos = {'M1 (Linear)'; 'M2 (Quadratico)'; 'M3 (Exponencial)'; 'M4 (Raiz)'; 'M5 (Potencia Perda)'};
funcoes = {f_M1, f_M2, f_M3, f_M4, f_M5};
params_str = {
    sprintf('c1=%.4g, c2=%.4g', c(1), c(2));
    sprintf('c1=%.4g, c2=%.4g, c3=%.4g', p2(1), p2(2), p2(3));
    sprintf('a=%.4g, b=%.4g', a3, b3);
    sprintf('c1=%.4g, c2=%.4g', p4(1), p4(2));
    sprintf('a=%.4g, z=%.4g', a5, z5)
};

RMSE_tr = zeros(5, 1); RMSE_te = zeros(5, 1); R2_tr = zeros(5, 1);
residuos_tr = cell(5, 1);

fprintf('\n====================================================================================================\n');
fprintf('%-22s | %-34s | %-12s | %-12s | %-10s\n', ...
        'Modelo', 'Parametros (4 alg. sig.)', 'RMSE Treino', 'RMSE Teste', 'R2 Treino');
fprintf('----------------------------------------------------------------------------------------------------\n');

for i = 1:5
    Q_hat_tr = funcoes{i}(k_tr);
    residuos_tr{i} = Q_tr - Q_hat_tr;

    RMSE_tr(i) = rmse(Q_tr, Q_hat_tr);
    RMSE_te(i) = rmse(Q_te, funcoes{i}(k_te));
    R2_tr(i)   = coef_R2(Q_tr, Q_hat_tr);

    fprintf('%-22s | %-34s | %12.4g | %12.4g | %10.4g\n', ...
            modelos{i}, params_str{i}, RMSE_tr(i), RMSE_te(i), R2_tr(i));
end
fprintf('====================================================================================================\n\n');

% 4. Geração dos Gráficos da Tarefa 3 (Cinco Curvas Ajustadas e Resíduos)
[~, ordem] = sort(RMSE_te, 'ascend');
m1 = ordem(1); m2 = ordem(2);

titulos_fig = {
    'Ajuste e Extrapolação dos Modelos (M1 a M5) - Bateria B0005';
    sprintf('Resíduos de Treino: %s vs %s', modelos{m1}, modelos{m2})
};
legendas_inf = {
    'Figura 2: Comparação das cinco curvas ajustadas (M1 a M5) estendidas até o último ciclo';
    'Figura 3: Análise de resíduos no conjunto de treino para os dois melhores modelos'
};
arquivos_saida = {
    fullfile(MMQ_ROOT, 'figuras', 'tarefa3_curvas_ajustadas.png');
    fullfile(MMQ_ROOT, 'figuras', 'tarefa3_residuos_treino.png')
};

for g = 1:2
    f_atual = figure('Color', 'w', 'Units', 'pixels', 'OuterPosition', [pos_x, pos_y, largura, altura]);
    set(f_atual, 'PaperUnits', 'inches', 'PaperSize', [12.8, 7.2], ...
                 'PaperPositionMode', 'manual', 'PaperPosition', [0, 0, 12.8, 7.2]);
    hold on; grid on;

    if g == 1
        plot(k_tr, Q_tr, 'bo', 'MarkerSize', 4.5, 'DisplayName', 'Dados Treino');
        plot(k_te, Q_te, 'co', 'MarkerSize', 4.5, 'DisplayName', 'Dados Teste');

        cores = {[0.635, 0.078, 0.184], [0.850, 0.325, 0.098], [0.466, 0.674, 0.188], ...
                 [0.494, 0.184, 0.556], [0, 0, 0]};
        estilos = {':', '-', '--', '-.', '-'};
        for i = 1:5
            plot(k_plot, funcoes{i}(k_plot), 'Color', cores{i}, 'LineStyle', estilos{i}, ...
                 'LineWidth', 1.8, 'DisplayName', modelos{i});
        end

        ylabel('Q (Ah)');
        xlabel('k (número do ciclo)');
    else
        x_r_lim = [min(k_tr) - 2, max(k_tr) + 2];
        plot(k_tr, residuos_tr{m1}, 'o-', 'Color', [0, 0.447, 0.741], 'LineWidth', 1.2, ...
             'MarkerSize', 4.5, 'DisplayName', ['Resíduos ', modelos{m1}]);
        plot(k_tr, residuos_tr{m2}, 's--', 'Color', [0.850, 0.325, 0.098], 'LineWidth', 1.2, ...
             'MarkerSize', 4.5, 'DisplayName', ['Resíduos ', modelos{m2}]);
        plot(x_r_lim, [0, 0], 'k-', 'LineWidth', 1.2, 'DisplayName', 'Erro Zero');

        ylabel('Resíduo: Q_{obs} - Q_{modelo} (Ah)');
        xlabel('k (número do ciclo de treino)');
    end

    title(titulos_fig{g});

    % Reaproveita 'pos' ([0.10, 0.20, 0.85, 0.72]) definido na Tarefa 1
    set(gca, 'Position', pos);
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

    graf_leg = legend(graf_ax, 'Location', 'northeast', 'FontSize', 8.5, 'Box', 'on');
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
    annotation('textbox', [pos(1), 0.02, pos(3), 0.06], ...
        'String', legendas_inf{g}, 'EdgeColor', 'none', 'FitBoxToText', 'off', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontSize', 11, 'FontWeight', 'bold');

    drawnow;
    print(f_atual, '-dpng', '-r300', arquivos_saida{g});
end
