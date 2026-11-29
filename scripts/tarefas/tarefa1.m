1;

% Tarefa 1 -- dados
% Chamado por MainScript.m; usa o workspace do script chamador.

% Carregamento dos dados da célula B0005
d = dlmread(fullfile(MMQ_ROOT, 'dados', 'B0005_capacidade.csv'));
k = d(:,1);
Q = d(:,2);
Q0 = Q(1); % Capacidade inicial

% --- Definição dos limites visíveis ---
x_min = min(k) - 5;
x_max = max(k) + 5;
y_min = min([Q; 1.4]) - 0.05;
y_max = max(Q) + 0.05;


tela = get(groot, 'ScreenSize');
largura = min(960, round(tela(3) * 0.75));
altura  = round(largura * 9 / 16);

pos_x = tela(1) + round((tela(3) - largura) / 2);
pos_y = tela(2) + round((tela(4) - altura) / 2);

fig = figure('Color', 'w', 'Units', 'pixels', 'OuterPosition', [pos_x, pos_y, largura, altura]);

% --- 2. Garante exportação em 16:9 independente da janela ---
set(fig, 'PaperUnits', 'inches');
set(fig, 'PaperSize', [12.8, 7.2]);
set(fig, 'PaperPositionMode', 'manual');
set(fig, 'PaperPosition', [0, 0, 12.8, 7.2]);

% --- Etapa (a): Gráfico de Q x k apenas com pontos ---
plot(k, Q, 'o', 'MarkerSize', 5, 'DisplayName', 'Capacidade B0005');
grid on;
hold on;

% --- Etapa (b): Retas de limiar e separação treino/teste ---
plot([x_min, x_max], [0.8*Q0, 0.8*Q0], 'r-', 'LineWidth', 1.5, 'DisplayName', 'Q = 0,8*Q0 Ah');
plot([x_min, x_max], [1.4, 1.4], 'g-', 'LineWidth', 1.5, 'DisplayName', 'Q = 1,4 Ah');
plot([118, 118], [y_min, y_max], 'm--', 'LineWidth', 1.5, 'DisplayName', 'Treino / Teste (k = 118)');

xlim([x_min, x_max]);
ylim([y_min, y_max]);

% --- Etapa (c): Picos de regeneração ---
delta = 0.01 * Q0;
dQ = diff(Q);

idx_regen = find(dQ > delta) + 1;
k_regen = k(idx_regen);
Q_regen = Q(idx_regen);

fprintf('Ciclos com ponto de regeneração detectados (Q(i+1) - Q(i) > %.4f Ah):\n', delta);
disp(k_regen');

plot(k_regen, Q_regen, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5, ...
     'DisplayName', 'Ponto de Regeneração');

% --- Legenda interna posicionada no quadrante superior direito vazio ---
legend('Location', 'northeast', 'FontSize', 9.5);

xlabel('k (número do ciclo)');
ylabel('Q (Ah)');
title('Capacidade B0005');

% --- Ajuste da margem inferior para a legenda descritiva ---
set(gca, 'Position', [0.10, 0.20, 0.85, 0.72]);
pos = get(gca, 'Position');

% --- Legenda descritiva centralizada na base ---
annotation('textbox', [pos(1), 0.02, pos(3), 0.06], ...
    'String', 'Figura 1: Dados de capacidade da bateria B0005', ...
    'EdgeColor', 'none', ...
    'FitBoxToText', 'off', ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', ...
    'FontSize', 11, ...
    'FontWeight', 'bold');

drawnow;

print('-dpng', '-r300', fullfile(MMQ_ROOT, 'figuras', 'tarefa1_dados.png'));

% --- Etapa (d): Busca dos ciclos observados (gabarito) ---
idx_08Q0 = find(Q <= 0.8 * Q0, 1, 'first');
idx_14Ah = find(Q <= 1.4, 1, 'first');

k_obs_08Q0 = k(idx_08Q0);
k_obs_14Ah = k(idx_14Ah);

fprintf('Primeiro ciclo com Q <= 0,8*Q0 (%.4f Ah): k = %d (Q = %.4f Ah)\n', 0.8*Q0, k_obs_08Q0, Q(idx_08Q0));
fprintf('Primeiro ciclo com Q <= 1,4 Ah: k = %d (Q = %.4f Ah)\n', k_obs_14Ah, Q(idx_14Ah));
