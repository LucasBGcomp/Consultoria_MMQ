1;

% =====================================================================
% Projeto 1 -- Ohm & Gauss Analytics para VoltaVerde Mobilidade S.A.
% Integrantes: Lucas Espíndula Borges, André Moraes Rodrigues, Lucas Gomes de Oliveira Versão do Octave: 11.3.0
% Dados baixados em:  https://phm-datasets.s3.amazonaws.com/NASA/5.+Battery+Data+Set.zip
% =====================================================================

% -------------------- FUNÇÕES AUXILIARES --------------------
function r2 = coef_R2(y, yhat)
% coeficiente de determinação (na escala de y!)
r2 = 1 - sum((y - yhat).^2) / sum((y - mean(y)).^2);
end
function e = rmse(y, yhat)
e = sqrt(mean((y - yhat).^2));
end
function [x, it, hist] = bissecao(f, a, b, tol, maxit)
% hist: uma linha por iteração: [k, x_k, f(x_k), |x_k - x_{k-1}|]
if f(a)*f(b) > 0, error('f(a) e f(b) têm o mesmo sinal'); end
% TODO: implementar o laço da bissecção, preenchendo hist
end
function [x, it, hist] = newton(f, df, x0, tol, maxit)
% TODO: implementar o método de Newton, preenchendo hist
% parar quando |x_{k+1}-x_k| <= tol*(1+|x_{k+1}|) ou it = maxit
end
function c = dif_divididas(x, y)
% TODO: coeficientes do polinômio interpolador de Newton
end
function v = avalia_newton(c, xn, t)
% TODO: avalia o polinômio de Newton nos pontos t (esquema de Horner)
end
function [p, it, convergiu] = gauss_newton(f, J, p0, x, y, tol, maxit)
p = p0(:); convergiu = false;
for it = 1:maxit
r = y - f(p, x);
dp = J(p, x) \ r;
p = p + dp;
if norm(dp) <= tol*(1 + norm(p)), convergiu = true; break; end
end
end
% -------------------- PROGRAMA PRINCIPAL --------------------
close all; clc;
if ~exist('figuras', 'dir'), mkdir('figuras'); end
tol = 1e-8; maxit = 100; % regra R2

% Tarefa 1 -- dados
% Carregamento dos dados da célula B0005
d = dlmread('B0005_capacidade.csv');
k = d(:,1);
Q = d(:,2);
Q0 = Q(1); % Capacidade inicial (1.856487 Ah)

% --- Definição dinâmica dos limites visíveis (com margem de folga) ---
x_min = min(k) - 5;
x_max = max(k) + 5;
y_min = min([Q; 1.4]) - 0.05;
y_max = max(Q) + 0.05;

% --- 1. Cálculo exato do centro da tela em proporção 16:9 ---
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

% --- Exportação da imagem ---
if ~exist('figuras', 'dir')
    mkdir('figuras');
end
print('-dpng', '-r300', 'figuras/tarefa1_dados.png');

% --- Etapa (d): Busca dos ciclos observados (gabarito) ---
idx_08Q0 = find(Q <= 0.8 * Q0, 1, 'first');
idx_14Ah = find(Q <= 1.4, 1, 'first');

k_obs_08Q0 = k(idx_08Q0);
k_obs_14Ah = k(idx_14Ah);

fprintf('Primeiro ciclo com Q <= 0,8*Q0 (%.4f Ah): k = %d (Q = %.4f Ah)\n', 0.8*Q0, k_obs_08Q0, Q(idx_08Q0));
fprintf('Primeiro ciclo com Q <= 1,4 Ah: k = %d (Q = %.4f Ah)\n', k_obs_14Ah, Q(idx_14Ah));

% Tarefa 2 -- equações normais
A = [ones(n,1), x];
c = (A'*A) \ (A'*y);
c_conf = A \ y;
printf('c1 = %.4g, c2 = %.4g (diferença p/ A\\y: %.1e)\n', c(1), c(2), norm(c - c_conf));

%Carregamento dos dados
nk_70 = round(0.7 * length(k));
k_70 = k(1:nk_70);
Q_70 = Q(1:nk_70);
k_70 = k_70(:);
Q_70 = Q_70(:);

% --- Etapa (a) Cálculo do sistema 2x2

soma_phi1_phi1 = length(nk_70);
soma_phi1_phi2 = 0;
soma_phi2_phi2 = 0;
soma_phi1_Q = 0;
soma_phi2_Q = 0;

for i = 1:nk_70

  soma_phi1_phi2 = soma_phi1_phi2 + k_70(i);
  soma_phi2_phi2 = soma_phi2_phi2 + k_70(i)*k_70(i);

  soma_phi1_Q = soma_phi1_Q + Q_70(i);
  soma_phi2_Q = soma_phi2_Q + k_70*Q_70;

end

printf('%.4g.c1 + %.4g.c2 = %.4g\n', soma_phi1_phi1, soma_phi1_phi2, soma_phi1_Q);
printf('%.4g.c1 + %.4g.c2 = %.4g\n', soma_phi1_phi2, soma_phi2_phi2, soma_phi2_Q);

M = [soma_phi1_phi1, soma_phi1_phi2;
      soma_phi1_phi2, soma_phi2_phi2];
B = [soma_phi1_Q, soma_phi2_Q];

% Tarefa 3 -- modelos de ajuste


% Tarefa 4 --


% Tarefa 5 --


% Tarefa 6 --
