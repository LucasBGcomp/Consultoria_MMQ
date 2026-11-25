1;

% =====================================================================
% Projeto 1 -- Ohm & Gauss Analytics para VoltaVerde Mobilidade S.A.
% Integrantes: Lucas Espíndula Borges, André Moraes Rodrigues, Lucas Gomes de Oliveira Versão do Octave: 11.3.0
% Dados baixados em:  https://phm-datasets.s3.amazonaws.com/NASA/5.+Battery+Data+Set.zip
% =====================================================================

% -------------------- FUNÇÕES AUXILIARES --------------------
function r2 = coef_R2(y, yhat)
    % Coeficiente de determinação (na escala de y!)
    r2 = 1 - sum((y - yhat).^2) / sum((y - mean(y)).^2);
end

function e = rmse(y, yhat)
    % Raiz do erro quadrático médio
    e = sqrt(mean((y - yhat).^2));
end

function [x, it, hist] = bissecao(f, a, b, tol, maxit)
    % hist: uma linha por iteração: [k, x_k, f(x_k), |x_k - x_{k-1}|]
    fa = f(a);
    fb = f(b);
    if fa * fb > 0
        error('f(a) e f(b) têm o mesmo sinal');
    end

    hist = zeros(maxit, 4);
    x_ant = a;

    for it = 1:maxit
        x = 0.5 * (a + b);
        fx = f(x);

        if it == 1
            err = abs(b - a);
        else
            err = abs(x - x_ant);
        end

        hist(it, :) = [it, x, fx, err];

        % Critério de parada por raiz exata ou tolerância relativa/absoluta
        if fx == 0 || (it > 1 && err <= tol * (1 + abs(x)))
            hist = hist(1:it, :);
            return;
        end

        % Atualiza os extremos mantendo a troca de sinal
        if fa * fx < 0
            b = x;
            fb = fx;
        else
            a = x;
            fa = fx;
        end

        x_ant = x;
    end

    hist = hist(1:maxit, :);
end

function [x, it, hist] = newton(f, df, x0, tol, maxit)
    % hist: uma linha por iteração: [k, x_k, f(x_k), |x_k - x_{k-1}|]
    % Parar quando |x_{k+1} - x_k| <= tol*(1 + |x_{k+1}|) ou it = maxit
    hist = zeros(maxit, 4);
    x_atual = x0;

    for it = 1:maxit
        fx = f(x_atual);
        dfx = df(x_atual);

        if dfx == 0
            error('Derivada nula encontrada no método de Newton.');
        end

        x_prox = x_atual - fx / dfx;
        err = abs(x_prox - x_atual);

        hist(it, :) = [it, x_prox, f(x_prox), err];

        if err <= tol * (1 + abs(x_prox))
            x = x_prox;
            hist = hist(1:it, :);
            return;
        end

        x_atual = x_prox;
    end

    x = x_atual;
    hist = hist(1:maxit, :);
end

function c = dif_divididas(x, y)
    % Coeficientes do polinômio interpolador de Newton
    n = numel(x);
    x = x(:);
    c = y(:);

    for j = 2:n
        c(j:n) = (c(j:n) - c(j-1:n-1)) ./ (x(j:n) - x(1:n-j+1));
    end
end

function v = avalia_newton(c, xn, t)
    % Avalia o polinômio de Newton nos pontos t (esquema de Horner)
    n = numel(c);
    v = c(n) * ones(size(t));

    for k = n-1:-1:1
        v = c(k) + (t - xn(k)) .* v;
    end
end

function [p, it, convergiu] = gauss_newton(f, J, p0, x, y, tol, maxit)
    p = p0(:);
    convergiu = false;
    for it = 1:maxit
        r = y - f(p, x);
        dp = J(p, x) \ r;
        p = p + dp;
        if norm(dp) <= tol * (1 + norm(p))
            convergiu = true;
            break;
        end
    end
end
% -------------------- PROGRAMA PRINCIPAL --------------------
close all; clc;
if ~exist('figuras', 'dir')
    mkdir('figuras');
end
tol = 1e-8; maxit = 100; % regra R2

% Tarefa 1 -- dados
% Carregamento dos dados da célula B0005
d = dlmread('B0005_capacidade.csv');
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

print('-dpng', '-r300', 'figuras/tarefa1_dados.png');

% --- Etapa (d): Busca dos ciclos observados (gabarito) ---
idx_08Q0 = find(Q <= 0.8 * Q0, 1, 'first');
idx_14Ah = find(Q <= 1.4, 1, 'first');

k_obs_08Q0 = k(idx_08Q0);
k_obs_14Ah = k(idx_14Ah);

fprintf('Primeiro ciclo com Q <= 0,8*Q0 (%.4f Ah): k = %d (Q = %.4f Ah)\n', 0.8*Q0, k_obs_08Q0, Q(idx_08Q0));
fprintf('Primeiro ciclo com Q <= 1,4 Ah: k = %d (Q = %.4f Ah)\n', k_obs_14Ah, Q(idx_14Ah));

% Tarefa 2 -- equações normais
%Carregamento dos dados
nk_70 = round(0.7 * length(k));
k_70 = k(1:nk_70);
Q_70 = Q(1:nk_70);

% --- Etapa (a) Cálculo do sistema 2x2 ---
soma_phi1_phi1 = 0;
soma_phi1_phi2 = 0;
soma_phi2_phi2 = 0;
soma_phi1_Q = 0;
soma_phi2_Q = 0;

for i = 1:nk_70

  soma_phi1_phi1 = soma_phi1_phi1 + 1;
  soma_phi1_phi2 = soma_phi1_phi2 + k_70(i);
  soma_phi2_phi2 = soma_phi2_phi2 + k_70(i)*k_70(i);

  soma_phi1_Q = soma_phi1_Q + Q_70(i);
  soma_phi2_Q = soma_phi2_Q + k_70(i)*Q_70(i);

end

printf('\n%.4g.c1 + %.4g.c2 = %.4g\n', soma_phi1_phi1, soma_phi1_phi2, soma_phi1_Q);
printf('%.4g.c1 + %.4g.c2 = %.4g\n', soma_phi1_phi2, soma_phi2_phi2, soma_phi2_Q);

% --- Etapa(b) Resolver o sistema obtido com "\" ---
M = [soma_phi1_phi1, soma_phi1_phi2;
      soma_phi1_phi2, soma_phi2_phi2];
B = [soma_phi1_Q; soma_phi2_Q];

c = M\B;
printf('c1 = %.4g, c2 = %.4g\n\n', c(1), c(2));

% --- Etapa(c) Comparar resultados obtidos via outros métodos
A = [ones(nk_70,1), k_70];
%Método das Equações Normais
c_normal = (A'*A) \ (A'*Q_70);
%Método direto do MatLab
c_conf = A \ Q_70;

printf('--- Comparação dos métodos ---\n');
printf("Via (A'*A) \\ (A'*Q_70): c1 = %.4g | c2 = %.4g\n", c_normal(1), c_normal(2));   %c_normal -> c1 = 1.909 | c2 = -0.004048
printf("Via  A \\ Q_70:  c1 = %.4g | c2 = %.4g\n", c_conf(1), c_conf(2));      %c_conf -> c1 = 1.909 | c2 = -0.004048
printf("Diferença(norma): %.1e\n", norm(c_normal - c_conf));   %diferença -> 1.1e-15
printf("Função com os coeficientes c1 e c2: Q(k) = %.4g + %.4gk\n", c(1), c(2));    %c -> c1 = 1.909, c2 = -0.004048

% --- Etapa(d) O que c2 significa?
%c2 representa a taxa média de degradação da bateria e é o coeficiente angular da função, além disso, observa-se que ele
%sinal negativo, pois a capacidade máxima de carga Q tende a diminuir a cada ciclo de carga. A unidade de c2 é
%Ah/ciclo, pois Q está em Ah e k é o número de ciclos, logo, c2 deve ser ah/ciclo.

% Tarefa 3 -- modelos de ajuste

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
    'figuras/tarefa3_curvas_ajustadas.png';
    'figuras/tarefa3_residuos_treino.png'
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

        xlim([x_min, x_max]);
        ylim([y_min, y_max]);
        ylabel('Q (Ah)');
        xlabel('k (número do ciclo)');
    else
        x_r_lim = [min(k_tr) - 2, max(k_tr) + 2];
        plot(k_tr, residuos_tr{m1}, 'o-', 'Color', [0, 0.447, 0.741], 'LineWidth', 1.2, ...
             'MarkerSize', 4.5, 'DisplayName', ['Resíduos ', modelos{m1}]);
        plot(k_tr, residuos_tr{m2}, 's--', 'Color', [0.850, 0.325, 0.098], 'LineWidth', 1.2, ...
             'MarkerSize', 4.5, 'DisplayName', ['Resíduos ', modelos{m2}]);
        plot(x_r_lim, [0, 0], 'k-', 'LineWidth', 1.2, 'DisplayName', 'Erro Zero');

        res_comb = [residuos_tr{m1}; residuos_tr{m2}];
        margem   = 0.25 * (max(res_comb) - min(res_comb));

        xlim(x_r_lim);
        ylim([min(res_comb) - 0.1*margem, max(res_comb) + margem]);
        ylabel('Resíduo: Q_{obs} - Q_{modelo} (Ah)');
        xlabel('k (número do ciclo de treino)');
    end

    legend('Location', 'northeast', 'FontSize', 9);
    title(titulos_fig{g});

    % Reaproveita 'pos' ([0.10, 0.20, 0.85, 0.72]) definido na Tarefa 1
    set(gca, 'Position', pos);
    annotation('textbox', [pos(1), 0.02, pos(3), 0.06], ...
        'String', legendas_inf{g}, 'EdgeColor', 'none', 'FitBoxToText', 'off', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontSize', 11, 'FontWeight', 'bold');

    drawnow;
    print(f_atual, '-dpng', '-r300', arquivos_saida{g});
end

% Tarefa 4

% Tarefa 5 -- interpolação VS mínimos quadrados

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

Q_modelo = c(1) + c(2)*k_malha;

fig4 = figure('Color', 'w', 'Units', 'pixels', 'OuterPosition', [pos_x, pos_y, largura, altura]);
set(fig4, 'PaperUnits', 'inches', 'PaperSize', [12.8, 7.2], ...
          'PaperPositionMode', 'manual', 'PaperPosition', [0, 0, 12.8, 7.2]);

plot(k, Q, 'ko', 'MarkerSize', 4, 'DisplayName', 'Dados completos (B0005)');
hold on; grid on;
plot(k_interp, Q_interp, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6, 'DisplayName', '12 pontos interpolados');
plot(k_malha, P_malha, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Polinômio de Newton (grau 11)');
plot(k_malha, Q_modelo, 'g--', 'LineWidth', 2, 'DisplayName', 'Melhor modelo (Tarefa 3)');
hold off;

% Ajustes visuais do gráfico (padrão Figura 1)
ylim([0.5, 2.5]);
xlim([x_min, 1.15 * max(k) + 2]);
xlabel('k (número do ciclo)');
ylabel('Q (Ah)');
title('Interpolação Polinomial vs. Mínimos Quadrados');
legend('Location', 'southwest', 'FontSize', 9.5);

set(gca, 'Position', pos);
annotation('textbox', [pos(1), 0.02, pos(3), 0.06], ...
    'String', 'Figura 4: Interpolação polinomial de Newton (grau 11) versus ajuste por Mínimos Quadrados', ...
    'EdgeColor', 'none', 'FitBoxToText', 'off', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 11, 'FontWeight', 'bold');

drawnow;
print(fig4, '-dpng', '-r300', 'figuras/tarefa5_interpolacao.png');


% --- Etapa (d) A interpolação não serve para prever o fim da vida porque ela decora valores, mas entorta a curva para companhar esses
%valores. As medições da bateria têm pequenas oscilações, e ao forçar que um polinômio de grau 11 passe exatamente por essas medições provoca
%causa grandes oscilações nas bordas, o chamado Fenômeno de Runge, gerando valores que distoam absurdamemte entre uma medição e outra.
%Além disso, para projetar medições futuras fora do intervalo testado, um polinômio de grau 11 explode para -infinito ou +infinito, gerando
%previsões fisicamente impossíveis. O MMQ faz o contrário, usa menos parâmetros para ignorar ruídos pontuais e calcula apenas a tendência
%média do desgaste da bateria, gerando uma previsão suave e confiável para ciclos futuros.


% Tarefa 6 --


% Aprofundamento A1.1 -- O viés da linearização (Modelo M3)

% 1. Ajuste não linear por Gauss-Newton na escala original (Ah)
% Modelo: f(p, k) = a * exp(b * k), com p = [a; b]
f_gn = @(p, x) p(1) * exp(p(2) * x);
J_gn = @(p, x) [exp(p(2) * x), p(1) * x .* exp(p(2) * x)];

p0_gn  = [a3; b3]; % Chute inicial vindo da linearização (Tarefa 3)
tol_gn = 1e-10;    % Tolerância recomendada na Seção 9.2

[p_gn, it_gn, conv_gn] = gauss_newton(f_gn, J_gn, p0_gn, k_tr, Q_tr, tol_gn, maxit);

a3_gn = p_gn(1);
b3_gn = p_gn(2);
f_M3_gn = @(x) a3_gn * exp(b3_gn * x);

fprintf('\n--- Aprofundamento A1.1: Gauss-Newton no Modelo M3 ---\n');
fprintf('Convergiu: %d | Iterações: %d\n', conv_gn, it_gn);

% 2. Métricas de ajuste e previsão na escala original (Ah)
Sr_lin      = sum((Q_tr - f_M3(k_tr)).^2);
Sr_gn       = sum((Q_tr - f_M3_gn(k_tr)).^2);

RMSE_tr_gn  = rmse(Q_tr, f_M3_gn(k_tr));
RMSE_te_gn  = rmse(Q_te, f_M3_gn(k_te));
R2_tr_gn    = coef_R2(Q_tr, f_M3_gn(k_tr));

% 3. Previsão do Fim de Vida (FDV) pelas duas abordagens (0,8*Q0 e 1,4 Ah)
criterios_nome = {'0,8 * Q0'; '1,4 Ah'};
Q_fdv_vals     = [0.8 * Q0; 1.4];
k_obs_vals     = [k_obs_08Q0; k_obs_14Ah];

k_fdv_lin = zeros(2, 1);
k_fdv_gn  = zeros(2, 1);

for j = 1:2
    Q_alvo = Q_fdv_vals(j);

    % Busca numérica via Newton (chute inicial k0 = 120)
    [k_fdv_lin(j), ~, ~] = newton(@(x) a3 * exp(b3 * x) - Q_alvo, ...
                                  @(x) a3 * b3 * exp(b3 * x), 120, tol, maxit);
    [k_fdv_gn(j), ~, ~]  = newton(@(x) a3_gn * exp(b3_gn * x) - Q_alvo, ...
                                  @(x) a3_gn * b3_gn * exp(b3_gn * x), 120, tol, maxit);
end

% 4. Tabela Comparativa: M3 Linearizado vs. M3 Gauss-Newton
fprintf('\n====================================================================================================\n');
fprintf('%-24s | %-18s | %-18s | %-15s\n', ...
        'Métrica / Grandeza', 'M3 Linearizado', 'M3 Gauss-Newton', 'Diferença');
fprintf('----------------------------------------------------------------------------------------------------\n');
fprintf('%-24s | %18.4g | %18.4g | %+15.4g\n', 'Parâmetro a (Ah)', a3, a3_gn, a3_gn - a3);
fprintf('%-24s | %18.4g | %18.4g | %+15.4g\n', 'Parâmetro b (1/ciclo)', b3, b3_gn, b3_gn - b3);
fprintf('%-24s | %18.4g | %18.4g | %+15.4g\n', 'Sr Treino (Ah^2)', Sr_lin, Sr_gn, Sr_gn - Sr_lin);
fprintf('%-24s | %18.4g | %18.4g | %+15.4g\n', 'RMSE Treino (Ah)', RMSE_tr(3), RMSE_tr_gn, RMSE_tr_gn - RMSE_tr(3));
fprintf('%-24s | %18.4g | %18.4g | %+15.4g\n', 'RMSE Teste (Ah)', RMSE_te(3), RMSE_te_gn, RMSE_te_gn - RMSE_te(3));
fprintf('%-24s | %18.4g | %18.4g | %+15.4g\n', 'R2 Treino', R2_tr(3), R2_tr_gn, R2_tr_gn - R2_tr(3));
fprintf('----------------------------------------------------------------------------------------------------\n');

for j = 1:2
    rotulo_fdv = sprintf('FDV %s (ciclos)', criterios_nome{j});
    rotulo_err = sprintf('Erro vs Obs (%d)', k_obs_vals(j));

    fdv_lin_int = round(k_fdv_lin(j));
    fdv_gn_int  = round(k_fdv_gn(j));

    err_lin_int = fdv_lin_int - k_obs_vals(j);
    err_gn_int  = fdv_gn_int - k_obs_vals(j);

    fprintf('%-24s | %18d | %18d | %+15d\n', ...
            rotulo_fdv, fdv_lin_int, fdv_gn_int, fdv_gn_int - fdv_lin_int);
    fprintf('%-24s | %18d | %18d | %+15d\n', ...
            rotulo_err, err_lin_int, err_gn_int, err_gn_int - err_lin_int);
end
fprintf('====================================================================================================\n\n');

%A diferença entre os ciclos de fim de vida previstos pelas duas abordagens é de 2 ciclos.
%Para o planejamento de compra e troca de baterias de patinetes e motos elétricas,
%essa diferença é operacionalmente irrelevante frente à variabilidade natural entre células diferentes.

% Aprofundamento A1.3 -- Quão cedo dá para prever?
%idx_14Ah obtido na tarefa 1.d), momento em que Q <= 1,4Ah.
%k_obs_14Ah são os valores de k até Q <= 1,4Ah.

fracoes = [0.40, 0.50, 0.60, 0.70];
erro_mod1 = zeros(size(fracoes));
erro_mod2 = zeros(size(fracoes));

for i = 1:length(fracoes)
    % Define o corte dos dados de treino
    n_tr = round(fracoes(i) * n);
    k_tr = k(1:n_tr);
    Q_tr = Q(1:n_tr);

    % =========================================================
    % MODELO 1 -> M1 Linear
    A1 = [ones(n_tr, 1), k_tr];
    coef1 = A1 \ Q_tr;
    c1 = coef1(1);
    c2 = coef1(2);

    % Isolando k para Q = 1.4:
    k_prev1 = (1.4 - c1) / c2;
    erro_mod1(i) = abs(k_prev1 - k_obs_14Ah);   % Erro absoluto em ciclos

    % =========================================================
    % MODELO 2 -> M3 Exponencial
    A2 = [ones(n_tr, 1), k_tr];
    coef2 = A2 \ log(Q_tr);
    a = exp(coef2(1));
    b = coef2(2);

    % Isolando k para Q = 1.4:
    k_prev2 = log(1.4 / a) / b;
    erro_mod2(i) = abs(k_prev2 - k_obs_14Ah);   % Erro absoluto em ciclos
end

%Gráfico
fig5 = figure('Color', 'w', 'Units', 'pixels', 'OuterPosition', [pos_x, pos_y, largura, altura]);
set(fig5, 'PaperUnits', 'inches', 'PaperSize', [12.8, 7.2], ...
          'PaperPositionMode', 'manual', 'PaperPosition', [0, 0, 12.8, 7.2]);

plot(fracoes * 100, erro_mod1, 'bo-', 'LineWidth', 2, 'MarkerSize', 7, ...
     'DisplayName', 'Modelo 1 (Linear)');
hold on; grid on;
plot(fracoes * 100, erro_mod2, 'rs--', 'LineWidth', 2, 'MarkerSize', 7, ...
     'DisplayName', 'Modelo 2 (Exponencial)');
hold off;

xlim([37, 73]);
ylim([0, max([erro_mod1, erro_mod2]) * 1.15]);
xlabel('Fração de dados usada no treino (%)');
ylabel('Erro absoluto de previsão (ciclos)');
title('Confiabilidade da Previsão de Fim de Vida (Critério 1,4 Ah)');
xticks([40 50 60 70]);
legend('Location', 'northeast', 'FontSize', 9.5);

set(gca, 'Position', pos);
annotation('textbox', [pos(1), 0.02, pos(3), 0.06], ...
    'String', 'Figura 5: Erro absoluto de previsão do fim de vida em função da fração de treino', ...
    'EdgeColor', 'none', 'FitBoxToText', 'off', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 11, 'FontWeight', 'bold');

drawnow;
print(fig5, '-dpng', '-r300', 'figuras/aprofundamento_A1_3_fracoes.png');
