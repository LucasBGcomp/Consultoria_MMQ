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
fig_a13 = figure;
plot(fracoes * 100, erro_mod1, 'bo-', 'LineWidth', 2, 'MarkerSize', 7, ...
     'DisplayName', 'Modelo 1 (Linear)');
hold on;
plot(fracoes * 100, erro_mod2, 'rs--', 'LineWidth', 2, 'MarkerSize', 7, ...
     'DisplayName', 'Modelo 2 (Exponencial)');
hold off;

xlabel('Fração de dados usada no treino (%)');
ylabel('Erro absoluto de previsão (ciclos)');
title('Confiabilidade da Previsão de Fim de Vida (Critério 1,4 Ah)');
xticks([40 50 60 70]);
legend('Location', 'northeast');
grid on;
print(fig_a13, '-dpng', '-r300', ...
      fullfile(MMQ_ROOT, 'figuras', 'aprofundamento_A1_3_fracoes.png'));
