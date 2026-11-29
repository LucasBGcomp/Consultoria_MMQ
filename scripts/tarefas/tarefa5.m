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
fig5 = figure;
plot(k, Q, 'ko', 'MarkerSize', 4, 'DisplayName', 'Dados completos (B0005)');
hold on;
plot(k_interp, Q_interp, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6, 'DisplayName', '12 pontos interpolados');
plot(k_malha, P_malha, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Polinômio de Newton (grau 11)');
plot(k_malha, Q_modelo, 'g--', 'LineWidth', 2, 'DisplayName', 'Melhor modelo (Tarefa 3)');
hold off;

% Ajustes visuais do gráfico
ylim([0.5, 2.5]);
xlim([1, 1.15 * max(k)]);
xlabel('Ciclo de descarga (k)');
ylabel('Capacidade Q (Ah)');
title('Interpolação Polinomial vs. Mínimos Quadrados');
legend('Location', 'southwest');
grid on;
print(fig5, '-dpng', '-r300', fullfile(MMQ_ROOT, 'figuras', 'tarefa5_interpolacao.png'));


% --- Etapa (d) A interpolação não serve para prever o fim da vida porque ela decora valores, mas entorta a curva para companhar esses
%valores. As medições da bateria têm pequenas oscilações, e ao forçar que um polinômio de grau 11 passe exatamente por essas medições provoca
%causa grandes oscilações nas bordas, o chamado Fenômeno de Runge, gerando valores que distoam absurdamemte entre uma medição e outra.
%Além disso, para projetar medições futuras fora do intervalo testado, um polinômio de grau 11 explode para -infinito ou +infinito, gerando
%previsões fisicamente impossíveis. O MMQ faz o contrário, usa menos parâmetros para ignorar ruídos pontuais e calcula apenas a tendência
%média do desgaste da bateria, gerando uma previsão suave e confiável para ciclos futuros.
