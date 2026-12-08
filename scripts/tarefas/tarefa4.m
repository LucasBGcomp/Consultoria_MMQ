1;

% Tarefa 4 -- fim de vida por bisseção e Newton
% Chamado por MainScript.m; usa o workspace do script chamador.

%  Os dois melhores modelos da Tarefa 3 são o M1 e o M3
%  M1 = model(1) || M3 = model(2)

%  (a) - escrevam a equação f(k) = Qmodelo(k) − QFDV = 0 e a derivada f(k),
%        calculada à mão;

% Erro 4 corrigido: usar coeficientes calculados nas Tarefas 2 e 3
d1 = c(1);
d2 = c(2);

a = a3;
b = b3;

model = {@(x) d1 + d2 * x, @(x) a*exp(b * x)};
dfdx = { @(x) d2 * ones(size(x)), @(x) a*b*exp(b * x)};

% Erro 6 corrigido: salvar Q_fdv_08 antes de sobrescrever Q_fdv
Q_fdv_08 = 0.8 * Q0;
Q_fdv    = Q_fdv_08;

% Erro 5 corrigido: sinal de d2*x correto em f1 (era d1 - d2*x, curva crescente)
f1 = {@(x) (d1 + d2 * x) - Q_fdv, @(x) a*exp(b * x) - Q_fdv};

Q_fdv = 1.4;

% Erro 5 corrigido: sinal de d2*x correto em f2
f2 = {@(x) (d1 + d2 * x) - Q_fdv, @(x) a*exp(b * x) - Q_fdv};


for i = 1:2

  printf("f%d %s\n", i, func2str(f1{i}));
  printf("f%d %s\n", i, func2str(f2{i}));
endfor

for i = 1:2
  printf("f'%d %s\n", i, func2str(dfdx{i}));
endfor

xx = linspace(min(k), max(k), 300);

% (b) - resolvam por bissecção
%       (justifiquem o intervalo inicial com um gráfico de f) e
%       por Newton (justifiquem o chute inicial), com os critérios de
%       parada da regra R2;

% (c) - apresentem a tabela de iterações de cada método para um dos casos
%       e comparem o númerode iterações;

%----------------------------  BISSEÇAO ---------------------------------------
% Com base no gráfico, meu [a,b] no método da bissecção para M1 devem ser 104 e 105
% Para o M3 o [a,b] deve ser 105 e 106. Esses valores para Q_fdv = 0.8*Q0
% Agora para Q_fdv = 1.4, o [a,b] do M1 deve ser 125 e 126 e para o M3 deve ser 129 e 130


%----------------------------  NEWTON ---------------------------------------
% Com base no gráfico, meu [a,b] no método de newton x0 para M1 devem ser 104
% Para o M3 o x0 deve ser 105. Esses valores para Q_fdv = 0.8*Q0
% Agora para Q_fdv = 1.4, o x0 do M1 deve ser 125 e para o M3 deve ser 129

x = [];
g = 1;

tol = 1e-8; maxit = 100;

nome_crit = {"0.8*Q0", "1.4"};
Qfdv      = [0.8*Q0, 1.4];
nome_mod  = {"M1", "M3"};

% intervalos da bisseção: [a b] para cada (modelo, critério)
ab = { [104 105], [125 126];      % M1: critério 1, critério 2
       [105 106], [129 130] };    % M3: critério 1, critério 2

% chutes de Newton: x0 para cada (modelo, critério)
x0 = [104 125;                    % M1
      105 129];                   % M3


for i = 1:2
  fc = cellfun(@(g) @(x) g(x) - Qfdv(i), model, "UniformOutput", false);
  printf("\n=========== Qfdv = %s ===========\n", nome_crit{i});

  % -------------- Bisseção --------------
  printf("\n-------------- Metodo da Bissecao --------------\n");
  for j = 1:2
    printf("\nf(k) = %s - Qfdv = 0\n", nome_mod{j});
    [x(g), it, hist] = bissecao(fc{j}, ab{j, i}(1), ab{j,i}(2), tol, maxit);
    imprime_resultado(x(g++), it, hist);
  endfor

  % -------------- Newton --------------

  printf("\n-------------- Metodo de Newton --------------\n");
  for j = 1:2
    printf("\nf(k) = %s - Qfdv = 0\n", nome_mod{j});
    [x(g), it, hist] = newton(fc{j}, dfdx{j}, x0(j, i), tol, maxit);
    imprime_resultado(x(g++), it, hist, x0(j,i));
  endfor
endfor

g = 1;
h = 1;
kM1 = [];
kM3 = [];
% Erro 7 corrigido: validação do vetor x antes de particionar
n_raizes = length(x);
if mod(n_raizes, 2) != 0
  error('Número ímpar de raízes acumuladas (%d). Verifique convergência dos métodos.', n_raizes);
end
xQ0 = x(1:n_raizes/2);
xQ  = x(n_raizes/2+1:end);
x = {xQ0, xQ};

printf("\n\n----------- Solução Analítica ----------------\n\n");
for i = 1:2
  printf("\n=========== Qfdv = %s ===========\n", nome_crit{i});
  kM1(g) = (Qfdv(i) - d1) / d2;
  printf("M1 => k = %.8f\n", kM1(g++));
  kM3(h) = log(Qfdv(i)/a)/b;
  printf("M3 => k = %.8f\n", kM3(h++));

endfor

%(d) - quando houver solução analítica
%      (por exemplo, para M3: k∗ = ln(QFDV/a)/b), comparem com ela;

kM = {kM1, kM3};

printf("\n------------------- Comparação Analítica x Numérica ---------------------\n");
for i = 1:2
  printf("\n=========== Qfdv = %s ===========\n", nome_crit{i});

  % -------------- Bisseção --------------
  printf("\n-------------- Bissecao x Analitica --------------\n");
  for j = 1:2
    printf("%s = %.8f - %.8f = %.8f\n", nome_mod{j}, x{i}(j), kM{j}(i), abs(x{i}(j) - kM{j}(i)));
  endfor

  % -------------- Newton --------------

  printf("\n-------------- Newton x Analitica --------------\n");
  for j = 3:4
    printf("%s = %.8f - %.8f = %.8f\n", nome_mod{j-2}, x{i}(j), kM{j-2}(i), abs(x{i}(j) - kM{j-2}(i)));
  endfor
endfor

k_obs = {k_obs_08Q0, k_obs_14Ah};

printf("\n------------------- Comparação Ciclo Observado x Previsto ---------------------\n");
for i = 1:2
  printf("\n=========== Qfdv = %s ===========\n", nome_crit{i});
  for j = 1:2
    printf("%s = %d - %.8f = %d ciclos\n", nome_mod{j}, k_obs{i}, kM{j}(i), int32(abs(k_obs{i} - kM{j}(i))));
  endfor

endfor

% Plotar o gráfico dos modelos M1 e M3 e quando eles chegam a Qfdv
fig4 = figure('Color', 'w', 'Units', 'pixels', 'Position', [100, 100, 960, 540]);
set(fig4, 'PaperUnits', 'inches', 'PaperSize', [12.8, 7.2], ...
    'PaperPositionMode', 'manual', 'PaperPosition', [0, 0, 12.8, 7.2]);
hold on; grid on;
plot(k, Q, 'ko', 'MarkerSize', 5, 'DisplayName', 'Dados B0005');
plot (xx, model{1}(xx), 'r-', 'LineWidth', 2, 'DisplayName', 'M1 linear');
plot (xx, model{2}(xx), 'b--', 'LineWidth', 2, 'DisplayName', 'M3 exponencial');
plot (xlim(), [1.4, 1.4], 'm-', 'LineWidth', 1.5, 'DisplayName', 'Q_{FDV} = 1.4');
plot (xlim(), [Q_fdv_08 Q_fdv_08], '-', 'Color', [0.00, 0.55, 0.15], 'LineWidth', 1.5, 'DisplayName', 'Q_{FDV} = 0,8 Q_0');

set(gca, 'Units', 'normalized', 'Position', [0.10, 0.20, 0.85, 0.72], ...
    'FontSize', 11, 'Box', 'on');
xlabel('k (número do ciclo)', 'FontSize', 11);
ylabel('Q (Ah)', 'FontSize', 11);
title('Tarefa 4: modelos e limiar de fim de vida', 'FontSize', 12, 'FontWeight', 'bold');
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
annotation(fig4, 'textbox', [0.10, 0.02, 0.85, 0.06], ...
    'String', 'Figura 4: Modelos M1 e M3 e limiares de fim de vida da bateria B0005', ...
    'EdgeColor', 'none', 'FitBoxToText', 'off', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 11, 'FontWeight', 'bold');
drawnow;
print(fig4, '-dpng', '-r300', fullfile(MMQ_ROOT, 'figuras', 'figura4_modelos_limiar_fdv.png'));
