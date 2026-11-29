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
fig4 = figure('Color', 'w');
hold on; grid on;
plot(k, Q, 'ko', 'MarkerSize', 4, 'DisplayName', 'Dados B0005');
plot (xx, model{1}(xx), 'r-', 'LineWidth', 2, 'DisplayName', 'M1 linear');
plot (xx, model{2}(xx), 'b--', 'LineWidth', 2, 'DisplayName', 'M3 exponencial');
plot (xlim(), [1.4, 1.4], 'm-', 'LineWidth', 1.5, 'DisplayName', 'Q_{FDV} = 1.4');
plot (xlim(), [Q_fdv_08 Q_fdv_08], 'g-','LineWidth', 1.5, 'DisplayName', 'Q_{FDV} = 0,8 Q_0');

xlabel('k (número do ciclo)');
ylabel('Q (Ah)');
title('Tarefa 4: modelos e limiar de fim de vida');
legend('Location', 'northeast');
drawnow;
print(fig4, '-dpng', '-r300', fullfile(MMQ_ROOT, 'figuras', 'figura4_modelos_limiar_fdv.png'));
