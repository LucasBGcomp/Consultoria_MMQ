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

function e = RMSE(errqm, t)
    % Raiz do erro quadrático médio
    e = sqrt(errqm/t);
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

function imprime_resultado(x, it, hist, x0)
  printf("raiz = %.4f\n", x);
  printf("iteracoes = %d\n", it);
  printf("%4s %14s %14s %12s\n", "k", "x_k", "f(x_k)", "|dx|");
  if nargin > 3                        % Newton: mostra a iteração 0
    printf("%4d %14.8f %14s %12s\n", 0, x0, "-", "-");
  endif
  printf("%4d %14.8f %14.8e %12.3e\n", hist');
  printf("\n");
endfunction

function alpha = MMQ(x,f,phis)
  m = size(phis,1);
  for i = 1:m
    phi_i = str2func(sprintf("@(x) %s", phis(i, :)));

    for j = i:m
      phi_j = str2func(sprintf("@(x) %s", phis(j, :)));

      A(i, j) = 0;

      for k = 1:length(x)
        A(i,j) += phi_i(x(k)) * phi_j(x(k));
      endfor

      A(j,i) = A(i,j);

    endfor

    b(i,1) = 0;

    for k = 1:length(x)
      b(i) += phi_i(x(k)) * f(k);
    endfor


  endfor

  printf("A matriz dos coeficientes do sistema linear é:\n");
  A
  printf("\nO vetor b\n");
  b


  alpha = A\b;

  printf("\nVetor solução do sistema linear\n");
  for i = 1:m
    printf("alpha(%i) = %f\n", i, alpha(i));
  endfor


endfunction

function g = AdjustFunc(alpha, phis)
  #Contrução da função de ajuste

  m = size(phis,1)

  g = sprintf("@(x) ");

  for i = 1:m
    g = sprintf("%s + %f * %s", g, alpha(i), phis(i, :));
  endfor

  g = str2func(g);
endfunction

function [p, S, hist_it, convergiu] = GaussNewton(x, f, h, dpf, p, tol, maxit)

  convergiu = false;
  hist_it = [];

  for i = 1:maxit
    % Obter resíduo
    r = f - h(x, p);
    S = sum(r.^2);

    J = zeros(length(x), length(p));

    for j = 1:length(p)
      J(:, j) = dpf{j}(x, p);

    endfor

    dp = J \ r;

    % --- BUSCA LINEAR (BACKTRACKING) ---
    lambda = 1.0;
    p_candidato = p + lambda * dp;
    r_candidato = f - h(x, p_candidato);
    S_candidato = sum(r_candidato.^2);

    % Enquanto o erro novo for maior que o erro anterior, reduz o passo pela metade:
    while S_candidato >= S && lambda > tol
      lambda *= 0.5;
      p_candidato = p + dp * lambda;
      r_candidato = f - h(x, p_candidato);
      S_candidato = sum(r_candidato.^2);
    endwhile

    % Atualiza com o melhor lambda encontrado:
    p = p_candidato;
    S = S_candidato;

    tol_p = tol*(1 + norm(p));

    hist_it(i,:) = [i, p', norm(dp), S, tol_p];

    if norm(dp * lambda) <= tol_p;
      convergiu = true;
      break;
    endif

  endfor

endfunction


% -------------------- PROGRAMA PRINCIPAL --------------------
close all; clc;
MMQ_ROOT = fileparts(mfilename('fullpath'));
if isempty(MMQ_ROOT)
    MMQ_ROOT = pwd();
end
addpath(fullfile(MMQ_ROOT, 'scripts', 'tarefas'), ...
        fullfile(MMQ_ROOT, 'scripts', 'aprofundamentos'));

dir_figuras = fullfile(MMQ_ROOT, 'figuras');
if ~exist(dir_figuras, 'dir')
    mkdir(dir_figuras);
end
tol = 1e-10; maxit = 100; % regra R2


% Tarefa 1 -- dados (ver scripts/tarefas/tarefa1.m)
tarefa1;

% Tarefa 2 -- equações normais (ver scripts/tarefas/tarefa2.m)
tarefa2;

% Tarefa 3 -- modelos de ajuste (ver scripts/tarefas/tarefa3.m)
tarefa3;

% Tarefa 4 -- fim de vida por bisseção e Newton (ver scripts/tarefas/tarefa4.m)
tarefa4;

% Tarefa 5 -- interpolação VS mínimos quadrados (ver scripts/tarefas/tarefa5.m)
tarefa5;

% Tarefa 6 -- previsto x observado do fim de vida (ver scripts/tarefas/tarefa6.m)
tarefa6;

% Aprofundamento A1.1 -- O viés da linearização (ver scripts/aprofundamentos/aprA1_1.m)
aprA1_1;

% Aprofundamento A1.2 -- O modelo exponencial duplo (ver scripts/aprofundamentos/aprA1_2.m)
aprA1_2;

% Aprofundamento A1.3 -- Quão cedo dá para prever? (ver scripts/aprofundamentos/aprA1_3.m)
aprA1_3;

