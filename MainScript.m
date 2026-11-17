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
d = dlmread('B0005_capacidade.csv');
x = d(:,1); y = d(:,2); n = numel(x);
figure; plot(x, y, 'o', 'DisplayName', 'Capacidade B0005'); grid on; hold on;
plot([-2, 171], [0.8*1.856487, 0.8*1.856487], 'r', 'LineWidth', 1.5, 'DisplayName', 'Q = 0.8*Q0 Ah');
plot([-2, 171], [1.4, 1.4], 'g', 'LineWidth', 1.5, 'DisplayName', 'Q = 1.4 Ah');
plot([118, 118], [0, 2.1], 'y', 'LineWidth', 1.5, 'DisplayName', 'k = 118');
legend show;
xlabel('k (número do ciclo)'); ylabel('Q (Ah)'); title('Capacidade B0005');
print('-dpng', 'figuras/tarefa1_dados.png');

% Tarefa 2 -- equações normais
A = [ones(n,1), x];
c = (A'*A) \ (A'*y);
c_conf = A \ y;
printf('c1 = %.4g, c2 = %.4g (diferença p/ A\\y: %.1e)\n', c(1), c(2), norm(c - c_conf));

% Tarefas 3 a 6 ...

