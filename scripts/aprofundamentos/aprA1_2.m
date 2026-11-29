1; pkg load optim;

% Aprofundamento A1.2 -- O modelo exponencial duplo


maxit = 100;
tol = 1e-10;

d = dlmread(fullfile(MMQ_ROOT, "dados", "B0005_capacidade.csv"));
k = d(:, 1);
Q = d(:, 2);

k_tr = k(1:round(length(k)*0.7));
Q_tr = Q(1:length(k_tr));

k_te = k(length(k_tr)+1:end);
Q_te = Q(length(k_tr)+1:end);


k_tr_gn = k_tr(:)/100;
Q_tr_gn = Q_tr(:);

Q0 = Q(1);

ln_Q = log(Q_tr_gn);

func = ["1"; "x"];


alpha = MMQ(k_tr_gn, ln_Q, func);

a = exp(alpha(1));
b = alpha(2);
c = -0.01*Q0;
d = -2;

p = [a; b; c; d];



h = @(x,p) p(1)*exp(p(2)*x) + p(3)*exp(x*p(4));

dpf = {@(x,p) exp(p(2)*x), ...         % df/da
       @(x,p) p(1)*x.*exp(p(2)*x), ... % df/db
       @(x,p) exp(p(4)*x), ...         % df/dc
       @(x,p) p(3)*x.*exp(p(4)*x)};    % df/dd


convergiu = false;

pl = [];

figure;
hold on; grid on;
xlabel('k (número do ciclo)');
ylabel('Q (Ah)');
title('Modelo de exponencial dupla: Q(k) = a*e^(b*k) + c*e^(d*k)');


% Se der chutes com c cada vez menor, modela-se especialmente o parametro d cada vez menor isso faz com que e^(d*k), com o d tendendo
% a numeros grandes só que negativos, tenda a 0 isso faz com que a modelagem que antes era de duas exponenciais somadas passase para uma
% exponencial, por isso no gráfico 6 os outros modelos apresentados pela a variação em c não aparecem, pois estão sobrepostos sobre os dois
% modelos finais

xx = linspace(min(k_tr_gn), max(k_tr_gn), 300);



  [pf, S, hist_it, convergiu] = GaussNewton(k_tr_gn, Q_tr_gn, h, dpf, p, tol, maxit);
  [ajuste, pj, cvg, iter] = leasqr(k_tr_gn, Q_tr_gn, p, h, tol, maxit);

  yy = h(xx, pf);

  % ---------------- gráfico --------------
  plot(100*xx, yy,"r-", "LineWidth", 2, "DisplayName", sprintf("Modelo pf (a=%.3f, b=%.3f, c=%.3f, d=%.3f)", pf(1), pf(2), pf(3), pf(4)));
  plot(k_tr, Q_tr, "ko", "DisplayName", "Dados de treinamento");

  % ------------ tabela -------------------
  printf("\n%5s %12s %12s %12s %12s %12s %12s %12s\n", "itr", "a", "b", "c", "d", "||dp||", "S", "RMSE treino");
  printf("%s\n", repmat("-", 1, 83));


  for j = 1:rows(hist_it)
    e = RMSE(hist_it(j,7), length(k_tr_gn));
    printf("%5d %16.10f %16.10f %16.10f %16.10f %16.3e %16.10f %16.10f\n", hist_it(j, 1:7), e);
  endfor

  printf("%s\n", repmat("-", 1, 83));

  if convergiu
    printf("Convergiu em %d iterações.\n", hist_it(end, 1));
  else
    printf("Não convergiu em %d iterações.\n", maxit);
  endif




legend('Location', 'northeast');

hold off;

print(fullfile(MMQ_ROOT, 'figuras', 'aprofundamento_A1_2_modelo_dupla_exp_B0005.png'), '-dpng');

printf("\nParametros iniciais:\n");

printf("a = %.10f\n", a);
printf("b = %.10f\n", b);
printf("c = %.10f\n", c);
printf("d = %.10f\n", d);

printf("\nParametros ajustados:\n");

printf("a = %.10f\n", pf(1));
printf("b = %.10f\n", pf(2));
printf("c = %.10f\n", pf(3));
printf("d = %.10f\n", pf(4));


%printf("a = %.10f\n", pj(1));
%printf("b = %.10f\n", pj(2));
%printf("c = %.10f\n", pj(3));
%printf("d = %.10f\n", pj(4));

%printf("\nS = %.10f\n", sum((Q_tr_gn - ajuste).^2));

%printf("RMSE = %.10f\n", RMSE(sum((Q_tr_gn - ajuste).^2), length(Q_tr_gn)));

%printf("Iteracoes = %d\n", iter);

%if cvg
%    printf("Convergiu.\n");
%else
%    printf("Nao convergiu.\n");
%endif

% Uma boa aproximação para os parametros a,b, c e de forma que ambas as exponenciais tenham bastante relevancia na modelagem
% seria o 'a' e o 'b' mantendo os parâmetros de M3 modelado com k_tr/100, e o c = -0.001*Q0 e d = 2, o c*0.1 que o original faz o
% S(p) = 0.1449444421, diferente do original que tem um S(p) oscilativo. Os parametros modelado são
% a = 1.9172438498    b = -0.2395141380    c = 4.9706395108 d = -3627.0120607149

