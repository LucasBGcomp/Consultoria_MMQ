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

fig_a12 = figure('Color', 'w', 'Units', 'pixels', 'Position', [100, 100, 960, 540]);
set(fig_a12, 'PaperUnits', 'inches', 'PaperSize', [12.8, 7.2], ...
    'PaperPositionMode', 'manual', 'PaperPosition', [0, 0, 12.8, 7.2]);
hold on; grid on;
xlabel('k (número do ciclo)', 'FontSize', 11);
ylabel('Q (Ah)', 'FontSize', 11);
title('Modelo de exponencial dupla: Q(k) = a*e^(b*k) + c*e^(d*k)', ...
      'FontSize', 12, 'FontWeight', 'bold', 'Interpreter', 'none');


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
  plot(k_tr, Q_tr, "ko", "MarkerSize", 5, "DisplayName", "Dados de treinamento");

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




set(gca, 'Units', 'normalized', 'Position', [0.10, 0.20, 0.85, 0.72], ...
    'FontSize', 11, 'Box', 'on');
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

hold off;

annotation(fig_a12, 'textbox', [0.10, 0.02, 0.85, 0.06], ...
    'String', 'Figura 8: Ajuste do modelo exponencial duplo aos dados de treino da bateria B0005', ...
    'EdgeColor', 'none', 'FitBoxToText', 'off', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 11, 'FontWeight', 'bold');
drawnow;
print(fig_a12, '-dpng', '-r300', ...
      fullfile(MMQ_ROOT, 'figuras', 'aprofundamento_A1_2_modelo_dupla_exp_B0005.png'));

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

