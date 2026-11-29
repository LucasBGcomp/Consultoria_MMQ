1;

% Aprofundamento A1.1 -- O viés da linearização (Modelo M3)
% Chamado por MainScript.m; usa o workspace do script chamador.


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
