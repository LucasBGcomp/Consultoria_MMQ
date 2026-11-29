1;

% Tarefa 2 -- equações normais
% Chamado por MainScript.m; usa o workspace do script chamador.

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
