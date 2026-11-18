d = dlmread('B0005_capacidade.csv');
k = d(:,1);
Q = d(:,2);
Q0 = Q(1);

nk_70 = round(0.7 * length(k));
k_70 = k(1:nk_70);
Q_70 = Q(1:nk_70);

% --- Etapa (a) Cálculo do sistema 2x2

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

printf('%.4g.c1 + %.4g.c2 = %.4g\n', soma_phi1_phi1, soma_phi1_phi2, soma_phi1_Q);
printf('%.4g.c1 + %.4g.c2 = %.4g\n', soma_phi1_phi2, soma_phi2_phi2, soma_phi2_Q);

M = [soma_phi1_phi1, soma_phi1_phi2;
      soma_phi1_phi2, soma_phi2_phi2];
B = [soma_phi1_Q; soma_phi2_Q];


A = [ones(nk_70,1), k_70];
c = (A'*A) \ (A'*Q_70);
c_conf = A \ Q_70;

c = M\B;

printf('c1 = %.4g, c2 = %.4g (diferença p/ A\\y: %.1e)\n', c(1), c(2), norm(c - c_conf));
