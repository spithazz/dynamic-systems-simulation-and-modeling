% thema1.m
clear; clc; close all;
params;

%% 1.1 Μήτρες κατάστασης
A = [0,    1   ;
    -k/m, -c/m ];
B = [0  ; 1/m  ];

fprintf('=== Μήτρα A ===\n'); disp(A)
fprintf('=== Μήτρα B ===\n'); disp(B)

%% 1.2 Συνάρτηση μεταφοράς (χωρίς toolbox)
fprintf('=== Συνάρτηση Μεταφοράς ===\n')
fprintf('X(s)/U(s) = 1 / (%.4f*s^2 + %.4f*s + %.4f)\n', m, c, k)

%% 1.3 Προσομοίωση με ode45
t_vec = 0 : dt : T_end;
x0 = [0; 0;];

ode_fun = @(t, x) A*x + B*u_func(t);
opts    = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);
[t_out, X_out] = ode45(ode_fun, t_vec, x0, opts);

save('sim_data.mat', 't_out', 'X_out', 'm', 'k', 'c', 'u_func');

%% 1.4 Γραφικές παραστάσεις
figure('Position', [100 100 900 600]);

subplot(2,1,1)
plot(t_out, X_out(:,1), 'b', 'LineWidth', 1.5)
xlabel('t (sec)'); ylabel('x(t)  [m]')
title('Θέση x(t)'); grid on

subplot(2,1,2)
plot(t_out, X_out(:,2), 'r', 'LineWidth', 1.5)
xlabel('t (sec)'); ylabel('dx/dt  [m/s]')
title('Ταχύτητα dx/dt'); grid on

sgtitle(sprintf('m=%.2f kg,  k=%.2f N/m,  c=%.2f N·s/m', m, k, c))