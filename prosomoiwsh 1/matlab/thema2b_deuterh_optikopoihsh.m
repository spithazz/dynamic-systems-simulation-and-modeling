% tema2b.m
clear; clc; close all;
params;

A = [0, 1; -k/m, -c/m];
B = [0; 1/m];
x0      = [0; 0];
ode_fun = @(t,x) A*x + B*u_func(t);
opts    = odeset('RelTol',1e-6,'AbsTol',1e-9);

Ts_vec = 0.01 : 0.01 : 0.5;

err_m = zeros(size(Ts_vec));
err_c = zeros(size(Ts_vec));
err_k = zeros(size(Ts_vec));

for i = 1:length(Ts_vec)
    Ts  = Ts_vec(i);
    t_s = (0:Ts:T_end)';

    if length(t_s) < 5
        err_m(i) = NaN; err_c(i) = NaN; err_k(i) = NaN;
        continue;
    end

    [~, x_s] = ode45(ode_fun, t_s, x0, opts);
    x1_s = x_s(:,1);
    x2_s = x_s(:,2);
    u_s  = u_func(t_s);

    x2_dot = (x2_s(3:end) - x2_s(1:end-2)) / (2*Ts);
    x1_s   = x1_s(2:end-1);
    x2_s   = x2_s(2:end-1);
    u_s    = u_s(2:end-1);

    Phi       = [u_s, -x2_s, -x1_s];
    Y         = x2_dot;
    theta_hat = (Phi'*Phi) \ (Phi'*Y);

    m_hat = 1            / theta_hat(1);
    c_hat = theta_hat(2) * m_hat;
    k_hat = theta_hat(3) * m_hat;

    err_m(i) = abs(m - m_hat);
    err_c(i) = abs(c - c_hat);
    err_k(i) = abs(k - k_hat);
end

figure('Name', 'Thema 2b', 'Position', [100 100 900 650]);

subplot(3,1,1)
plot(Ts_vec, err_m, 'b', 'LineWidth', 1.5)
xlabel('T_s [sec]')
ylabel('|m - \hat{m}|')
title('Σφάλμα εκτίμησης m')
grid on

subplot(3,1,2)
plot(Ts_vec, err_c, 'r', 'LineWidth', 1.5)
xlabel('T_s [sec]')
ylabel('|c - \hat{c}|')
title('Σφάλμα εκτίμησης c')
grid on

subplot(3,1,3)
plot(Ts_vec, err_k, 'k', 'LineWidth', 1.5)
xlabel('T_s [sec]')
ylabel('|k - \hat{k}|')
title('Σφάλμα εκτίμησης k')
grid on

sgtitle('Επίδραση T_s στην Ακρίβεια ΜΕΤ - Θέμα 2β')