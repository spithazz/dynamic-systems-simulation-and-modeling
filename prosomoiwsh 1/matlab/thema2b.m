% thema2b.m
% =========================================================
% Θέμα 2β: Επίδραση περιόδου δειγματοληψίας Ts στην εκτίμηση
% =========================================================

clear; clc; close all;
params;
load('sim_data.mat');   % t_out, X_out, m, k, c, u_func

% Εύρος τιμών Ts (log scale)
Ts_values = logspace(-3, 0, 40);   % 0.001 έως 1 sec

err_m = nan(size(Ts_values));
err_c = nan(size(Ts_values));
err_k = nan(size(Ts_values));

for idx = 1:length(Ts_values)

    Ts_i = Ts_values(idx);

    % -------------------------
    % Δειγματοληψία
    % -------------------------
    t_s = (0:Ts_i:T_end)';

    if length(t_s) < 4
        continue;   % πολύ λίγα σημεία → skip
    end

    x_s  = interp1(t_out, X_out(:,1), t_s, 'linear');
    xd_s = interp1(t_out, X_out(:,2), t_s, 'linear');
    u_s  = u_func(t_s);

    N = length(t_s);

    % -------------------------
    % Υπολογισμός επιτάχυνσης
    % -------------------------
    xdd_s = zeros(N,1);

    % forward
    xdd_s(1) = (xd_s(2) - xd_s(1)) / Ts_i;

    % central
    for i = 2:N-1
        xdd_s(i) = (xd_s(i+1) - xd_s(i-1)) / (2*Ts_i);
    end

    % backward
    xdd_s(end) = (xd_s(end) - xd_s(end-1)) / Ts_i;

    % -------------------------
    % Least Squares
    % -------------------------
    Phi = [xdd_s, xd_s, x_s];

    % πιο σταθερό numerically
    theta_hat = Phi \ u_s;

    % Σφάλματα
    err_m(idx) = abs(theta_hat(1) - m);
    err_c(idx) = abs(theta_hat(2) - c);
    err_k(idx) = abs(theta_hat(3) - k);

end

%% ----------------------------------------------------------
%  Γράφημα σφάλματος vs Ts
% ----------------------------------------------------------

figure('Name', 'Θέμα 2β', 'Position', [100 100 900 600]);

h1 = loglog(Ts_values, err_m, 'b-o', 'MarkerSize', 4, 'LineWidth', 1.5); hold on
h2 = loglog(Ts_values, err_c, 'r-s', 'MarkerSize', 4, 'LineWidth', 1.5);
h3 = loglog(Ts_values, err_k, 'g-^', 'MarkerSize', 4, 'LineWidth', 1.5);

xlabel('T_s  (sec)')
ylabel('|εκτιμώμενο − αληθές|')
title('Θέμα 2β — Σφάλμα εκτίμησης συναρτήσει T_s')

% Κατακόρυφη γραμμή Ts = 0.05 (χωρίς να μπει στο legend)
xline(0.05, 'k--', 'T_s = 0.05', ...
    'LabelVerticalAlignment', 'bottom');

legend([h1 h2 h3], '|m̂ − m|', '|ĉ − c|', '|k̂ − k|', ...
    'Location', 'northwest')

grid on