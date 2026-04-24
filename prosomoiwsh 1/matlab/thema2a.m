% thema2a.m
% =========================================================
% Θέμα 2α: Εκτίμηση m, k, c με Ελάχιστα Τετράγωνα
%           Ts = 0.05 sec, σύγκριση x(t) vs x_hat(t)
% =========================================================

clear; clc; close all;
params;
load('sim_data.mat');   % t_out, X_out, m, k, c, u_func

Ts = 0.05;   % [sec] περίοδος δειγματοληψίας

%% ----------------------------------------------------------
%  2α.1  Δειγματοληψία
% ----------------------------------------------------------

t_s  = (0 : Ts : T_end)';
x_s  = interp1(t_out, X_out(:,1), t_s);   % θέση
xd_s = interp1(t_out, X_out(:,2), t_s);   % ταχύτητα
u_s  = u_func(t_s);                        % είσοδος

N = length(t_s);

%% ----------------------------------------------------------
%  2α.2  Υπολογισμός επιτάχυνσης x'' με κεντρικές διαφορές
% ----------------------------------------------------------

xdd_s = zeros(N, 1);

xdd_s(1) = (xd_s(2) - xd_s(1)) / Ts;

for i = 2 : N-1
    xdd_s(i) = (xd_s(i+1) - xd_s(i-1)) / (2*Ts);
end

xdd_s(end) = (xd_s(end) - xd_s(end-1)) / Ts;

%% ----------------------------------------------------------
%  2α.3  Κατασκευή μήτρας παρατηρήσεων Φ και εκτίμηση θ
%
%  mx'' + cx' + kx = u
%  => [x'', x', x] * [m; c; k] = u
%  => Phi * theta = y  =>  theta_hat = (Phi'*Phi)^{-1} * Phi'*y
% ----------------------------------------------------------

Phi       = [xdd_s, xd_s, x_s];   % N x 3
y         = u_s;                   % N x 1

theta_hat = (Phi' * Phi) \ (Phi' * y);

m_hat = theta_hat(1);
c_hat = theta_hat(2);
k_hat = theta_hat(3);

fprintf('=== Αληθείς vs Εκτιμώμενες Παράμετροι ===\n')
fprintf('  m:  αληθής = %.4f,   εκτιμώμενη = %.4f,   σφάλμα = %.2e\n', m, m_hat, abs(m - m_hat))
fprintf('  c:  αληθής = %.4f,   εκτιμώμενη = %.4f,   σφάλμα = %.2e\n', c, c_hat, abs(c - c_hat))
fprintf('  k:  αληθής = %.4f,   εκτιμώμενη = %.4f,   σφάλμα = %.2e\n', k, k_hat, abs(k - k_hat))

%% ----------------------------------------------------------
%  2α.4  Προσομοίωση με εκτιμώμενες παραμέτρους
% ----------------------------------------------------------

A_hat = [0,           1       ;
        -k_hat/m_hat, -c_hat/m_hat];
B_hat = [0; 1/m_hat];

ode_hat = @(t, x) A_hat*x + B_hat*u_func(t);
opts    = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);

[t_hat, X_hat] = ode45(ode_hat, t_out, [0; 0], opts);

x_hat  = X_hat(:, 1);    % εκτιμώμενη θέση
x_true = X_out(:, 1);    % αληθής θέση

% Παρεμβολή x_hat στο κοινό grid t_out
x_hat_interp = interp1(t_hat, x_hat, t_out);

%% ----------------------------------------------------------
%  2α.5  Γραφικές παραστάσεις
% ----------------------------------------------------------

figure('Name', 'Thema 2a', 'Position', [100 100 1000 700]);

% --- Subplot 1: Σύγκριση x(t) vs x_hat(t) ---
subplot(3,1,1)
plot(t_out, x_true, 'b', 'LineWidth', 1.5); hold on
plot(t_out, x_hat_interp, 'r--', 'LineWidth', 1.5)
legend('x(t) - αληθής', 'x\_hat(t) - εκτιμώμενη', 'Location', 'northeast')
xlabel('t (sec)')
ylabel('x (m)')
title('Σύγκριση x(t) kai x\_hat(t)')
grid on

% --- Subplot 2: Zoom στα πρώτα 3 sec ---
subplot(3,1,2)
plot(t_out, x_true, 'b', 'LineWidth', 1.5); hold on
plot(t_out, x_hat_interp, 'r--', 'LineWidth', 1.5)
xlim([0 3])
legend('x(t)', 'x\_hat(t)', 'Location', 'northeast')
xlabel('t (sec)')
ylabel('x (m)')
title('Zoom [0-3 sec]')
grid on

% --- Subplot 3: Σφάλμα ex(t) ---
subplot(3,1,3)
e_x = x_true - x_hat_interp;
plot(t_out, e_x, 'k', 'LineWidth', 1.2)
xlabel('t (sec)')
ylabel('ex (m)')
title('Σφάλμα ex(t) = x(t) - x\_hat(t)')
grid on

sgtitle('Θέμα 2a - Εκτίμιση με Ελάχιστα Τετράγωνα (Ts = 0.05 sec)')