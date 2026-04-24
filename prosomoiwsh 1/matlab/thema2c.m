% tema2c.m
% =========================================================
% Θέμα 2γ: Εκτίμηση παραμέτρων με λευκό Γκαουσιανό θόρυβο
%           Plot 1: σφάλμα vs sigma
%           Plot 2: σφάλμα [%] vs SNR (bar chart)
% =========================================================

clear; clc; close all;
params;
load('sim_data.mat');

Ts    = 0.05;
sigma = 0.01;
rng(42);

%% ----------------------------------------------------------
%  Βοηθητική συνάρτηση επιτάχυνσης
% ----------------------------------------------------------

compute_xdd = @(xd, Ts) [
    (xd(2)-xd(1))/Ts;
    (xd(3:end) - xd(1:end-2)) / (2*Ts);
    (xd(end)-xd(end-1))/Ts
];

%% ----------------------------------------------------------
%  Δειγματοληψία καθαρών σημάτων
% ----------------------------------------------------------

t_s  = (0 : Ts : T_end)';
x_s  = interp1(t_out, X_out(:,1), t_s, 'linear');
xd_s = interp1(t_out, X_out(:,2), t_s, 'linear');
u_s  = u_func(t_s);
N    = length(t_s);

%% ----------------------------------------------------------
%  Εκτίμηση ΧΩΡΙΣ θόρυβο (baseline)
% ----------------------------------------------------------

xdd_clean   = compute_xdd(xd_s, Ts);
Phi_clean   = [xdd_clean, xd_s, x_s];
theta_clean = (Phi_clean' * Phi_clean) \ (Phi_clean' * u_s);

m_clean = theta_clean(1);
c_clean = theta_clean(2);
k_clean = theta_clean(3);

%% ----------------------------------------------------------
%  Εκτίμηση ΜΕ θόρυβο (sigma = 0.01)
% ----------------------------------------------------------

rng(42);
x_noisy  = x_s  + sigma * randn(N,1);
xd_noisy = xd_s + sigma * randn(N,1);

xdd_noisy   = compute_xdd(xd_noisy, Ts);
Phi_noisy   = [xdd_noisy, xd_noisy, x_noisy];
theta_noisy = (Phi_noisy' * Phi_noisy) \ (Phi_noisy' * u_s);

m_noisy = theta_noisy(1);
c_noisy = theta_noisy(2);
k_noisy = theta_noisy(3);

fprintf('=== Συγκριση Εκτιμησεων (sigma = %.3f) ===\n', sigma)
fprintf('         Αληθης    Χωρις θορυβο    Με θορυβο\n')
fprintf('  m:     %.4f     %.4f          %.4f\n', m, m_clean, m_noisy)
fprintf('  c:     %.4f     %.4f          %.4f\n', c, c_clean, c_noisy)
fprintf('  k:     %.4f     %.4f          %.4f\n', k, k_clean, k_noisy)

%% ----------------------------------------------------------
%  PLOT 1: Σφάλμα vs sigma (log-log)
% ----------------------------------------------------------

sigma_vals = logspace(-3, -1, 30);
err_m_n = zeros(size(sigma_vals));
err_c_n = zeros(size(sigma_vals));
err_k_n = zeros(size(sigma_vals));

for ii = 1:length(sigma_vals)
    rng(42);
    sig  = sigma_vals(ii);
    xn   = x_s  + sig * randn(N,1);
    xdn  = xd_s + sig * randn(N,1);
    xddn = compute_xdd(xdn, Ts);
    Pn   = [xddn, xdn, xn];
    th   = (Pn'*Pn) \ (Pn'*u_s);
    err_m_n(ii) = abs(th(1) - m);
    err_c_n(ii) = abs(th(2) - c);
    err_k_n(ii) = abs(th(3) - k);
end

figure('Name', 'Thema 2g - Plot 1', 'Position', [100 100 850 500]);
loglog(sigma_vals, err_m_n, 'b-o', 'MarkerSize', 4, 'LineWidth', 1.5); hold on
loglog(sigma_vals, err_c_n, 'r-s', 'MarkerSize', 4, 'LineWidth', 1.5)
loglog(sigma_vals, err_k_n, 'g-^', 'MarkerSize', 4, 'LineWidth', 1.5)
xline(0.01, 'k--', 'sigma = 0.01', 'LabelVerticalAlignment', 'bottom')
xlabel('Τυπική απόκλιση του θορύβου μέτρησης [m]')
ylabel('|εκτιμώμενο - αληθές|')
title('Θέμα 2γ - Σφάλμα εκτίμησης vs Στάθμη Θορύβου')
legend('|m\_hat - m|', '|c\_hat - c|', '|k\_hat - k|', 'Location', 'northwest')
grid on

%% ----------------------------------------------------------
%  PLOT 2: Σφάλμα [%] vs SNR — Bar Chart
%          SNR = 20*log10( std(signal)/sigma )
% ----------------------------------------------------------

% Επιλογή επιπέδων SNR: 60, 50, 40, 30 dB + καθαρό
snr_db     = [60, 50, 40, 30];
signal_std = std(x_s);   % χρησιμοποιούμε std(x) ως βάση SNR

% sigma αντίστοιχο κάθε SNR: sigma = std(signal) / 10^(SNR/20)
sigma_snr = signal_std ./ (10.^(snr_db/20));

err_m_snr = zeros(1, length(snr_db)+1);
err_c_snr = zeros(1, length(snr_db)+1);
err_k_snr = zeros(1, length(snr_db)+1);

for ii = 1:length(snr_db)
    rng(42);
    sig  = sigma_snr(ii);
    xn   = x_s  + sig * randn(N,1);
    xdn  = xd_s + sig * randn(N,1);
    xddn = compute_xdd(xdn, Ts);
    Pn   = [xddn, xdn, xn];
    th   = (Pn'*Pn) \ (Pn'*u_s);
    err_m_snr(ii) = abs(th(1) - m) / m * 100;
    err_c_snr(ii) = abs(th(2) - c) / c * 100;
    err_k_snr(ii) = abs(th(3) - k) / k * 100;
end

% Τελευταία στήλη = καθαρό σήμα
err_m_snr(end) = abs(m_clean - m) / m * 100;
err_c_snr(end) = abs(c_clean - c) / c * 100;
err_k_snr(end) = abs(k_clean - k) / k * 100;

figure('Name', 'Thema 2g - Plot 2', 'Position', [100 100 850 500]);

bar_data = [err_m_snr; err_k_snr; err_c_snr]';   % N_bars x 3
b = bar(bar_data);
b(1).FaceColor = [0.2 0.4 0.8];   % μπλε — m
b(2).FaceColor = [0.9 0.3 0.2];   % κόκκινο — k
b(3).FaceColor = [0.2 0.7 0.3];   % πράσινο — c

set(gca, 'XTickLabel', {'60 dB', '50 dB', '40 dB', '30 dB', 'Katharos'})
xlabel('Επίπεδο θορύβου (SNR)')
ylabel('Σφάλμα εκτίμησης [%]')
title('Θέμα 2γ - Σφάλμα εκτίμησης vs Επίπεδο θορύβου')
legend('Σφάλμα m', 'Σφάλμα k', 'Σφάλμα c', 'Location', 'northwest')
grid on