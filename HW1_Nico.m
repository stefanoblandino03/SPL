%% HOMEWORK #1 - Time-Delay and Frequency-Shift Estimation with CRB
% AA 2026/2027


clc; clear all; clear;


%% 2.1 Ambiguity Function

% Parameters definition

% N.B. Here w isn't used, since its parameters aren't discussed
a = 1;
N = 256;
n = [0:N-1].';
n_2 = [-N+1 : N-1];
Tg = 32;
omega_0 = pi/2;
gamma = [0, pi/2048, pi/512].';
tau = N/2-2 + 4*rand(1);
D_omega = -pi/64 + (pi/32)*rand(1);
phi = 2*pi*rand(1);

% analytical expression of x(n-tau)
% ho rappresentato il segnale echo per i tre rispettivi valori di gamma,
% nel primo caso mantenendo l'espressione analitica, nel secondo caso
% applicando l'interpolazione per ritardi frazionari, e ho calcolato
% l'errore tra i due risultati



delta_tau = tau - N/2; % Scostamento rispetto al centro N/2
%in questa soluzione il segnale x_2 è stato centrato in N/2, in modo che,
%dal momento che è necessario usare la spline per valori di tau molto
%elevati, permettendo di ottenere un'interpolazione appropriata e
%mantenendo n compreso tra 0 e N-1


fig_an  = figure('Name', 'Chirp Analitico');
fig_sp  = figure('Name', 'Chirp Interpolato (Spline)');
fig_err = figure('Name', 'Errore (Analitico - Spline)');

for i = 1:length(gamma)
    g = gamma(i);

    % 1. Chirp analitico ritardato di tau
    v_1 = exp(-((n - tau).^2) / (2 * Tg^2));
    x_1 = a * v_1 .* cos((omega_0 + D_omega)*(n - tau) + g*(n - tau).^2 + phi);

    % 2. Chirp di riferimento centrato in N/2
    v_2 = exp(-((n - N/2).^2) / (2 * Tg^2));
    x_2 = a * v_2 .* cos((omega_0 + D_omega)*(n - N/2) + g*(n - N/2).^2 + phi);

    % 3. Interpolazione spline
    x_interpolated = spline(n, x_2, n - delta_tau);

    % 4. Calcolo dell'errore
    err = x_1 - x_interpolated;
    nmse_dB = 10 * log10(sum(err.^2) / sum(x_1.^2));
    max_err = max(abs(err));
    fprintf('gamma = %.5f | Max Err = %.4e | NMSE = %.2f dB\n', g, max_err, nmse_dB);

    % Figura 1: Analitico
    figure(fig_an);
    subplot(length(gamma), 1, i);
    plot(n, x_1, 'b', 'LineWidth', 1.2);
    grid on; ylabel('Ampiezza');
    title(sprintf('Analitico - \\gamma = %.5f', g));
    if i == length(gamma), xlabel('n'); end

    % Figura 2: Spline
    figure(fig_sp);
    subplot(length(gamma), 1, i);
    plot(n, x_interpolated, 'r', 'LineWidth', 1.2);
    grid on; ylabel('Ampiezza');
    title(sprintf('Spline - \\gamma = %.5f (NMSE = %.1f dB)', g, nmse_dB));
    if i == length(gamma), xlabel('n'); end

    % Figura 3: Errore residuo
    figure(fig_err);
    subplot(length(gamma), 1, i);
    plot(n, err, 'k', 'LineWidth', 1.2);
    grid on; ylabel('Errore');
    title(sprintf('Errore (x_1 - x_{spline}) per \\gamma = %.5f | Max = %.2e', g, max_err));
    if i == length(gamma), xlabel('n'); end
end