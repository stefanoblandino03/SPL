%% HOMEWORK #1 - Time-Delay and Frequency-Shift Estimation with CRB
% AA 2026/2027


clc; close all; clear;



%% Delayed Chirp generation
% In this Section the chirp waveform is generated both analytically and by fractional-delay interpolation
% As interpolator the spline function, which implements a third order spline interpolation, in used
% 
% Since in this Homework the size of n vector is set from 0 up to N-1, and
% since the frequency shift is on the order of N/2, for the second waveform
% the center is replaced in order to avoid errors in the interpolation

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



delta_tau = tau -N/2; % Scostamento rispetto al centro N/2
%in questa soluzione il segnale x_2 è stato centrato in N/2, in modo che,
%dal momento che è necessario usare la spline per valori di tau molto
%elevati, permettendo di ottenere un'interpolazione appropriata e
%mantenendo n compreso tra 0 e N-1


fig_an  = figure('Name', 'Chirp Analitico');
fig_sp  = figure('Name', 'Chirp Interpolato');
fig_err = figure('Name', 'Errore');

for i = 1:length(gamma)
    g = gamma(i);

    % 1. Chirp analitico ritardato di tau
    v_1 = exp(-((n - tau).^2) / (2 * Tg^2));
    x_1 = a * v_1 .* cos((omega_0 + D_omega)*(n - tau) + g*(n - tau).^2 + phi);

    % 2. Chirp di riferimento centrato in N/2
    v_2 = exp(-((n - N/2).^2) / (2 * Tg^2));
    x_2 = a * v_2 .* cos((omega_0 + D_omega)*(n - N/2) + g*(n-N/2).^2 + phi);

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


%% 2.1 Ambiguity Function

%2.1.a

% N.B Ho tenuto un range di Dw molto alto per far vedere che oltre il range
% di +-pi/2 i ci sono dei nuovi valori di Ambiguità.
%
% N_tau e N_D_omega devono essere uguali per avere la matrice che lavori

% Ho calcolato i dB come 20*log(...) perché sono ampiezze e non potenze


N = 256;
n = [0:N-1].';
N_tau = 2*N;
N_D_omega = 2*N;

% 2. Griglie di ricerca per l'Ambiguity Function
tau_grid     = linspace(0 , N, N_tau).';           
D_omega_grid = linspace(-pi, pi, N_D_omega).';     

fig_anal = figure('Name', 'Analytic Ambiguity Function', 'Position', [100, 100, 1200, 350]);
fig_inter = figure ('Name', 'Interpolated Ambiguity Function', 'Position', [100, 100, 1200, 350]);

% Preallocazione della matrice 2D: colonne = D_omega, righe = tau
Ambiguity_mod_anal = zeros(length(tau_grid), length(D_omega_grid));
Ambiguity_mod_inter = zeros(length(tau_grid), length(D_omega_grid));


for i = 1:length(gamma)
    
    g = gamma(i);
    v_1 = exp(-((n - tau).^2) / (2 * Tg^2));
    x_1 = a * v_1 .* cos((omega_0 + D_omega)*(n - tau) + g*(n - tau).^2 + phi);

    v_2 = exp(-((n - N/2).^2) / (2 * Tg^2));
    x_2 = a * v_2 .* cos((omega_0 + D_omega)*(n - N/2) + g*(n-N/2).^2 + phi);
    x_interpolated = spline(n, x_2, n - delta_tau);

    for k = 1:length(tau_grid)
        % Fase per tutte le D_omega contemporaneamente: matrice (M_w x N)
        u = n - tau_grid(k);
        v = exp(-((n - tau_grid(k)).^2) / (2 * Tg^2));
        phase = (omega_0 + D_omega_grid) * (n - tau_grid(k)).' + g * (((n - tau_grid(k)).^2).');

        % I chirp generati devono essere delle matrici di dimensione
        % N_D_omega x N_tau
        chirp_temp_I = v.' .* cos(phase);
        chirp_temp_Q = v.' .* sin(phase);

        % Correlazione lungo n tramite prodotto matriciale: vettori (M_w x 1)
        psi_anal_I = chirp_temp_I * x_1;
        psi_anal_Q = chirp_temp_Q * x_1;

        psi_inter_I = chirp_temp_I * x_interpolated;
        psi_inter_Q = chirp_temp_Q * x_interpolated;

        % Modulo dell'Ambiguity Function (oppure senza sqrt per il modulo quadro)
        Ambiguity_mod_anal(:,k) = sqrt(psi_anal_I.^2 + psi_anal_Q.^2);
        Ambiguity_mod_inter(:,k) = sqrt(psi_inter_I.^2 + psi_inter_Q.^2);

    end

    massimo = max(Ambiguity_mod_anal(:));
    A_anal_dB  = 20*log10(Ambiguity_mod_anal  / massimo + eps);
    A_inter_dB = 20*log10(Ambiguity_mod_inter / massimo + eps);



figure(fig_anal);

subplot(1, length(gamma), i);                      % riga 1: analitico
imagesc(tau_grid, D_omega_grid, A_anal_dB);
set(gca, 'YDir', 'normal'); caxis([-40 0]); colormap('jet'); colorbar;
xlabel('\tau [campioni]'); ylabel('\Delta\omega [rad/campione]');
title(sprintf('Analitico, \\gamma = %.5f', g));
if i == length(gamma); end

figure (fig_inter);
subplot(1, length(gamma), i);      % riga 2: interpolato
imagesc(tau_grid, D_omega_grid, A_inter_dB);
set(gca, 'YDir', 'normal'); caxis([-40 0]); colormap('jet'); colorbar;
xlabel('\tau [campioni]'); ylabel('\Delta\omega [rad/campione]');
title(sprintf('Spline, \\gamma = %.5f', g));
if i == length(gamma); end

end



%%

