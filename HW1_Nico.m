%% HOMEWORK #1 - Time-Delay and Frequency-Shift Estimation with CRB

% Leonardo Nico
% Signal Processing and Learning
% A.A. 2026/2027


clc; close all; clear;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Some parameters to define a the beginning of the project

% For excercise 2
a = 1;
N = 256;
n = [0:N-1].';
Tg = 32;
omega_0 = pi/2;
gamma = [0, pi/2048, pi/512].';
 
tau = N/2-2 + 4*rand(1);
D_omega = -pi/64 + (pi/32)*rand(1);
phi = 2*pi*rand(1);
N =256;
SNR_dB = 25;
K_chosen = 20; % Final chosen interpolator length to get a maximum error of -40dB

%This parameter is used for MLE estimation
guard_bins_chosen = 2;
N_fft = 1025;



%% 1.1 Correlated noise by truncated AR filtering

sec_1.1;

%% 1.2 The effect of the truncated ideal filter

B_values = [pi/8, pi/2, 0.9*pi];
K_values = [5, 10, 20, 50];
sigma_s  = 1;        % signal power
N        = 512;      % s[n] length
L        = 500;      % Variance Reduction (periodogram averaging)

N_fft = 1025; % odd number for symmetric frequency axis around 0
omega = (-(N_fft-1)/2 : (N_fft-1)/2) * (2*pi / N_fft); % frequency axis 

% Plots creation: 3 rows , 2 columns (Linear | dB)
figure('Name', 'PSD Estimation (Linear vs dB)', 'Position', [100, 100, 1300, 800]);
tiledlayout(length(B_values), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
colors = lines(length(K_values));

for i = 1:length(B_values)
    B = B_values(i);

    % Create left (Linear) and right (dB) axes for the current row
    ax_lin = nexttile; hold(ax_lin, 'on');
    ax_dB  = nexttile; hold(ax_dB,  'on');

    % Input white noise variance
    sigma_u2 = (sigma_s^2) * (pi / B);

    % Ideal PSD
    PSD_ideal = zeros(size(omega));
    PSD_ideal(abs(omega) <= B) = sigma_u2;

    plot(ax_lin, omega, PSD_ideal, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Ideal PSD');
    plot(ax_dB,  omega, 10*log10(PSD_ideal + eps), 'k--', 'LineWidth', 1.5, 'DisplayName', 'Ideal PSD');

    for j = 1:length(K_values)
        K = K_values(j);
        k = -K:K;

        % Truncated impulse response of the filter
        h_b = sin(B * k) ./ (pi * k);
        h_b(k == 0) = B / pi;

        % L realizations in parallel + discard 2K transient samples
        u = sqrt(sigma_u2) * randn(N + 2*K, L);
        s = filter(h_b, 1, u, [], 1);
        s = s(2*K + 1 : end, :);

        % Averaged periodogram over L realizations
        S_fft   = fftshift(fft(s, N_fft, 1), 1);
        PSD_est = mean((abs(S_fft).^2) / N, 2);

        % Plot on both axes
        plot(ax_lin, omega, PSD_est, 'Color', colors(j, :), 'LineWidth', 1.2, ...
            'DisplayName', sprintf('K = %d', K));
        plot(ax_dB,  omega, 10*log10(PSD_est), 'Color', colors(j, :), 'LineWidth', 1.2, ...
            'DisplayName', sprintf('K = %d', K));
    end

    hold(ax_lin, 'off');
    hold(ax_dB,  'off');

    % Formatting Left Column (Linear Scale)
    xlim(ax_lin, [-pi, pi]);
    ylim(ax_lin, [0, sigma_u2 + 1]);
    grid(ax_lin, 'on');
    ylabel(ax_lin, 'PSD [linear]');
    title(ax_lin, sprintf('Linear Scale (B = %.2f\\pi, L = %d)', B/pi, L));

    % Formatting Right Column (dB Scale)
    xlim(ax_dB, [-pi, pi]);
    ylim(ax_dB, [-60, 15]);
    grid(ax_dB, 'on');
    ylabel(ax_dB, 'PSD [dB]');
    title(ax_dB, sprintf('dB Scale (B = %.2f\\pi, L = %d)', B/pi, L));
    legend(ax_dB, 'Location', 'northeastoutside'); % One legend per row on the right

    % X-axis label only on the bottom row
    if i == length(B_values)
        xlabel(ax_lin, '\omega [rad/sample]');
        xlabel(ax_dB,  '\omega [rad/sample]');
    end
end
% some oscillations are present and the BW is not a rectangle in the
% truncated case as expected (the signal BW is bigger than the ideal case
% as expected)

%% 1.2b
%find the values of K at which the out-of-band power is 40dB lower than the
%in-band one

% logarithmic grid to cover high values of K
K_grid  = unique(round(logspace(0.7, 4, 120))); % K values from 10^(0.7) to 10^(3.6) in logarithmic way

B_values = [pi/8, pi/2, 0.9*pi].';
OBR_dB = zeros(length(B_values), length(K_grid)); % Out-of-Band to In-Band Ratio [dB]
K_min_40dB = zeros(1, length(B_values)); %values of minimum K to get the wanted spectral leakage

for i = 1:length(B_values)
    B = B_values(i);
     
    for j = 1:length(K_grid)
        K = K_grid(j);
        k = -K:K;
        
        N_fft = max(8193, 2^nextpow2(64 * (2*K + 1))+1);
        omega = (-(N_fft-1)/2 : (N_fft-1)/2 ) * (2*pi / N_fft);
        in_band  = abs(omega) <= B;
        out_band = abs(omega) > B;

        %truncated filter impulse response PSD |H_K(e^{j*omega})|^2
        h_b = sin(B * k) ./ (pi * k);
        h_b(k == 0) = B / pi;
        H_sq = abs(fftshift(fft(h_b, N_fft))).^2;
        
        P_in  = sum(H_sq(in_band)); % In-Band Power
        P_out = sum(H_sq(out_band)); % Out-of-Band Power
        
        OBR_dB(i, j) = 10 * log10(P_out / P_in);
    end
    
    % Wanted K minimum value
    idx = find(OBR_dB(i, :) <= -40, 1, 'first');
    if ~isempty(idx) %check if idx is not empty
        K_min_40dB(i) = K_grid(idx);
    end
end

figure('Name', '1.2b - Spectral Error vs K', 'Position', [150, 150, 850, 500]);
hold on;
colors_b = lines(length(B_values));

for i = 1:length(B_values)
    semilogx(K_grid, OBR_dB(i, :), 'Color', colors_b(i, :), ...
        'DisplayName', sprintf('B = %.2f\\pi (K_{min} \\approx %d)', B_values(i)/pi, K_min_40dB(i)));
end

yline(-40, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Soglia -40 dB');
hold off;
grid on;
xlabel('Filter Length K (logarithminc scale)');
ylabel('Out-of-Band Power / In-Band Power [dB]');
title('Spectral Error (Out-of-Band Power Leakage) ');
legend('Location', 'southwest');


fprintf('--- minimum K to have out-of-band power at -40 dB ---\n');
for i = 1:length(B_values)
    fprintf('B = %.2f*pi  -->  K_min ≈ %d\n', B_values(i)/pi, K_min_40dB(i));
end



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 2 - Delay and frequency estimation using a chirp as waveform %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% In this section the difference between the analytic expression of the
% delayed waveform and the echo generated by fractional-delay interpolation
% is evaluated


% Arbitrary values
rho = 0.5;                                

% If the noise is generated here I'm comparing the two waveforms for the
% same noise samples
w = noise_generate(a, SNR_dB, rho, N);

% Some values of K, which is the number of samples to use in the filter
K_values = [2, 5, 10, 15, 20, 30, 40, 50, 60];

% K_chosen is declared at the beginning of the code

NMSE_dB = zeros(length(gamma), length(K_values)); %store NMSE [dB] for every (gamma, K)

fig_an  = figure('Name', 'Chirp Analitico');
fig_int  = figure('Name', 'Chirp Interpolato');
fig_err = figure('Name', 'Errore');
fig_nmse = figure('Name', 'NMSE vs K');


for i = 1:length(gamma)
    g = gamma(i);

  
    for k = 1:length(K_values)
        K = K_values(k);
        
        [x_an, x_int] = chirp_generate(tau, n, a, Tg, omega_0, D_omega, g, phi, K, N);

        x_an = x_an + w;
        x_int = x_int + w;

        % Normalized MSE (NMSE) in dB
        err = x_an - x_int;
        NMSE_dB(i, k) = 10 * log10((err.' * err) / (x_an.' * x_an));

        % Save signal and error for the chosen K to plot in Figure 1
        if K == K_chosen
            x_interp_chosen = x_int;
            err_chosen      = err;
            nmse_chosen     = NMSE_dB(i, k);
        end
    end
        
% Figura 1: Analitico
    figure(fig_an);
    subplot(length(gamma), 1, i);
    plot(n, x_an, 'b', 'LineWidth', 1.2);
    grid on; ylabel('Ampiezza');
    title(sprintf('Analitico - \\gamma = %.5f', g));
    if i == length(gamma), xlabel('n'); end

    % Figura 2: Interpolato (per K_chosen)
    figure(fig_int);
    subplot(length(gamma), 1, i);
    plot(n, x_interp_chosen, 'r', 'LineWidth', 1.2);
    grid on; ylabel('Ampiezza');
    title(sprintf('Interpolato (K = %d) - \\gamma = %.5f (NMSE = %.1f dB)', K_chosen, g, nmse_chosen));
    if i == length(gamma), xlabel('n'); end

    % Figura 3: Errore residuo (per K_chosen)
    figure(fig_err);
    subplot(length(gamma), 1, i);
    plot(n, err_chosen, 'k', 'LineWidth', 1.2);
    grid on; ylabel('Errore');
    title(sprintf('Errore per \\gamma = %.5f | Max = %.2e', g, max(abs(err_chosen))));
    if i == length(gamma), xlabel('n'); end
end % <--- Chiusura del ciclo su gamma PRIMA della Figura 4

% Figura 4: Andamento NMSE [dB] vs K e valori esatti in K_chosen
figure(fig_nmse);
clf; hold on; grid on;
colors_nmse = lines(length(gamma));
idx_chosen  = (K_values == K_chosen);

for i = 1:length(gamma)
    nmse_at_K = NMSE_dB(i, idx_chosen);

    % Curva NMSE vs K con valore a K_chosen in legenda
    plot(K_values, NMSE_dB(i, :), '-o', ...
        'Color', colors_nmse(i, :), 'LineWidth', 1.5, 'MarkerSize', 5, ...
        'DisplayName', sprintf('\\gamma = %.5f (a K=%d: %.2f dB)', gamma(i), K_chosen, nmse_at_K));

    % Quadrato pieno sul punto K_chosen (escluso dalla legenda per non duplicare voci)
    plot(K_chosen, nmse_at_K, 's', ...
        'Color', colors_nmse(i, :), 'MarkerFaceColor', colors_nmse(i, :), ...
        'MarkerSize', 9, 'HandleVisibility', 'off');
end

xline(K_chosen, 'k--', 'LineWidth', 1.2, ...
    'DisplayName', sprintf('K_{chosen} = %d', K_chosen));
hold off;

xlabel('Semi-lunghezza interpolatore K [campioni]');
ylabel('NMSE [dB]');
title(sprintf('Errore di interpolazione NMSE vs K (\\tau_{frac} = %.3f)', tau - round(tau)));
legend('Location', 'northeast');


%% 2.1.a Ambiguity Function


% 1) Vettore tempi discreti n (colonna N x 1) e griglia tau fitta (riga 1 x N_tau)
n        = (1 : N).';
step_tau = 0.25;                   % Passo sub-campione (usa 0.1 per ancora più dettaglio)
tau_grid = (1 : step_tau : N);     % Stesso intervallo [1, N] di n
N_tau    = length(tau_grid);

% Differenza esterna: matrice (N x N_tau)
u = n - tau_grid;

% 2) Griglia Doppler fitta tramite zero-padding FFT
N_fft        = 4096;
D_omega_fft  = (-N_fft/2 : N_fft/2 - 1).' * (2*pi / N_fft);
valid_mask = (D_omega_fft >= -pi/2) & (D_omega_fft <= pi/2);
D_omega_grid = D_omega_fft(valid_mask);

% 3) Parametri filtro interpolatore e rumore
K      = K_chosen;
rho    = 0.5;
SNR_dB = 25;
w      = noise_generate(a, SNR_dB, rho, N);
w      = w(:);

fig_an  = figure('Name', 'Analytic Ambiguity Function',     'Position', [100, 100, 1250, 360]);
fig_int = figure('Name', 'Interpolated Ambiguity Function', 'Position', [100, 500, 1250, 360]);

for i = 1:length(gamma)
    g = gamma(i);

    % Genera i segnali usando lo stesso vettore n = (1:N).'
    [x_an, x_int] = chirp_generate(tau, n, a, Tg, omega_0, D_omega, g, phi, K, N);

    x_an  = x_an(:)  + w;
    x_int = x_int(:) + w;

    % Template analitico complesso (N x N_tau) valutato ai ritardi frazionari tau_grid
    exp_mat = exp(-(u.^2) / (2 * Tg^2) - 1j * (omega_0 * u + g * (u.^2)));

    % FFT lungo le colonne (dimensione 1)
    Z_an  = fftshift(fft(x_an  .* exp_mat, N_fft, 1), 1);
    Z_int = fftshift(fft(x_int .* exp_mat, N_fft, 1), 1);

    Ambiguity_mod_an  = abs(Z_an(valid_mask, :));
    Ambiguity_mod_int = abs(Z_int(valid_mask, :));

    % Normalizzazione in dB rispetto al massimo analitico
    massimo  = max(Ambiguity_mod_an(:));
    A_an_dB  = 20*log10(Ambiguity_mod_an  / massimo + eps);
    A_int_dB = 20*log10(Ambiguity_mod_int / massimo + eps);

    % --- Plot Analitico ---
    figure(fig_an);
    subplot(1, length(gamma), i);
    imagesc(tau_grid, D_omega_grid, A_an_dB);
    set(gca, 'YDir', 'normal');
    clim([-40 0]); colormap('jet'); colorbar;
    xlabel('\tau [campioni]');
    ylabel('\Delta\omega [rad/campione]');
    title(sprintf('Analitico, \\gamma = %.5f', g));

    % --- Plot Interpolato (Spline) ---
    figure(fig_int);
    subplot(1, length(gamma), i);
    imagesc(tau_grid, D_omega_grid, A_int_dB);
    set(gca, 'YDir', 'normal');
    clim([-40 0]); colormap('jet'); colorbar;
    xlabel('\tau [campioni]');
    ylabel('\Delta\omega [rad/campione]');
    title(sprintf('Spline (K = %d), \\gamma = %.5f', K, g));
end

%% 2.1b 

% Non ho la minima idea di dove mettere le mani. Ci rinuncio


%% 2.2b MLE

% The point 2.2.a is explained in the report

% number of samples for the filter
K = K_chosen; 

% The value of rho is set by the text
rho = 0;
% Arbitrary values
SNR_dB = 40;
g = gamma(2);

% If the noise is generated here I'm comparing the two waveforms for the
% same noise samples
w = noise_generate(a, SNR_dB, rho, N);

% the declaration of this value is useful in 2.2.c and 2.2.d, in order to reduce
% drastically the number of computations (because of the Monte Carlo simulation)

tau_step = 0.5;
% 1 x (N_tau_coarse + 2*guard_bins*tau_step)
tau_grid = (N/2 - 2 - (guard_bins * tau_step) : tau_step : ...
    N/2 + 2 + (guard_bins*tau_step));
u  = n - tau_grid;
exponential = exp(-u.^2 / (2*Tg^2) - 1j * (omega_0 * u + g * u.^2));


for i = 1:length(gamma)
    g = gamma(i);

    [x_an, x_int] = chirp_generate(tau, n, a, Tg, omega_0, D_omega, g, phi, K, N);

    x_an = x_an + w;
    x_int = x_int + w;

    [tau_hat_an,  D_omega_hat_an,  tau_coarse_an,  D_omega_coarse_an]  = run_mle(x_an, exponential, tau_grid, N_fft, guard_bins_chosen);
    [tau_hat_int, D_omega_hat_int, tau_coarse_int, D_omega_coarse_int] = run_mle(x_int, exponential, tau_grid, N_fft, guard_bins_chosen);

    fprintf('\n================ gamma = %.5f ================\n', g);
    fprintf('Parametro |   Vero    |  Coarse   |   Fine    | Err Coarse |  Err Fine\n');
    fprintf('------------------------------------------------------------------------\n');
    fprintf('tau (An.) | %9.4f | %9.4f | %9.4f | %+10.2e | %+10.2e\n', ...
        tau, tau_coarse_an, tau_hat_an, tau_coarse_an - tau, tau_hat_an - tau);
    fprintf('tau (Int.)| %9.4f | %9.4f | %9.4f | %+10.2e | %+10.2e\n', ...
        tau, tau_coarse_int, tau_hat_int, tau_coarse_int - tau, tau_hat_int - tau);
    fprintf('dw  (An.) | %9.5f | %9.5f | %9.5f | %+10.2e | %+10.2e\n', ...
        D_omega, D_omega_coarse_an, D_omega_hat_an, D_omega_coarse_an - D_omega, D_omega_hat_an - D_omega);
    fprintf('dw  (Int.)| %9.5f | %9.5f | %9.5f | %+10.2e | %+10.2e\n', ...
        D_omega, D_omega_coarse_int, D_omega_hat_int, D_omega_coarse_int - D_omega, D_omega_hat_int - D_omega);

end


%% 2.2.c

rho_local = 0;
SNR_dB_grid = (-10:2:30).';

K = K_chosen;

% Number of Monte-Carlo realizations
M = 200;   

% Energia dell'inviluppo gaussiano
Ev = sum(exp(-(n - N/2).^2 / Tg^2));

MSE_tau_an = zeros(length(gamma), length(SNR_dB_grid));
MSE_D_omega_an = zeros(length(gamma), length(SNR_dB_grid));
MSE_tau_int = zeros(length(gamma), length(SNR_dB_grid));
MSE_D_omega_int = zeros(length(gamma), length(SNR_dB_grid));

% Preallocazione CRB teorici (analitici)
CRB_tau_joint = zeros(length(gamma), length(SNR_dB_grid));
CRB_D_omega_joint  = zeros(length(gamma), length(SNR_dB_grid));
CRB_tau_single= zeros(length(gamma), length(SNR_dB_grid));
CRB_D_omega_single = zeros(length(gamma), length(SNR_dB_grid));


for i = 1:length(gamma)
    g = gamma(i);

    % the declaration of this value is useful in 2.2.c, in order to reduce
    % drastically the number of computations (because of the Monte Carlo simulation)
    tau_grid    = (N/2 - 2 : 0.5 : N/2 + 2);
    u  = n - tau_grid;
    exponential = exp(-u.^2 / (2*Tg^2) - 1j * (omega_0 * u + g * u.^2));

    for is = 1:length(SNR_dB_grid)
        snr_db      = SNR_dB_grid(is);
        snr_lin     = 10^(snr_db / 10);


        [MSE_tau_an(i, is), MSE_D_omega_an(i, is), MSE_tau_int(i, is), MSE_D_omega_int(i, is)] =  run_mse(M, N, Tg, n, a, snr_db, rho_local, omega_0, g, K, exponential);

        [CRB_tau_single(i, is), CRB_D_omega_single(i, is), CRB_tau_joint(i, is), CRB_D_omega_joint(i, is)] = run_crb(Tg, g, snr_lin, Ev); 

    end
end

gamma_titles = {'\gamma = 0', '\gamma = \pi/2048', '\gamma = \pi/512'};

fig_22c = figure('Name', '2.2c - MSE vs CRB', 'Position', [80, 80, 1350, 720]);
t = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(t, sprintf('Stima MLE vs Cramér-Rao Bound (M = %d realizzazioni, \\rho = %.1f)', M, rho_local), ...
      'FontWeight', 'bold');

ax_tau = gobjects(1, length(gamma));
ax_dw  = gobjects(1, length(gamma));

% --- RIGA 1: MSE(tau) ---
for i = 1:length(gamma)
    ax_tau(i) = nexttile(i);
    hold on; grid on;

    p1 = plot(SNR_dB_grid, 10*log10(MSE_tau_an(i, :)     + eps), '-o', ...
              'Color', [0 0.447 0.741], 'LineWidth', 1.4, 'MarkerSize', 5, ...
              'DisplayName', 'MSE Analitico');
    p2 = plot(SNR_dB_grid, 10*log10(MSE_tau_int(i, :)    + eps), '--x', ...
              'Color', [0.85 0.325 0.098], 'LineWidth', 1.3, 'MarkerSize', 6, ...
              'DisplayName', 'MSE Interpolato');
    p3 = plot(SNR_dB_grid, 10*log10(CRB_tau_joint(i, :)  + eps), 'k-', ...
              'LineWidth', 1.8, 'DisplayName', 'CRB Joint');
    p4 = plot(SNR_dB_grid, 10*log10(CRB_tau_single(i, :) + eps), 'm--', ...
              'LineWidth', 1.5, 'DisplayName', 'CRB Single');

    hold off;
    xlim([min(SNR_dB_grid), max(SNR_dB_grid)]);
    title(gamma_titles{i});
    if i == 1
        ylabel('MSE(\tau) [dB re campioni^2]');
    end
end

% --- RIGA 2: MSE(D_omega) ---
for i = 1:length(gamma)
    ax_dw(i) = nexttile(length(gamma) + i);
    hold on; grid on;

    plot(SNR_dB_grid, 10*log10(MSE_D_omega_an(i, :)     + eps), '-o', ...
         'Color', [0 0.447 0.741], 'LineWidth', 1.4, 'MarkerSize', 5);
    plot(SNR_dB_grid, 10*log10(MSE_D_omega_int(i, :)    + eps), '--x', ...
         'Color', [0.85 0.325 0.098], 'LineWidth', 1.3, 'MarkerSize', 6);
    plot(SNR_dB_grid, 10*log10(CRB_D_omega_joint(i, :)  + eps), 'k-', ...
         'LineWidth', 1.8);
    plot(SNR_dB_grid, 10*log10(CRB_D_omega_single(i, :) + eps), 'm--', ...
         'LineWidth', 1.5);

    hold off;
    xlim([min(SNR_dB_grid), max(SNR_dB_grid)]);
    xlabel('SNR [dB]');
    if i == 1
        ylabel('MSE(\Delta\omega) [dB re (rad/campione)^2]');
    end
end

% Scala Y condivisa per riga: rende immediato il confronto tra i 3 gamma
linkaxes(ax_tau, 'y');
linkaxes(ax_dw,  'y');

% Legenda unica in basso
lgd = legend([p1, p2, p3, p4], 'Orientation', 'horizontal');
lgd.Layout.Tile = 'south';


%% 2.2.d 


% Nota interessante: nello script dell'MLE non c'è una dipendenza esplicita
% dai parametri N, gamma e Tg. Nonostante questo possa apparire fuorviante,
% trova spiegazione nel fatto che il vettore exponential, dichiarato
% esternamente per evitare la ripetizione di questo calcolo all'interno del
% Monte Carlo, dipenda da tutti e tre i parametri.
% Per quanto riguarda il CRB, Tg e gamma vengono utilizzati  direttamente
% nella funzione, mentre la dipendena da N è dovuta al parametro Ev_is


rho_local = 0;
SNR_dB_local = 10;
SNR_lin_local = 10^(SNR_dB_local / 10);
Tg_grid = [8, 16, 32, 64].';
K = K_chosen;

% Number of Monte-Carlo realizations
M = 200;   

MSE_tau_an = zeros(length(gamma), length(Tg_grid));
MSE_D_omega_an = zeros(length(gamma), length(Tg_grid));
MSE_tau_int = zeros(length(gamma), length(Tg_grid));
MSE_D_omega_int = zeros(length(gamma), length(Tg_grid));

% Preallocazione CRB teorici (analitici)
CRB_tau_joint = zeros(length(gamma), length(Tg_grid));
CRB_D_omega_joint  = zeros(length(gamma), length(Tg_grid));
CRB_tau_single= zeros(length(gamma), length(Tg_grid));
CRB_D_omega_single = zeros(length(gamma), length(Tg_grid));

for i = 1 : length(gamma)
    g = gamma(i);

    for is = 1 : length(Tg_grid)

        % N adaptation 
        N_is = N * (Tg_grid(is)/Tg);
        n_is = [0:N_is-1].';
        % gamma adaptation
        g_is = g * (Tg/Tg_grid(is));

        % Now the envelope Energy varies because of Tg and N
        Ev_is = sum(exp(-(n_is - N_is/2).^2 / Tg_grid(is)^2));

        % the declaration of this value is useful in 2.2.c and 2.2.d, in order to reduce
        % drastically the number of computations (because of the Monte Carlo simulation)
        % Note that in this section it is declared after the declaration of
        % n_j
        tau_grid    = (N_is/2 - 10 : 0.5 : N_is/2 + 10);
        u_is  = n_is - tau_grid;
        exponential = exp(-u_is.^2 / (2*Tg_grid(is)^2) - 1j * (omega_0 * u_is + g_is * u_is.^2));
        
        [MSE_tau_an(i, is), MSE_D_omega_an(i, is), MSE_tau_int(i, is), MSE_D_omega_int(i, is)] =  run_mse(M, N_is, Tg_grid(is), n_is, a, SNR_dB_local, rho_local, omega_0, g, K, exponential);

        [CRB_tau_single(i, is), CRB_D_omega_single(i, is), CRB_tau_joint(i, is), CRB_D_omega_joint(i, is)] = run_crb(Tg_grid(is), g, SNR_lin_local, Ev_is); 
    end

end


% Plot 2.2.d: MSE e CRB al variare di Tg (stessa swept band, SNR = 10 dB)

gamma_titles = {'\gamma_0 = 0', '\gamma_0 = \pi/2048', '\gamma_0 = \pi/512'};

fig_22d = figure('Name', '2.2d - MSE & CRB vs Tg (Constant Swept Band)', ...
    'Position', [80, 80, 1350, 720]);
t = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(t, sprintf('MSE vs T_g a banda spazzata costante (SNR = %d dB, M = %d, \\rho = %.1f)', ...
    SNR_dB_local, M, rho_local), 'FontWeight', 'bold');

ax_tau = gobjects(1, length(gamma));
ax_dw  = gobjects(1, length(gamma));

% --- RIGA 1: MSE(tau) vs Tg ---
for i = 1:length(gamma)
    ax_tau(i) = nexttile(i);
    hold on; grid on;

    p1 = semilogx(Tg_grid, 10*log10(MSE_tau_an(i, :)     + eps), '-o', ...
        'Color', [0 0.447 0.741], 'LineWidth', 1.5, 'MarkerSize', 6, ...
        'DisplayName', 'MSE Analitico');
    p2 = semilogx(Tg_grid, 10*log10(MSE_tau_int(i, :)    + eps), '--x', ...
        'Color', [0.85 0.325 0.098], 'LineWidth', 1.4, 'MarkerSize', 7, ...
        'DisplayName', 'MSE Interpolato');
    p3 = semilogx(Tg_grid, 10*log10(CRB_tau_joint(i, :)  + eps), 'k-s', ...
        'LineWidth', 1.8, 'MarkerSize', 5, 'DisplayName', 'CRB Joint');
    p4 = semilogx(Tg_grid, 10*log10(CRB_tau_single(i, :) + eps), 'm--^', ...
        'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', 'CRB Single');

    hold off;
    set(gca, 'XScale', 'log', 'XTick', Tg_grid, 'XMinorGrid', 'off');
    xlim([Tg_grid(1)*0.85, Tg_grid(end)*1.15]);
    title(gamma_titles{i});
    if i == 1
        ylabel('MSE(\tau) [dB re campioni^2]');
    end
end

% --- RIGA 2: MSE(D_omega) vs Tg ---
for i = 1:length(gamma)
    ax_dw(i) = nexttile(length(gamma) + i);
    hold on; grid on;

    semilogx(Tg_grid, 10*log10(MSE_D_omega_an(i, :)     + eps), '-o', ...
        'Color', [0 0.447 0.741], 'LineWidth', 1.5, 'MarkerSize', 6);
    semilogx(Tg_grid, 10*log10(MSE_D_omega_int(i, :)    + eps), '--x', ...
        'Color', [0.85 0.325 0.098], 'LineWidth', 1.4, 'MarkerSize', 7);
    semilogx(Tg_grid, 10*log10(CRB_D_omega_joint(i, :)  + eps), 'k-s', ...
        'LineWidth', 1.8, 'MarkerSize', 5);
    semilogx(Tg_grid, 10*log10(CRB_D_omega_single(i, :) + eps), 'm--^', ...
        'LineWidth', 1.5, 'MarkerSize', 5);

    hold off;
    set(gca, 'XScale', 'log', 'XTick', Tg_grid, 'XMinorGrid', 'off');
    xlim([Tg_grid(1)*0.85, Tg_grid(end)*1.15]);
    xlabel('Durata impulso T_g [campioni]');
    if i == 1
        ylabel('MSE(\Delta\omega) [dB re (rad/campione)^2]');
    end
end

% Scala Y allineata per riga per leggere subito l'effetto del coupling al variare di gamma
linkaxes(ax_tau, 'y');
linkaxes(ax_dw,  'y');

lgd = legend([p1, p2, p3, p4], 'Orientation', 'horizontal');
lgd.Layout.Tile = 'south';


%% 2.3 - Up-Down Chirp

% 2.3.a 

% Dimension of the Ambiguity Function Matrix
N_tau = 4*N;
N_D_omega = 4*N;

% number of samples for the filter
K = K_chosen;

% Griglie di ricerca per l'Ambiguity Function
tau_grid     = linspace(0 , 2*N, N_tau).';           
D_omega_grid = linspace(-pi/2, pi/2, N_D_omega).';  

SNR_dB_local = 25;
SNR_lin_local = 10^(SNR_dB_local / 10);
rho_local = 0;

% Energia dell'inviluppo gaussiano
Ev = sum(exp(-(n - N/2).^2 / Tg^2));

% Fasi indipendenti per i due chirp e normalizzazione energia totale (a / sqrt(2))
phi_1  = 2*pi * rand(1);
phi_2  = 2*pi * rand(1);
a_half = a / sqrt(2);

w = noise_generate(a, SNR_dB_local, rho_local, 2*N);

% --- FIGURE 2D (imagesc) ---
fig_an_23  = figure('Name', '2.3a - 2D Analytic Ambiguity Function (Up+Down)', ...
    'Position', [50, 500, 1200, 350]);
fig_int_23 = figure('Name', '2.3a - 2D Interpolated Ambiguity Function (Up+Down)', ...
    'Position', [50, 100, 1200, 350]);

% --- FIGURE 3D (surf a due variabili) ---
fig_an_23_3d  = figure('Name', '2.3a - 3D Analytic Ambiguity Function (Up+Down)', ...
    'Position', [100, 450, 1200, 400]);
fig_int_23_3d = figure('Name', '2.3a - 3D Interpolated Ambiguity Function (Up+Down)', ...
    'Position', [100, 50, 1200, 400]);

Ambiguity_mod_an  = zeros(length(D_omega_grid), length(tau_grid));
Ambiguity_mod_int = zeros(length(D_omega_grid), length(tau_grid));

% Preallocazione CRB teorici (analitici)
CRB_tau_joint = zeros(length(gamma), 1);
CRB_D_omega_joint  = zeros(length(gamma), 1);
CRB_tau_single= zeros(length(gamma), 1);
CRB_D_omega_single = zeros(length(gamma), 1);

% Griglia 2D per il plot 3D (leggermente sottocampionata per fluidità grafica)
step_3d = 4;
[TAU_3D, DW_3D] = meshgrid(tau_grid(1:step_3d:end), D_omega_grid(1:step_3d:end));

for i = 1 : length(gamma)

    g_up =  gamma(i);
    g_down = -g_up;
    [x_an_up, x_int_up] = chirp_generate(tau, n, a_half, Tg, omega_0, D_omega, g_up, phi_1, K, N);
    [x_an_down, x_int_down] = chirp_generate(tau, n, a_half, Tg, omega_0, D_omega, g_down, phi_2, K, N);

    x_an = [x_an_up; x_an_down] + w;
    x_int = [x_int_up; x_int_down] + w;

    for k = 1:length(tau_grid)
        % Fase per tutte le D_omega contemporaneamente: matrice (M_w x N)
        u = n - tau_grid(k);
        v = exp(-((n - tau_grid(k)).^2) / (2 * Tg^2));
        phase_up = [(omega_0 + D_omega_grid) * u.' + g_up * (u.^2).'];
        phase_down = [(omega_0 + D_omega_grid) * u.' + g_down * (u.^2).'];

        % I chirp generati devono essere delle matrici di dimensione
        % N_D_omega x N_tau
        c_I = [v.' .* cos(phase_up), v.' .* cos(phase_down)];
        c_Q = [v.' .* sin(phase_up), v.' .* sin(phase_down)];

        % Correlazione lungo n tramite prodotto matriciale: vettori (M_w x 1)
        psi_an_I = c_I * x_an;
        psi_an_Q = c_Q * x_an;

        psi_int_I = c_I * x_int;
        psi_int_Q = c_Q * x_int;

        % Modulo dell'Ambiguity Function (oppure senza sqrt per il modulo quadro)
        Ambiguity_mod_an(:,k) = sqrt(psi_an_I.^2 + psi_an_Q.^2);
        Ambiguity_mod_int(:,k) = sqrt(psi_int_I.^2 + psi_int_Q.^2);

    end
    
    massimo = max(Ambiguity_mod_an(:));
    A_an_dB  = 20*log10(Ambiguity_mod_an  / massimo + eps);
    A_int_dB = 20*log10(Ambiguity_mod_int / massimo + eps);

    [CRB_tau_single(i), CRB_D_omega_single(i), CRB_tau_joint(i), CRB_D_omega_joint(i)] = run_crb_up_down(Tg, g_up, SNR_lin_local, Ev);

% --- PLOT 2D: Analitico ---
    figure(fig_an_23);
    subplot(1, length(gamma), i);
    imagesc(tau_grid, D_omega_grid, A_an_dB);
    set(gca, 'YDir', 'normal'); clim([-40 0]); colormap('jet'); colorbar;
    xlabel('\tau [campioni]'); ylabel('\Delta\omega [rad/campione]');
    title(sprintf('2D Analitico (Up+Down), \\gamma = %.5f', g_up));

    % --- PLOT 2D: Interpolato ---
    figure(fig_int_23);
    subplot(1, length(gamma), i);
    imagesc(tau_grid, D_omega_grid, A_int_dB);
    set(gca, 'YDir', 'normal'); clim([-40 0]); colormap('jet'); colorbar;
    xlabel('\tau [campioni]'); ylabel('\Delta\omega [rad/campione]');
    title(sprintf('2D Interpolato (Up+Down), \\gamma = %.5f', g_up));

    % --- PLOT 3D: Analitico ---
    figure(fig_an_23_3d);
    subplot(1, length(gamma), i);
    Z_an_3d = A_an_dB(1:step_3d:end, 1:step_3d:end);
    surf(TAU_3D, DW_3D, Z_an_3d, 'EdgeColor', 'none');
    shading interp; colormap('jet'); clim([-40 0]); zlim([-40 0]);
    view(-35, 45); % Angolazione ottimale per vedere la forma a X
    xlabel('\tau [campioni]'); ylabel('\Delta\omega [rad/camp.]'); zlabel('|A| [dB]');
    title(sprintf('3D Analitico, \\gamma = %.5f', g_up));

    % --- PLOT 3D: Interpolato ---
    figure(fig_int_23_3d);
    subplot(1, length(gamma), i);
    Z_int_3d = A_int_dB(1:step_3d:end, 1:step_3d:end);
    surf(TAU_3D, DW_3D, Z_int_3d, 'EdgeColor', 'none');
    shading interp; colormap('jet'); clim([-40 0]); zlim([-40 0]);
    view(-35, 45);
    xlabel('\tau [campioni]'); ylabel('\Delta\omega [rad/camp.]'); zlabel('|A| [dB]');
    title(sprintf('3D Interpolato, \\gamma = %.5f', g_up));

end

%% 2.3.b

g = gamma(3);
g_up = g;
g_down = -g;
rho_local = 0;

SNR_dB_grid = (-10:2:30).';
 
K = K_chosen;
guard_bins = guard_bins_chosen;

% Number of Monte-Carlo realizations
M = 200;   


a_half = a/sqrt(2);

MSE_tau_an_single = zeros(1, length(SNR_dB_grid));
MSE_D_omega_an_single = zeros(1, length(SNR_dB_grid));
MSE_tau_int_single = zeros(1, length(SNR_dB_grid));
MSE_D_omega_int_single = zeros(1, length(SNR_dB_grid));

MSE_tau_an_up_down = zeros(1, length(SNR_dB_grid));
MSE_D_omega_an_up_down = zeros(1, length(SNR_dB_grid));
MSE_tau_int_up_down = zeros(1, length(SNR_dB_grid));
MSE_D_omega_int_up_down = zeros(1, length(SNR_dB_grid));

tau_grid = (N/2 - 10 : 0.5 : N/2 + 10);
u = n - tau_grid;
exponential = exp(-u.^2/(2*Tg^2) - 1j*(omega_0*u + g*u.^2));

exp_up = exp(-u.^2/(2*Tg^2) - 1j*(omega_0*u + g_up*u.^2));
exp_down = exp(-u.^2/(2*Tg^2) - 1j*(omega_0*u + g_down*u.^2));


for i = 1: length(SNR_dB_grid)
    snr_db = SNR_dB_grid(i);
   
    [MSE_tau_an_single(i), MSE_D_omega_an_single(i), MSE_tau_int_single(i), MSE_D_omega_int_single(i)] = run_mse(M, N, Tg, n, a, snr_db, rho_local, omega_0, g, K, exponential);

    [MSE_tau_an_up_down(i), MSE_D_omega_an_up_down(i), MSE_tau_int_up_down(i), MSE_D_omega_int_up_down(i)] = run_mse_up_down(M, N, Tg, n, a_half, snr_db, rho_local, omega_0, g_up, K, exp_up, exp_down, guard_bins);

end




%% 2.4 Two echoes and resolution

rho_local = 0;
SNR_dB_local = 20;
SNR_lin_local = 10^(SNR_dB_local / 10);

% In questo esercizio le fasi dei quattro chirp sono considerate
% indipendenti tra di loro
phi_up_1  = 2*pi * rand(1);
phi_down_1  = 2*pi * rand(1);
phi_up_2  = 2*pi * rand(1);
phi_down_2  = 2*pi * rand(1);

a_half = a / sqrt(2);

Ev = sum(exp(-(n - N/2).^2 / Tg^2)); 

K = K_chosen;
guard_bins = guard_bins_chosen;

% In questo caso ho assunto che potessero variare di un decimo rispetto
% alla varianza di tau e D_omega, parametro del tutto arbitrario
d_t = 0.1 * (4^2)/12 * rand(1); 
d_w =  0.1 * ((pi/32)^2)/12 * rand(1);

tau_1 = tau;
tau_2 = tau_1 + d_t;
D_omega_1 = D_omega;
D_omega_2 = D_omega_1 + d_w;

w = noise_generate(a, SNR_dB_local, rho_local, 2*N);

for i = 1 : length(gamma)

    g_up =  gamma(i);
    g_down = -g_up;

    tau_grid = (N/2 - 10 : 0.5 : N/2 + 10);
    u = n - tau_grid;
    exp_up = exp(-u.^2/(2*Tg^2) - 1j*(omega_0*u + g_up*u.^2));
    exp_down = exp(-u.^2/(2*Tg^2) - 1j*(omega_0*u + g_down*u.^2));


    [x_an_up_1, x_int_up_1] = chirp_generate(tau_1, n, a_half, Tg, omega_0, D_omega_1, g_up, phi_up_1, K, N);
    [x_an_down_1, x_int_down_1] = chirp_generate(tau_1, n, a_half, Tg, omega_0, D_omega_1, g_down, phi_down_1, K, N);

   
    [x_an_up_2, x_int_up_2] = chirp_generate(tau_2, n, a_half, Tg, omega_0, D_omega_2, g_up, phi_up_2, K, N);
    [x_an_down_2, x_int_down_2] = chirp_generate(tau_2, n, a_half, Tg, omega_0, D_omega_2, g_down, phi_down_2, K, N);

    x_an_up = x_an_up_1 + x_an_up_2 + w(1:N);
    x_an_down = x_an_down_1 + x_an_down_2 + w(N+1:2*N);
    x_int_up = x_int_up_1 + x_int_up_2 + w(1:N);
    x_int_down = x_int_down_1 + x_int_down_2 + w(N+1:2*N);

end 



%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                                        %%%%%%%%%%%%%%%%%%%
                                        % LOCAL FUNCTIONS %
                                        %%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Local Function Delayed Chirp Generation %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% This function generates the delayed chirp both by using the analytic
% function and by the fractional-delay interpolator

function [x_an, x_int] = chirp_generate(tau, n, a, Tg, omega_0, D_omega, g, phi, K, N)

% Decomposition of tau in integer and fractional part for fractional delay
% interpolation
tau_int  = round(tau);
tau_frac = tau - tau_int;

    % Analytic Chirp Signal 
    u_an = n - tau;
    x_an = a * exp(-(u_an.^2) / (2*Tg^2)) .* cos((omega_0 + D_omega)*u_an + g*(u_an.^2) + phi);

        n_ext = (-K : N-1+K).'; % Extended axis to avoid edge transients
        u_int = n_ext - tau_int;

        % Integer-delayed chirp
        x_int_ext = a * exp(-(u_int.^2) / (2*Tg^2)) .* cos((omega_0 + D_omega)*u_int + g*(u_int.^2) + phi);

        % Fractional delay filter impulse response: h[k] = sinc(k - tau_frac)
        k_grid   = (-K:K).';
        arg = k_grid - tau_frac;
        h_fd = sin(pi * arg) ./ (pi * arg);
        h_fd(arg == 0) = 1; % Avoid NaN

        % Fractional Delay Interpolation
        x_int = filter(h_fd, 1, x_int_ext);
        x_int = x_int(2*K + 1 : 2*K + N);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Local Function Noise Generation %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [w] = noise_generate(a, SNR_dB, rho, N)


sigma_omega = sqrt((a^2 / 2) / 10^(SNR_dB/10));

% N0 warm-up samples
epsilon = 1e-4;
if rho == 0
    N0 = 0;
else
    N0 = ceil(log(1/epsilon) / (2 * (1 - abs(rho))));
end

% Generazione di UNA singola realizzazione stazionaria di lunghezza N
a_ar = [1, -rho];                          % NON chiamarla 'a' per non sovrascrivere l'ampiezza!
b_ar = sqrt(1 - rho^2) * sigma_omega;

u = randn(N0 + N, 1);                      % 1 sola colonna, lunghezza N0 + N
w_fil = filter(b_ar, a_ar, u);            % filtraggio AR(1)
w = w_fil(N0 + 1 : end);     

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Local Function MLE Estimator %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [tau_hat, D_omega_hat, tau_coarse,  D_omega_coarse] = run_mle(x, exponential, tau_grid,  N_fft, guard_bins)
x = x(:);

% --- PASSO 1: COARSE SEARCH (Griglia in tau + FFT vettorizzata) ---

D_omega_step = (2*pi / N_fft);
D_omega_fft = (-N_fft/2 : N_fft/2 - 1).' * D_omega_step;

valid_mask = (D_omega_fft >= -pi/64 - (guard_bins * D_omega_step)) & ...
    (D_omega_fft <=  pi/64 + (guard_bins * D_omega_step));
D_omega_grid = D_omega_fft(valid_mask);

% De-chirping in parallelo per tutti i ritardi di tau_grid (matrice N x N_tau_coarse)
z  = x .* exponential;

% FFT lungo le colonne (dim 1) in un'unica operazione
Z    = fftshift(fft(z, N_fft, 1), 1);
A_coarse = abs(Z(valid_mask, :));

% Ricerca massimo 2D senza ind2sub
[col_max, row_idx] = max(A_coarse, [], 1);
[~, c_max]         = max(col_max);
r_max              = row_idx(c_max);

tau_coarse     = tau_grid(c_max);
D_omega_coarse = D_omega_grid(r_max);

tau_hat     = tau_grid(c_max);
D_omega_hat = D_omega_grid(r_max);

% 2. Fine Search: vertice del paraboloide 2D su log(A_coarse)
% dato che per il chirp gaussiano ln∣A(τ,Δω)∣ è analiticamente un paraboloide esatto,
% estrarre il vertice dal blocchetto 3×3 attorno al massimo della FFT 

    % Verifichiamo che il massimo discreto non sia ai bordi della matrice
    % A_coarse, perché ho bisogno che il picco abbia un campione "prima" e uno "dopo" 
    if r_max > 1 && r_max < size(A_coarse, 1) && c_max > 1 && c_max < size(A_coarse, 2)
        Z = log(A_coarse(r_max-1:r_max+1, c_max-1:c_max+1) + eps);

        g_t  = 0.5 * (Z(2,3) - Z(2,1));
        g_w  = 0.5 * (Z(3,2) - Z(1,2));
        h_tt = Z(2,3) - 2*Z(2,2) + Z(2,1);
        h_ww = Z(3,2) - 2*Z(2,2) + Z(1,2);
        h_tw = 0.25 * (Z(3,3) - Z(3,1) - Z(1,3) + Z(1,1));

        det_H = h_tt * h_ww - h_tw^2;
        if h_tt < 0 && det_H > 0
            % Inversa 2x2 esplicita (evita anche l'overhead del backslash su 2x2)
            d_t = -( h_ww * g_t - h_tw * g_w) / det_H;
            d_w = -(-h_tw * g_t + h_tt * g_w) / det_H;

            if abs(d_t) <= 2 && abs(d_w) <= 2
                tau_hat     = tau_hat     + d_t * (tau_grid(2) - tau_grid(1));
                D_omega_hat = D_omega_hat + d_w * (D_omega_grid(2) - D_omega_grid(1));
            end
        end
        else
        % Fallback 1D se un outlier cade sul bordo: raffina almeno l'asse con 3 punti validi
        if c_max > 1 && c_max < size(A_coarse, 2)
            z_t  = log(A_coarse(r_max, c_max-1:c_max+1) + eps);
            h_tt = z_t(3) - 2*z_t(2) + z_t(1);
            if h_tt < 0
                d_t = -0.5 * (z_t(3) - z_t(1)) / h_tt;
                if abs(d_t) <= 1
                    tau_hat = tau_hat + d_t * tau_step;
                end
            end
        end
        if r_max > 1 && r_max < size(A_coarse, 1)
            z_w  = log(A_coarse(r_max-1:r_max+1, c_max) + eps);
            h_ww = z_w(3) - 2*z_w(2) + z_w(1);
            if h_ww < 0
                d_w = -0.5 * (z_w(3) - z_w(1)) / h_ww;
                if abs(d_w) <= 1
                    D_omega_hat = D_omega_hat + d_w * D_omega_step;
                end
            end
        end 
    end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Local Function MLE Estimator (Up-Down Chirp) %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [tau_hat, D_omega_hat, tau_coarse,  D_omega_coarse] = run_mle_up_down(x_up, x_down, exp_up, exp_down, tau_grid, N_fft, guard_bins)

% --- PASSO 1: COARSE SEARCH (Griglia in tau + FFT vettorizzata) ---

D_omega_step = (2*pi / N_fft);
D_omega_fft = (-N_fft/2 : N_fft/2 - 1).' * D_omega_step;

valid_mask = (D_omega_fft >= -pi/64 - (guard_bins * D_omega_step)) & ...
    (D_omega_fft <=  pi/64 + (guard_bins * D_omega_step));
D_omega_grid = D_omega_fft(valid_mask);

% De-chirping in parallelo per tutti i ritardi di tau_grid (matrice N x N_tau_coarse)
z_up  = x_up .* exp_up;
z_down = x_down .* exp_down;

% FFT lungo le colonne per entrambi i chirp
Z_up = fftshift(fft(z_up, N_fft, 1), 1);
Z_down = fftshift(fft(z_down, N_fft, 1), 1);

% Somma incoerente (moduli quadri) dovuta alle fasi indipendenti phi_1 e phi_2
A_coarse = abs(Z_up(valid_mask, :)).^2 + abs(Z_down(valid_mask, :)).^2;

% Ricerca massimo 2D senza ind2sub
[col_max, row_idx] = max(A_coarse, [], 1);
[~, c_max]         = max(col_max);
r_max              = row_idx(c_max);

tau_coarse     = tau_grid(c_max);
D_omega_coarse = D_omega_grid(r_max);

tau_hat     = tau_grid(c_max);
D_omega_hat = D_omega_grid(r_max);

% 2. Fine Search: vertice del paraboloide 2D su log(A_coarse)
% dato che per il chirp gaussiano ln∣A(τ,Δω)∣ è analiticamente un paraboloide esatto,
% estrarre il vertice dal blocchetto 3×3 attorno al massimo della FFT 

% Verifichiamo che il massimo discreto non sia ai bordi della matrice
% A_coarse, perché ho bisogno che il picco abbia un campione "prima" e uno "dopo" 
if r_max > 1 && r_max < size(A_coarse, 1) && c_max > 1 && c_max < size(A_coarse, 2)
    Z = log(A_coarse(r_max-1:r_max+1, c_max-1:c_max+1) + eps);

    g_t  = 0.5 * (Z(2,3) - Z(2,1));
    g_w  = 0.5 * (Z(3,2) - Z(1,2));
    h_tt = Z(2,3) - 2*Z(2,2) + Z(2,1);
    h_ww = Z(3,2) - 2*Z(2,2) + Z(1,2);
    h_tw = 0.25 * (Z(3,3) - Z(3,1) - Z(1,3) + Z(1,1));

    det_H = h_tt * h_ww - h_tw^2;
    if h_tt < 0 && det_H > 0
        % Inversa 2x2 esplicita (evita anche l'overhead del backslash su 2x2)
        d_t = -( h_ww * g_t - h_tw * g_w) / det_H;
        d_w = -(-h_tw * g_t + h_tt * g_w) / det_H;

        if abs(d_t) <= 2 && abs(d_w) <= 2
            tau_hat     = tau_hat     + d_t * tau_step;
            D_omega_hat = D_omega_hat + d_w * D_omega_step;
        end
    end
else
    % Fallback 1D se un outlier cade sul bordo: raffina almeno l'asse con 3 punti validi
    if c_max > 1 && c_max < size(A_coarse, 2)
        z_t  = log(A_coarse(r_max, c_max-1:c_max+1) + eps);
        h_tt = z_t(3) - 2*z_t(2) + z_t(1);
        if h_tt < 0
            d_t = -0.5 * (z_t(3) - z_t(1)) / h_tt;
            if abs(d_t) <= 1
                tau_hat = tau_hat + d_t * tau_step;
            end
        end
    end
    if r_max > 1 && r_max < size(A_coarse, 1)
        z_w  = log(A_coarse(r_max-1:r_max+1, c_max) + eps);
        h_ww = z_w(3) - 2*z_w(2) + z_w(1);
        if h_ww < 0
            d_w = -0.5 * (z_w(3) - z_w(1)) / h_ww;
            if abs(d_w) <= 1
                D_omega_hat = D_omega_hat + d_w * D_omega_step;
            end
        end
    end 
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Local Function MSE Estimator %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [MSE_tau_an, MSE_D_omega_an, MSE_tau_int, MSE_D_omega_int] = run_mse(M, N, Tg, n, a, SNR_dB, rho, omega_0, g, K, exponential)

err_tau_an      = zeros(M, 1);
err_D_omega_an  = zeros(M, 1);
err_tau_int     = zeros(M, 1);
err_D_omega_int = zeros(M, 1);

for m = 1:M

    % For every realization I evaluate the new parameters
    tau_m     = N/2 - 2 + 4 * rand(1);
    D_omega_m = -pi/64 + (pi/32) * rand(1);
    phi_m     = 2 * pi * rand(1);

    w_m = noise_generate(a, SNR_dB, rho, N);

    [x_an, x_int] = chirp_generate(tau_m, n, a, Tg, omega_0, D_omega_m, g, phi_m, K, N);

    x_an  = x_an  + w_m;
    x_int = x_int + w_m;

    % MLE Estimation
    [tau_hat_an,  D_omega_hat_an]  = run_mle(x_an, exponential,  n, N_fft, Tg, omega_0, g, guard_bins_chosen);
    [tau_hat_int, D_omega_hat_int] = run_mle(x_int, exponential , n, N_fft, Tg, omega_0, g, guard_bins_chosen);

    err_tau_an(m) = tau_hat_an - tau_m;
    err_D_omega_an(m) = D_omega_hat_an - D_omega_m;
    err_tau_int(m) = tau_hat_int - tau_m;
    err_D_omega_int(m) = D_omega_hat_int - D_omega_m;
end

MSE_tau_an = mean(err_tau_an.^2);
MSE_D_omega_an = mean(err_D_omega_an.^2);
MSE_tau_int = mean(err_tau_int.^2);
MSE_D_omega_int = mean(err_D_omega_int.^2);  

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Local Function MSE Estimator (Up-Down Chirp) %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [MSE_tau_an, MSE_D_omega_an, MSE_tau_int, MSE_D_omega_int] = run_mse_up_down(M, N, Tg, n, a_half, SNR_dB, rho, omega_0, g_up, K, exp_up, exp_down, guard_bins)

g_down = -g_up;

err_tau_an      = zeros(M, 1);
err_D_omega_an  = zeros(M, 1);
err_tau_int     = zeros(M, 1);
err_D_omega_int = zeros(M, 1);

for m = 1:M

    % For every realization I evaluate the new parameters
    tau_m     = N/2 - 2 + 4 * rand(1);
    D_omega_m = -pi/64 + (pi/32) * rand(1);
    phi_1_m     = 2 * pi * rand(1);
    phi_2_m     = 2 * pi * rand(1);

    w_m = noise_generate(a, SNR_dB, rho, N);

    [x_an_up, x_int_up] = chirp_generate(tau_m, n, a_half, Tg, omega_0, D_omega_m, g_up, phi_1_m, K, N);
    [x_an_down, x_int_down] = chirp_generate(tau_m, n, a_half, Tg, omega_0, D_omega_m, g_down, phi_2_m, K, N);

    x_an_up = x_an_up + w_m(1:N);
    x_int_up = x_int_up + w_m(1:N);
    x_an_down = x_an_down + w_m(N+1:2*N);
    x_int_down = x_int_down + w_m(N+1:2*N);

    % MLE Estimation
    [tau_hat_an, D_omega_hat_an] = run_mle_up_down(x_an_up, x_an_down, exp_up, exp_down, tau_grid, N_fft, guard_bins);
    [tau_hat_int, D_omega_hat_int] = run_mle_up_down(x_int_up, x_int_down, exp_up, exp_down, tau_grid, N_fft, guard_bins);

    err_tau_an(m) = tau_hat_an - tau_m;
    err_D_omega_an(m) = D_omega_hat_an - D_omega_m;
    err_tau_int(m) = tau_hat_int - tau_m;
    err_D_omega_int(m) = D_omega_hat_int - D_omega_m;
end

MSE_tau_an = mean(err_tau_an.^2);
MSE_D_omega_an = mean(err_D_omega_an.^2);
MSE_tau_int = mean(err_tau_int.^2);
MSE_D_omega_int = mean(err_D_omega_int.^2);  

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Local Function CRB Estimator %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [CRB_tau_single, CRB_D_omega_single, CRB_tau_joint, CRB_D_omega_joint] = run_crb(Tg, g, snr_lin, Ev)

J_tt = (1 / (2 * Tg^2)) + 2 * (g^2) * (Tg^2);
J_ww = (Tg^2) / 2;
J_tw = -g * (Tg^2);

CRB_tau_single = 1 / (snr_lin * Ev * J_tt);
CRB_D_omega_single  = 1 / (snr_lin * Ev * J_ww);

det_J = J_tt * J_ww - J_tw^2;
CRB_tau_joint  = (J_ww / det_J) / (snr_lin * Ev);
CRB_D_omega_joint = (J_tt / det_J) / (snr_lin * Ev);

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Local Function CRB Estimator (Up-Down Chirp)%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [CRB_tau_single, CRB_D_omega_single, CRB_tau_joint, CRB_D_omega_joint] = run_crb_up_down(Tg, g_up, snr_lin, Ev)

g_down = -g_up;

J_tt = (1 / (2 * Tg^2)) + 2 * (g_up^2) * (Tg^2) + (1 / (2 * Tg^2)) + 2 * (g_down^2) * (Tg^2);
J_ww = (Tg^2) / 2 + (Tg^2) / 2;
J_tw = (-g_up) * (Tg^2) + (-g_down) * (Tg^2);

CRB_tau_single = 1 / (snr_lin * Ev * J_tt);
CRB_D_omega_single  = 1 / (snr_lin * Ev * J_ww);

det_J = J_tt * J_ww - J_tw^2;
CRB_tau_joint  = (J_ww / det_J) / (snr_lin * Ev);
CRB_D_omega_joint = (J_tt / det_J) / (snr_lin * Ev);

end




