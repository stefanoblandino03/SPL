%% HW 1 - VANNUCCI LUCA 300808
clc; clear; close all;

%% 1.1) Signal Generation by Truncation:    Correlated noise by truncated AR filtering

rho_values = [0, 0.5, 0.9, 0.99];         %AR(1) filter parameter
N0_values  = [0 5 10 20 50 100 200].';    %warm-up length
N_values   = linspace(20, 200, 10);       %number of valid samples
sigma_w  = 1;                             %power of noise w (normalized MSE)
sigma_u = 1;                              %power of white noise u
epsilon = 1e-4;                           %MSE value for finished transient

L = 20000;                                % number of Monte-Carlo simulations (-43dB)
%this way the variance floor due to Monte-Carlo simulation in below (-40dB)
%which is the epsilon

%Non-Bayesian MSE matrix (for any value of rho, N, N0)
MSE_mat = zeros(length(rho_values), length(N_values), length(N0_values));

for ir = 1:length(rho_values)
    rho = rho_values(ir);

    % Filter AR(1): w[n] - rho*w[n-1] = sqrt(1-rho^2)*sigma_w*u[n]
    a = [1, -rho];
    b = sqrt(1 - rho^2) * sigma_w;

    for iN = 1:length(N_values)
        N = N_values(iN);

        Cww = (sigma_w^2) * toeplitz(rho.^(0:(N-1))); %Ideal Covariance matrix

        for i0 = 1:length(N0_values)
            N0 = N0_values(i0);

            %white noise input of the filter
            u = sigma_u * randn(N0 + N, L); %L realizations in parallel for Monte-Carlo

            %colored noise (white noise in AR(1) IIR filter
            w = filter(b, a, u, [], 1);
            w = w(N0 + 1 : end, :); % discard N0 IIR filter warm-up samples

            % Sample Covariance
            C_hat = (w * w.') / L;

            MSE_mat(ir, iN, i0) = mean((C_hat - Cww).^2, 'all'); %scalar value
        end
    end
end


% Plot of MSE [dB] vs N0 for any rho value, with the varying of N
figure('Name', '1.1 - MSE vs Warm-up Length N0', 'Position', [100, 100, 1100, 750]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

colors = parula(length(N_values));

for ir = 1:length(rho_values)
    nexttile; hold on; grid on;

    for iN = 1:length(N_values)
        mse_curve = squeeze(MSE_mat(ir, iN, :));
        plot(N0_values, 10*log10(mse_curve), '-o', ...
            'Color', colors(iN, :), 'MarkerSize', 4, ...
            'DisplayName', sprintf('N = %d', N_values(iN)));
    end

    hold off;
    xlabel('Warm-up length N_0 [samples]');
    ylabel('MSE [dB]');
    title(sprintf('\\rho = %.2f  (L = %d)', rho_values(ir), L));
    ylim([-50 0]);

    if ir == length(rho_values)
        legend('Location', 'northeastoutside');
    end
end

%Computation of the N0 value to finish the transient
N0_ideal = zeros(size(rho_values));
for ir = 1:length(rho_values)
    rho = rho_values(ir);
    N0_ideal(ir) = ceil(log(1/epsilon) / (2 * (1 - abs(rho))));
    fprintf("rho = %.2f -> ideal N0  = %.4f samples\n", rho, N0_ideal(ir));
end

%% 1.2) The effect of the truncated ideal filter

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

%% 2 : Chirp signal

N = 256; % number of samples
Tg = 32; %time constant of the envelope function
omega_0= pi/2; %fixed frequency of chirp signal
gammax = [0 pi/2048 pi/512].'; %chirp coefficients  [0]: pulsed sinusoid, pi/512: sweeps the band
tau = N/2 - 2 + 4*rand(); %delay of the signal
d_omega = -pi/64 + pi/32*rand(); %frequency shift (doppler effect)
phi = 2*pi*rand(); %initial phase of the chirp signal

n = (0:N-1).';
envelope = exp(-(n - tau).^2/2*Tg^2);

t=linspace(0,N-1,1000); %time axis for interpolated signal

analiticchirpSignal = envelope .* cos((omega_0 + d_omega)*(n - tau) + gammax(2)*(n-tau).^2 + phi) + w;
plot(n,analiticchirpSignal,'b')
%chirp_notdelayed = exp(-n.^2/2*Tg^2) .* cos((omega_0 + d_omega)*(n) + gammax(2)*(n).^2 + phi);


% for i = 1:length(gammax)
%     %analytic signal
%     analiticchirpSignal = envelope .* cos((omega_0 + d_omega)*(n - tau) + gammax(i)*(n-tau).^2 + phi) + w;
% 
%     %fractional-delay interpolation
%     chirp_notdelayed = exp(n.^2/2*Tg^2) .* cos((omega_0 + d_omega)*(n) + gammax(i)*(n).^2 + phi);
% 
% 
% end
% Il testo suggerisce di generare segnali tramite "modelli troncati".
% Un ritardo tau ideale è una sinc infinita centrata in tau.
% Noi la "tronchiamo" limitandola ai nostri N campioni.

% --- 1. METODO ANALITICO (Per confronto) ---
x_analitico = exp(-(n - tau).^2 / (2*Tg^2)) .* cos((omega_0 + d_omega)*(n - tau) + gammax(2)*(n - tau).^2 + phi);


% --- 2. METODO DSP (Il vero Fractional Delay con filtro Sinc) ---

% Scomponiamo il ritardo in parte intera e frazionaria
tau_int = floor(tau);      % Es: 126
tau_frac = tau - tau_int;  % Es: 0.3

% A. Generiamo il chirp applicando SOLO il ritardo intero (nessuna interpolazione qui)
x_intero = exp(-(n - tau_int).^2 / (2*Tg^2)) .* cos((omega_0 + d_omega)*(n - tau_int) + gammax(2)*(n - tau_int).^2 + phi);

% B. Costruiamo il filtro Sinc troncato per il ritardo frazionario.
% Scegliamo una lunghezza dispari per il filtro (es. L=31) in modo che abbia un centro simmetrico.
L_filtro = 31;
ritardo_causale = (L_filtro - 1) / 2; % 15 campioni. Serve per far operare il filtro nel "presente"
m = (0 : L_filtro-1).';

% La Sinc traslata del ritardo frazionario e spostata in avanti per causalità
den = (m - ritardo_causale - tau_frac);
h_sinc = sin(pi * den) ./ (pi * den);
h_sinc(den == 0) = 1; 

% (Opzionale ma molto apprezzato in DSP): applichiamo una finestra per controllare 
% gli "effetti del troncamento" richiesti dal testo (evita oscillazioni di Gibbs)
finestra = 0.5 - 0.5 * cos(2*pi*m / (L_filtro-1)); % Hanning window
h_sinc = h_sinc .* finestra;

% C. Usiamo la risposta all'impulso! Convoluzione con il segnale intero
% Questo sposterà il segnale in avanti di (tau_frac + ritardo_causale)
x_filtrato = filter(h_sinc, 1, x_intero);

% D. Compensiamo il "ritardo_causale" inserito per costruire il filtro
% Spostiamo indietro l'array finale di 15 campioni per allinearlo correttamente a 'tau'
x_dsp_finale = zeros(N, 1);
x_dsp_finale(1 : N - ritardo_causale) = x_filtrato(ritardo_causale + 1 : N);

% --- PLOT DI CONFRONTO ---
figure;
plot(n, x_analitico, 'b', 'LineWidth', 2); hold on;
plot(n, x_dsp_finale, 'r--', 'LineWidth', 2);
title('Confronto Generazione: Analitico vs Filtro Sinc Fractional Delay');
legend('Analitico Esatto', 'Ritardo DSP (Filter + Sinc)');
grid on;