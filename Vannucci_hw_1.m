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

%% 2 : Chirp signal: Delayed Chirp Generation
clc; close all;

a = 1;                              % amplitude
N = 256;                            % number of samples
Tg = 32;                            %time constant of the envelope function
omega_0= pi/2;                      %fixed frequency of chirp signal
gammax = [0 pi/2048 pi/512].';      %chirp coefficients  [0]: pulsed sinusoid, [pi/512]: sweeps the band
tau = N/2 - 2 + 4*rand();           %delay of the signal (tau = N/2 + 1.5; to test the maximum error)
d_omega = -pi/64 + pi/32*rand();    %frequency shift (doppler effect)
phi = 2*pi*rand();                  %initial phase of the chirp signal

% Decomposition of tau in integer and fractional part for fractional delay
% interpolation
tau_int  = round(tau);
tau_frac = tau - tau_int;

n = (0:N-1).';
K_values = [2, 5, 10, 15, 20, 30, 40, 50, 60]; % Semi-lengths of the interpolator (2*K+1) to test
%I try with more values to evaluate the effect of the interpolator length
K_chosen = 40; % Final chosen interpolator length to get a maximum error of -40dB

NMSE_dB = zeros(length(gammax), length(K_values)); %store NMSE [dB] for every (gamma, K)

% Prepare Figure 1: Analytic vs Interpolated (left) & Error (right) for K = K_chosen
fig1 = figure('Name', sprintf('Analytic vs Fractional Delay (K = %d)', K_chosen), ...
    'Position', [80, 80, 1200, 800]);
tiledlayout(length(gammax), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
gamma_labels = {'\gamma = 0 (Pulsed Sinusoid)', ...
    '\gamma = \pi/2048 (Medium Chirp)', ...
    '\gamma = \pi/512 (Full-Band Chirp)'};

for ig = 1:length(gammax)
    gamma = gammax(ig);

    % Analytic Chirp Signal 
    u_an = n - tau;
    x_analytic = a * exp(-(u_an.^2) / (2*Tg^2)) .* ...
        cos((omega_0 + d_omega)*u_an + gamma*(u_an.^2) + phi);

    fprintf('--- gamma = %s ---\n', gamma_labels{ig});

    % Signal Generated by Fractional-Delay Interpolator
    for iK = 1:length(K_values)
        K = K_values(iK);

        n_ext = (-K : N-1+K).'; % Extended axis to avoid edge transients
        u_int = n_ext - tau_int;

        % Integer-delayed chirp
        x_int_ext = a * exp(-(u_int.^2) / (2*Tg^2)) .* ...
            cos((omega_0 + d_omega)*u_int + gamma*(u_int.^2) + phi);

        % Fractional delay filter impulse response: h[k] = sinc(k - tau_frac)
        k   = (-K:K).';
        arg = k - tau_frac;
        h_fd = sin(pi * arg) ./ (pi * arg);
        h_fd(arg == 0) = 1; % Avoid NaN

        % Fractional Delay Interpolation
        x_interpolated = filter(h_fd, 1, x_int_ext);
        x_interpolated = x_interpolated(2*K + 1 : 2*K + N);

        % Normalized MSE (NMSE) in dB
        err = x_analytic - x_interpolated;
        NMSE_dB(ig, iK) = 10 * log10((err.' * err) / (x_analytic.' * x_analytic));

        fprintf('  K = %2d -> NMSE = %6.2f dB  (max abs err = %.2e)\n', ...
            K, NMSE_dB(ig, iK), max(abs(err)));

        % Save signal and error for the chosen K to plot in Figure 1
        if K == K_chosen
            x_interp_chosen = x_interpolated;
            err_chosen      = err;
            nmse_chosen     = NMSE_dB(ig, iK);
        end
    end

    % Plot row for current gamma in Figure 1 (at K = K_chosen)
    figure(fig1);

    % Left column: Analytic vs Interpolated
    nexttile;
    plot(n, x_analytic, 'b', 'LineWidth', 1.3); hold on;
    plot(n, x_interp_chosen, 'r--', 'LineWidth', 1.1);
    hold off; grid on; xlim([0, N-1]);
    ylabel('Amplitude');
    title(sprintf('Chirp (\\gamma = %s, \\tau = %.3f, K = %d)', ...
        gamma_labels{ig}, tau, K_chosen));
    if ig == 1
        legend('Analytic', 'Fractional-Delay', 'Location', 'northeast');
    end
    if ig == length(gammax)
        xlabel('Sample index n');
    end

    % Right column: Approximation Error
    nexttile;
    plot(n, err_chosen, 'k', 'LineWidth', 1.1);
    grid on; xlim([0, N-1]);
    ylabel('Error');
    title(sprintf('Approximation Error (NMSE = %.2f dB)', nmse_chosen));
    if ig == length(gammax)
        xlabel('Sample index n');
    end
end

% Figure 2: NMSE [dB] vs K for all gamma values
figure('Name', 'NMSE vs Interpolator Semi-Length K', 'Position', [150, 150, 850, 500]);
hold on; grid on;
colors = lines(length(gammax));

for ig = 1:length(gammax)
    plot(K_values, NMSE_dB(ig, :), '-o', 'Color', colors(ig, :), ...
        'LineWidth', 1.6, 'MarkerSize', 5, ...
        'DisplayName', sprintf('\\gamma = %s', gamma_labels{ig}));
end

yline(-40, 'k--', '-40 dB threshold', 'LineWidth', 1.3, ...
    'LabelHorizontalAlignment', 'right', 'HandleVisibility', 'off');
xline(K_chosen, 'r:', sprintf('Chosen K = %d', K_chosen), 'LineWidth', 1.3, ...
    'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');

hold off;
xlabel('Interpolator semi-length K (filter length 2K+1)');
ylabel('NMSE [dB]');
title(sprintf('Interpolation Accuracy vs K (\\tau_{frac} = %.3f)', tau_frac));
legend('Location', 'northeast');

%% 2.1 Ambiguity Function

tau_true  = N/2;   % delay centered in the window (128 samples)
d_omega_true   = 0;     %  Nominal Doppler Shift null
phi_true  = 0;     % arbitrary phase (|A| doesn't depend on phi)
N_tau = 501;
N_d_omega = 501;

%  2D grid (tau, d_omega) centered around (tau_true, dw_true)
tau_grid = linspace(tau_true - 80, tau_true + 80, N_tau);      % 1 x N_tau (row vector)
d_omega_grid  = linspace(d_omega_true -pi/3, d_omega_true + pi/3, N_d_omega);              % 1 x N_dw (row vector)

U   = n - tau_grid; % [N x N_tau]  at every sample of the signal (every row) it's considered all the possible tau of the grid
env = exp(-(U.^2) / (2*Tg^2)); % envelope v(n - tau)

figure('Name', '2.1a - Chirp Ambiguity Function |A(tau, d_omega)|', ...
    'Position', [80, 120, 1400, 480]);
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for ig = 1:length(gammax)
    gamma = gammax(ig);

    % Deterministic Echo (with nominal values) without noise
    u_true = n - tau_true;
    x = a * exp(-(u_true.^2) / (2*Tg^2)) .* ...
        cos((omega_0 + d_omega_true)*u_true + gamma*(u_true.^2) + phi_true);

    % 2. computation of ambiguity function |A(tau, d_omega)| over the 2D grid
    A_mag = zeros(N_tau, N_d_omega);

    for iw = 1:N_d_omega
        dw = d_omega_grid(iw);

        psi = (omega_0 + dw) * U + gamma * (U.^2); %instantaneous phase psi(n - tau)

        S_I = env .* cos(psi);
        S_Q = env .* sin(psi);

        %Cross-correlation
        R_I = S_I.' * x;
        R_Q = S_Q.' * x;

        % Absolute value of auto-ambiguity function
        A_mag(iw, :) = sqrt(R_I.^2 + R_Q.^2).';
    end

    % peak normalization at 0dB
    A_norm = A_mag / max(A_mag(:));

    % cut -3 dB (1/sqrt(2))
    nexttile;
    imagesc(tau_grid, d_omega_grid/pi, A_norm);
    set(gca, 'YDir', 'normal');
    hold on;
    contour(tau_grid, d_omega_grid/pi, A_norm, [1/sqrt(2), 1/sqrt(2)], ...
        'k--', 'LineWidth', 1.5);
    hold off;

    colormap('parula');
    cb = colorbar;
    if ig == length(gammax)
        ylabel(cb, 'Normalized |A(\tau, \Delta\omega)|');
    end

    grid on;
    xlabel('Delay \tau [samples]');
    if ig == 1
        ylabel('Frequency shift \Delta\omega / \pi [rad/sample]');
    end
    title(gamma_labels{ig});
end
