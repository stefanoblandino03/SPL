%% HOMEWORK #1 - Time-Delay and Frequency-Shift Estimation with CRB
% AA 2026/2027


clc; close all; clear;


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




%% Delayed Chirp generation



% In this Section the chirp waveform is generated both analytically and by fractional-delay interpolation
% As interpolator the spline function, which implements a third order spline interpolation, in used
% 
% Since in this Homework the size of n vector is set from 0 up to N-1, and
% since the frequency shift is on the order of N/2, for the second waveform
% the center is replaced in order to avoid errors in the interpolation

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

% Qui scrivo il rumore, da scrivere bene
w = 0.1 * rand(N, 1);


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
    x_1 = a * v_1 .* cos((omega_0 + D_omega)*(n - tau) + g*(n - tau).^2 + phi) + w;

    % 2. Chirp di riferimento centrato in N/2
    v_2 = exp(-((n - N/2).^2) / (2 * Tg^2));
    x_2 = a * v_2 .* cos((omega_0 + D_omega)*(n - N/2) + g*(n-N/2).^2 + phi) + w;

    % 3. Interpolazione spline
    x_interpolated = spline(n, x_2, n - delta_tau);

    % 4. Calcolo dell'errore
    err = x_1 - x_interpolated;
    nmse_dB = 10 * log10(sum(err.^2) / sum(x_1.^2));
    max_err = max(abs(err));
    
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
    x_1 = a * v_1 .* cos((omega_0 + D_omega)*(n - tau) + g*(n - tau).^2 + phi) + w;

    v_2 = exp(-((n - N/2).^2) / (2 * Tg^2));
    x_2 = a * v_2 .* cos((omega_0 + D_omega)*(n - N/2) + g*(n-N/2).^2 + phi) + w;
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



%% 2.1b 

% Non ho la minima idea di dove mettere le mani. Ci rinuncio porcamadonna


%% 2.2a


% Ho scritto w come randn() perchè non avevo voglia di riscriverlo bene,
% tanto lo prendiamo dai punti precedenti. L'importante è ricordarsi di
% sostituirlo con l'espressione corretta
w = 0.1 * randn(N,1);

% Dal momento che rho = 0, la matrice di covarianza di w sarà pari alla
% matrice Identità.
% Non mi ricordo se sigma_w_2 sia 0.1
% a e phi sono nuisance parameters
N = 256;
a = 1;
n = [0:N-1].';
n_2 = [-N+1 : N-1];
Tg = 32;
gamma = [0, pi/2048, pi/512].';
omega_0 = pi/2;
tau = N/2-2 + 4*rand(1);
D_omega = -pi/64 + (pi/32)*rand(1);
phi = 2*pi*rand(1);

rho = 0;
sigma_w_2 = 0.1;
w_vec = rho.^(0:N-1).';
C_ww = sigma_w_2 * toeplitz(w_vec);
for i = 1:N
    w_vec(i) = rho^(i-1); 
end
C_ww = sigma_w_2 * toeplitz(w_vec);

delta_tau = tau -N/2; % Scostamento rispetto al centro N/2
%in questa soluzione il segnale x_2 è stato centrato in N/2, in modo che,
%dal momento che è necessario usare la spline per valori di tau molto
%elevati, permettendo di ottenere un'interpolazione appropriata e
%mantenendo n compreso tra 0 e N-1


% Posso calcolare la MLE sapendo applicando il mio modello con rumore Gaussiano 
% con theta = (tau, D_omega).'
% x(theta) = s(theta) * (theta) + w;

% L(x|theta) = C - 1/2 * [x - s(theta)].' * C_ww\ * [x - s(theta)]
% s(theta) = H(tau, D_omega) * alpha;


% Vorrò stimare con MLE i parametri t_est e D_omega_est. Per farlo provo a
% inizializzarli con il loro valore medio per poi avere una stima appropriata, anche
% se non sono sicuro che questo sia legit.
% Mi trovo costretto a farlo per costruire la matrice H(tau, D_omega).
% All'interno del ciclo for questi due valori verranno reinizializzati in
% modo da poter prima stimare alpha. Successivamente verranno ridefiniti e
% stimati attraverso l'MLE.
tau_est = tau;
D_omega_est = D_omega;


for i = 1:length(gamma)
    g = gamma(i);

    % 1. Chirp analitico ritardato di tau
    v_1 = exp(-((n - tau).^2) / (2 * Tg^2));
    x_1 = a * v_1 .* cos((omega_0 + D_omega)*(n - tau) + g*(n - tau).^2 + phi) + w;

    % 2. Chirp di riferimento centrato in N/2
    v_2 = exp(-((n - N/2).^2) / (2 * Tg^2));
    x_2 = a * v_2 .* cos((omega_0 + D_omega)*(n - N/2) + g*(n-N/2).^2 + phi) + w;

    % 3. Interpolazione spline
    x_interpolated = spline(n, x_2, n - delta_tau);
        
    %Generazione matrice H(tau_est, D_omega_est)
    c_I = exp(-((n - tau_est).^2) / (2 * Tg^2)) .* cos((omega_0 + D_omega_est)*(n - tau_est) + g*(n - tau_est).^2);
    c_Q = exp(-((n - tau_est).^2) / (2 * Tg^2)) .* sin((omega_0 + D_omega_est)*(n - tau_est) + g*(n - tau_est).^2);
    H = [c_I , c_Q];

    alpha = [a * cos(phi), -a * sin(phi)].';

    % Possiamo stimare alpha assumendo tau_est e D_omega_est come costanti
    % e pari al loro valor medio
    tau_est = N/2;
    D_omega_est = 0;

    alpha_est_1 = (H.' * (C_ww\ H))\ (H.' * (C_ww\ x_1));
    err_1 = alpha_est_1 - alpha
    alpha_est_2 = (H.' * (C_ww\ H))\ (H.' * (C_ww\ x_interpolated));
    err_2 = alpha_est_2 - alpha

    % Dalla teoria possiamo definire la matrice di Proiezione ortogonale
    % P(tau_ D_omega)
%
    P = H * ((H.' * (C_ww \ H)) \ (H.' / C_ww));
    puttana = trace(P*x_1*x_1.');
end