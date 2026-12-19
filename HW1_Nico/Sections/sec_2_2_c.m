% 2.2.c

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
