% 2.2.d 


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
