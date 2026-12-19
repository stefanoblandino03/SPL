% 2.1.a Ambiguity Function


% 1) Vettore tempi discreti n (colonna N x 1) e griglia tau fitta (riga 1 x N_tau)
n        = (1 : N).';
step_tau = 0.25;                   % Passo sub-campione (usa 0.1 per ancora più dettaglio)
tau_grid = (1 : step_tau : N);     % Stesso intervallo [1, N] di n
N_tau    = length(tau_grid);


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

    [A_an_dB, A_int_dB] = run_ambiguity(x_an, x_int, n, omega_0, Tg, tau_grid, g, N_fft, valid_mask);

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
