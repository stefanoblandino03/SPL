% 2.3.a 

% Dimension of the Ambiguity Function Matrix
N_tau = 4*N;
N_D_omega = 4*N;
valid_mask = (D_omega_fft >= -pi/2) & (D_omega_fft <= pi/2);

% number of samples for the filter
K = K_chosen;

% Griglie di ricerca per l'Ambiguity Function
tau_grid     = linspace(0 , N-1, N_tau).';           
valid_mask   = (D_omega_fft >= -pi/2) & (D_omega_fft <= pi/2);
D_omega_grid = D_omega_fft(valid_mask); 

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

    x_an_up = x_an_up + w(1:N);
    x_int_up = x_int_up + w(1:N);
    x_an_down = x_an_down + w(N+1:2*N);
    x_int_down = x_int_down + w(N+1:2*N);
    
    [~, ~, mod_an_up, mod_int_up] = run_ambiguity(x_an_up, x_int_up, n, omega_0, Tg, tau_grid, g_up, N_fft, valid_mask);
    [~, ~, mod_an_down, mod_int_down] = run_ambiguity(x_an_down, x_int_down, n, omega_0, Tg, tau_grid, g_down, N_fft, valid_mask);

    % sqrt(|chi_up|^2 + |chi_down|^2)
    mod_an_tot  = hypot(mod_an_up,  mod_an_down);
    mod_int_tot = hypot(mod_int_up, mod_int_down);

    % Conversione finale in dB rispetto al massimo analitico combinato
    massimo  = max(mod_an_tot(:));
    A_an_dB  = 20 * log10(mod_an_tot  / massimo + eps);
    A_int_dB = 20 * log10(mod_int_tot / massimo + eps);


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
