% 2.3.b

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

    [MSE_tau_an_single(i), MSE_D_omega_an_single(i), MSE_tau_int_single(i), MSE_D_omega_int_single(i)] = run_mse(M, N, Tg, n, a, snr_db, rho_local, omega_0, g, K, exponential, N_fft, guard_bins);

    [MSE_tau_an_up_down(i), MSE_D_omega_an_up_down(i), MSE_tau_int_up_down(i), MSE_D_omega_int_up_down(i)] = run_mse_up_down(M, N, Tg, n, a_half, snr_db, rho_local, omega_0, g_up, K, exp_up, exp_down, N_fft, guard_bins);

end
