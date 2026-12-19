% 2.2b MLE

% The point 2.2.a is explained in the report

% number of samples for the filter
K = K_chosen; 
guard_bins = guard_bins_chosen;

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