%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Local Function MSE Estimator (Up-Down Chirp) %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [MSE_tau_an, MSE_D_omega_an, MSE_tau_int, MSE_D_omega_int] = run_mse_up_down(M, N, Tg, n, a_half, SNR_dB, rho, omega_0, g_up, K, exp_up, exp_down, N_fft, guard_bins)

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

