%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Local Function MSE Estimator %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [MSE_tau_an, MSE_D_omega_an, MSE_tau_int, MSE_D_omega_int] = run_mse(M, N, Tg, n, a, SNR_dB, rho, omega_0, g, K, exponential, N_fft, guard_bins)

err_tau_an      = zeros(M, 1);
err_D_omega_an  = zeros(M, 1);
err_tau_int     = zeros(M, 1);
err_D_omega_int = zeros(M, 1);

for m = 1:M

    % For every realization I evaluate the new parameters
    tau_m     = N/2 - 2 + 4 * rand(1);
    D_omega_m = -pi/64 + (pi/32) * rand(1);
    phi_m     = 2 * pi * rand(1);

    w_m = noise_generate(a, SNR_dB, rho, N);

    [x_an, x_int] = chirp_generate(tau_m, n, a, Tg, omega_0, D_omega_m, g, phi_m, K, N);

    x_an  = x_an  + w_m;
    x_int = x_int + w_m;

    % MLE Estimation
    [tau_hat_an,  D_omega_hat_an]  = run_mle(x_an, exponential,  n, N_fft, Tg, omega_0, g, guard_bins);
    [tau_hat_int, D_omega_hat_int] = run_mle(x_int, exponential , n, N_fft, Tg, omega_0, g, guard_bins);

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