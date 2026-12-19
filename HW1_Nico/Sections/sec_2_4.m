%% 2.4 Two echoes and resolution

rho_local = 0;
SNR_dB_local = 20;
SNR_lin_local = 10^(SNR_dB_local / 10);

% In questo esercizio le fasi dei quattro chirp sono considerate
% indipendenti tra di loro
phi_up_1  = 2*pi * rand(1);
phi_down_1  = 2*pi * rand(1);
phi_up_2  = 2*pi * rand(1);
phi_down_2  = 2*pi * rand(1);

a_half = a / sqrt(2);

Ev = sum(exp(-(n - N/2).^2 / Tg^2)); 

K = K_chosen;
guard_bins = guard_bins_chosen;

% In questo caso ho assunto che potessero variare di un decimo rispetto
% alla varianza di tau e D_omega, parametro del tutto arbitrario
d_t = 0.1 * (4^2)/12 * rand(1); 
d_w =  0.1 * ((pi/32)^2)/12 * rand(1);

tau_1 = tau;
tau_2 = tau_1 + d_t;
D_omega_1 = D_omega;
D_omega_2 = D_omega_1 + d_w;

w = noise_generate(a, SNR_dB_local, rho_local, 2*N);

for i = 1 : length(gamma)

    g_up =  gamma(i);
    g_down = -g_up;

    tau_grid = (N/2 - 10 : 0.5 : N/2 + 10);
    u = n - tau_grid;
    exp_up = exp(-u.^2/(2*Tg^2) - 1j*(omega_0*u + g_up*u.^2));
    exp_down = exp(-u.^2/(2*Tg^2) - 1j*(omega_0*u + g_down*u.^2));


    [x_an_up_1, x_int_up_1] = chirp_generate(tau_1, n, a_half, Tg, omega_0, D_omega_1, g_up, phi_up_1, K, N);
    [x_an_down_1, x_int_down_1] = chirp_generate(tau_1, n, a_half, Tg, omega_0, D_omega_1, g_down, phi_down_1, K, N);


    [x_an_up_2, x_int_up_2] = chirp_generate(tau_2, n, a_half, Tg, omega_0, D_omega_2, g_up, phi_up_2, K, N);
    [x_an_down_2, x_int_down_2] = chirp_generate(tau_2, n, a_half, Tg, omega_0, D_omega_2, g_down, phi_down_2, K, N);

    x_an_up = x_an_up_1 + x_an_up_2 + w(1:N);
    x_an_down = x_an_down_1 + x_an_down_2 + w(N+1:2*N);
    x_int_up = x_int_up_1 + x_int_up_2 + w(1:N);
    x_int_down = x_int_down_1 + x_int_down_2 + w(N+1:2*N);

end 