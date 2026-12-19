%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Local Function Delayed Chirp Generation %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% This function generates the delayed chirp both by using the analytic
% function and by the fractional-delay interpolator

function [x_an, x_int] = chirp_generate(tau, n, a, Tg, omega_0, D_omega, g, phi, K, N)

% Decomposition of tau in integer and fractional part for fractional delay
% interpolation
tau_int  = round(tau);
tau_frac = tau - tau_int;

% Analytic Chirp Signal 
u_an = n - tau;
x_an = a * exp(-(u_an.^2) / (2*Tg^2)) .* cos((omega_0 + D_omega)*u_an + g*(u_an.^2) + phi);

n_ext = (-K : N-1+K).'; % Extended axis to avoid edge transients
u_int = n_ext - tau_int;

% Integer-delayed chirp
x_int_ext = a * exp(-(u_int.^2) / (2*Tg^2)) .* cos((omega_0 + D_omega)*u_int + g*(u_int.^2) + phi);

% Fractional delay filter impulse response: h[k] = sinc(k - tau_frac)
k_grid   = (-K:K).';
arg = k_grid - tau_frac;
h_fd = sin(pi * arg) ./ (pi * arg);
h_fd(arg == 0) = 1; % Avoid NaN

% Fractional Delay Interpolation
x_int = filter(h_fd, 1, x_int_ext);
x_int = x_int(2*K + 1 : 2*K + N);
end