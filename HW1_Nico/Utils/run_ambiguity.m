
% NOTA: l'AF in dB è calcolato con 20*log(...), perché non è una potenza
% checka che sia corretto

function [A_an_dB, A_int_dB, module_an, module_int] = run_ambiguity(x_an, x_int, n, omega_0, Tg, tau_grid, g, N_fft, valid_mask)

n = n(:);
tau_grid = tau_grid(:).';

% Template analitico complesso (N x N_tau) valutato ai ritardi frazionari tau_grid
u = n - tau_grid;
exp_mat = exp(-(u.^2) / (2 * Tg^2) - 1j * (omega_0 * u + g * (u.^2)));

% FFT lungo le colonne (dimensione 1)
Z_an  = fftshift(fft(x_an  .* exp_mat, N_fft, 1), 1);
Z_int = fftshift(fft(x_int .* exp_mat, N_fft, 1), 1);

module_an  = abs(Z_an(valid_mask, :));
module_int = abs(Z_int(valid_mask, :));

% Normalizzazione in dB rispetto al massimo analitico
massimo  = max(module_an(:));
A_an_dB  = 20*log10(module_an  / massimo + eps);
A_int_dB = 20*log10(module_int / massimo + eps);

end