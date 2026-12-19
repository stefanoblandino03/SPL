%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Local Function Noise Generation %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [w] = noise_generate(a, SNR_dB, rho, N)


sigma_omega = sqrt((a^2 / 2) / 10^(SNR_dB/10));

% N0 warm-up samples
epsilon = 1e-4;
if rho == 0
    N0 = 0;
else
    N0 = ceil(log(1/epsilon) / (2 * (1 - abs(rho))));
end

% Generazione di UNA singola realizzazione stazionaria di lunghezza N
a_ar = [1, -rho];                          % NON chiamarla 'a' per non sovrascrivere l'ampiezza!
b_ar = sqrt(1 - rho^2) * sigma_omega;

u = randn(N0 + N, 1);                      % 1 sola colonna, lunghezza N0 + N
w_fil = filter(b_ar, a_ar, u);            % filtraggio AR(1)
w = w_fil(N0 + 1 : end);     

end