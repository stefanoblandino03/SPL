%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Local Function MLE Estimator (Up-Down Chirp) %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [tau_hat, D_omega_hat, tau_coarse,  D_omega_coarse] = run_mle_up_down(x_up, x_down, exp_up, exp_down, tau_grid, N_fft, guard_bins)

% --- PASSO 1: COARSE SEARCH (Griglia in tau + FFT vettorizzata) ---

D_omega_step = (2*pi / N_fft);
D_omega_fft = (-N_fft/2 : N_fft/2 - 1).' * D_omega_step;

valid_mask = (D_omega_fft >= -pi/64 - (guard_bins * D_omega_step)) & ...
    (D_omega_fft <=  pi/64 + (guard_bins * D_omega_step));
D_omega_grid = D_omega_fft(valid_mask);

% De-chirping in parallelo per tutti i ritardi di tau_grid (matrice N x N_tau_coarse)
z_up  = x_up .* exp_up;
z_down = x_down .* exp_down;

% FFT lungo le colonne per entrambi i chirp
Z_up = fftshift(fft(z_up, N_fft, 1), 1);
Z_down = fftshift(fft(z_down, N_fft, 1), 1);

% Somma incoerente (moduli quadri) dovuta alle fasi indipendenti phi_1 e phi_2
A_coarse = abs(Z_up(valid_mask, :)).^2 + abs(Z_down(valid_mask, :)).^2;

% Ricerca massimo 2D senza ind2sub
[col_max, row_idx] = max(A_coarse, [], 1);
[~, c_max]         = max(col_max);
r_max              = row_idx(c_max);

tau_coarse     = tau_grid(c_max);
D_omega_coarse = D_omega_grid(r_max);

tau_hat     = tau_grid(c_max);
D_omega_hat = D_omega_grid(r_max);

% 2. Fine Search: vertice del paraboloide 2D su log(A_coarse)
% dato che per il chirp gaussiano ln∣A(τ,Δω)∣ è analiticamente un paraboloide esatto,
% estrarre il vertice dal blocchetto 3×3 attorno al massimo della FFT 

% Verifichiamo che il massimo discreto non sia ai bordi della matrice
% A_coarse, perché ho bisogno che il picco abbia un campione "prima" e uno "dopo" 
if r_max > 1 && r_max < size(A_coarse, 1) && c_max > 1 && c_max < size(A_coarse, 2)
    Z = log(A_coarse(r_max-1:r_max+1, c_max-1:c_max+1) + eps);

    g_t  = 0.5 * (Z(2,3) - Z(2,1));
    g_w  = 0.5 * (Z(3,2) - Z(1,2));
    h_tt = Z(2,3) - 2*Z(2,2) + Z(2,1);
    h_ww = Z(3,2) - 2*Z(2,2) + Z(1,2);
    h_tw = 0.25 * (Z(3,3) - Z(3,1) - Z(1,3) + Z(1,1));

    det_H = h_tt * h_ww - h_tw^2;
    if h_tt < 0 && det_H > 0
        % Inversa 2x2 esplicita (evita anche l'overhead del backslash su 2x2)
        d_t = -( h_ww * g_t - h_tw * g_w) / det_H;
        d_w = -(-h_tw * g_t + h_tt * g_w) / det_H;

        if abs(d_t) <= 2 && abs(d_w) <= 2
            tau_hat     = tau_hat     + d_t * tau_step;
            D_omega_hat = D_omega_hat + d_w * D_omega_step;
        end
    end
else
    % Fallback 1D se un outlier cade sul bordo: raffina almeno l'asse con 3 punti validi
    if c_max > 1 && c_max < size(A_coarse, 2)
        z_t  = log(A_coarse(r_max, c_max-1:c_max+1) + eps);
        h_tt = z_t(3) - 2*z_t(2) + z_t(1);
        if h_tt < 0
            d_t = -0.5 * (z_t(3) - z_t(1)) / h_tt;
            if abs(d_t) <= 1
                tau_hat = tau_hat + d_t * tau_step;
            end
        end
    end
    if r_max > 1 && r_max < size(A_coarse, 1)
        z_w  = log(A_coarse(r_max-1:r_max+1, c_max) + eps);
        h_ww = z_w(3) - 2*z_w(2) + z_w(1);
        if h_ww < 0
            d_w = -0.5 * (z_w(3) - z_w(1)) / h_ww;
            if abs(d_w) <= 1
                D_omega_hat = D_omega_hat + d_w * D_omega_step;
            end
        end
    end 
end
end