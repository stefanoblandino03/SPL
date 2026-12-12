%% 1.a.2 Step Length Estimation (Weinberg Algorithm)

% 1) Filtro passa-basso del 4° ordine a 3 Hz (senza ritardo di fase)
fc = 3; 
[b, a_filt] = butter(4, fc / (Fs/2), 'low');
a_tilde = filtfilt(b, a_filt, a);


% 2) Calcolo della lunghezza per ogni passo
K = 0.45; % Costante empirica (vedi nota sotto per la calibrazione)
step_lengths = zeros(num_steps - 1, 1); 

for k = 1 : (num_steps - 1)
    idx_start = step_indices(k);
    idx_end   = step_indices(k + 1);

    a_max = max(a_tilde(idx_start:idx_end));
    a_min = min(a_tilde(idx_start:idx_end));

    step_lengths(k) = K * (a_max - a_min)^(1/4);
end

fprintf('Lunghezza media del passo: %.2f m\n', mean(step_lengths));
fprintf('Distanza totale stimata: %.2f m\n', sum(step_lengths));

% plot passi steplenght
figure;
plot(step_lengths, '-o', 'LineWidth', 1.2);
grid on;
xlabel('Numero del passo');
ylabel('Lunghezza del passo (m)');
title('Lunghezza stimata di ogni passo');