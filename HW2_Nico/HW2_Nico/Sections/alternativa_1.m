%% Stima della fondamentale f0 via FFT e filtro passa-banda adattivo
N = length(a);
a_ac = a - mean(a);                     % rimuove la DC (gravità)
A_fft = abs(fft(a_ac, N));
freqs = (0:N-1).' * (Fs / N);

% Cerca il picco nella banda fisiologica della camminata [0.8, 3.0] Hz
mask = (freqs >= 0.8) & (freqs <= 3.0);
[~, idx_max] = max(A_fft(mask));
freqs_band = freqs(mask);
f0 = freqs_band(idx_max);

% Passa-banda centrato su f0 con margine per variazioni di ritmo
f_low  = max(0.3, 0.5 * f0);
f_high = min(Fs/2 - 1, 1.5 * f0);
[b_bp, a_bp] = butter(4, [f_low, f_high] / (Fs/2), 'bandpass');
a_filt = filtfilt(b_bp, a_bp, a_ac);

% Rilevamento passi con periodo refrattario adattivo (es. 60% del periodo medio)
min_step_time = 0.6 / f0;
[~, step_indices] = findpeaks(a_filt, ...
    'MinPeakDistance', round(min_step_time * Fs), ...
    'MinPeakProminence', 0.5 * std(a_filt));