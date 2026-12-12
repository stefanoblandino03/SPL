% 1.a.1 Step Detection using an accelerometer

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

% Questa parte la rimuoviamo ma calcola i picchi se vogliamo
% Rilevamento passi con periodo refrattario adattivo (es. 60% del periodo medio)
%min_step_time = 0.6 / f0;
%[~, step_indices] = findpeaks(a_filt, ...
%    'MinPeakDistance', round(min_step_time * Fs), ...
%    'MinPeakProminence', 0.5 * std(a_filt));

% Da qua calcoliamo la media di a_filt invece di a

% local acceleration variance over a window of samples
w = round(0.1* Fs); %0.15 * Fs in HW.2.mat file
window_length = 2*w+1; %for the moving variance

a_mean = movmean(a_filt,window_length); %local mean of the acceleration
sigma2a = movvar(a_filt,window_length); %local variance of the acceleration
sigma_a = sqrt(sigma2a); %[m/s^2]

%plot of the standard deviation of the moving acceleration to graphically
%select the thresholds
figure()
plot(timestep,sigma_a)
grid on

%Adaptive Thresholding
T_high = 0.82 * mean(sigma_a);
T_low  = 0.72 * mean(sigma_a);
Thresholds = [T_high T_low].';  % [2.5 1.9] for the HW.2.1.mat file data

%Thresholding for swing phase (fase di oscillazione nel passo)
B1 = zeros(size(sigma_a));
B1(sigma_a > Thresholds(1)) = Thresholds(1);

%Thresholding for stance phase (fase di appoggio nel passo)
B2 = zeros(size(sigma_a));
B2(sigma_a <  Thresholds(2)) =  Thresholds(2);

step_indices = []; %samples where the step happens

%Step detections when swing phase ends and stance phase starts
for i = 2 : (length(sigma_a) - w)

    cond1 = (B1(i-1) > B1(i)); %transition from high to low acceleration
    cond2 = (max(B2(i : i+w)) == Thresholds(2));%at least one low acceleration detection in a window of size w ahead of current sample
    cond3 = isempty(step_indices) || (timestep(i) - timestep(step_indices(end)) > min_step_time); %minimum distance between 2 steps

    if cond1 && cond2 && cond3
        step_indices = [step_indices; i];
    end

end

num_steps = length(step_indices);
fprintf('Number of steps: %d\n', num_steps);

figure()
plot(timestep, sigma_a, 'g'); hold on;
plot(timestep, B1, 'k');
plot(timestep, B2, 'r');
plot(timestep(step_indices), zeros(size(step_indices)), 'ro', 'MarkerFaceColor', 'r');
legend('\sigma_a', 'B_1', 'B_2', 'Steps');
xlabel('Time [s]');
ylabel('Acceleration [m/s^2]');
title(['Step Detection - Total Steps: ', num2str(num_steps)]);
grid on;
