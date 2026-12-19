% 1.2b
%find the values of K at which the out-of-band power is 40dB lower than the
%in-band one

% logarithmic grid to cover high values of K
K_grid  = unique(round(logspace(0.7, 4, 120))); % K values from 10^(0.7) to 10^(3.6) in logarithmic way

B_values = [pi/8, pi/2, 0.9*pi].';
OBR_dB = zeros(length(B_values), length(K_grid)); % Out-of-Band to In-Band Ratio [dB]
K_min_40dB = zeros(1, length(B_values)); %values of minimum K to get the wanted spectral leakage

for i = 1:length(B_values)
    B = B_values(i);

    for j = 1:length(K_grid)
        K = K_grid(j);
        k = -K:K;

        N_fft = max(8193, 2^nextpow2(64 * (2*K + 1))+1);
        omega = (-(N_fft-1)/2 : (N_fft-1)/2 ) * (2*pi / N_fft);
        in_band  = abs(omega) <= B;
        out_band = abs(omega) > B;

        %truncated filter impulse response PSD |H_K(e^{j*omega})|^2
        h_b = sin(B * k) ./ (pi * k);
        h_b(k == 0) = B / pi;
        H_sq = abs(fftshift(fft(h_b, N_fft))).^2;

        P_in  = sum(H_sq(in_band)); % In-Band Power
        P_out = sum(H_sq(out_band)); % Out-of-Band Power

        OBR_dB(i, j) = 10 * log10(P_out / P_in);
    end

    % Wanted K minimum value
    idx = find(OBR_dB(i, :) <= -40, 1, 'first');
    if ~isempty(idx) %check if idx is not empty
        K_min_40dB(i) = K_grid(idx);
    end
end

figure('Name', '1.2b - Spectral Error vs K', 'Position', [150, 150, 850, 500]);
hold on;
colors_b = lines(length(B_values));

for i = 1:length(B_values)
    semilogx(K_grid, OBR_dB(i, :), 'Color', colors_b(i, :), ...
        'DisplayName', sprintf('B = %.2f\\pi (K_{min} \\approx %d)', B_values(i)/pi, K_min_40dB(i)));
end

yline(-40, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Soglia -40 dB');
hold off;
grid on;
xlabel('Filter Length K (logarithminc scale)');
ylabel('Out-of-Band Power / In-Band Power [dB]');
title('Spectral Error (Out-of-Band Power Leakage) ');
legend('Location', 'southwest');


fprintf('--- minimum K to have out-of-band power at -40 dB ---\n');
for i = 1:length(B_values)
    fprintf('B = %.2f*pi  -->  K_min ≈ %d\n', B_values(i)/pi, K_min_40dB(i));
end
