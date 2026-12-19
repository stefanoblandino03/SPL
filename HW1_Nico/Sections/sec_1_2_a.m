% 1.2.a 

B_values = [pi/8, pi/2, 0.9*pi];
K_values = [5, 10, 20, 50];
sigma_s  = 1;        % signal power
N        = 512;      % s[n] length
L        = 500;      % Variance Reduction (periodogram averaging)

N_fft = 1025; % odd number for symmetric frequency axis around 0
omega = (-(N_fft-1)/2 : (N_fft-1)/2) * (2*pi / N_fft); % frequency axis 

% Plots creation: 3 rows , 2 columns (Linear | dB)
figure('Name', 'PSD Estimation (Linear vs dB)', 'Position', [100, 100, 1300, 800]);
tiledlayout(length(B_values), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
colors = lines(length(K_values));

for i = 1:length(B_values)
    B = B_values(i);

    % Create left (Linear) and right (dB) axes for the current row
    ax_lin = nexttile; hold(ax_lin, 'on');
    ax_dB  = nexttile; hold(ax_dB,  'on');

    % Input white noise variance
    sigma_u2 = (sigma_s^2) * (pi / B);

    % Ideal PSD
    PSD_ideal = zeros(size(omega));
    PSD_ideal(abs(omega) <= B) = sigma_u2;

    plot(ax_lin, omega, PSD_ideal, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Ideal PSD');
    plot(ax_dB,  omega, 10*log10(PSD_ideal + eps), 'k--', 'LineWidth', 1.5, 'DisplayName', 'Ideal PSD');

    for j = 1:length(K_values)
        K = K_values(j);
        k = -K:K;

        % Truncated impulse response of the filter
        h_b = sin(B * k) ./ (pi * k);
        h_b(k == 0) = B / pi;

        % L realizations in parallel + discard 2K transient samples
        u = sqrt(sigma_u2) * randn(N + 2*K, L);
        s = filter(h_b, 1, u, [], 1);
        s = s(2*K + 1 : end, :);

        % Averaged periodogram over L realizations
        S_fft   = fftshift(fft(s, N_fft, 1), 1);
        PSD_est = mean((abs(S_fft).^2) / N, 2);

        % Plot on both axes
        plot(ax_lin, omega, PSD_est, 'Color', colors(j, :), 'LineWidth', 1.2, ...
            'DisplayName', sprintf('K = %d', K));
        plot(ax_dB,  omega, 10*log10(PSD_est), 'Color', colors(j, :), 'LineWidth', 1.2, ...
            'DisplayName', sprintf('K = %d', K));
    end

    hold(ax_lin, 'off');
    hold(ax_dB,  'off');

    % Formatting Left Column (Linear Scale)
    xlim(ax_lin, [-pi, pi]);
    ylim(ax_lin, [0, sigma_u2 + 1]);
    grid(ax_lin, 'on');
    ylabel(ax_lin, 'PSD [linear]');
    title(ax_lin, sprintf('Linear Scale (B = %.2f\\pi, L = %d)', B/pi, L));

    % Formatting Right Column (dB Scale)
    xlim(ax_dB, [-pi, pi]);
    ylim(ax_dB, [-60, 15]);
    grid(ax_dB, 'on');
    ylabel(ax_dB, 'PSD [dB]');
    title(ax_dB, sprintf('dB Scale (B = %.2f\\pi, L = %d)', B/pi, L));
    legend(ax_dB, 'Location', 'northeastoutside'); % One legend per row on the right

    % X-axis label only on the bottom row
    if i == length(B_values)
        xlabel(ax_lin, '\omega [rad/sample]');
        xlabel(ax_dB,  '\omega [rad/sample]');
    end
end
% some oscillations are present and the BW is not a rectangle in the
% truncated case as expected (the signal BW is bigger than the ideal case
% as expected)
