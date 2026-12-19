% 1.1 Correlated noise by truncated AR filtering

rho_values = [0, 0.5, 0.9, 0.99];         %AR(1) filter parameter
N0_values  = [0 5 10 20 50 100 200].';    %warm-up length
N_values   = linspace(20, 200, 10);       %number of valid samples
sigma_omega  = 1;                             %power of noise w (normalized MSE)
sigma_u = 1;                              %power of white noise u
epsilon = 1e-4;                           %MSE value for finished transient

L = 20000;                                % number of Monte-Carlo simulations (-43dB)
%this way the variance floor due to Monte-Carlo simulation in below (-40dB)
%which is the epsilon

%Non-Bayesian MSE matrix (for any value of rho, N, N0)
MSE_mat = zeros(length(rho_values), length(N_values), length(N0_values));

for ir = 1:length(rho_values)
    rho = rho_values(ir);

    % Filter AR(1): w[n] - rho*w[n-1] = sqrt(1-rho^2)*sigma_w*u[n]
    a_ar = [1, -rho];
    b_ar = sqrt(1 - rho^2) * sigma_omega;

    for iN = 1:length(N_values)
        M = N_values(iN);

        Cww = (sigma_omega^2) * toeplitz(rho.^(0:(M-1))); %Ideal Covariance matrix

        for i0 = 1:length(N0_values)
            N0 = N0_values(i0);

            %white noise input of the filter
            u = sigma_u * randn(N0 + M, L); %L realizations in parallel for Monte-Carlo

            %colored noise (white noise in AR(1) IIR filter
            w = filter(b_ar, a_ar, u, [], 1);
            w = w(N0 + 1 : end, :); % discard N0 IIR filter warm-up samples

            % Sample Covariance
            C_hat = (w * w.') / L;

            MSE_mat(ir, iN, i0) = mean((C_hat - Cww).^2, 'all'); %scalar value
        end
    end
end


% Plot of MSE [dB] vs N0 for any rho value, with the varying of N
figure('Name', '1.1 - MSE vs Warm-up Length N0', 'Position', [100, 100, 1100, 750]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

colors = parula(length(N_values));

for ir = 1:length(rho_values)
    nexttile; hold on; grid on;

    for iN = 1:length(N_values)
        mse_curve = squeeze(MSE_mat(ir, iN, :));
        plot(N0_values, 10*log10(mse_curve), '-o', ...
            'Color', colors(iN, :), 'MarkerSize', 4, ...
            'DisplayName', sprintf('N = %d', N_values(iN)));
    end

    hold off;
    xlabel('Warm-up length N_0 [samples]');
    ylabel('MSE [dB]');
    title(sprintf('\\rho = %.2f  (L = %d)', rho_values(ir), L));
    ylim([-50 0]);

    if ir == length(rho_values)
        legend('Location', 'northeastoutside');
    end
end

%Computation of the N0 value to finish the transient
N0_ideal = zeros(size(rho_values));
for ir = 1:length(rho_values)
    rho = rho_values(ir);
    N0_ideal(ir) = ceil(log(1/epsilon) / (4 * (1 - abs(rho))));
    fprintf("rho = %.2f -> ideal N0  = %.2f samples\n", rho, N0_ideal(ir));
end
