classdef hw1_1Kernel < handle
    % hw1_1Kernel Engine for HW1 Section 1 (Signal generation by truncation)

    properties
        Config struct
    end

    properties (SetAccess = private) %none outside this code can modify the results
        Results struct = struct()
    end

    methods

        %validation of parameters loaded from .json
        function obj = hw1_1Kernel(parameters)
            arguments
                parameters (1,1) struct %scalar struct coming from .json file
            end
            obj.Config = parameters;
        end

        %Execution of 1.1 and 1.2
        function results = run(obj)
            arguments
                obj (1,1) truncation.hw1_1Kernel
            end
            
            correlatedNoise = obj.runAr1Study(); %1.1 execution
            hw1_1_2 = obj.truncationEffects(); %1.2 execution

            results = struct("CorrelatedNoise", correlatedNoise, ...
                             "truncationEffects", hw1_1_2 );

            obj.Results = results ;
        end

        %1.1 Correlated noise by truncated AR filtering
        function out = runAr1Study(obj)
            arguments
                obj (1,1) truncation.hw1_1Kernel
            end

            rng(obj.Config.rngSeed, 'twister'); %RNG seed fixed for reproducible Monte Carlo results

            c = obj.Config.correlatedNoise; %parameters for correlated noise generation
            rhoVals = c.rhoValues(:).';
            NVals   = c.NValues(:).';
            N0Vals  = c.N0Values(:).';
            L       = c.MonteCarloSim;
            sigma2w = c.sigma2w;

            nRho = numel(rhoVals);
            nN   = numel(NVals);
            nN0  = numel(N0Vals);

            % Non-Bayesian MSE matrix (for any value of rho, N, N0)
            mseMat = zeros(nRho, nN, nN0);

            for ir = 1:nRho
                rho = rhoVals(ir);

                for iN = 1:nN
                    N   = NVals(iN);
                    Cww = sigma2w * toeplitz(rho.^(0:(N-1))); % Ideal covariance matrix

                    for i0 = 1:nN0
                        N0 = N0Vals(i0);

                        % Generate L realizations for MonteCarlo simulations
                        w = obj.generateAr1Noise(rho, N, N0, L, sigma2w);

                        % Sample covariance over L realizations
                        C_hat = (w * w.') / L;

                        mseMat(ir, iN, i0) = mean((C_hat - Cww).^2, 'all');
                    end
                end
            end

            %Computation of the N0 value to finish the transient
            N0Ideal = zeros(size(rhoVals));
            for ir = 1:length(rhoVals)
                rho = rhoVals(ir);
                N0Ideal(ir) = ceil(log(1/c.epsilon) / (2 * (1 - abs(rho))));
                fprintf("rho = %.2f -> ideal N0  = %.4f samples\n", rho, N0Ideal(ir));
            end

            out = struct( ...
                'MSE_mat',       mseMat, ...
                'MSE_dB',        10 * log10(mseMat), ...
                'N0Ideal',      N0Ideal, ...
                'rhoValues',     rhoVals, ...
                'NValues',       NVals, ...
                'N0Values',      N0Vals, ...
                'sigma2w',       sigma2w, ...
                'epsilon',       c.epsilon, ...
                'L',             L);
        end

        %1.2 effect of the truncated ideal filter (1.2a & 1.2b)
        function out = truncationEffects(obj)
            
            arguments
                obj (1,1) truncation.hw1_1Kernel
            end

            psdOut     = obj.runPsdStudy();
            leakageOut = obj.runSpectralLeakageStudy();

            out = struct( ...
                'PsdStudy',        psdOut, ...
                'SpectralLeakage', leakageOut);
        end

        function out = runPsdStudy(obj)
            % 1.2a Averaged periodogram PSD vs ideal PSD for selected (B, K) pairs.
            arguments
                obj (1,1) truncation.hw1_1Kernel
            end

            tfCfg   = obj.Config.truncatedFilter; %parameters for 1.2
            BVals   = tfCfg.BValues(:).' * pi;
            c       = tfCfg.psdStudy; %parameters for 1.2a 
            KVals   = c.KValues(:).';
            sigma2s = c.sigma2s;        % signal power
            N       = c.N;              % s[n] length
            L       = c.L;              % Variance Reduction (periodogram averaging)
            Nfft    = c.Nfft;           % odd number for symmetric frequency axis around 0

            omega = (-(Nfft - 1)/2 : (Nfft - 1)/2) * (2 * pi / Nfft); %frequency axis

            nB = numel(BVals);
            nK = numel(KVals);

            %Initialization to store values for all B and K values
            sigma2uVals = zeros(1, nB);
            psdIdealMat = zeros(nB, Nfft);
            psdEstMat   = zeros(nB, nK, Nfft);

            for i = 1 : nB
                B = BVals(i);

                % Input white noise variance ensuring output power sigma2s
                sigma2u = sigma2s * (pi / B);
                sigma2uVals(i) = sigma2u;

                % Ideal flat PSD inside [-B, B]
                psdIdeal = zeros(1, Nfft);
                psdIdeal(abs(omega) <= B) = sigma2u;
                psdIdealMat(i, :) = psdIdeal;

                for j = 1 : nK
                    K = KVals(j);

                    % L realizations in parallel to lower variance of periodogram
                    s = obj.generateBandlimitedSignal(B, K, N, sigma2s, L);

                    % Averaged periodogram over L realizations
                    S_fft  = fftshift(fft(s, Nfft, 1), 1);
                    psdEst = mean((abs(S_fft).^2) / N, 2);

                    psdEstMat(i, j, :) = psdEst.';
                end
            end

            out = struct( ...
                'omega',       omega, ...
                'BValues',     BVals, ...
                'BOverPi',     tfCfg.BValues(:).', ...
                'KValues',     KVals, ...
                'sigma2s',     sigma2s, ...
                'sigma2u',     sigma2uVals, ...
                'N',           N, ...
                'L',           L, ...
                'Nfft',        Nfft, ...
                'PSD_ideal',   psdIdealMat, ...
                'PSD_est',     psdEstMat);
        end

        function out = runSpectralLeakageStudy(obj)
            % 1.2b Out-of-band to in-band power ratio (OBR) vs K on a log grid
            arguments
                obj (1,1) truncation.hw1_1Kernel
            end

            tfCfg = obj.Config.truncatedFilter;
            BVals = tfCfg.BValues(:).' * pi;
            c     = tfCfg.spectralLeakage;

            % logarithmic grid to cover high values of K: from 10^(0.7) to 10^(3.6) in logarithmic way
            KGrid = unique(round(logspace(c.kGridLogStart, c.kGridLogStop, c.kGridNumPoints)));  
            nB    = numel(BVals);
            nK    = numel(KGrid);

            obr_dB   = zeros(nB, nK);   % Out-of-Band to In-Band Ratio [dB]
            kMinVals = nan(1, nB);      %values of minimum K to get the wanted spectral leakage

            for i = 1 : nB
                B = BVals(i);

                for j = 1 : nK
                    K = KGrid(j);

                    % truncated sinc impulse response of the filter
                    h_b = obj.designTruncatedLowPass(B, K);

                    % Power-of-2 FFT for fast evaluation of |H_K(e^{j*omega})|^2
                    Nfft    = max(c.minNfft, 2^nextpow2(c.fftOversampling * (2*K + 1)));
                    omega   = (-Nfft/2 : Nfft/2 - 1) * (2 * pi / Nfft);
                    inBand  = abs(omega) <= B;
                    outBand = ~inBand;

                    H_sq = abs(fftshift(fft(h_b, Nfft))).^2;

                    P_in  = sum(H_sq(inBand));
                    P_out = sum(H_sq(outBand));

                    obr_dB(i, j) = 10 * log10(max(P_out, eps) / P_in);
                end

                % Wanted K minimum value
                idx = find(obr_dB(i, :) <= c.obrThreshold_dB, 1, 'first');
                if ~isempty(idx)%check if idx is not empty
                    kMinVals(i) = KGrid(idx);
                end
            end

            out = struct( ...
                'BValues',      BVals, ...
                'BOverPi',      tfCfg.BValues(:).', ...
                'K_grid',       KGrid, ...
                'OBR_dB',       obr_dB, ...
                'threshold_dB', c.obrThreshold_dB, ...
                'K_min',        kMinVals);
        end   
    end


    methods (Static) %so that can be called externally

        function w = generateAr1Noise(rho, N, N0, L, sigma2w)
            % generateAr1Noise Reusable atomic generator for L realizations
            % of an AR(1) Gaussian process discarding N0 warm-up samples.
            arguments
                rho     (1,1) double {mustBeGreaterThan(rho, -1), mustBeLessThan(rho, 1)}
                N       (1,1) double {mustBeInteger, mustBePositive}
                N0      (1,1) double {mustBeInteger, mustBeNonnegative}
                L       (1,1) double {mustBeInteger, mustBePositive} = 1
                sigma2w (1,1) double {mustBePositive} = 1
            end

            % AR(1) filter: w[n] - rho*w[n-1] = sqrt((1 - rho^2))*sigma_w * u[n]
            a = [1, -rho];
            b = sqrt((1 - rho^2) * sigma2w);

            u = randn(N0 + N, L);         % Unit-variance white Gaussian input (L realizations in parallel)
            w = filter(b, a, u, [], 1);   % Filter along columns (time axis)
            w = w(N0 + 1 : end, :);       % Discard transient
        end

        function h_b = designTruncatedLowPass(B, K)
            % designTruncatedLowPass Truncated ideal low-pass FIR impulse response
            % h_B[k] = (B/pi) * sinc(B*k/pi) for |k| <= K.
            arguments
                B (1,1) double {mustBeGreaterThan(B, 0), mustBeLessThan(B, 3.141592653589793)}
                K (1,1) double {mustBeInteger, mustBeNonnegative}
            end

            k   = -K : K;
            h_b = sin(B * k) ./ (pi * k);
            h_b(k == 0) = B / pi;
        end

        function s = generateBandlimitedSignal(B, K, N, sigma2s, L)
            % generateBandlimitedSignal Reusable generator for L realizations of
            % a band-limited Gaussian process (bandwidth B, power sigma2s),
            % discarding 2K transient samples of the truncated FIR filter.
            arguments
                B       (1,1) double {mustBeGreaterThan(B, 0), mustBeLessThan(B, 3.141592653589793)}
                K       (1,1) double {mustBeInteger, mustBeNonnegative}
                N       (1,1) double {mustBeInteger, mustBePositive}
                sigma2s (1,1) double {mustBePositive} = 1
                L       (1,1) double {mustBeInteger, mustBePositive} = 1
            end

            % Inside a Static method, call sibling static methods via class name
            h_b     = truncation.hw1_1Kernel.designTruncatedLowPass(B, K);
            sigma2u = sigma2s * (pi / B);

            u = sqrt(sigma2u) * randn(N + 2*K, L);
            s = filter(h_b, 1, u, [], 1);
            s = s(2*K + 1 : end, :);
        end
    end
end