%% Vannucci Luca 300808 - HW1 - Time-Delay and Frequency-Shift Estimation with CRB
clc; close all;

projectRoot = currentProject().RootFolder;
useCache    = true; % FALSE: re-run MonteCarlo simulations | TRUE: MonteCarlo results already saved in cache

% 1) Load configuration
cfgFile    = fullfile(projectRoot, 'config', 'config_report.json');
parameters = jsondecode(fileread(cfgFile));

% 2) Kernel execution (if MonteCarlo simulation results are already saved in cache, it is avoided the repetition of the analysis) 
cacheDir  = fullfile(projectRoot, 'output');  %file path of output folder
cacheFile = fullfile(cacheDir, 'cache_hw1_1.mat');

if useCache && isfile(cacheFile)  %MonteCarlo sim actually stored in cache && useCache = true
    fprintf('Loading cached results from %s...\n', cacheFile);
    loaded  = load(cacheFile, 'results');
    results = loaded.results;
else %actually run MonteCarlo sim to create data to be visualized
    fprintf('Running Section 1 Monte Carlo simulations...\n');
    kernel1 = truncation.hw1_1Kernel(parameters);
    results = kernel1.run();

    if ~isfolder(cacheDir)%output folder creation (if it doesn't exists)
        mkdir(cacheDir);
    end
    save(cacheFile, 'results', 'parameters'); %saved 'results' and 'parameters' in cache file
    fprintf('Results cached to %s.\n', cacheFile);
end
 
% 3) Visualization
%---- print of command window
ar1 = results.CorrelatedNoise;
fprintf('\n--- 1.1 Warm-up length rule (epsilon = %.1e, L = %d) ---\n', ...
    ar1.epsilon, ar1.L);
for ir = 1:numel(ar1.rhoValues)
    fprintf('rho = %.2f -> N0_ideal (exact) = %3d \n', ...
        ar1.rhoValues(ir), ar1.N0Ideal(ir));
end

splk = results.truncationEffects.SpectralLeakage;
fprintf('\n--- 1.2b Minimum K for OBR <= %d dB ---\n', splk.threshold_dB);
for i = 1 : numel(splk.BValues)
    fprintf('B = %.3g*pi -> K_min = %d\n', splk.BOverPi(i), splk.K_min(i));
end

%---- plots 
figDir = fullfile(projectRoot, 'figures');
viz.hw1Plots(results);
%viz.hw1Plots(results, SaveDir=figDir, Prefix="HW1"); %optional vector export
