%% HW 2

clc; clear; close all;


addpath('Sections', 'Utils');


%load("/Users/neaks/Documents/SPL/HW2_Nico/Data&Movie/HW2.1.mat")

%% Importazione e sincronizzazione dati da A_1.xlsx
xlsx_file = 'A_1.xlsx';
mat_file  = 'A_1.mat';

if isfile(mat_file)
    load(mat_file, 'A', 'G', 'timestep', 'Fs');
else
    % 1) Lettura dei fogli 'Accelerometer' e 'Gyroscope'
    acc_raw = readmatrix(xlsx_file, 'Sheet', 'Accelerometer');
    gyr_raw = readmatrix(xlsx_file, 'Sheet', 'Gyroscope');

    % 2) Asse temporale di riferimento (N x 1) e frequenza di campionamento
    timestep = acc_raw(:, 1);
    Fs       = 1 / mean(diff(timestep));   % ~100.03 Hz

    % 3) Accelerometro in formato 3 x N
    A = acc_raw(:, 2:4).';

    % 4) Sincronizzazione del Giroscopio su 'timestep' e formato 3 x N
    t_gyr  = gyr_raw(:, 1);
    G_sync = interp1(t_gyr, gyr_raw(:, 2:4), timestep, 'linear', 'extrap');
    G      = G_sync.';

    % 5) Salvataggio nel vero formato binario .mat per i run successivi
    save(mat_file, 'A', 'G', 'timestep', 'Fs');
end
%%
a_x = A(1, :);
a_y = A(2, :);
a_z = A(3, :);

% instantaneous acceleration used this way to be independent
% of how the sensor is oriented
a = sqrt(a_x.^2 + a_y.^2 + a_z.^2);


Fs = 1/(timestep(3) - timestep(2));

min_step_time = 0.35;



%% 1.a.1 Step Detection using accelerators

sec_1_a1;
%alternativa_1;


%% 1.a.2 Step Length Estimation (Weinberg Algorithm)

sec_1_a2;


%% 1.a.3 Heading Estimation using Gyroscope

sec_1_a3;

%% 1.a4 Relative position

sec_1_a4;