%% HOMEWORK #1 - Time-Delay and Frequency-Shift Estimation with CRB

% Leonardo Nico
% Signal Processing and Learning
% A.A. 2026/2027



% NOTA: bisogna sistemare ambiguity function. è possibile renderla una
% fuznione locale e implementarla anche nell'MLE. 

% NOTA: bisogna sistemare 2.4


clc; close all; clear;

addpath("Sections", "Utils");

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Some parameters to define a the beginning of the project

% For excercise 2
a = 1;
N = 256;
n = [0:N-1].';
Tg = 32;
omega_0 = pi/2;
gamma = [0, pi/2048, pi/512].';

tau = N/2-2 + 4*rand(1);
D_omega = -pi/64 + (pi/32)*rand(1);
phi = 2*pi*rand(1);
N =256;
SNR_dB = 25;
K_chosen = 20; % Final chosen interpolator length to get a maximum error of -40dB

%This parameter is used for MLE estimation
guard_bins_chosen = 2;
N_fft = 2048;



%% 1.1 Correlated noise by truncated AR filtering

sec_1_1;

%% 1.2 The eﬀect of the truncated ideal filter
% 1.2.a

sec_1_2_a;

%% 1.2b

sec_1_2_b;

%% 2 Delay and frequency estimation using a chirp as waveform

sec_2;

%% 2.1a

sec_2_1_a;

%% 2.2b

sec_2_2_b;

%% 2.2c

sec_2_2_c;

%% 2.2d

sec_2_2_d;

%% 2.3a 

sec_2_3_a;

%% 2.3b

sec_2_3_b;

%% 2.4

sec_2_4;


