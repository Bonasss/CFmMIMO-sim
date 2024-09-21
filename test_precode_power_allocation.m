clc;
clear;

% Set parameters
L = 4;  % Number of APs
K = 5;  % Number of UEs
N = 2;  % Number of antennas per AP
tau_c = 200; % Length of coherence block
tau_p = 10; % Length of pilot sequences
prelogFactor = (1-tau_p/tau_c);
rho_max = 200; % Total downlink transmit power per AP (mW)


% Randomly generate spatial correlation matrices B and R
B = randn(N, N, L, K) + 1i * randn(N, N, L, K);
R = randn(N, N, L, K) + 1i * randn(N, N, L, K);

% Generate DCC matrix D
D = randi([0, 1], L, K);  % Randomly generate 0 or 1

% Generate pilot indices for each UE
pilotIndex = randi([1, K], K, 1);  % Randomly assign pilot indices

% Randomly generate channel gains (in dB)
gain = randn(L, K) * 10;

% MR precoding function (uplink)
[signal_MR, interf_MR, cont_MR] = MR_precoding_uplink(L, K, B, R, D, pilotIndex, gain,rho_max);

% MR precoding function (downlink)
% [signal_MR, interf_MR, cont_MR] = MR_precoding_downlink(L, K, B, R, D, pilotIndex, gain,rho_max);


SE_MR = prelogFactor*real(log2(1+(abs(signal_MR).^2) ./ (interf_MR + sum(abs(cont_MR).^2,2) - abs(signal_MR).^2 + 1)));

% Display results
disp('Signal Power received by each UE:');
disp(signal_MR);

disp('Incoherent interference received by each UE:');
disp(interf_MR); 

disp('Coherent interference between UEs:');
disp(cont_MR); 

disp('SE:');
disp(SE_MR); 
