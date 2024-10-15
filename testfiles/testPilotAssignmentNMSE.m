%% 

clc
clear
close all
addpath("../functions/")
%% Scenario

% Parameter definition

rng(80)

squareLength = 1000;

numAP = 16;
numUE = 24;
numAntennas = 4;
verticalDistance = 10;

[distances,APclusters, APx, APy,  UEx, UEy] = generateScenarioHardClusters(numAP, numUE, ...
                                                                squareLength, verticalDistance);

%% Channel modeling

tau_c = 100; % Length of coherence block
tau_p = numUE; % Length of pilot sequences

prelogFactor = (1-tau_p/tau_c);
rho_max = 200; % Total downlink transmit power per AP (mW)
bw = 20e6; % Bandwidth in Hz
noiseFigure = 7; % Noise figure in dB
alpha = 36.7; % Path loss exponent
constantTerm = -30.5; % Constant term in path loss model
sigma_sf = 4; % Shadow fading standard deviation
ASD_varphi = deg2rad(1);
ASD_theta = deg2rad(1);
antennaSpacing = 1/2;

% pilotIndex = randi([1, tau_p], num_UE, 1);  % Randomly assign pilot indices

% Channel modeling
[R, h,~, noiseVardbW, measuredGain] = channelModeling(...
    numAP, numUE, numAntennas, distances);
B = zeros(numAntennas, numAntennas, numAP, numUE);

% Assign the UEs to the cluster of the AP with the max gain wrt to them
[UEclusters, clustMat] = assignPredefinedClusters(measuredGain, APclusters);

% Assign master AP
[masterGain, masterIdx] = assignMaster(numAP, numUE, measuredGain);

% Pilot assignment
taup2 = 8;
pilotIndex1 = mod(1:numUE, taup2);
pilotIndex2 = mod(1:numUE, tau_p);

% Channel estimate
etas = logspace(-6, 2);
thNMSEs = zeros(length(etas), numAP, numUE);
thContNMSEs = zeros(length(etas), numAP, numUE);
thAssNMSEs = zeros(length(etas), numAP, numUE);

for eta = etas

    pilotIndex3 = pilotAssignment(numUE, R, db2pow(noiseVardbW), taup2, masterIdx, eta, 20);

    [~, ~, ~, hhat1, NMSEs1] = estimateAllChannels(numAP, numUE, numAntennas, R, h, ...
                                              taup2, pilotIndex1, eta, noiseVardbW);
    [~, ~, ~, hhat2, NMSEs2] = estimateAllChannels(numAP, numUE, numAntennas, R, h, ...
                                              tau_p, pilotIndex2, eta, noiseVardbW);
    [~, ~, ~, hhat3, NMSEs3] = estimateAllChannels(numAP, numUE, numAntennas, R, h, ...
                                              taup2, pilotIndex3, eta, noiseVardbW);
    thContNMSEs(etas == eta, :, :) = NMSEs1;
    thNMSEs(etas == eta, :, :) = NMSEs2;
    thAssNMSEs(etas == eta, :, :) = NMSEs3;

end

%% Plots

niceplot

figure
set(0, 'DefaultLineLineWidth', 1.2);
semilogx(etas, mean(thNMSEs, [2 3]), "DisplayName", "$K = \tau_p$")
hold on
semilogx(etas, mean(thContNMSEs, [2 3]), ...
    "DisplayName", sprintf("$K = %.0f\\tau_p$ random", numUE/taup2))
plot(etas, mean(thAssNMSEs, [2 3]), 'k--', ...
    "DisplayName", sprintf("$K = %.0f\\tau_p$ min interf.", numUE/taup2))
xlabel("UE power [W]")
ylabel("NMSE")
legend()
grid on