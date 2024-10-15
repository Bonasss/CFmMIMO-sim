%% 

clc
clear
close all
addpath("../functions/")
%% Scenario

% Parameter definition

rng(42)

squareLength = 1000;

numAP = 16;
numUE = 32;
numAntennas = 4;
verticalDistance = 10;

[distances,APclusters, APx, APy,  UEx, UEy] = generateScenarioHardClusters(numAP, numUE, ...
                                                                squareLength, verticalDistance);

%% Channel modeling

tau_c = 100; % Length of coherence block
tau_p = 16; % Length of pilot sequences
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

pilotIndex = pilotAssignment(numUE, R, db2pow(noiseVardbW), 8, masterIdx, 0.1, 10);

%% Plots

niceplot
plotScenario(APx, APy, UEx, UEy, APclusters, UEclusters, squareLength, masterIdx, masterGain)
for k = 1:numUE
    text(UEx(k)-8, UEy(k), int2str(pilotIndex(k)), "HorizontalAlignment", "right")
end