%%

clc
clear
close all
addpath("./functions/")
%% Scenario

% Parameter definition

rng(42)

squareLength = 1000;

numAP = 16;
numUE = 40;
numAntennas = 4;
verticalDistance = 10;

[distances,APclusters, APx, APy,  UEx, UEy] = generateScenarioHardClusters(numAP, numUE, ...
    squareLength, verticalDistance);

%% Channel modeling

tau_p = 8; % Length of pilot sequences

% Channel modeling
[~, betas, ~] = channelModeling(...
    numAP, numUE, numAntennas, distances);
B = zeros(numAntennas, numAntennas, numAP, numUE);

% Assign the UEs to the cluster of the AP with the max gain wrt to them
[UEclusters, clustMat] = assignPredefinedClusters(betas, APclusters);

% Assign master AP
[masterGain, masterIdx] = assignMaster(numAP, numUE, betas);

pilotIndexRand = mod(1:numUE, tau_p) + 1;
pilotIndexMinGain = pilotAssignment(numUE, db2pow(betas), tau_p, masterIdx);

%% Plots

niceplot

% Scenario plot
plotScenario(APx, APy, UEx, UEy, APclusters, UEclusters, squareLength, masterIdx, pilotIndexRand)
%title("Random pilot assignment")
plotScenario(APx, APy, UEx, UEy, APclusters, UEclusters, squareLength, masterIdx, pilotIndexMinGain)
%title("Min Interference assignment")