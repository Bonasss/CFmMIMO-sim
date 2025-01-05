%% Script for visualizing how DCC methods affect the scenario

clc
clear
close all
addpath("./functions/")
%% Scenario

% Parameter definition

rng(5)

squareLength = 1000;

numAP = 36;
numUE = 16;
numAntennas = 4;
verticalDistance = 10;
APsPerCluster = 3;

[distances, APx, APy,  UEx, UEy] = generateScenario(numAP, numUE, ...
    squareLength, verticalDistance);

%% Channel modeling

tau_p = 8; % Length of pilot sequences

% Channel modeling
[~, betas, ~] = channelModeling(...
    numAP, numUE, numAntennas, distances);
B = zeros(numAntennas, numAntennas, numAP, numUE);

% Assign the UEs to the cluster of the AP with the max gain wrt to them
% [UEclusters, clustMat] = assignPredefinedClusters(betas, APclusters);

% Dynamic clustering based on best gains
%[D, APclusters, UEclusters] = dynamicClusterAssignment(betas, numAP, numUE, APx, APy, UEx, UEy);
clustMat = dynamicClustering(betas, numAP, numUE, APsPerCluster);


% Assign master AP
[masterGain, masterIdx] = assignMaster(numAP, numUE, betas);

pilotIndex = pilotAssignment(numUE, db2pow(betas), tau_p, masterIdx);

%% Plots

niceplot

% Scenario plot
%plotScenario(APx, APy, UEx, UEy, APclusters, UEclusters, squareLength, masterIdx, pilotIndex);
plotScenario1(APx, APy, UEx, UEy, clustMat, 1:numUE, squareLength, masterIdx, pilotIndex)
%title("Random pilot assignment")
% devPlotScenario(APx, APy, UEx, UEy, APclusters, UEclusters, squareLength, masterIdx, pilotIndex)
%title("Min Interference assignment")