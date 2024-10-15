%% Scripts to test Master Allocation

clc
clear
close all
addpath("../functions/")
%% Scenario
% Parameter definition

rng(80)

squareLength = 1000;

numAP = 16;
numUE = 50;
numAntennas = 4;
verticalDistance = 10;

[distances, APclusters, APx, APy, UEx, UEy] = generateScenarioHardClusters(numAP, numUE, squareLength, verticalDistance);

%% Channel modeling

% Generate channel realizations
[R, h, gainDB, noiseVardbW, measuredGain] = channelModeling(...
    numAP, numUE, numAntennas, distances);

% Assign the UEs to the cluster of the AP with the max gain wrt to them
[UEclusters, clustMat] = assignPredefinedClusters(-measuredGain, APclusters);

% Assign master AP
[masterGain, masterIdx] = assignMaster(numAP, numUE, measuredGain);

plotScenario(APx, APy, UEx, UEy, APclusters, UEclusters, squareLength, masterIdx, masterGain)