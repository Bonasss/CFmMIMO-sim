clc
clear
close all
addpath("./functions/")
%% Scenario

% Parameter definition


squareLength = 1000;

numAP = 36;
numUE = 16;
numAntennas = 4;
APsPerCluster = 3;
verticalDistance = 10;


[distances, APx, APy, UEx, UEy] = generateScenario(numAP, numUE, ...
    squareLength, verticalDistance);

%% Channel modeling

tau_p = 4; % Length of pilot sequences

% Channel modeling
[~, betas, ~] = channelModeling(...
    numAP, numUE, numAntennas, distances);
B = zeros(numAntennas, numAntennas, numAP, numUE);

% Dynamic clustering based on best gains

[masterGain, masterIdx] = assignMaster(numAP, numUE, betas);
pilotIndexRand = (mod(1:numUE, tau_p) + 1).';
pilotIndex1 = pilotAssignment(numUE, db2pow(betas), tau_p, masterIdx);
D1 = dynamicClusterAssignment(betas, numAP, numUE, APsPerCluster, pilotIndex1);
ueindexdcc_new = 1:numUE
disp(masterIdx)

% Assign master AP
[masterGain, masterIdx] = assignMaster(numAP, numUE, betas);
pilotIndex = pilotAssignment(numUE, db2pow(betas), tau_p, masterIdx);
D2 = dynamicClustering_withoutLB(betas, numAP, numUE, APsPerCluster);
ueindexdcc_withoutlb = 1:numUE
disp(masterIdx)

niceplot;
plotScenario1(APx, APy, UEx, UEy, D1, 1:numUE, squareLength, masterIdx, pilotIndex)
legend('show', 'Location', 'Best');
title('AP-UE Connections (DCC_new and Pilot Assignment Method (Greedy))', 'FontWeight', 'bold', 'FontSize', 12);
xlabel('X Coordinate (meters)', 'FontWeight', 'bold');
ylabel('Y Coordinate (meters)', 'FontWeight', 'bold');
xlim([0, squareLength]);
ylim([0, squareLength]);
grid on;
hold off;
plotScenario1(APx, APy, UEx, UEy, D2, 1:numUE, squareLength, masterIdx, pilotIndex)

% Legend and Labels
legend('show', 'Location', 'Best');
title('AP-UE Connections (DCC Pilot Assignment Method (Greedy))', 'FontWeight', 'bold', 'FontSize', 12);
xlabel('X Coordinate (meters)', 'FontWeight', 'bold');
ylabel('Y Coordinate (meters)', 'FontWeight', 'bold');
xlim([0, squareLength]);
ylim([0, squareLength]);
grid on;
hold off;
