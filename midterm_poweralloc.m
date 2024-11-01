close all;
clear;
clc;

rng(42)
addpath("./functions/")

%% Define simulation setup

%Number of APs 
L = 64;

%Number of antennas per AP
N = 4;

%Number of UEs in the network
K = 16;

distanceVertical = 10;

%Length of coherence block
tau_c = 100;

%Length of pilot sequences
tau_p = 8;

prelogFactor = (1-tau_p/tau_c);

%% Propagation parameters

%Total uplink transmit power per UE (mW)
p = 100;

%Total downlink transmit power per AP (mW)
rho_tot = 200;

%Bandwidth
bw = 20e6;

%Noise figure (in dB)
noiseFigure = 7;

%Pathloss parameters for the model in (5.42)
alpha = 36.7;
constantTerm = -30.5;

%Standard deviation of the shadow fading in (5.43)
sigma_sf = 4;

%Size of the coverage area (as a square with wrap-around)
squareLength = 1000; %meter


% Generate scenario, APs on a grid, with network centric clusters and UE uniformly distributed in the area
[distances, APclusters, APx, APy,  UEx, UEy] = generateScenarioHardClusters(L, K, ...
    squareLength, distanceVertical);


[R, gainOverNoisedB] = channelModelingNorm(L,K, N, distances, bw, noiseFigure, ...
    alpha, constantTerm, sigma_sf, 0);

% Assign the UEs to the best AP in terms of gain (MASTER AP)
[UEclusters, D] = assignPredefinedClusters(gainOverNoisedB, APclusters);
[~, masterIdx] = assignMaster(L, K, gainOverNoisedB);

pilotIndexRand = (mod(1:K, tau_p) + 1).';
pilotIndexMinGain = pilotAssignment(K, db2pow(gainOverNoisedB), tau_p, masterIdx);


rho = powerAllocation(gainOverNoisedB, rho_tot, L, K, D);
%% Power allocation bar plot
gainOverNoiseLinear = db2pow(gainOverNoisedB);

energyAllocationMatrix = zeros(L, K);
gainMatrix = zeros(L, K);

for selectedAP = 1:L
    servedUEs = find(D(selectedAP, :) == 1);

    energyAllocationMatrix(selectedAP, servedUEs) = rho(selectedAP, servedUEs);

    gainMatrix(selectedAP, servedUEs) = gainOverNoiseLinear(selectedAP, servedUEs);
end

barData = energyAllocationMatrix; 
barData(barData == 0) = NaN; 

hBar = bar(1:L, barData, 'stacked', 'BarWidth', 1);
colors = jet(K);
for ue_idx = 1:K
hBar(ue_idx).FaceColor = 'flat'; 
hBar(ue_idx).CData = repmat(colors(ue_idx, :), L, 1); 
end
title('Power Assigned to Each UE for each AP');
xlabel('Access Point (AP)');
ylabel('Power (mW)');
xticks(1:L);
xticklabels(arrayfun(@(x) sprintf('%d', x), 1:L, 'UniformOutput', false));
xtickangle(90);
legend(arrayfun(@(x) sprintf('UE %d', x), 1:K, 'UniformOutput', false), 'Location', 'northeastoutside');
grid on;

for selectedAP = 1:L
    servedUEs = find(D(selectedAP, :) == 1);
    
    for ueIdx = 1:length(servedUEs)
        ue = servedUEs(ueIdx);
        height = barData(selectedAP, ue);
        
        if height > 0
            if ueIdx == 1
                midHeight = height / 2;
            else
                midHeight = sum(barData(selectedAP, servedUEs(1:ueIdx))) - height / 2;
            end
            
            text(selectedAP, midHeight, sprintf('%.1f', 1000*gainOverNoiseLinear(selectedAP, ue)), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Color', 'white', 'Rotation', 90);
        end
    end
end

legend(arrayfun(@(x) ['UE ' num2str(x)], 1:K, 'UniformOutput', false), 'Location', 'BestOutside');
grid on;