%% Cell-Free Massive MIMO with Dynamic Clustering and Spectral Efficiency Analysis

close all;
clear;
clc;

rng(42)
addpath("./functions/")

%% Define simulation setup

% Number of Monte-Carlo setups
nbrOfSetups = 50;

% Number of channel realizations per setup
nbrOfRealizations =100;

% Number of APs 
L = 49;

% Number of antennas per AP
N = 4;

% Number of UEs in the network
K = 36;

distanceVertical = 10;

% Length of coherence block
tau_c = 100;

% Length of pilot sequences
tau_p = 8;

prelogFactor = (1 - tau_p / tau_c);

%% Propagation parameters

% Total uplink transmit power per UE (mW)
p = 100;

% Total downlink transmit power per AP (mW)
rho_tot = 200;

% Bandwidth
bw = 20e6;

% Noise figure (in dB)
noiseFigure = 7;

% Pathloss parameters for the model in (5.42)
alpha = 36.7;
constantTerm = -30.5;

% Standard deviation of the shadow fading in (5.43)
sigma_sf = 4;

% Size of the coverage area (as a square with wrap-around)
squareLength = 1000; % meter

% Parameter for DCC
N0 = -174 + 10 * log10(bw) + noiseFigure;
APsPerCluster = 4;
maxLoadPerAP = 5;

% Preallocate results
SEs_LMMSE_DCC_LB = zeros(K, nbrOfSetups);

tic
for n = 1:nbrOfSetups
    
    % Display simulation progress
    clc
    disp(['Setup ' num2str(n) ' out of ' num2str(nbrOfSetups)]);

    % Generate scenario, APs on a grid, with network-centric clusters and UE uniformly distributed in the area
    [distances, APclusters, APx, APy, UEx, UEy] = generateScenarioHardClusters(L, K, squareLength, distanceVertical);

    [R, gainOverNoisedB] = channelModelingNorm(L, K, N, distances, bw, noiseFigure, alpha, constantTerm, sigma_sf, 0);
    
    % Dynamic Cluster Assignment with Local Minimum Interference
    D_DCC_LB = dynamicClusterAssignment(gainOverNoisedB, L, K, APsPerCluster);
    
    % Assign the UEs to the best AP in terms of gain (MASTER AP)
    [~, masterIdx] = assignMaster(L, K, gainOverNoisedB);

    pilotIndex = pilotAssignment(K, db2pow(gainOverNoisedB), tau_p, masterIdx);
    
    % Generate channel realizations with estimates and estimation error correlation matrices
    [Hhat_DCC_LB, H_DCC_LB, B_DCC_LB, C_DCC_LB] = channelEstimates(R, nbrOfRealizations, L, K, N, tau_p, pilotIndex, p);
    
    %% Spectral Efficiency Computation

    rho_DCC_LB = powerAllocation(gainOverNoisedB, rho_tot, L, K, D_DCC_LB);
    
    % Compute SEs with min interference pilot allocation
    [SE_LMMSE_DCC_LB, ~, ~] = seCalculate(Hhat_DCC_LB, H_DCC_LB, D_DCC_LB, C_DCC_LB, prelogFactor, nbrOfRealizations, N, K, L, p, rho_DCC_LB, 1, "w");
    
    % Save SE values
    SEs_LMMSE_DCC_LB(:, n) = SE_LMMSE_DCC_LB; 
end
toc

%% Extract 10 Lowest SE Pairs for DCC_LB (Cluster-Specific)

% Initialize an array to hold the spectral efficiency values with corresponding UE, AP, and pilot indices
lowSEs_DCC_LB = [];

% Loop through each setup to collect the SE values for DCC_LB
for n = 1:nbrOfSetups
    % L-MMSE DCC_LB
    for k = 1:K
        % Get the APs in the cluster for the current UE
        clusterAPs = find(D_DCC_LB(:, k) == 1); 
        
        % For each AP in the cluster, store the SE values
        for apIndex = clusterAPs'
            lowSEs_DCC_LB = [lowSEs_DCC_LB; SEs_LMMSE_DCC_LB(k, n), k, apIndex, pilotIndex(k)]; 
        end
    end
end

% Sort the array based on the SE values
lowSEs_DCC_LB_sorted = sortrows(lowSEs_DCC_LB, 1);

% Extract the 10 lowest SE values and their corresponding UE, AP, and pilot indices
lowestSEs_DCC_LB = lowSEs_DCC_LB_sorted(1:10, :);

% Display the results
disp('10 Lowest SE Pairs for DCC_LB:');
disp('Spectral Efficiency (bit/s/Hz)    UE Index    AP Index    Pilot Index');
disp(lowestSEs_DCC_LB);

%% Visualization of the scenario with lowest SE pairs for DCC_LB

% Scenario visualization with lowest pairs highlighted
figure;
hold on; box on;

% Plot the scenario with APs and UEs
plotScenario1(APx, APy, UEx, UEy, D_DCC_LB, 1:K, squareLength, masterIdx, pilotIndex);

% Annotate all UEs with their respective pilot indices
for k = 1:K
    % Annotate each UE with its pilot index
    text(UEx(k) + 10, UEy(k), sprintf('UE %d\nPilot %d', k, pilotIndex(k)), ...
        'FontSize', 8, 'Color', 'blue');
end

% Highlight the lowest spectral efficiency pairs and annotate UE indices
for i = 1:size(lowestSEs_DCC_LB, 1)
    ueIndex = lowestSEs_DCC_LB(i, 2);
    apIndex = lowestSEs_DCC_LB(i, 3);
    pilotIdx = lowestSEs_DCC_LB(i, 4);
    
    % Plot the corresponding UE and AP
    plot(APx(apIndex), APy(apIndex), 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r'); % AP marker
    plot(UEx(ueIndex), UEy(ueIndex), 'bo', 'MarkerSize', 10, 'MarkerFaceColor', 'b'); % UE marker
    
    % Connect the AP and UE with a line
    plot([APx(apIndex), UEx(ueIndex)], [APy(apIndex), UEy(ueIndex)], 'g--', 'LineWidth', 1.5);
    
    % Highlight the lowest SE UE and its pilot index
    text(UEx(ueIndex) + 10, UEy(ueIndex), sprintf('UE %d\nPilot %d', ueIndex, pilotIdx), ...
        'FontSize', 10, 'Color', 'red', 'FontWeight', 'bold');
end

title('Scenario with Pilot Sequences and Lowest SE Pairs (DCC_LB)');
xlabel('X Position (m)');
ylabel('Y Position (m)');
legend({'AP', 'UE', 'Connections'}, 'Location', 'SouthEast');
axis equal;
grid on;
