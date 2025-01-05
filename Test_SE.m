%% main_simulation.m
% Calculate the spectral efficiency of a cell-free massive MIMO network with dynamic clustering and 
% compare it to the case with hard clustering. The pilot assignment is done with local minimum interference

close all;
clear;
clc;

rng(42)
addpath("./functions/") 

%% Define simulation setup

%Number of Monte-Carlo setups
nbrOfSetups = 20; 

%Number of channel realizations per setup
nbrOfRealizations = 100; 

%Number of APs 
L = 49;

%Number of antennas per AP
N = 4;

%Number of UEs in the network
% K = 64; 

distanceVertical = 10;

%Length of coherence block
tau_c = 100;

%Length of pilot sequences
tau_p = 8;

prelogFactor = (1 - tau_p / tau_c);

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

%Parameter for DCC
N0 = -174 + 10 * log10(bw) + noiseFigure;
APsPerCluster = 4;
%maxLoadPerAP = 5;

% Define K_values
K_values = 10:10:140; 
num_K = length(K_values);

% Initialize results arrays
SEs_LMMSE = zeros(num_K, 1);


SEs_LMMSE_DCC_LB = zeros(num_K, 1);


SEs_LMMSE_DCC = zeros(num_K, 1);

tic
for k_idx = 1:num_K
    K = K_values(k_idx); 

    SEs_LMMSE_setup = zeros(K, nbrOfSetups);

    SEs_LMMSE_DCC_LB_setup = zeros(K, nbrOfSetups);

    SEs_LMMSE_DCC_setup = zeros(K, nbrOfSetups);

    for n = 1:nbrOfSetups
        %Display simulation progress
        clc
        disp(['K = ' num2str(K) ', Setup ' num2str(n) ' out of ' num2str(nbrOfSetups)]);

        % Generate scenario
        [distances, APclusters, APx, APy, UEx, UEy] = generateScenarioHardClusters(L, K, ...
            squareLength, distanceVertical);

        [R, gainOverNoisedB] = channelModelingNorm(L, K, N, distances, bw, noiseFigure, ...
                                      alpha, constantTerm, sigma_sf, 0);
        % Form the two clustering matrices
        [UEclusters, D] = assignPredefinedClusters(gainOverNoisedB, APclusters);

         % Assign the UEs to the best AP in terms of gain (MASTER AP)
        [~, masterIdx] = assignMaster(L, K, gainOverNoisedB);

        pilotIndex = pilotAssignment(K, db2pow(gainOverNoisedB), tau_p, masterIdx);
        
        % Dynamic Clustering with Load Balancing (DCC_LB)
        D_DCC_LB = dynamicClusterAssignment(gainOverNoisedB, L, K, APsPerCluster,pilotIndex);
        
        % Dynamic Clustering without Load Balancing (DCC)
        D_DCC = dynamicClustering_withoutLB(gainOverNoisedB, L, K);
        
 
        %Generate channel realizations with estimates and estimation error correlation matrices
        [Hhat, H, B, C] = channelEstimates(R, nbrOfRealizations, L, K, N, tau_p, pilotIndex, p);
        [Hhat_DCC_LB, H_DCC_LB, B_DCC_LB, C_DCC_LB] = channelEstimates(R, nbrOfRealizations, L, K, N, tau_p, pilotIndex, p);
        [Hhat_DCC, H_DCC, B_DCC, C_DCC] = channelEstimates(R, nbrOfRealizations, L, K, N, tau_p, pilotIndex, p);

        %% Cell-Free Massive MIMO with DCC

        rho = powerAllocation(gainOverNoisedB, rho_tot, L, K, D);
        rho_DCC_LB = powerAllocation(gainOverNoisedB, rho_tot, L, K, D_DCC_LB);
        rho_DCC = powerAllocation(gainOverNoisedB, rho_tot, L, K, D_DCC);

        %Compute SEs with hardcoded clusters
        [SE_LMMSE] = seCalculate(Hhat, H, D, C, ...
            prelogFactor, nbrOfRealizations, N, K, L, p, rho, 1, "w");

        % Compute SEs with dynamic clustering and load balancing (DCC_LB)
        [SE_LMMSE_DCC_LB] = seCalculate(Hhat_DCC_LB, H_DCC_LB, D_DCC_LB, C_DCC_LB, ...
            prelogFactor, nbrOfRealizations, N, K, L, p, rho_DCC_LB, 1, "w");

        % Compute SEs with dynamic clustering without load balancing (DCC)
        [SE_LMMSE_DCC] = seCalculate(Hhat_DCC, H_DCC, D_DCC, C_DCC, ...
            prelogFactor, nbrOfRealizations, N, K, L, p, rho_DCC, 1, "w");

        % Save SE values obtained with channel estimates
        SEs_LMMSE_setup(:, n) = SE_LMMSE;
       

        % Save SE values obtained with dynamic clustering and load balancing
        SEs_LMMSE_DCC_LB_setup(:, n) = SE_LMMSE_DCC_LB;
      

        % Save SE values obtained with dynamic clustering without load balancing
        SEs_LMMSE_DCC_setup(:, n) = SE_LMMSE_DCC;
   
    end
    
    SEs_LMMSE(k_idx) = mean(SEs_LMMSE_setup(:));
    SEs_LMMSE_DCC_LB(k_idx) = mean(SEs_LMMSE_DCC_LB_setup(:));
    SEs_LMMSE_DCC(k_idx) = mean(SEs_LMMSE_DCC_setup(:));

    % 95%likely
    %SEs_LMMSE(k_idx) = prctile(SEs_LMMSE_setup(:), 5);

    %SEs_LMMSE_DCC_LB(k_idx) = prctile(SEs_LMMSE_DCC_LB_setup(:), 5);
   
    %SEs_LMMSE_DCC(k_idx) = prctile(SEs_LMMSE_DCC_setup(:), 5);

end
toc

%% Plot simulation results


figure;
hold on; box on;


K_interp = 20:1:140; 

% interp1
SEs_LMMSE_interp = interp1(K_values, SEs_LMMSE, K_interp, 'spline');

SEs_LMMSE_DCC_LB_interp = interp1(K_values, SEs_LMMSE_DCC_LB, K_interp, 'spline');

SEs_LMMSE_DCC_interp = interp1(K_values, SEs_LMMSE_DCC, K_interp, 'spline');


plot(K_interp, SEs_LMMSE_interp, 'r-','LineWidth',2);


plot(K_interp, SEs_LMMSE_DCC_LB_interp, 'g--','LineWidth',2);

plot(K_interp, SEs_LMMSE_DCC_interp, 'b-.','LineWidth',2);

xlabel('Number of UEs');
ylabel('Average Spectral efficiency [bit/s/Hz]');
legend({'L-MMSE (HC)', 'L-MMSE (DCC_NEW)', 'L-MMSE (DCC)'},...
        'Location','NorthEast');
grid on;
