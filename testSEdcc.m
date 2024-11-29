%% Calculate the spectral efficiency of a cell-free massive MIMO network with dynamic clustering and 
% compare it to the case with hard clustering. The pilot assignment is done with local minimum interference

close all;
clear;
clc;

rng(42)
addpath("./functions/")

%% Define simulation setup

%Number of Monte-Carlo setups
nbrOfSetups = 50;

%Number of channel realizations per setup
nbrOfRealizations = 100;

%Number of APs 
L = 49;

%Number of antennas per AP
N = 4;

%Number of UEs in the network
K = 36;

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

%Parameter for DCC
N0 = -174 + 10*log10(bw) + noiseFigure;
APsPerCluster = 4;
maxLoadPerAP = 5;

% preallocate results
SEs_LMMSE = zeros(K,nbrOfSetups);
SEs_LPMMSE = zeros(K,nbrOfSetups);
SEs_MR = zeros(K,nbrOfSetups);

SEs_LMMSE_DCC_LB = zeros(K,nbrOfSetups);
SEs_LPMMSE_DCC_LB = zeros(K,nbrOfSetups);
SEs_MR_DCC_LB = zeros(K,nbrOfSetups);

SEs_LMMSE_DCC = zeros(K,nbrOfSetups);
SEs_LPMMSE_DCC = zeros(K,nbrOfSetups);
SEs_MR_DCC = zeros(K,nbrOfSetups);

tic
for n = 1:nbrOfSetups
    
    %Display simulation progress
    clc
    disp(['Setup ' num2str(n) ' out of ' num2str(nbrOfSetups)]);

    % Generate scenario, APs on a grid, with network centric clusters and UE uniformly distributed in the area
    [distances, APclusters, APx, APy,  UEx, UEy] = generateScenarioHardClusters(L, K, ...
        squareLength, distanceVertical);


    [R, gainOverNoisedB] = channelModelingNorm(L,K, N, distances, bw, noiseFigure, ...
                                  alpha, constantTerm, sigma_sf, 0);
    % Form the two clustering matrices
    [UEclusters, D] = assignPredefinedClusters(gainOverNoisedB, APclusters);
    %[D_DCC,APclusters_DCC, UEclusters_DCC] = dynamicClusterAssignment(gainOverNoisedB, L, K, APx, APy, UEx, UEy);
    D_DCC_LB = dynamicClusterAssignment(gainOverNoisedB, L, K, APsPerCluster,  maxLoadPerAP);
    D_DCC = dynamicClustering_withoutLB(gainOverNoisedB, L, K);

    differenceMatrix = D_DCC_LB - D_DCC;
    numDifferences = sum(sum(D_DCC_LB ~= D_DCC));
    fprintf('different connection with D_DCC_LB and D_DCC ：%d\n', numDifferences);
    % Assign the UEs to the best AP in terms of gain (MASTER AP)
    [~, masterIdx] = assignMaster(L, K, gainOverNoisedB);

    pilotIndex = pilotAssignment(K, db2pow(gainOverNoisedB), tau_p, masterIdx);
    
    %Generate channel realizations with estimates and estimation
    
    %error correlation matrices
    [Hhat,H,B,C] = channelEstimates(R,nbrOfRealizations,L,K,N,tau_p,pilotIndex,p);
    [Hhat_DCC_LB,H_DCC_LB,B_DCC_LB,C_DCC_LB] = channelEstimates(R,nbrOfRealizations,L,K,N,tau_p,pilotIndex,p);
    [Hhat_DCC,H_DCC,B_DCC,C_DCC] = channelEstimates(R,nbrOfRealizations,L,K,N,tau_p,pilotIndex,p);
    
    %% Cell-Free Massive MIMO with DCC

    rho = powerAllocation(gainOverNoisedB, rho_tot, L, K, D);
    rho_DCC_LB = powerAllocation(gainOverNoisedB, rho_tot, L, K, D_DCC_LB);
    rho_DCC = powerAllocation(gainOverNoisedB, rho_tot, L, K, D_DCC);
    
     %Compute SEs with hardcoded clusters
    [SE_LMMSE, SE_LPMMSE, SE_MR] = seCalculate(Hhat,H,D,C,...
        prelogFactor,nbrOfRealizations,N,K,L,p,rho, 1, "w");
    
    % Compute SEs with min interference pilot allocation
    [SE_LMMSE_DCC_LB, SE_LPMMSE_DCC_LB, SE_MR_DCC_LB] = seCalculate(Hhat_DCC_LB, H_DCC_LB,D_DCC_LB,C_DCC_LB,...
        prelogFactor,nbrOfRealizations,N,K,L,p,rho_DCC_LB, 1, "w");

    [SE_LMMSE_DCC, SE_LPMMSE_DCC, SE_MR_DCC] = seCalculate(Hhat_DCC, H_DCC,D_DCC,C_DCC,...
        prelogFactor,nbrOfRealizations,N,K,L,p,rho_DCC, 1, "w");
    
    % Save SE values obtained with channel estimates
    SEs_LMMSE(:,n) = SE_LMMSE;
    SEs_LPMMSE(:,n) = SE_LPMMSE;
    SEs_MR(:,n) = SE_MR;

    % Save SE values obtained with pilot assignment method
    SEs_LMMSE_DCC_LB(:,n) = SE_LMMSE_DCC_LB;
    SEs_LPMMSE_DCC_LB(:,n) = SE_LPMMSE_DCC_LB;
    SEs_MR_DCC_LB(:,n) = SE_MR_DCC_LB; 

    SEs_LMMSE_DCC(:,n) = SE_LMMSE_DCC;
    SEs_LPMMSE_DCC(:,n) = SE_LPMMSE_DCC;
    SEs_MR_DCC(:,n) = SE_MR_DCC; 
end
toc

%% Plot simulation results

niceplot

% Cluster formation comparison
figure;
hold on; box on;

plot(sort(SEs_LMMSE(:)),linspace(0,1,K*nbrOfSetups),'r-.','LineWidth',2);
plot(sort(SEs_LPMMSE(:)),linspace(0,1,K*nbrOfSetups),'k:','LineWidth',2);
plot(sort(SEs_MR(:)),linspace(0,1,K*nbrOfSetups),'b--','LineWidth',2);

plot(sort(SEs_LMMSE_DCC_LB(:)),linspace(0,1,K*nbrOfSetups),'r','LineWidth',2);
plot(sort(SEs_LPMMSE_DCC_LB(:)),linspace(0,1,K*nbrOfSetups),'k','LineWidth',2);
plot(sort(SEs_MR_DCC_LB(:)),linspace(0,1,K*nbrOfSetups),'b','LineWidth',2);

plot(sort(SEs_LMMSE_DCC(:)),linspace(0,1,K*nbrOfSetups),'r-.','LineWidth',2);
plot(sort(SEs_LPMMSE_DCC(:)),linspace(0,1,K*nbrOfSetups),'k-.','LineWidth',2);
plot(sort(SEs_MR_DCC(:)),linspace(0,1,K*nbrOfSetups),'b-.','LineWidth',2);

xlabel('Spectral efficiency [bit/s/Hz]');
ylabel('CDF','Interpreter','Latex');
legend({'L-MMSE (HC)','LP-MMSE (HC)','MR (HC)', 'L-MMSE (DCC_LB)', 'LP-MMSE (DCC_LB)', 'MR (DCC_LB)', 'L-MMSE (DCC)', 'LP-MMSE (DCC)', 'MR (DCC)'},...
        'Location','SouthEast');
xticks(0:1:15)

grid on;