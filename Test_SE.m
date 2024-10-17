close all;
clear;
clc;

rng(42)

%% Define simulation setup

%Number of Monte-Carlo setups
nbrOfSetups = 100;

%Number of channel realizations per setup
nbrOfRealizations = 100;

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

%Total uplink transmit power per UE (W)
p = 0.100;

%Total downlink transmit power per AP (W)
rho_tot = 0.200;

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

% preallocate results
SEs_LMMSE = zeros(K,nbrOfSetups);
SEs_LPMMSE = zeros(K,nbrOfSetups);
SEs_MR = zeros(K,nbrOfSetups);
SEs_LMMSE_perf = zeros(K,nbrOfSetups);
SEs_LPMMSE_perf = zeros(K,nbrOfSetups);
SEs_MR_perf = zeros(K,nbrOfSetups);
NMSE = zeros(K,nbrOfSetups);

for n = 1:nbrOfSetups
    
    %Display simulation progress
    disp(['Setup ' num2str(n) ' out of ' num2str(nbrOfSetups)]);

    % Generate scenario, APs on a grid, with network centric clusters and UE uniformly distributed in the area
    [distances, APclusters, APx, APy,  UEx, UEy] = generateScenarioHardClusters(L, K, ...
        squareLength, distanceVertical);

    % Assign the UEs to the cluster of the AP closest to them

    [R, betas_dB, noiseVar_dbW] = channelModeling(L,K, N, distances);

    [UEclusters, D] = assignPredefinedClusters(betas_dB, APclusters);

    pilotIndex = (mod(1:K, tau_p) + 1).';
    
    %Generate channel realizations with estimates and estimation
    
    %error correlation matrices
    % [Hhat,H,B,C] = channelEstimates(R,nbrOfRealizations,L,K,N,tau_p,pilotIndex,p);

    [psi, B, C, H, Hhat, NMSEs] = estimateCollectiveChannel(L, K, N, nbrOfRealizations, R, ...
                                                        tau_p, D, pilotIndex, p, noiseVar_dbW, "dbw");
    H = reshape(H, [N, L, K, nbrOfRealizations]);
    Hhat = reshape(Hhat, [N, L, K, nbrOfRealizations]);
    
    %% Cell-Free Massive MIMO with DCC

    rho = powerAllocation(betas_dB, rho_tot, L, K, D);

     %Compute SEs
    [SE_LMMSE, SE_LPMMSE, SE_MR] = seCalculate(Hhat,H,D,C,...
        prelogFactor,nbrOfRealizations,N,K,L,p,rho, noiseVar_dbW, "dbw");

    [SE_LMMSE_perf, SE_LPMMSE_perf, SE_MR_perf] = seCalculate(H,H,D,C,...
        prelogFactor,nbrOfRealizations,N,K,L,p,rho, noiseVar_dbW, "dbw");

    
    % Save SE values obtained with channel estimates
    SEs_LMMSE(:,n) = SE_LMMSE;
    SEs_LPMMSE(:,n) = SE_LPMMSE;
    SEs_MR(:,n) = SE_MR;

    % Save SE values obtained with perfect channel knowledge
    SEs_LMMSE_perf(:,n) = SE_LMMSE_perf;
    SEs_LPMMSE_perf(:,n) = SE_LPMMSE_perf;
    SEs_MR_perf(:,n) = SE_MR_perf;

    % Save NMSE values
    NMSE(:,n) = NMSEs;
    
    
end

%% Plot simulation results

figure;
hold on; box on;

plot(sort(SEs_LMMSE(:)),linspace(0,1,K*nbrOfSetups),'r-.','LineWidth',2);
plot(sort(SEs_LPMMSE(:)),linspace(0,1,K*nbrOfSetups),'k:','LineWidth',2);
plot(sort(SEs_MR(:)),linspace(0,1,K*nbrOfSetups),'b--','LineWidth',2);

plot(sort(SEs_LMMSE_perf(:)),linspace(0,1,K*nbrOfSetups),'r','LineWidth',2);
plot(sort(SEs_LPMMSE_perf(:)),linspace(0,1,K*nbrOfSetups),'k','LineWidth',2);
plot(sort(SEs_MR_perf(:)),linspace(0,1,K*nbrOfSetups),'b','LineWidth',2);

xlabel('Spectral efficiency [bit/s/Hz]','Interpreter','Latex');
ylabel('CDF','Interpreter','Latex');
legend({'L-MMSE','LP-MMSE','MR', 'perfect L-MMSE', 'perfect LP-MMSE', 'perfect MR'},...
        'Interpreter','Latex','Location','SouthEast');
xticks(0:1:15)

grid on;

figure;
hold on; box on;
plot(sort(NMSE(:)),linspace(0,1,K*nbrOfSetups),'r-.','LineWidth',2);
