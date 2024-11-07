close all;
clear;
clc;

rng(42)
addpath("./functions/")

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

% preallocate results
SEs_LMMSE = zeros(K,nbrOfSetups);
SEs_LPMMSE = zeros(K,nbrOfSetups);
SEs_MR = zeros(K,nbrOfSetups);

SEs_LMMSE2 = zeros(K,nbrOfSetups);
SEs_LPMMSE2 = zeros(K,nbrOfSetups);
SEs_MR2 = zeros(K,nbrOfSetups);

SEs_LMMSE_perf = zeros(K,nbrOfSetups);
SEs_LPMMSE_perf = zeros(K,nbrOfSetups);
SEs_MR_perf = zeros(K,nbrOfSetups);


for n = 1:nbrOfSetups
    
    %Display simulation progress
    disp(['Setup ' num2str(n) ' out of ' num2str(nbrOfSetups)]);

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
    
    %Generate channel realizations with estimates and estimation
    
    %error correlation matrices
    [Hhat,H,B,C] = channelEstimates(R,nbrOfRealizations,L,K,N,tau_p,pilotIndexRand,p);
    [Hhat2,H2,B2,C2] = channelEstimates(R,nbrOfRealizations,L,K,N,tau_p,pilotIndexMinGain,p);
    
    %% Cell-Free Massive MIMO with DCC

    rho = powerAllocation(gainOverNoisedB, rho_tot, L, K, D);

    D_new = D_change(L,K,N,D);

    % Compute SEs with random pilot allocation
    % MR
    w_MR = MR_precoder(Hhat,D_new,nbrOfRealizations,N,K,L,rho);
    SE_MR = SE_calculation(w_MR,H,D_new,prelogFactor,nbrOfRealizations,...
        K,L,1, 'w');
    % L-MMSE
    w_LMMSE = LMMSE_precoder(Hhat,D_new,C,nbrOfRealizations,N,K,L,p,rho,1,'w');
    SE_LMMSE = SE_calculation(w_LMMSE,H,D_new,prelogFactor,nbrOfRealizations,...
        K,L,1, 'w');
    % LP-MMSE
    w_LPMMSE = LPMMSE_precoder(Hhat,D_new,D,C,nbrOfRealizations,N,K,L,p,rho,1,'w');
    SE_LPMMSE = SE_calculation(w_LPMMSE,H,D_new,prelogFactor,nbrOfRealizations,...
        K,L,1, 'w');

    % Compute SEs with min interference pilot allocation
    % w_MR = MR_precoder(Hhat2,D_new,nbrOfRealizations,N,K,L,rho);
    % SE_MR2 = SE_calculation(w_MR,H2,D_new,prelogFactor,nbrOfRealizations,...
    %     K,L,1, 'w');
    % % L-MMSE
    % w_LMMSE = LMMSE_precoder(Hhat2,D_new,C2,nbrOfRealizations,N,K,L,p,rho,1,'w');
    % SE_LMMSE2 = SE_calculation(w_LMMSE,H2,D_new,prelogFactor,nbrOfRealizations,...
    %     K,L,1, 'w');
    % % LP-MMSE
    % w_LPMMSE = LPMMSE_precoder(Hhat2,D_new,D,C2,nbrOfRealizations,N,K,L,p,rho,1,'w');
    % SE_LPMMSE2 = SE_calculation(w_LPMMSE,H2,D_new,prelogFactor,nbrOfRealizations,...
    %     K,L,1, 'w');
    
    % Compute perfect channel knowledge SEs
    Z = zeros(N, N, L, K);
    % MR
    w_MR = MR_precoder(H,D_new,nbrOfRealizations,N,K,L,rho);
    SE_MR_perf = SE_calculation(w_MR,H,D_new,prelogFactor,nbrOfRealizations,...
        K,L,1, 'w');
    % L-MMSE
    w_LMMSE = LMMSE_precoder(H,D_new,C,nbrOfRealizations,N,K,L,p,rho,1,'w');
    SE_LMMSE_perf = SE_calculation(w_LMMSE,H,D_new,prelogFactor,nbrOfRealizations,...
        K,L,1, 'w');
    % LP-MMSE
    w_LPMMSE = LPMMSE_precoder(H,D_new,D,C,nbrOfRealizations,N,K,L,p,rho,1,'w');
    SE_LPMMSE_perf = SE_calculation(w_LPMMSE,H,D_new,prelogFactor,nbrOfRealizations,...
        K,L,1, 'w');
    
    % Save SE values obtained with channel estimates
    SEs_LMMSE(:,n) = SE_LMMSE;
    SEs_LPMMSE(:,n) = SE_LPMMSE;
    SEs_MR(:,n) = SE_MR;

    % Save SE values obtained with pilot assignment method
    % SEs_LMMSE2(:,n) = SE_LMMSE2;
    % SEs_LPMMSE2(:,n) = SE_LPMMSE2;
    % SEs_MR2(:,n) = SE_MR2;

    % Save SE values obtained with perfect channel knowledge
    SEs_LMMSE_perf(:,n) = SE_LMMSE_perf;
    SEs_LPMMSE_perf(:,n) = SE_LPMMSE_perf;
    SEs_MR_perf(:,n) = SE_MR_perf;   
    
end

%% Plot simulation results

% Perfect channel knowledge comparison
figure;
hold on; box on;

plot(sort(SEs_LMMSE(:)),linspace(0,1,K*nbrOfSetups),'r-.','LineWidth',1);
plot(sort(SEs_LPMMSE(:)),linspace(0,1,K*nbrOfSetups),'k:','LineWidth',1);
plot(sort(SEs_MR(:)),linspace(0,1,K*nbrOfSetups),'b--','LineWidth',1);

plot(sort(SEs_LMMSE_perf(:)),linspace(0,1,K*nbrOfSetups),'r','LineWidth',1);
plot(sort(SEs_LPMMSE_perf(:)),linspace(0,1,K*nbrOfSetups),'k','LineWidth',1);
plot(sort(SEs_MR_perf(:)),linspace(0,1,K*nbrOfSetups),'b','LineWidth',1);

xlabel('Spectral efficiency [bit/s/Hz]','Interpreter','Latex');
ylabel('CDF','Interpreter','Latex');
legend({'L-MMSE','LP-MMSE','MR', 'perfect L-MMSE', 'perfect LP-MMSE', 'perfect MR'},...
        'Interpreter','Latex','Location','SouthEast');
xticks(0:1:15)

grid on;

% Pilot assignment comparison
% figure;
% hold on; box on;
% 
% plot(sort(SEs_LMMSE(:)),linspace(0,1,K*nbrOfSetups),'r-.','LineWidth',2);
% plot(sort(SEs_LPMMSE(:)),linspace(0,1,K*nbrOfSetups),'k:','LineWidth',2);
% plot(sort(SEs_MR(:)),linspace(0,1,K*nbrOfSetups),'b--','LineWidth',2);
% 
% plot(sort(SEs_LMMSE2(:)),linspace(0,1,K*nbrOfSetups),'r','LineWidth',2);
% plot(sort(SEs_LPMMSE2(:)),linspace(0,1,K*nbrOfSetups),'k','LineWidth',2);
% plot(sort(SEs_MR2(:)),linspace(0,1,K*nbrOfSetups),'b','LineWidth',2);
% 
% xlabel('Spectral efficiency [bit/s/Hz]','Interpreter','Latex');
% ylabel('CDF','Interpreter','Latex');
% legend({'L-MMSE','LP-MMSE','MR', 'L-MMSE (min Interf)', 'LP-MMSE (min Interf)', 'MR (min Interf)'},...
%         'Interpreter','Latex','Location','SouthEast');
% xticks(0:1:15)
% 
% grid on;
