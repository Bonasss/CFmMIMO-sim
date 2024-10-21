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
p = 100;

%Total downlink transmit power per AP (W)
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

NMSEs = zeros(K, L, nbrOfSetups);
NMSEs2 = zeros(K, L, nbrOfSetups);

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

    % Calculate the NMSE of channel estimates
    for l = 1:L
        for k = 1:K
            NMSEs(k, l, n) = trace(C(:, :, l, k))/trace(R(:, :, l, k));
            NMSEs2(k, l, n) = trace(C2(:, :, l, k))/trace(R(:, :, l, k));
        end
    end
end

%% Plot simulation results

%% NMSE CDF
figure;
hold on; box on;
plot(sort(NMSEs(:)),linspace(0,1,L*K*nbrOfSetups),'r-.','LineWidth',2);
plot(sort(NMSEs2(:)),linspace(0,1,L*K*nbrOfSetups),'b--','LineWidth',2);
xlabel("NMSE")
ylabel("CDF")
legend("Random PA", "Min interf. PA")
grid on