close all;
clear;

%% Define simulation setup

%Number of Monte-Carlo setups
nbrOfSetups = 300;

%Number of channel realizations per setup
nbrOfRealizations = 100;

%Number of APs 
L = 64;

%Number of antennas per AP
N = 4;

%Number of UEs in the network
K = 24;

distanceVertical = 10;

%Length of coherence block
tau_c = 100;

%Length of pilot sequences
tau_p = 8;

prelogFactor = (1-tau_p/tau_c);

%Angular standard deviation in the local scattering model (in radians)
ASD_varphi = deg2rad(15);  %azimuth angle
ASD_theta = deg2rad(15);   %elevation angle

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

%% AP location

num_AP_rows = floor(sqrt(L));
num_AP_cols = ceil(sqrt(L));

x_spacing = squareLength / (num_AP_cols + 1);
y_spacing = squareLength / (num_AP_rows + 1);

% Initialization of AP postions
AP_positions_x = zeros(1, L);
AP_positions_y = zeros(1, L);

% Initialization of cluster assignment to APs
APclusters = zeros(1, L);

idx = 1;
for row = 1:num_AP_rows
    for col = 1:num_AP_cols
        AP_positions_x(idx) = col * x_spacing;
        AP_positions_y(idx) = row * y_spacing;
        idx = idx + 1;
        if idx > L
            break;
        end
    end
end

% Generate cluster indices based on the location of the APs
APclusters = APclusters + (AP_positions_x < squareLength/2 & AP_positions_y < squareLength/2);
APclusters = APclusters + 2*(AP_positions_x < squareLength/2 & AP_positions_y > squareLength/2);
APclusters = APclusters + 3*(AP_positions_x > squareLength/2 & AP_positions_y < squareLength/2);
APclusters = APclusters + 4*(AP_positions_x > squareLength/2 & AP_positions_y > squareLength/2);

%% Go through all setups

for n = 1:nbrOfSetups
    
    %Display simulation progress
    disp(['Setup ' num2str(n) ' out of ' num2str(nbrOfSetups)]);

    % Uniformly place UEs in the area
    UE_positions_x = squareLength * rand(1, K);
    UE_positions_y = squareLength * rand(1, K);

    % Compute the distance of each UE from each AP
    distances = computePairwiseDist(...
        AP_positions_x, AP_positions_y, ...
        UE_positions_x, UE_positions_y, ...
        distanceVertical, squareLength);

    % Assign the UEs to the cluster of the AP closest to them
    [UEclusters, D] = assignPredefinedClusters(distances, APclusters);

    [R, gainOverNoisedB] = channelModeling(L,K, N, distances, bw,...
        noiseFigure, alpha, constantTerm, sigma_sf, 0);

    pilotIndex = (mod(1:K, tau_p) + 1).';
    
    %Generate channel realizations with estimates and estimation
    %error correlation matrices
    [Hhat,H,B,C] = channelEstimates(R,nbrOfRealizations,L,K,N,tau_p,pilotIndex,p);
    
    %% Cell-Free Massive MIMO with DCC

    rho = powerAllocation(gainOverNoisedB, rho_tot, L, K, D);
    
    Z = zeros(N,N,L,K);

     %Compute SEs for DCC case
    [SE_LMMSE, SE_LPMMSE, SE_MR] = seCalculate(Hhat,H,D,C,...
        prelogFactor,nbrOfRealizations,N,K,L,p,rho);
    
    %Save SE values
    SE_LMMSE_DCC(:,n) = SE_LMMSE;
    SE_LPMMSE_DCC(:,n) = SE_LPMMSE;
    SE_MR_DCC(:,n) = SE_MR;
    
end

%% Plot simulation results

figure;
hold on; box on;

plot(sort(SE_LMMSE_DCC(:)),linspace(0,1,K*nbrOfSetups),'r-.','LineWidth',2);
plot(sort(SE_LPMMSE_DCC(:)),linspace(0,1,K*nbrOfSetups),'k:','LineWidth',2);
plot(sort(SE_MR_DCC(:)),linspace(0,1,K*nbrOfSetups),'b--','LineWidth',2);

xlabel('Spectral efficiency [bit/s/Hz]','Interpreter','Latex');
ylabel('CDF','Interpreter','Latex');
legend({'L-MMSE','LP-MMSE','MR'},'Interpreter','Latex','Location','SouthEast');
xticks(0:1:15)