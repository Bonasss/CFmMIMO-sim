%% 

clc
clear
close all

addpath("..\functions\")
rng(42)
%% Scenario
% Parameter definition
squareLength = 1000;

num_AP = 64;
num_UE = 24;
numAntennas = 4;
distanceVertical = 10;

tau_c = 100;                    % Length of coherence block
tau_p = 8;                      % Length of pilot sequences
prelogFactor = (1-tau_p/tau_c);
rho_max = 200;                  % Total downlink transmit power per AP (mW)
bw = 20e6;                      % Bandwidth in Hz
noiseFigure = 7;                % Noise figure in dB
alpha = 36.7;                   % Path loss exponent
constantTerm = -30.5;           % Constant term in path loss model
sigma_sf = 4;                   % Shadow fading standard deviation
ASD_varphi = deg2rad(1);
ASD_theta = deg2rad(1);
antennaSpacing = 1/2;

num_AP_rows = floor(sqrt(num_AP));
num_AP_cols = ceil(sqrt(num_AP));

x_spacing = squareLength / (num_AP_cols + 1);
y_spacing = squareLength / (num_AP_rows + 1);

% Initialization of AP postions
AP_positions_x = zeros(1, num_AP);
AP_positions_y = zeros(1, num_AP);

% Initialization of cluster assignment to APs
APclusters = zeros(1, num_AP);

idx = 1;
for row = 1:num_AP_rows
    for col = 1:num_AP_cols
        AP_positions_x(idx) = col * x_spacing;
        AP_positions_y(idx) = row * y_spacing;
        idx = idx + 1;
        if idx > num_AP
            break;
        end
    end
end

% Generate cluster indices based on the location of the APs
APclusters = APclusters + (AP_positions_x < squareLength/2 & AP_positions_y < squareLength/2);
APclusters = APclusters + 2*(AP_positions_x < squareLength/2 & AP_positions_y > squareLength/2);
APclusters = APclusters + 3*(AP_positions_x > squareLength/2 & AP_positions_y < squareLength/2);
APclusters = APclusters + 4*(AP_positions_x > squareLength/2 & AP_positions_y > squareLength/2);

Nsim = 1000;
SE_MRs = [];
SE_LMMSEs = [];
SE_LPMMSEs = [];

for i=1:Nsim

    % Uniformly place UEs in the area
    UE_positions_x = squareLength * rand(1, num_UE);
    UE_positions_y = squareLength * rand(1, num_UE);
    
    % Compute the distance of each UE from each AP
    distances = computePairwiseDist(...
        AP_positions_x, AP_positions_y, ...
        UE_positions_x, UE_positions_y, ...
        distanceVertical, squareLength);
    
    % Assign the UEs to the cluster of the AP closest to them
    [UEclusters, clustMat] = assignPredefinedClusters(distances, APclusters);
    
    %% Channel modeling
    
    % Random pilot allocation (each pilot sequence assigned with the same frequency)
    pilotIndex = mod(1:num_UE, tau_p) + 1;
       
    % Channel modeling
    B = zeros(numAntennas, numAntennas, num_AP, num_UE);  % Channel estimate correlation matrix
    C = zeros(numAntennas, numAntennas, num_AP, num_UE);  % Estimate error correlation matrix


    [R, h, noiseVardbW] = channelModelingRefactor(num_AP, num_UE, numAntennas, distances, ...
         bw, noiseFigure, alpha, constantTerm, sigma_sf);
    
    %% Channel estimate   

    % Check estimation goodness for various UE powers eta
    eta = 0.01; % UE power in W
    
    hhat = zeros(numAntennas, num_AP, num_UE);
    % Loop over all APs
    for l=1:num_AP
        for k=1:num_UE
        % Evaluate pilot correlation matrix for AP-UE combination (l, k)
        corrMat = pilotCorrelMat(k, tau_p, pilotIndex, eta, R(:, :, l, :), db2pow(noiseVardbW));
        % Generate the channel estimates
        [B(:,:, l, k), hhat(:, l, k), C(:,:,l,k)] = estimateChannel(eta, tau_p, ...
                                        squeeze(R(:, :, l, k)), corrMat, h(:,l,k));
        end
    end
    
    %% Precoding & Power Allocation
    
    noiseLin = db2pow(noiseVardbW); % Noise variance in W

    p = 0.01; % Total uplink transmit power per UE (W)

    D = D_change(num_AP,num_UE,numAntennas,clustMat);
    
    channelGainLin = squeeze(R(1,1,:,:));
    rho = Power_Allocation(num_AP,num_UE,clustMat,channelGainLin,rho_max);
    
    % MR Precoding
    w_MR = MR_precoding(num_AP,num_UE,numAntennas,D,h,rho);

    % L-MMSE Precoding
    w_LMMSE = LMMSE_precoding(num_AP,num_UE,numAntennas,D,h,C,rho,p,noiseLin);

    % LP-MMSE Precoding
    w_LPMMSE = LPMMSE_precoding(num_AP,num_UE,numAntennas,D,h,C,rho,p,noiseLin,clustMat);
    %% SE

    [SE_MR,SINR_MR] = SE_calculate(num_AP,num_UE, numAntennas,...
        hhat, ... % channel
       clustMat,w_MR,noiseLin,prelogFactor);

    [SE_LMMSE,SINR_LMMSE] = SE_calculate(num_AP,num_UE,numAntennas,...
        hhat,clustMat,w_LMMSE,noiseLin,prelogFactor);

    [SE_LPMMSE,SINR_LPMMSE] = SE_calculate(num_AP,num_UE,numAntennas,...
        hhat,clustMat,w_LPMMSE,noiseLin,prelogFactor);

    % [SE_ZF,SINR_ZF] = SE_calculate(num_AP,num_UE, numAntennas, h,...
    %     clustMat,w_ZF,noiseLin,prelogFactor);

    SE_MRs = [SE_MRs; SE_MR];

    SE_LMMSEs = [SE_LMMSEs; SE_LMMSE];

    SE_LPMMSEs = [SE_LPMMSEs; SE_LPMMSE]; 

end

SE_MR_sorted = sort(SE_MRs);
CDF_SE = (1:length(SE_MR_sorted)) / length(SE_MR_sorted);

SE_LMMSE_sorted = sort(SE_LMMSEs);
CDF_LMMSE_SE = (1:length(SE_LMMSE_sorted)) / length(SE_LMMSE_sorted);

SE_LPMMSE_sorted = sort(SE_LPMMSEs);
CDF_LPMMSE_SE = (1:length(SE_LPMMSE_sorted)) / length(SE_LPMMSE_sorted);


%% Plot SE CDF
figure(1)
plot(SE_MR_sorted, CDF_SE','r-',...
    SE_LMMSE_sorted, CDF_LMMSE_SE,'b--',...
    SE_LPMMSE_sorted, CDF_LPMMSE_SE, ...
    'k:','LineWidth', 2);
xlabel("Spectral efficiency [bits/s/Hz]")
ylabel("CDF")
legend('MR', 'L-MMSE', 'LP-MMSE');
grid on