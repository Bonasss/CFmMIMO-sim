%% 

clc
clear
close all
addpath("../functions/")
%% Scenario
% Parameter definition
squareLength = 1000;

num_AP = 30;
num_UE = 10;
numAntennas = 4;
distanceVertical = 10;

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

% Uniformly place UEs in the area
UE_positions_x = squareLength * rand(1, num_UE);
UE_positions_y = squareLength * rand(1, num_UE);

% Generate cluster indices based on the location of the APs
APclusters = APclusters + (AP_positions_x < squareLength/2 & AP_positions_y < squareLength/2);
APclusters = APclusters + 2*(AP_positions_x < squareLength/2 & AP_positions_y > squareLength/2);
APclusters = APclusters + 3*(AP_positions_x > squareLength/2 & AP_positions_y < squareLength/2);
APclusters = APclusters + 4*(AP_positions_x > squareLength/2 & AP_positions_y > squareLength/2);

% Compute the distance of each UE from each AP
distances = computePairwiseDist(...
    AP_positions_x, AP_positions_y, ...
    UE_positions_x, UE_positions_y, ...
    distanceVertical, squareLength);

% Assign the UEs to the cluster of the AP closest to them
[UEclusters, clustMat] = assignPredefinedClusters(distances, APclusters);

%% plotting
figure;
hold on;
% Area
rectangle('Position', [0, 0, squareLength, squareLength], 'EdgeColor', 'k', 'LineWidth', 2);
axis([0 squareLength 0 squareLength]);
% APs
scatter(AP_positions_x, AP_positions_y, [], APclusters, 'filled', 'v', 'SizeData', 80,...
        'MarkerEdgeColor', 'k','DisplayName', 'APs');
%UEs
scatter(UE_positions_x, UE_positions_y, [], UEclusters, 'filled', 'o', 'SizeData', 80, ...
       'MarkerEdgeColor', 'k', 'DisplayName', 'UEs');

xlabel(['X Position (', num2str(squareLength), ' m)']);
ylabel(['Y Position (', num2str(squareLength), ' m)']);
title('Cell-free massive MIMO with Fixed AP Placement in Grid');

legend('APs', 'UEs');

grid on;

% disp('AP positions (x, y):');
% disp([AP_positions_x' AP_positions_y']);
% disp('UE positions (x, y):');
% disp([UE_positions_x' UE_positions_y']);

%% Channel modeling

tau_c = 300; % Length of coherence block
tau_p = 15; % Length of pilot sequences
prelogFactor = (1-tau_p/tau_c);
rho_max = 200e-3; % Total downlink transmit power per AP (mW)
bw = 20e6; % Bandwidth in Hz
noiseFigure = 7; % Noise figure in dB
alpha = 36.7; % Path loss exponent
constantTerm = -30.5; % Constant term in path loss model
sigma_sf = 4; % Shadow fading standard deviation
ASD_varphi = deg2rad(1);
ASD_theta = deg2rad(1);
antennaSpacing = 1/2;

seed = 1; 

[finalGain_dB, gainOverNoisedB, h, R] = channelModeling(num_AP, num_UE, numAntennas, bw, ...
    noiseFigure, alpha, distances,constantTerm, sigma_sf, seed);

B = zeros(numAntennas, numAntennas, num_AP, num_UE);
C = zeros(numAntennas, numAntennas, num_AP, num_UE);

%plot

distances_flat = distances(:);
gainOverNoisedB_flat = gainOverNoisedB(:);
finalGain_dB_flat = finalGain_dB(:);

distances_expanded = repmat(distances, [1, 1, numAntennas]);
distances_expanded = permute(distances_expanded, [3, 1, 2]); %  (numAntennas x num_AP x num_UE)

% Expand Distances and Channel Gain to 1d
distances_flat1 = distances_expanded(:);
channelGain_flat1 = finalGain_dB(:);

% plot
figure;
scatter(distances_flat1, channelGain_flat1, '.');
xlabel('Distances(m)');
ylabel('ChannelGain（dB）');
title('Total Gain vs Distances');
grid on;

figure;
scatter(distances_flat, gainOverNoisedB_flat, '.');
title('Gain Over Noise (dB) vs Distances');
xlabel('Distances');
ylabel('Gain Over Noise (dB)');
grid on;
% extract real and imag of h
h_real = real(h(:));
h_imag = imag(h(:));
h_abs = abs(h(:));

xmin = 0;
xmax = 2;

% plot PDF of Rayleigh
r = linspace(xmin, xmax, 20);
sigma = sqrt(1/2);
pdf_rayleigh = (r / sigma^2) .* exp(-r.^2 / (2 * sigma^2));

% plot PDF
figure;
histogram(h_abs, 50, 'Normalization', 'pdf', 'BinLimits', [xmin, xmax]);
hold on;
plot(r, pdf_rayleigh, 'r', 'LineWidth', 2);
xlim([xmin, xmax]);
title('Histogram of h Amplitude and Theoretical Rayleigh Distribution');
xlabel('Amplitude');
ylabel('Probability Density');
legend('Actual Data', 'Theoretical Rayleigh Distribution');
% Shadow Fading histogram
figure;
shadowFading = sigma_sf * randn(num_AP, num_UE); 
histogram(shadowFading(:), 'Normalization', 'pdf'); 
title('Shadow Fading Distribution');
xlabel('Shadow Fading (dB)');
ylabel('Probability Density');
grid on;

hold on;
x_shadow = linspace(min(shadowFading(:)), max(shadowFading(:)), 100);
y_shadow = normpdf(x_shadow, 0, sigma_sf); 
plot(x_shadow, y_shadow, 'r--', 'LineWidth', 2); %
hold off;

%% Channel estimate

gainOverNoiseLin = db2pow(gainOverNoisedB) / 1000;

% pilotIndex = randi([1, tau_p], num_UE, 1);  % Randomly assign pilot indices
pilotIndex = 1:num_UE;

etas = linspace(10e-3,100e-3,1000);
NMSEs = zeros(size(etas));
clustNMSEs = zeros(size(etas));

for eta = etas
hhat = zeros(numAntennas, num_AP, num_UE);
% Loop over all APs
for l=1:num_AP
    for k=1:num_UE
    corrMat = pilotCorrelMat(k, tau_p, pilotIndex, eta, R(:, :, l, :), 1);
    [B(:,:, l, k), hhat(:, l, k),C(:,:,l,k)] = estimateChannel(eta, tau_p, ...
                                    squeeze(R(:, :, l, k)), corrMat, h(:,l,k));
    end
end

NMSEs(etas == eta) = mean(abs(h - hhat).^2, 'all')/mean(abs(hhat).^2, 'all');
clustNMSEs(etas == eta) = mean(abs(h(:, clustMat) - hhat(:, clustMat)).^2, 'all')/mean(abs(hhat(:, clustMat)).^2, 'all');
end

figure
plot(etas, clustNMSEs)
hold on
plot(etas, NMSEs)
xlabel("UE power [W]")
ylabel("NMSE")
legend("NMSE for clusters", "NMSE all APs")
grid on

%% Precoding & Power Allocation

p = 100e-3; % Total uplink transmit power per UE (W)

noise = -174 + 10*log10(bw) + noiseFigure; 
noise = 10^((noise) / 10) * 1e-3;

D = D_change(num_AP,num_UE,numAntennas,clustMat);

rho = Power_Allocation(num_AP,num_UE,clustMat,gainOverNoisedB,rho_max);

% MR Precoding
w_MR = MR_precoding(num_AP,num_UE,numAntennas,D,hhat,rho);

% L-MMSE Precoding
w_LMMSE = LMMSE_precoding(num_AP,num_UE,numAntennas,D,hhat,C,rho,p,noise);

% LP-MMSE Precoding
w_LPMMSE = LPMMSE_precoding(num_AP,num_UE,numAntennas,D,hhat,C,rho,p,noise,clustMat);

% ZF Precoding
% w_ZF = ZF_precoding(num_AP,num_UE,numAntennas,D,hhat,rho);

%% SE

[SE_MR,SINR_MR, signal_MR, interf_MR] = SE_calculate(num_AP,num_UE,numAntennas,h,clustMat,w_MR,noise,prelogFactor);

[SE_LMMSE,SINR_LMMSE, signal_LMMSE, interf_LMMSE] = SE_calculate(num_AP,num_UE,numAntennas,h,clustMat,w_LMMSE,noise,prelogFactor);

[SE_LPMMSE,SINR_LPMMSE, signal_LPMMSE, interf_LPMMSE] = SE_calculate(num_AP,num_UE,numAntennas,h,clustMat,w_LPMMSE,noise,prelogFactor);


% [SE_ZF,SINR_ZF] = SE_calculate(num_AP,num_UE,h,D,w_ZF,noise,prelogFactor);

SE_MR_sorted = sort(SE_MR);
CDF_MR = (1:length(SE_MR_sorted)) / length(SE_MR_sorted);

SE_LMMSE_sorted = sort(SE_LMMSE);
CDF_LMMSE = (1:length(SE_LMMSE_sorted)) / length(SE_LMMSE_sorted);

SE_LPMMSE_sorted = sort(SE_LPMMSE);
CDF_LPMMSE = (1:length(SE_LPMMSE_sorted)) / length(SE_LPMMSE_sorted);

% SE_ZF_sorted = sort(SE_ZF);
% CDF_ZF = (1:length(SE_ZF_sorted)) / length(SE_ZF_sorted);

figure;
plot(SE_MR_sorted, CDF_MR, 'r-', ...    
     SE_LMMSE_sorted, CDF_LMMSE, 'b--', ... 
     SE_LPMMSE_sorted, CDF_LPMMSE, 'k:','LineWidth', 2); 
xlabel('Spectral Efficiency (bps/Hz)');
ylabel('CDF');
title('CDF of Spectral Efficiency for UEs');
legend('MR', 'L-MMSE', 'LP-MMSE');
grid on;
