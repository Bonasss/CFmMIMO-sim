%% 

clc
clear
close all
addpath("../functions/")
%% Scenario
% Parameter definition

% rng(80)

squareLength = 1000;

num_AP = 16;
num_UE = 16;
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

tau_c = 100; % Length of coherence block
tau_p = 16; % Length of pilot sequences
prelogFactor = (1-tau_p/tau_c);
rho_max = 200; % Total downlink transmit power per AP (mW)
bw = 20e6; % Bandwidth in Hz
noiseFigure = 7; % Noise figure in dB
alpha = 36.7; % Path loss exponent
constantTerm = -30.5; % Constant term in path loss model
sigma_sf = 4; % Shadow fading standard deviation
ASD_varphi = deg2rad(1);
ASD_theta = deg2rad(1);
antennaSpacing = 1/2;

% pilotIndex = randi([1, tau_p], num_UE, 1);  % Randomly assign pilot indices
pilotIndex1 = mod(1:num_UE, 8);
pilotIndex2 = mod(1:num_UE, tau_p);

% Channel modeling
% APpositions = AP_positions_x + 1i*AP_positions_y;
% UEpositions = UE_positions_x + 1i*UE_positions_y;
% [gainOverNoisedB, R] = channelModelingFromScenario( ...
%     numAntennas, APpositions, UEpositions, distanceVertical, bw, noiseFigure, alpha, constantTerm, ...
%     sigma_sf, ASD_varphi, ASD_theta, antennaSpacing, seed);

% Channel modeling
[R, h, noiseVardbW] = channelModeling(...
    num_AP, num_UE, numAntennas, distances);
B = zeros(numAntennas, numAntennas, num_AP, num_UE);

% Channel estimate
etas = logspace(-6, 2);
% thNMSEs = zeros(length(etas), num_AP, num_UE);
% thContNMSEs = zeros(length(etas), num_AP, num_UE);

thNMSEs = zeros(length(etas), 1);
thContNMSEs = zeros(length(etas), 1);

for eta = etas

%     [~, ~, ~, hhat1, NMSEs1] = estimateAllChannels(num_AP, num_UE, numAntennas, R, h, ...
%                                               8, pilotIndex1, eta, noiseVardbW);
%     [~, ~, ~, hhat2, NMSEs2] = estimateAllChannels(num_AP, num_UE, numAntennas, R, h, ...
%                                               tau_p, pilotIndex2, eta, noiseVardbW);
% 
%     thContNMSEs(etas == eta, :, :) = NMSEs1;
%     thNMSEs(etas == eta, :, :) = NMSEs2;
% 
% end
% Loop over all APs
    for l=1:num_AP
        for k=1:num_UE
        corrMat1 = pilotCorrelMat(k, 8, pilotIndex1, eta, R(:, :, l, :), db2pow(noiseVardbW));
        [B1(:,:, l, k), hhat1(:, l, k), C1] = estimateChannel(eta, 8, ...
                                        squeeze(R(:, :, l, k)), corrMat1, h(:,l,k));
    
        corrMat2 = pilotCorrelMat(k, tau_p, pilotIndex2, eta, R(:, :, l, :), db2pow(noiseVardbW));
        [B2(:,:, l, k), hhat2(:, l, k), C2] = estimateChannel(eta, tau_p, ...
                                        squeeze(R(:, :, l, k)), corrMat2, h(:,l,k));
    
        thNMSEs(etas == eta) = thNMSEs(etas == eta) + trace(C2)/trace(R(:,:,l,k));
        thContNMSEs(etas == eta) = thContNMSEs(etas == eta) + trace(C1)/trace(R(:,:,l,k));
        end
    end
    thNMSEs(etas == eta) = thNMSEs(etas == eta)/(num_UE * num_AP);
    thContNMSEs(etas == eta) = thContNMSEs(etas == eta)/(num_UE * num_AP);
end

%% Plots
figure
% plot(etas, mean(thContNMSEs, [2 3]))
% hold on
% plot(etas, mean(thNMSEs, [2 3]))
semilogx(etas, thContNMSEs)
hold on
plot(etas, thNMSEs)
xlabel("UE power [W]")
ylabel("NMSE")
legend("$K = 2\tau_p$", "$K = \tau_p$", ...
    "Interpreter", "Latex")
grid on