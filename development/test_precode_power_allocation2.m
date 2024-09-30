%% test2 precode power allocation

clc
clear
close all

%% Scenario
% Parameter definition
area_length = 100;
area_width = 100;

num_AP = 16;
num_UE = 15;
numAntennas = 4;
distanceVertical = 10;

num_AP_rows = floor(sqrt(num_AP));
num_AP_cols = ceil(sqrt(num_AP));

x_spacing = area_length / (num_AP_cols + 1);
y_spacing = area_width / (num_AP_rows + 1);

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
UE_positions_x = area_length * rand(1, num_UE);
UE_positions_y = area_width * rand(1, num_UE);

% Generate cluster indices based on the location of the APs
APclusters = APclusters + (AP_positions_x < area_width/2 & AP_positions_y < area_length/2);
APclusters = APclusters + 2*(AP_positions_x < area_width/2 & AP_positions_y > area_length/2);
APclusters = APclusters + 3*(AP_positions_x > area_width/2 & AP_positions_y < area_length/2);
APclusters = APclusters + 4*(AP_positions_x > area_width/2 & AP_positions_y > area_length/2);

% Compute the distance of each UE from each AP
distances = computePairwiseDist(AP_positions_x, AP_positions_y, UE_positions_x, UE_positions_y, distanceVertical, area_length);
% Assign the UEs to the cluster of the AP closest to them
[UEclusters, clustMat] = assignPredefinedClusters(distances, APclusters);
%% plotting
figure;
hold on;
% Area
rectangle('Position', [0, 0, area_length, area_width], 'EdgeColor', 'k', 'LineWidth', 2);
axis([0 area_length 0 area_width]);
% APs
scatter(AP_positions_x, AP_positions_y, [], APclusters, 'filled', 'v', 'SizeData', 80,...
        'MarkerEdgeColor', 'k','DisplayName', 'APs');
%UEs
scatter(UE_positions_x, UE_positions_y, [], UEclusters, 'filled', 'o', 'SizeData', 80, ...
       'MarkerEdgeColor', 'k', 'DisplayName', 'UEs');

xlabel(['X Position (', num2str(area_length), ' m)']);
ylabel(['Y Position (', num2str(area_length), ' m)']);
title('Cell-free massive MIMO with Fixed AP Placement in Grid');

legend('APs', 'UEs');

grid on;

disp('AP positions (x, y):');
disp([AP_positions_x' AP_positions_y']);
disp('UE positions (x, y):');
disp([UE_positions_x' UE_positions_y']);

%% SE calculation

tau_c = 300; % Length of coherence block
tau_p = 15; % Length of pilot sequences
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
pilotIndex = 1:15;

seed = 1; 

% Channel modeling
APpositions = AP_positions_x + 1i*AP_positions_y;
UEpositions = UE_positions_x + 1i*UE_positions_y;
[gainOverNoisedB, R] = channelModelingFromScenario( ...
    numAntennas, APpositions, UEpositions, distanceVertical, bw, noiseFigure, alpha, constantTerm, ...
    sigma_sf, ASD_varphi, ASD_theta, antennaSpacing, seed);

B = zeros(numAntennas, numAntennas, num_AP, num_UE);

% Channel estimate
gains = db2pow(gainOverNoisedB);
eta = 10;
for l=1:num_AP
    for k=1:num_UE
    corrMat = pilotCorrelMat(k, tau_p, pilotIndex, eta, R(:, :, l, :), 1);
    B(:,:, l, k) = estimateChannel(eta*gains(l, k), tau_p, squeeze(R(:, :, l, k)), corrMat);
    end
end

% MR precoding function (uplink)
[signal_MR, interf_MR, cont_MR] = MR_precoding_uplink(num_AP, num_UE, B, R, clustMat, pilotIndex, gainOverNoisedB,rho_max);

% MR precoding function (downlink)
% [signal_MR, interf_MR, cont_MR] = MR_precoding_downlink(L, K, B, R, D, pilotIndex, gain,rho_max);


SE_MR = prelogFactor*real(log2(1+(abs(signal_MR).^2) ./ (interf_MR + sum(abs(cont_MR).^2,2) - abs(signal_MR).^2 + 1)));

% Display results
disp('Signal Power received by each UE:');
disp(signal_MR);

disp('Incoherent interference received by each UE:');
disp(interf_MR); 

disp('Coherent interference between UEs:');
disp(cont_MR); 

disp('SE:');
disp(SE_MR); 