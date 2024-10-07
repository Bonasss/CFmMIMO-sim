%% Predefined clusters script
% The following script generates a scenario with equispaced APs and
% uniformly distributed UEs in a square area. 4 network-centric clusters
% are hardcoded. The UE is assigned to the cluster of the AP closest to it.

clc
clear
close all
addpath("../functions/")

% Parameter definition
area_length = 1000;
area_width = 1000;

num_AP = 16;
num_UE = 15000;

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
distances = computePairwiseDist(AP_positions_x, AP_positions_y, ...
                                UE_positions_x, UE_positions_y, ...
                                10, area_length);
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