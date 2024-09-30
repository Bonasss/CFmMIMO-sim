%% Predefined clusters script
% The following script generates a scenario with equispaced APs and
% uniformly distributed UEs in a square area. 4 network-centric clusters
% are hardcoded. The UE is assigned to the cluster of the AP closest to it.

clc
clear
close all

% Parameter definition
areaLength = 100;
areaWidth = 100;

numAP = 16;
numUE = 15;

numAProws = floor(sqrt(numAP));
numAPcols = ceil(sqrt(numAP));

x_spacing = areaLength / (numAPcols + 1);
y_spacing = areaWidth / (numAProws + 1);

% Initialization of AP postions
APposx = zeros(1, numAP);
APposy = zeros(1, numAP);

% Initialization of cluster assignment to APs
APclusters = zeros(1, numAP);

idx = 1;
for row = 1:numAProws
    for col = 1:numAPcols
        APposx(idx) = col * x_spacing;
        APposy(idx) = row * y_spacing;
        idx = idx + 1;
        if idx > numAP
            break;
        end
    end
end

% Uniformly place UEs in the area
UEposx = areaLength * rand(1, numUE);
UEposy = areaWidth * rand(1, numUE);

% Generate cluster indices based on the location of the APs
APclusters = APclusters + (APposx < areaWidth/2 & APposy < areaLength/2);
APclusters = APclusters + 2*(APposx < areaWidth/2 & APposy > areaLength/2);
APclusters = APclusters + 3*(APposx > areaWidth/2 & APposy < areaLength/2);
APclusters = APclusters + 4*(APposx > areaWidth/2 & APposy > areaLength/2);

% Compute the distance of each UE from each AP
distances = computePairwiseDist(APposx, APposy, UEposx, UEposy, ...
                                10, areaLength);
% Assign the UEs to the cluster of the AP closest to them
[UEclusters, clustMat] = assignPredefinedClusters(distances, APclusters);
%% plotting
figure;
hold on;
% Area
rectangle('Position', [0, 0, areaLength, areaWidth], 'EdgeColor', 'k', 'LineWidth', 2);
axis([0 areaLength 0 areaWidth]);
% APs
scatter(APposx, APposy, [], APclusters, 'filled', 'v', 'SizeData', 80,...
        'MarkerEdgeColor', 'k','DisplayName', 'APs');
%UEs
scatter(UEposx, UEposy, [], UEclusters, 'filled', 'o', 'SizeData', 80, ...
       'MarkerEdgeColor', 'k', 'DisplayName', 'UEs');

xlabel(['X Position (', num2str(areaLength), ' m)']);
ylabel(['Y Position (', num2str(areaLength), ' m)']);
title('Cell-free massive MIMO with Fixed AP Placement in Grid');

legend('APs', 'UEs');

grid on;

disp('AP positions (x, y):');
disp([APposx' APposy']);
disp('UE positions (x, y):');
disp([UEposx' UEposy']);