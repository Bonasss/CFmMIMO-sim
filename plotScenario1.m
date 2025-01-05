function plotScenario1(APposx, APposy, UEposx, UEposy, APclusters, UEclusters, squareLength, masterIdx, pilotIndex)

% Plots the scenario with APs and UEs in a square area
% with wrap-around connections
%
% INPUTS:
% APposx : vector : x-coordinate of the APs
% APposy : vector : y-coordinate of the APs
% UEposx : vector : x-coordinate of the UEs
% UEposy : vector : y-coordinate of the UEs
% APclusters : matrix [L x K] or vector : APs clusters, if a vector is given, the elements are the cluster number
%                                         if a matrix is given, element (l, k) is 1 if the AP l serves UE k
% UEclusters : vector [L x K] : UEs clusters
% squareLength : integer : Size of the square area
% masterIdx : vector : Index of the master AP for each UE
% pilotIndex : vector : Index of the pilot assigned to each UE

figure("Position", [100 20 720 720]);
hold on;
% Area
% rectangle('Position', [0, 0, squareLength, squareLength], 'EdgeColor', 'k', 'LineWidth', 2);
axis([0 squareLength 0 squareLength]);
%UEs
scatter(UEposx, UEposy, [], UEclusters, 'filled', 'o', 'SizeData', 80, ...
    'MarkerEdgeColor', 'k', 'DisplayName', 'UEs');

if numel(APclusters) == length(APposx)
    % If the clusters are not overlapping paint them by color
    scatter(APposx, APposy, [], APclusters, 'filled', 'v', 'SizeData', 80,...
        'MarkerEdgeColor', 'k','DisplayName', 'APs');
else
    scatter(APposx, APposy, 'filled', 'v', 'SizeData', 80,...
    'MarkerEdgeColor', 'k','DisplayName', 'APs');
end

% Draw lines connecting UEs with masters
for k = 1:length(masterIdx)
    UEx = UEposx(k);
    UEy = UEposy(k);
    APidx = masterIdx(k);
    APx = APposx(APidx);
    APy = APposy(APidx);
    drawSegment(UEx, UEy, APx, APy, squareLength, "r--") 

    % Draw remaining APs in the cluster
    for l = 1:length(APposx)

        if l == APidx
            continue
        end

        if (size(APclusters, 1) == length(APposx)) && (APclusters(l, k) == 1)
            APx = APposx(l);
            APy = APposy(l);
            drawSegment(UEx, UEy, APx, APy, squareLength, "k--") 
        end

    end

end

% plot the pilot assignment
for k = 1:length(pilotIndex)
    text(UEposx(k)-8, UEposy(k), int2str(pilotIndex(k)), "HorizontalAlignment", "right")
end

xlabel(['X Position (', num2str(squareLength), ' m)']);
ylabel(['Y Position (', num2str(squareLength), ' m)']);
xticks(linspace(0, squareLength ,11))
yticks(linspace(0, squareLength ,11))

legend();

grid on
box on
end

% Helper function

function drawSegment(UEx, UEy, APx, APy, squareLength, lineStyle)
    % Draws a line connecting AP and UE in a wrapped world
    % using the specifications in lineStyle

    % Calculate if the shortest ditance goes through the side edges
    if (abs(UEx - APx) > squareLength/2)
        APxP = APx - sign(APx - UEx) * squareLength;
        UExP = UEx + sign(APx - UEx) * squareLength;
    else
        APxP = APx;
        UExP = UEx;
    end
        
    % Calculate if the shortest ditance goes through the top and bottom edges
    if (abs(UEy - APy) > squareLength/2)
        APyP = APy - sign(APy - UEy) * squareLength;
        UEyP = UEy + sign(APy - UEy) * squareLength;
    else
        APyP = APy;
        UEyP = UEy;
    end
    
    % Plot
    if all([APxP APyP] == [APx APy])
        plot([UEx APx], [UEy APy], lineStyle, "HandleVisibility","off")
    else
        plot([UEx APxP], [UEy APyP], lineStyle, "HandleVisibility","off")
        plot([UExP APx], [UEyP APy], lineStyle, "HandleVisibility","off")
    end

end