function plotScenario(APposx, APposy, UEposx, UEposy, APclusters, UEclusters, squareLength, masterIdx, pilotIndex)

figure("Position", [100 20 720 720]);
hold on;
% Area
% rectangle('Position', [0, 0, squareLength, squareLength], 'EdgeColor', 'k', 'LineWidth', 2);
axis([0 squareLength 0 squareLength]);
% APs
scatter(APposx, APposy, [], APclusters, 'filled', 'v', 'SizeData', 80,...
    'MarkerEdgeColor', 'k','DisplayName', 'APs');
%UEs
scatter(UEposx, UEposy, [], UEclusters, 'filled', 'o', 'SizeData', 80, ...
    'MarkerEdgeColor', 'k', 'DisplayName', 'UEs');

xlabel(['X Position (', num2str(squareLength), ' m)']);
ylabel(['Y Position (', num2str(squareLength), ' m)']);
xticks(linspace(0, squareLength ,11))
yticks(linspace(0, squareLength ,11))

legend('APs', 'UEs');

for k = 1:length(masterIdx)
    UEx = UEposx(k);
    UEy = UEposy(k);
    APidx = masterIdx(k);
    APx = APposx(APidx);
    APy = APposy(APidx);
    if (abs(UEx - APx) > squareLength/2)
        APxP = 2*UEx - APx;
        UExP = 2*APx - UEx;
    else
        APxP = APx;
        UExP = UEx;
    end
    
    if (abs(UEy - APy) > squareLength/2)
        APyP = 2*UEy - APy;
        UEyP = 2*APy - UEy;
    else
        APyP = APy;
        UEyP = UEy;
    end
    
    if all([APxP APyP] == [APx APy])
        plot([UEx APx], [UEy APy], "r--", "HandleVisibility","off")
    else
        plot([UEx APxP], [UEy APyP], "r--", "HandleVisibility","off")
        plot([UExP APx], [UEyP APy], "r--", "HandleVisibility","off")
    end
    % text(mean([APx UEx]), mean([APy, UEy]), sprintf("%.0f", masterGain(k)))
end

for k = 1:length(pilotIndex)
    text(UEposx(k)-8, UEposy(k), int2str(pilotIndex(k)), "HorizontalAlignment", "right")
end

grid on
box on
end