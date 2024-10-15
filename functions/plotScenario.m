function plotScenario(APposx, APposy, UEposx, UEposy, APclusters, UEclusters, squareLength, masterIdx, masterGain)
    figure;
    hold on;
    % Area
    rectangle('Position', [0, 0, squareLength, squareLength], 'EdgeColor', 'k', 'LineWidth', 2);
    axis([0 squareLength 0 squareLength]);
    % APs
    scatter(APposx, APposy, [], APclusters, 'filled', 'v', 'SizeData', 80,...
            'MarkerEdgeColor', 'k','DisplayName', 'APs');
    %UEs
    scatter(UEposx, UEposy, [], UEclusters, 'filled', 'o', 'SizeData', 80, ...
           'MarkerEdgeColor', 'k', 'DisplayName', 'UEs');
    
    xlabel(['X Position (', num2str(squareLength), ' m)']);
    ylabel(['Y Position (', num2str(squareLength), ' m)']);
    title('Cell-free massive MIMO with Fixed AP Placement in Grid');
    
    legend('APs', 'UEs');

    for k = 1:length(masterIdx)
        UEx = UEposx(k);
        UEy = UEposy(k);
        APidx = masterIdx(k);
        APx = APposx(APidx);
        APy = APposy(APidx);
        if norm([UEx UEy] - [APx APy]) < squareLength/sqrt(2)
            plot([UEx APx], [UEy APy], "r--", "HandleVisibility","off")
        else
            APP = 2*[UEx UEy] - [APx APy];
            UEP = 2*[APx APy] - [UEx UEy];
            plot([UEx APP(1)], [UEy APP(2)], "r--", "HandleVisibility","off")
            plot([UEP(1) APx], [UEP(2) APy], "r--", "HandleVisibility","off")
        end
        % text(mean([APx UEx]), mean([APy, UEy]), sprintf("%.0f", masterGain(k)))
    end
    
    grid on;
end