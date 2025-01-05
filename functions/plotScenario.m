function plotScenario(APposx, APposy, UEposx, UEposy, APclusters, UEclusters, squareLength, masterIdx, pilotIndex)
    % Plots the scenario with APs and UEs in a square area with wrap-around connections

    figure("Position", [100 20 720 720]);
    hold on;
    axis([0 squareLength 0 squareLength]);

    % 获取唯一集群编号，并为每个集群分配独立颜色
    uniqueClusters = unique(UEclusters);
    numClusters = length(uniqueClusters);
    colors = hsv(numClusters); % 使用 colormap 为每个集群生成颜色

    % 按集群颜色绘制 AP 和 UE
    for i = 1:numClusters
        clusterColor = colors(i, :); % 颜色为 RGB 三元组
        clusterUEs = find(UEclusters == uniqueClusters(i));
        clusterAPs = find(APclusters == uniqueClusters(i));

        % 过滤掉超出范围的 AP 索引
        clusterAPs = clusterAPs(clusterAPs <= length(APposx));

        % 绘制 UE
        scatter(UEposx(clusterUEs), UEposy(clusterUEs), 80, 'o', 'filled', ...
            'MarkerEdgeColor', 'k', 'MarkerFaceColor', clusterColor, ...
            'DisplayName', ['UE Cluster ', num2str(uniqueClusters(i))]);

        % 绘制 AP
        scatter(APposx(clusterAPs), APposy(clusterAPs), 80, 'v', 'filled', ...
            'MarkerEdgeColor', 'k', 'MarkerFaceColor', clusterColor, ...
            'DisplayName', ['AP Cluster ', num2str(uniqueClusters(i))]);
    end

    %master AP
    for k = 1:length(masterIdx)
        UEx = UEposx(k);
        UEy = UEposy(k);
        APidx = masterIdx(k);
        APx = APposx(APidx);
        APy = APposy(APidx);
        clusterIdx = UEclusters(k);
        clusterColor = colors(find(uniqueClusters == clusterIdx, 1), :);

        plot([UEx, APx], [UEy, APy], "r--", "Color", clusterColor, "HandleVisibility", "off");
    end

    % 绘制 pilot 分配的标签
    for k = 1:length(pilotIndex)
        text(UEposx(k) - 8, UEposy(k), int2str(pilotIndex(k)), "HorizontalAlignment", "right");
    end

    xlabel(['X Position (', num2str(squareLength), ' m)']);
    ylabel(['Y Position (', num2str(squareLength), ' m)']);
    xticks(linspace(0, squareLength, 11));
    yticks(linspace(0, squareLength, 11));
    legend();
    grid on;
    box on;
end
