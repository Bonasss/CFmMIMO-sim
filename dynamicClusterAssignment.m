function [D, APclusters, UEclusters] = dynamicClusterAssignment(gain, numAP, numUE, APx, APy, UEx, UEy)
    % dynamicClusterAssignment: 为每个UE集群分配一组AP，让AP共同服务集群内所有UE
    % 使用DBSCAN进行聚类，并将噪声点分配到最近的集群，同时优化AP和UE的比值

    %% Step 1: DBSCAN聚类对UE进行聚类
    epsilon = 150;        % DBSCAN邻域半径参数，单位：米
    minpts = 1;           % DBSCAN最小点数参数
    UE_positions = [UEx' UEy'];

    % 使用DBSCAN聚类
    clusterIndices = dbscan(UE_positions, epsilon, minpts);
    uniqueClusters = unique(clusterIndices);
    uniqueClusters = uniqueClusters(uniqueClusters > 0);  % 忽略噪声点
    numClusters = numel(uniqueClusters);                   % 有效集群数量

    % 重新索引集群，使得集群编号连续
    clusterMap = containers.Map(num2cell(uniqueClusters), num2cell(1:numClusters));
    for i = 1:numUE
        if clusterIndices(i) > 0
            clusterIndices(i) = clusterMap(clusterIndices(i));
        end
    end

    % 更新后的集群分配
    UEclusters = clusterIndices;

    % 初始化AP-UE关联矩阵和AP集群标记向量
    D = zeros(numAP, numUE);
    APclusters = zeros(numAP, 1);

    %% Step 2: 计算每个集群的UE数量
    clusterUECounts = histcounts(UEclusters, 1:(numClusters+1));

    %% Step 3: 计算全局AP-UE比值，并分配AP数量
    globalAPtoUERatio = numAP / numUE;
    APsPerCluster = max(round(clusterUECounts * globalAPtoUERatio), 1);

    % 调整APsPerCluster，使其总和等于numAP
    while sum(APsPerCluster) > numAP
        % 找到AP-UE比值最高的集群，减少其AP数量
        [~, idx] = max(APsPerCluster ./ clusterUECounts);
        if APsPerCluster(idx) > 1
            APsPerCluster(idx) = APsPerCluster(idx) - 1;
        else
            break; % 如果AP数量已经为1，停止减少
        end
    end

    while sum(APsPerCluster) < numAP
        % 找到AP-UE比值最低的集群，增加其AP数量
        [~, idx] = min(APsPerCluster ./ clusterUECounts);
        APsPerCluster(idx) = APsPerCluster(idx) + 1;
    end

    %% Step 4: 计算每个AP对各个集群的贡献度（基于增益）
    contributionMatrix = zeros(numAP, numClusters);
    for clusterIdx = 1:numClusters
        clusterUEs = find(UEclusters == clusterIdx);
        if isempty(clusterUEs)
            continue;
        end
        contributionMatrix(:, clusterIdx) = mean(gain(:, clusterUEs), 2);
    end

    %% Step 5: 按照贡献度排序并分配AP
    % 创建一个AP-Cluster对的列表，按贡献度降序排序
    [sortedValues, sortedIndices] = sort(contributionMatrix(:), 'descend');
    [sortedAPIdx, sortedClusterIdx] = ind2sub(size(contributionMatrix), sortedIndices);

    assignedAPs = false(numAP, 1);       % 标记AP是否已分配
    clusterAssignedAPs = cell(numClusters, 1); % 每个集群分配的AP列表

    for i = 1:length(sortedValues)
        apIdx = sortedAPIdx(i);
        clusterIdx = sortedClusterIdx(i);

        % 检查AP是否已被分配，且当前集群的AP需求是否已满足
        if assignedAPs(apIdx) || length(clusterAssignedAPs{clusterIdx}) >= APsPerCluster(clusterIdx)
            continue;
        end

        % 分配AP给当前集群
        APclusters(apIdx) = clusterIdx;
        clusterAssignedAPs{clusterIdx} = [clusterAssignedAPs{clusterIdx}, apIdx];
        assignedAPs(apIdx) = true;

        % 更新AP-UE关联矩阵
        clusterUEs = find(UEclusters == clusterIdx);
        D(apIdx, clusterUEs) = 1;
    end

    %% Step 6: 检查未满足需求的集群并进行调整
    remainingAPs = find(~assignedAPs);
    for clusterIdx = 1:numClusters
        while length(clusterAssignedAPs{clusterIdx}) < APsPerCluster(clusterIdx) && ~isempty(remainingAPs)
            % 找到剩余AP中对当前集群贡献度最高的AP
            currentContributions = contributionMatrix(remainingAPs, clusterIdx);
            [~, maxIdx] = max(currentContributions);
            if currentContributions(maxIdx) <= 0
                break; % 如果没有AP对当前集群有贡献度，停止分配
            end
            apToAssign = remainingAPs(maxIdx);

            % 分配AP给当前集群
            APclusters(apToAssign) = clusterIdx;
            clusterAssignedAPs{clusterIdx} = [clusterAssignedAPs{clusterIdx}, apToAssign];
            assignedAPs(apToAssign) = true;
            D(apToAssign, find(UEclusters == clusterIdx)) = 1;

            % 更新剩余AP列表
            remainingAPs(maxIdx) = [];
        end
    end

    %% Step 7: 处理噪声点
    noiseUEs = find(UEclusters == 0);
    for ue = noiseUEs'
        % 计算该噪声UE到所有AP的距离
        distances = sqrt((APx - UEx(ue)).^2 + (APy - UEy(ue)).^2);
        [~, closestAP] = min(distances);

        % 将噪声UE分配给最近的AP
        D(closestAP, ue) = 1;

        % 如果该AP未被分配到任何集群，则分配给最近集群
        if APclusters(closestAP) == 0
            if numClusters > 0
                clusterCentroids = zeros(numClusters, 2);
                for clusterIdx = 1:numClusters
                    clusterUEs = find(UEclusters == clusterIdx);
                    if ~isempty(clusterUEs)
                        clusterCentroids(clusterIdx, :) = mean(UE_positions(clusterUEs, :), 1);
                    else
                        clusterCentroids(clusterIdx, :) = inf(1, 2);
                    end
                end
                distancesToClusters = vecnorm([APx(closestAP), APy(closestAP)] - clusterCentroids, 2, 2);
                [~, closestCluster] = min(distancesToClusters);
                APclusters(closestAP) = closestCluster;
                clusterAssignedAPs{closestCluster} = [clusterAssignedAPs{closestCluster}, closestAP];
            end
        end
    end

    %% Step 8: 输出并验证结果
    fprintf('AP分配结果:\n');
    for clusterIdx = 1:numClusters
        numUEsInCluster = sum(UEclusters == clusterIdx);
        numAPsInCluster = length(clusterAssignedAPs{clusterIdx});
        apToUERatio = numAPsInCluster / numUEsInCluster;
        fprintf('Cluster %d: UEs = %d, APs = %d, AP/UE Ratio = %.2f\n', ...
                clusterIdx, numUEsInCluster, numAPsInCluster, apToUERatio);
    end

    if ~isempty(noiseUEs)
        fprintf('噪声UE分配结果:\n');
        for ue = noiseUEs'
            closestAP = find(D(:, ue), 1);
            fprintf('UE %d: 分配到AP %d\n', ue, closestAP);
        end
    end
end
