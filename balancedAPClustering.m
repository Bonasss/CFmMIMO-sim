function [D, APclusters, UEclusters] = balancedAPClustering(gain, numAP, numUE, APx, APy, UEx, UEy)
    % dynamicClustering: 使用基于AP-UE比值的AP分配
    % 确保每个集群中AP和UE的比值大致相等

    %% Step 1: 计算全局AP-UE比值
    totalUE = numUE;
    totalAP = numAP;
    globalAPtoUERatio = totalAP / totalUE;

    %% Step 2: DBSCAN 聚类
    epsilon = 150;  % 定义聚类半径，单位：米
    minPoints = 1;  % 定义核心点的最小邻域点数
    UE_positions = [UEx' UEy'];

    % 运行 DBSCAN 聚类
    clusterIndices = dbscan(UE_positions, epsilon, minPoints);
    uniqueClusters = unique(clusterIndices(clusterIndices > 0));  % 忽略噪声点的集群

    % 将噪声点划分到最近的集群
    centroids = zeros(length(uniqueClusters), 2);  % 每行存储一个集群质心的坐标
    for idx = 1:length(uniqueClusters)
        clusterIdx = uniqueClusters(idx);
        clusterUEs = find(clusterIndices == clusterIdx);
        centroids(idx, :) = mean(UE_positions(clusterUEs, :), 1);
    end

    noisePoints = find(clusterIndices == -1);
    for i = 1:length(noisePoints)
        noisePoint = noisePoints(i);
        distances = vecnorm(UE_positions(noisePoint, :) - centroids, 2, 2);
        [~, closestCluster] = min(distances);
        clusterIndices(noisePoint) = uniqueClusters(closestCluster);
    end

    % 更新后的集群分配
    UEclusters = clusterIndices;

    %% Step 3: 根据每个集群的UE数量，计算需要分配的AP数量
    % 计算每个集群的UE数量
    clusterUECounts = histcounts(UEclusters(UEclusters > 0), 1:max(UEclusters)+1);

    % 计算每个集群应分配的AP数量
    APsPerCluster = clusterUECounts * globalAPtoUERatio;

    % 将APsPerCluster取整，并确保至少分配一个AP
    APsPerCluster = max(round(APsPerCluster), 1);

    %% Step 4: 调整AP数量以满足总AP数量的限制
    while sum(APsPerCluster) > numAP
        % 找到AP-UE比值最高的集群，减少其AP数量
        [~, idx] = max(APsPerCluster ./ clusterUECounts);
        if APsPerCluster(idx) > 1
            APsPerCluster(idx) = APsPerCluster(idx) - 1;
        else
            % 如果已经为1，寻找下一个
            APsPerCluster(idx) = APsPerCluster(idx);
        end
    end

    while sum(APsPerCluster) < numAP
        % 找到AP-UE比值最低的集群，增加其AP数量
        [~, idx] = min(APsPerCluster ./ clusterUECounts);
        APsPerCluster(idx) = APsPerCluster(idx) + 1;
    end

    %% Step 5: 计算每个 AP 对各个集群的贡献度（基于增益）
    contributionMatrix = zeros(numAP, length(uniqueClusters));
    for idx = 1:length(uniqueClusters)
        clusterIdx = uniqueClusters(idx);
        clusterUEs = find(UEclusters == clusterIdx);
        for apIdx = 1:numAP
            contributionMatrix(apIdx, idx) = mean(gain(apIdx, clusterUEs));
        end
    end

    %% Step 6: 按照贡献度分配AP
    assignedAPs = [];  % 记录已分配的 AP
    clusterAssignedAPs = cell(length(uniqueClusters), 1);

    % 创建贡献度排序列表，将 AP-集群对按照贡献度降序排序
    [sortedValues, sortedIndices] = sort(contributionMatrix(:), 'descend');
    [sortedAPIdx, sortedClusterIdx] = ind2sub(size(contributionMatrix), sortedIndices);

    % 按照贡献度优先进行分配，同时满足每个集群的 AP 数量需求
    for i = 1:length(sortedValues)
        apIdx = sortedAPIdx(i);
        clusterListIdx = sortedClusterIdx(i);  % 注意这里使用的是列表索引
        clusterIdx = uniqueClusters(clusterListIdx);  % 获取实际的集群编号

        % 检查 AP 是否已被分配，且当前集群的需求是否已满足
        if ismember(apIdx, assignedAPs) || length(clusterAssignedAPs{clusterListIdx}) >= APsPerCluster(clusterListIdx)
            continue;
        end

        % 分配 AP 给当前集群
        APclusters(apIdx) = clusterIdx;
        clusterAssignedAPs{clusterListIdx} = [clusterAssignedAPs{clusterListIdx}, apIdx];
        assignedAPs = [assignedAPs; apIdx];

        % 让分配的 AP 为集群内所有 UE 提供服务
        clusterUEs = find(UEclusters == clusterIdx);
        for ue = clusterUEs'
            D(apIdx, ue) = 1;
        end
    end

    %% Step 7: 检查未满足需求的集群并进行调整
    for idx = 1:length(uniqueClusters)
        clusterIdx = uniqueClusters(idx);
        if length(clusterAssignedAPs{idx}) < APsPerCluster(idx)
            % 为未满足需求的集群分配剩余的 AP（按贡献度递减）
            remainingAPs = setdiff(1:numAP, assignedAPs);
            remainingContributions = contributionMatrix(remainingAPs, idx);
            [~, sortedRemainingIdx] = sort(remainingContributions, 'descend');
            additionalAPs = remainingAPs(sortedRemainingIdx);
            neededAPs = min(APsPerCluster(idx) - length(clusterAssignedAPs{idx}), length(additionalAPs));

            % 分配额外的 AP
            for j = 1:neededAPs
                apIdx = additionalAPs(j);
                APclusters(apIdx) = clusterIdx;
                clusterAssignedAPs{idx} = [clusterAssignedAPs{idx}, apIdx];
                assignedAPs = [assignedAPs; apIdx];
                for ue = find(UEclusters == clusterIdx)'
                    D(apIdx, ue) = 1;
                end
            end
        end
    end

    %% Step 8: 输出并验证结果
    for idx = 1:length(uniqueClusters)
        clusterIdx = uniqueClusters(idx);
        numUEsInCluster = clusterUECounts(idx);
        numAPsInCluster = length(clusterAssignedAPs{idx});
        apToUERatio = numAPsInCluster / numUEsInCluster;
        disp(['Cluster ', num2str(clusterIdx), ': UEs = ', num2str(numUEsInCluster), ', APs = ', num2str(numAPsInCluster), ', AP/UE Ratio = ', num2str(apToUERatio)]);
    end
end
