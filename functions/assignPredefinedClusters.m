function [UEclusters, clustMatrix] = assignPredefinedClusters(distances, APclusters)
     % Takes as input UE-to-AP distances and the predefined clusters
     % and assigns the user to the cluster of the AP nearest to him
     % Parameters:
     % -----------
     % distances = LxK matrix, where L is AP number and K is UE number
     % APclusters = vector of length L containing the cluster assignment of each AP
     % 
     % Returns:
     % --------
     % UEclusters = A vector of length K with the cluster assignment of each UE
     % clustMat = A matrix LxK in which

     [~, idx] = min(distances);
     UEclusters = APclusters(idx);
     clustMatrix = APclusters' == UEclusters;
end