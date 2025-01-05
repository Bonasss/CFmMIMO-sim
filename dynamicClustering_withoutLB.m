function D = dynamicClustering_withoutLB(gain, numAP, numUE, APsPerCluster)
    % This function implements the dynamic clustering algorithm.
    % The algorithm assigns each UE to the APs with the highest gain.
    % Inputs:
    % ----------------
    % gain : matrix [L x K] : Gain between each AP and UE
    % numAP : integer : Number of APs
    % numUE : integer : Number of UEs
    % APsPerCluster : integer : Number of APs per cluster
    %
    % Outputs:
    % ----------------
    % D : matrix [L x K] : Assignment matrix, where D(l,k) = 1 if UE k is assigned to AP l

    D = zeros(numAP, numUE);  % Initialize the assignment matrix
    
    APsPerCluster =5;
    for ue_index = 1:numUE
        % Get the gain vector for the current UE
        gain_vector = gain(:, ue_index);
        
        % Find the indices of the top N APs based on gain
        [~, top_AP_indices] = maxk(gain_vector, APsPerCluster);
        
        % Assign the selected APs to the UE
        D(top_AP_indices, ue_index) = 1;  
    end
end