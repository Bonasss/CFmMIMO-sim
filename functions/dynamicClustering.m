function D = dynamicClustering(gain, numAP, numUE, APsPerCluster, maxLoadPerAP)
    % dynamicClusteringWithReassignment: Dynamic clustering algorithm based on load
    % First performs initial allocation using the original code, then reassigns overloaded APs
    %
    % Input Parameters:
    % ----------------
    % gain          : [numAP x numUE] matrix, each element represents the gain between an AP and a UE
    % numAP         : Number of APs
    % numUE         : Number of UEs
    % APsPerCluster : Maximum number of APs each UE can connect to
    % maxLoadPerAP  : Maximum load allowed for each AP (maximum number of UEs it can serve)
    %
    % Output Parameters:
    % ----------------
    % D : [numAP x numUE] allocation matrix, D(l,k) = 1 indicates that UE k is assigned to AP l

    % Step 1: Initial Allocation
    APsPerCluster = 4;
    D = zeros(numAP, numUE);  % Initialize allocation matrix
    maxLoadPerAP = 2;
    for ue_index = 1:numUE
        % Get the gain vector for the current UE
        gain_vector = gain(:, ue_index);
        
        % Find the top APsPerCluster APs with the highest gain
        [~, top_AP_indices] = maxk(gain_vector, APsPerCluster);
        
        % Assign these APs to the current UE
        D(top_AP_indices, ue_index) = 1;  
    end

    % Step 2: Calculate AP Load
    AP_load = sum(D, 2);  % Calculate the number of UEs assigned to each AP

    % Step 3: Identify Overloaded APs
    overloaded_APs = find(AP_load > maxLoadPerAP);

    % Step 4: Reassign Overloaded APs
    for ap_idx = overloaded_APs'
        % Find UEs connected to the overloaded AP
        connected_UEs = find(D(ap_idx, :) == 1);
        % Sort these UEs by gain in ascending order (prioritize reassignment of UEs with lower gain on this AP)
        [~, sorted_indices] = sort(gain(ap_idx, connected_UEs), 'ascend');
        % Number of UEs to reassign
        num_to_reassign = AP_load(ap_idx) - maxLoadPerAP;
        % Indices of UEs that need reassignment
        UEs_to_reassign = connected_UEs(sorted_indices(1:num_to_reassign));

        for ue_idx = UEs_to_reassign
            % Unassign from the overloaded AP
            D(ap_idx, ue_idx) = 0;

            % Get the gain vector for the current UE
            gain_vector = gain(:, ue_idx);

            % Calculate adjusted gain (considering AP load as weight)
            AP_load_adjusted = sum(D, 2);  % Updated AP load
            weight = exp(-0.5 * AP_load_adjusted);  % Weight function, can adjust parameters
            adjusted_gain = gain_vector .* weight;

            % Set already assigned APs as unavailable
            assigned_APs = find(D(:, ue_idx) == 1);
            adjusted_gain(assigned_APs) = -inf;

            % Find a new AP for assignment
            [~, sorted_indices_new] = sort(adjusted_gain, 'descend');

            assigned_APs_count = sum(D(:, ue_idx));

            i = 1;
            while assigned_APs_count < APsPerCluster && i <= numAP
                new_ap_idx = sorted_indices_new(i);
                % Check if the load of the new AP exceeds the maximum load
                if AP_load_adjusted(new_ap_idx) < maxLoadPerAP
                    D(new_ap_idx, ue_idx) = 1;
                    AP_load_adjusted(new_ap_idx) = AP_load_adjusted(new_ap_idx) + 1;
                    assigned_APs_count = assigned_APs_count + 1;
                end
                i = i + 1;
            end
        end

        % Update AP load
        AP_load(ap_idx) = sum(D(ap_idx, :));
    end
end
