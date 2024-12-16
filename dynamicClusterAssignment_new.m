function D = dynamicClusterAssignment(gain, numAP, numUE, APsPerCluster, pilotAssignments)
    % Dynamic clustering algorithm with added constraints and pilot control.

    % Input parameters:
    % gain          : [numAP x numUE] Gain matrix
    % numAP         : Number of Access Points (APs)
    % numUE         : Number of User Equipments (UEs)
    % APsPerCluster : Number of APs per cluster
    % pilotAssignments : [1 x numUE] Pilot assignments for UEs (e.g., integers representing pilot codes)

    % Output parameters:
    % D : [numAP x numUE] Assignment matrix

    % =================== Dynamically calculate maxLoadPerAP ===================
    averageLoadPerAP = ceil((numUE * APsPerCluster) / numAP);
    overloadFactor = 1.4; % Overload factor
    threshold_gain = 13;
    if numUE < 0.5 * numAP
        maxLoadPerAP = 4;
    else
        maxLoadPerAP = ceil(averageLoadPerAP * overloadFactor);
    end

    % Initialize the assignment matrix and AP load
    D = zeros(numAP, numUE);
    AP_load = zeros(numAP, 1);

    gainThresholdHighPerUE = zeros(1, numUE);
    gainThresholdLowPerUE = zeros(1, numUE);

    % Initialize the high-gain connection matrix
    isHighGainConnection = false(numAP, numUE);

    % =================== Initial assignment phase ===================
    for ue_index = 1:numUE
        gain_vector = gain(:, ue_index);

        % Calculate gain percentiles
        sorted_gain = sort(gain_vector, 'descend');
        highGainPercentile = 5;
        lowGainPercentile = 30;
        gainThresholdHighPerUE(ue_index) = prctile(gain_vector, 100 - highGainPercentile);
        gainThresholdLowPerUE(ue_index) = prctile(gain_vector, 100 - lowGainPercentile);

        % Get indices of APs that meet the minimum gain threshold
        candidate_APs = find(gain_vector >= gainThresholdLowPerUE(ue_index));

        % If no APs meet the minimum gain threshold, choose the AP with the highest gain
        if isempty(candidate_APs)
            [~, max_gain_ap] = max(gain_vector);
            candidate_APs = max_gain_ap;
        end

        % Compute composite scores (considering gain and load)
        alpha = 0.8; % Weight parameter, adjusting the influence of gain and load
        max_gain = max(gain_vector);
        min_gain = min(gain_vector);
        normalized_gain = (gain_vector(candidate_APs) - min_gain) / (max_gain - min_gain + eps);
        normalized_load = AP_load(candidate_APs) / maxLoadPerAP;
        % Compute composite scores
        scores = alpha * normalized_gain - (1 - alpha) * normalized_load;

        % Sort based on composite scores
        [~, sorted_indices] = sort(scores, 'descend');
        sorted_APs = candidate_APs(sorted_indices);

        assigned_APs = 0;
        i = 1;
        while assigned_APs < APsPerCluster && i <= length(sorted_APs)
            ap_idx = sorted_APs(i);
            gain_ap_ue = gain_vector(ap_idx);

            % Check if it is a high-gain connection
            if gain_ap_ue >= gainThresholdHighPerUE(ue_index)
                % High-gain connection, force assign even if overloaded
                D(ap_idx, ue_index) = 1;
                AP_load(ap_idx) = AP_load(ap_idx) + 1;
                isHighGainConnection(ap_idx, ue_index) = true;
                assigned_APs = assigned_APs + 1;
            else
                % For normal connection, only assign if the gain is within threshold_gain dB of max gain
                if AP_load(ap_idx) < maxLoadPerAP
                    if gain_ap_ue >= (max_gain - threshold_gain)
                        D(ap_idx, ue_index) = 1;
                        AP_load(ap_idx) = AP_load(ap_idx) + 1;
                        assigned_APs = assigned_APs + 1;
                    end
                end
            end
            i = i + 1;
        end

        % =================== If UE is not fully assigned, stop assigning ===================
        if assigned_APs < APsPerCluster
            fprintf('UE %d could not be assigned to enough APs. Stopped assignment.\n', ue_index);
        end
    end

    % =================== Handle pilot conflicts ===================
    for ap_idx = 1:numAP
        connected_UEs = find(D(ap_idx, :) == 1);
        if numel(connected_UEs) > 1
            % Check for duplicate pilot assignments
            [unique_pilots, ~, pilot_counts] = unique(pilotAssignments(connected_UEs));
            duplicate_pilots = unique_pilots(histcounts(pilot_counts, 1:length(unique_pilots) + 1) > 1);

            for pilot = duplicate_pilots'
                % Identify UEs with the conflicting pilot
                conflicting_UEs = connected_UEs(pilotAssignments(connected_UEs) == pilot);

                % Drop the UE with the lowest gain (without considering load)
                [~, min_gain_idx] = min(gain(ap_idx, conflicting_UEs));
                ue_to_drop = conflicting_UEs(min_gain_idx);

                % Remove the UE from this AP
                D(ap_idx, ue_to_drop) = 0;
                AP_load(ap_idx) = AP_load(ap_idx) - 1;
                fprintf('Pilot conflict resolved: Dropped UE %d from AP %d due to pilot conflict.\n', ue_to_drop, ap_idx);

                
            end
        end
    end

    % =================== Debugging Information ===================
    for ue_index = 1:numUE
        assigned_APs = sum(D(:, ue_index));
        fprintf('UE %d is assigned to %d AP(s).\n', ue_index, assigned_APs);
    end

    for ap_idx = 1:numAP
        fprintf('AP %d has a load of %d.\n', ap_idx, AP_load(ap_idx));
    end
    fprintf('Dynamically calculated maxLoadPerAP for each AP: %d\n', maxLoadPerAP);
end
