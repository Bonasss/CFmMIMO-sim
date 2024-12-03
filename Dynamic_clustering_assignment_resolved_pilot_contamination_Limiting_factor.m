function D = dynamicClusterAssignment(gain, numAP, numUE, APsPerCluster, pilotAssignments)
    % Dynamic clustering algorithm with pilot reassignment.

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
    overloadFactor = 1.4; % Overload factor, adjustable as needed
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
    reassignedUEsDueToConflict = []; % Track UEs removed due to pilot conflict

    % =================== Initial assignment phase ===================
    for ue_index = 1:numUE
        gain_vector = gain(:, ue_index);

        % Calculate gain percentiles
        highGainPercentile = 5;
        lowGainPercentile = 20;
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
        scores = alpha * normalized_gain - (1 - alpha) * normalized_load;

        % Sort based on composite scores
        [~, sorted_indices] = sort(scores, 'descend');
        sorted_APs = candidate_APs(sorted_indices);

        assigned_APs = 0;
        i = 1;
        while assigned_APs < APsPerCluster && i <= length(sorted_APs)
            ap_idx = sorted_APs(i);
            gain_ap_ue = gain_vector(ap_idx);

            if gain_ap_ue >= gainThresholdHighPerUE(ue_index) && AP_load(ap_idx) < maxLoadPerAP
                % High-gain connection
                D(ap_idx, ue_index) = 1;
                AP_load(ap_idx) = AP_load(ap_idx) + 1;
                isHighGainConnection(ap_idx, ue_index) = true;
                assigned_APs = assigned_APs + 1;
            elseif AP_load(ap_idx) < maxLoadPerAP
                % Normal connection
                D(ap_idx, ue_index) = 1;
                AP_load(ap_idx) = AP_load(ap_idx) + 1;
                assigned_APs = assigned_APs + 1;
            end
            i = i + 1;
        end

        if assigned_APs == 0
            % Assign the AP with the highest gain
            [~, max_gain_ap] = max(gain_vector);
            D(max_gain_ap, ue_index) = 1;
            AP_load(max_gain_ap) = AP_load(max_gain_ap) + 1;
        end
    end

    % =================== Handle overloaded APs ===================
    for ap_idx = 1:numAP
        if AP_load(ap_idx) > maxLoadPerAP
            connected_UEs = find(D(ap_idx, :) == 1);

            % Separate high-gain connections from others
            highGainUEs = connected_UEs(isHighGainConnection(ap_idx, connected_UEs));
            otherUEs = setdiff(connected_UEs, highGainUEs);

            % Number of connections to release
            num_to_release = AP_load(ap_idx) - maxLoadPerAP;

            if ~isempty(otherUEs)
                % Sort by gain in ascending order
                gains_otherUEs = gain(ap_idx, otherUEs);
                [~, sorted_indices] = sort(gains_otherUEs, 'ascend');
                ues_to_release = otherUEs(sorted_indices);

                for idx = 1:length(ues_to_release)
                    if num_to_release <= 0
                        break;
                    end
                    ue_idx = ues_to_release(idx);
                    D(ap_idx, ue_idx) = 0;
                    AP_load(ap_idx) = AP_load(ap_idx) - 1;
                    num_to_release = num_to_release - 1;
                    isHighGainConnection(ap_idx, ue_idx) = false;

                    % Add to reassigned list due to conflict
                    reassignedUEsDueToConflict = [reassignedUEsDueToConflict, ue_idx];
                    fprintf('Overloded APs conflict resolved: Dropping UE %d from AP %d due to AP overload.\n', ue_idx, ap_idx);
                end
            end
        end
    end

    % =================== Pilot reassignment phase ===================
    for ap_idx = 1:numAP
        connected_UEs = find(D(ap_idx, :) == 1);
        if numel(connected_UEs) > 1
            [unique_pilots, ~, idx] = unique(pilotAssignments(connected_UEs));
            duplicate_pilot_groups = unique_pilots(histc(idx, 1:numel(unique_pilots)) > 1);

            for pilot = duplicate_pilot_groups'
                conflicting_UEs = connected_UEs(pilotAssignments(connected_UEs) == pilot);

                [~, min_gain_idx] = min(gain(ap_idx, conflicting_UEs));
                ue_to_drop = conflicting_UEs(min_gain_idx);

                D(ap_idx, ue_to_drop) = 0;
                AP_load(ap_idx) = AP_load(ap_idx) - 1;
                reassignedUEsDueToConflict = [reassignedUEsDueToConflict, ue_to_drop];

                fprintf('Pilot conflict resolved: Dropping UE %d from AP %d due to pilot conflict.\n', ue_to_drop, ap_idx);
            end
        end
    end

    % =================== Reassign dropped UEs ===================
    reassigned_UEs = unique(reassignedUEsDueToConflict); % Ensure only unique UEs are considered for reassignment
    for ue_index = reassigned_UEs
        assigned_APs = sum(D(:, ue_index));
        if assigned_APs < APsPerCluster
            gain_vector = gain(:, ue_index);
            assigned_APs_indices = find(D(:, ue_index) == 1);
            available_APs = setdiff(1:numAP, assigned_APs_indices);

            % Exclude the APs where the UEs were dropped from
            dropped_AP_indices = find(AP_load > maxLoadPerAP);
            available_APs = setdiff(available_APs, dropped_AP_indices);

            % Exclude UEs that were removed due to pilot conflict from reassignment
            if ismember(ue_index, reassignedUEsDueToConflict)
                continue; % Skip this UE if it was removed due to a pilot conflict
            end

            % Filter APs with gain above the minimum threshold
            gainThresholdLow = gainThresholdLowPerUE(ue_index);
            valid_APs = available_APs(gain_vector(available_APs) >= gainThresholdLow);

            if isempty(valid_APs)
                [sorted_gains, sorted_indices] = sort(gain_vector(available_APs), 'descend');
                valid_APs = available_APs(sorted_indices);
            else
                % Compute scores similar to the initial assignment
                alpha = 0.8; % Adjust weight parameter as needed
                max_gain = max(gain_vector);
                min_gain = min(gain_vector);
                normalized_gain = (gain_vector(valid_APs) - min_gain) / (max_gain - min_gain + eps);
                normalized_load = AP_load(valid_APs) / maxLoadPerAP;
                scores = alpha * normalized_gain - (1 - alpha) * normalized_load;
                [~, score_sorted_indices] = sort(scores, 'descend');
                valid_APs = valid_APs(score_sorted_indices);
            end

            % Assign the UE to the best valid AP
            for ap_idx = valid_APs
                if AP_load(ap_idx) < maxLoadPerAP
                    D(ap_idx, ue_index) = 1;
                    AP_load(ap_idx) = AP_load(ap_idx) + 1;
                    break;
                end
            end
        end
    end

    % =================== Summary of assignments ===================
    assigned_UE_set = []; % Store unique assigned UEs
    for ap_idx = 1:numAP
        assigned_UEs = find(D(ap_idx, :) == 1);
        numAssignedUEs = numel(assigned_UEs);
        fprintf('AP %d is assigned to %d UE(s): %s\n', ap_idx, numAssignedUEs, mat2str(assigned_UEs));
        assigned_UE_set = [assigned_UE_set, assigned_UEs]; % Combine assigned UEs
    end

    % Ensure uniqueness
    assigned_UE_set = unique(assigned_UE_set); % Remove duplicates
    totalAssignedUEs = numel(assigned_UE_set); % Unique count of assigned UEs
    fprintf('\nTotal UEs assigned to APs: %d (out of %d)\n', totalAssignedUEs, numUE);
    unassignedUEs = find(sum(D, 1) == 0); % Identify unassigned UEs
    if ~isempty(unassignedUEs)
        fprintf('Unassigned UEs: %s\n', mat2str(unassignedUEs));
    else
        fprintf('All UEs were successfully assigned.\n');
    end
     for ue_index = 1:numUE
        assigned_APs = sum(D(:, ue_index));
        fprintf('UE %d is assigned to %d AP(s).\n', ue_index, assigned_APs);
    end

    for ap_idx = 1:numAP
        fprintf('AP %d has a load of %d.\n', ap_idx, AP_load(ap_idx));
    end
end
