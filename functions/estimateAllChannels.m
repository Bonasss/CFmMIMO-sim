function [psi, B, C, hhat, NMSEs] = estimateAllChannels(numAP, numUE, numAntennas, R, h, ...
                                                        tau_p, pilotIndex, eta, noisePower, noiseFormat)
    % Function that estimates all channels. Based on section 4.2 of Massive
    % MIMO book
    % Inputs:
    % --------------------
    % numAP : no of APs
    % numUE : no of UEs
    % numAntennas : no of Antennas on each AP
    % R : N xN x L x K spatial correlation matrices
    % h : N x L x K channel realizations
    % tau_p : length of pilot sequence
    % pilotIndex : vector of length numUE, each element is the pilot index
    % for a user
    % eta : UE UL power in linear units
    % noisePower : white noise variance, default in dbw
    % noiseFormat (optional) : string indicating the format of noise power,
    % possible values are "dbw" (default) | "w" | "dbm"
    % Outputs:
    % --------------------
    % psi = N x N x L x K collection of pilot correlation matrices
    % B = N x N x L x K   collection of channel estimate covariance matrices
    % C = N x N x L x K collection of channel estimate error covariance matrices
    % hhat = N x L x K  generated channel estimates
    % NMSEs = L x K matrix of NMSE of channel estimate for each AP/UE pair

    arguments
        numAP 
        numUE 
        numAntennas 
        R 
        h 
        tau_p 
        pilotIndex 
        eta 
        noisePower 
        noiseFormat string = "dbw"
    end

    if noiseFormat == "dbw"
        noiseVar = db2pow(noisePower);
    elseif noiseFormat == "w"
        noiseVar = noisePower;
    elseif noiseFormat == "dbm"
        noiseVar = db2pow(noisePower - 30);
    else
        error("Noise format not valid!")
    end

    hhat = zeros(numAntennas, numAP, numUE);
    B = zeros(numAntennas, numAntennas, numAP, numUE);
    C = zeros(numAntennas, numAntennas, numAP, numUE);
    NMSEs = zeros(numAP, numUE);
    % Loop over all APs
    for l=1:numAP
        for k=1:numUE
        % Evaluate pilot correlation matrix for AP-UE combination (l, k)
        psi = pilotCorrelMat(k, tau_p, pilotIndex, eta, R(:, :, l, :), noiseVar);
        % Generate the channel estimates
        [B(:,:, l, k), hhat(:, l, k), C(:,:,l,k)] = estimateChannel(eta, tau_p, ...
                                        squeeze(R(:, :, l, k)), psi, h(:,l,k));
        NMSEs(l, k) = NMSEs(l, k) + trace(C(:, :, l, k))/trace(R(:,:,l,k));
        end
    end
end