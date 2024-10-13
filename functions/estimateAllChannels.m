function [psi, B, C, hhat, NMSEs] = estimateAllChannels(numAP, numUE, numAntennas, R, h, ...
                                                        tau_p, pilotIndex, eta, noisePower, noiseFormat)

    % Function that estimates all channels between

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