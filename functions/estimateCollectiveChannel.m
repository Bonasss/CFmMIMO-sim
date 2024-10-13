function [psi, B, C, hhat, NMSEs] = estimateCollectiveChannel(numAP, numUE, numAntennas, R, h, ...
                                                        pilotLen, clustMat, pilotIndex, UEpow, noisePower, noiseFormat)

    % Function that estimates channels and calculates NMSEs for users.
    % Takes clustering into consideration, since each AP will only estimate
    % the channels of the APs it serves.
    % Based on section 4.3.2 of Massive MIMO book.

    arguments
        numAP 
        numUE 
        numAntennas 
        R 
        h 
        pilotLen 
        clustMat
        pilotIndex 
        UEpow 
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
    psi = zeros(numAntennas, numAntennas, numAP, numUE);
    B = zeros(numAntennas, numAntennas, numAP, numUE);
    C = zeros(numAntennas, numAntennas, numAP, numUE);
    NMSEs = zeros(numUE, 1);

    % size of the collective channel matrices is MxM
    M = numAP * numAntennas;

    % Generate the clustering matrizes of the collective channel
    D = D_change(numAP, numUE, numAntennas, clustMat);

    % Loop over all APs        
    for k=1:numUE
        Dk = collectiveMatrix(numAntennas, numUE, D(:, :, :, k));

        for l=1:numAP   
        % Evaluate pilot correlation matrix for AP-UE combination (l, k)
        psi(:, :, l, k) = pilotCorrelMat(k, pilotLen, pilotIndex, UEpow, R(:, :, l, :), noiseVar);
        rayMat = squeeze(R(:, :, l, k));
        % Generate the channel statistics
        B(:, :, l, k) = UEpow * pilotLen * rayMat * (squeeze(psi(:, :, l, k)) \ rayMat);   
        C(:, :, l, k)= rayMat - B(:, :, l, k);
        end         
        Ck = collectiveMatrix(numAntennas, numUE, C(:, :, :, k));
        Rk = collectiveMatrix(numAntennas, numUE, R(:, :, :, k));
        % Generate channel estimate errors
        covMat = Dk*Ck;
        % Generate a small plus factor to make the matrix positive definite
        plusFactor = 1e-10*trace(covMat);
        sigmaHhat = chol(covMat + plusFactor*eye(M));
        % Generate error samples
        err = sigmaHhat * sqrt(0.5) * (randn(M, 1) + 1i * randn(M, 1));
        % Generate channel estimate
        hhat(:, :, k) = h(:, :, k) + reshape(err, size(h(:, :, k)));
        NMSEs(k) = trace(Dk*Ck)/trace(Dk*Rk);
    end
end