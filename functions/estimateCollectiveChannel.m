function [psi, B, C, hhat, NMSEs] = estimateCollectiveChannel(numAP, numUE, numAntennas, R, h, ...
                                                        pilotLen, clustMat, pilotIndex, UEpow, noisePower, noiseFormat)

    % Function that estimates channels and calculates NMSEs for users.
    % Takes clustering into consideration, since each AP will only estimate
    % the channels of the APs it serves.
    % Based on section 4.3.2 of Massive MIMO book.
    % Inputs:
    % --------------------
    % numAP : no of APs
    % numUE : no of UEs
    % numAntennas : no of Antennas on each AP
    % R : N xN x L x K spatial correlation matrices
    % h : N x L x K channel realizations
    % pilotLen : length of pilot sequence
    % clustMat : L x K matrix of 0s and 1s. If element in position (l, k) = 1, AP l serves UE k 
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
        pilotLen 
        clustMat
        pilotIndex 
        UEpow 
        noisePower 
        noiseFormat string = "dbw"
    end

    % Checking noise format is among the valid formats
    if noiseFormat == "dbw"
        noiseVar = db2pow(noisePower);
    elseif noiseFormat == "w"
        noiseVar = noisePower;
    elseif noiseFormat == "dbm"
        noiseVar = db2pow(noisePower - 30);
    else
        error("Noise format not valid!")
    end
    
    % preallocate outputs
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