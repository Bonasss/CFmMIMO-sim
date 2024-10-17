function [psi, B, C, H, hhat, NMSEs] = estimateCollectiveChannel(numAP, numUE, numAntennas, numRealizations, R, ...
                                                        pilotLen, clustMat, pilotIndex, UEpow, noisePower, noiseFormat)

    % Function that estimates channels and calculates NMSEs for users.
    % Takes clustering into consideration, since each AP will only estimate
    % the channels of the APs it serves.
    % Based on section 4.3.2 of Massive MIMO book.
    %
    % Inputs:
    % --------------------
    % numAP :                   no of APs
    % numUE :                   no of UEs
    % numAntennas :             no of Antennas on each AP
    % R :                       N xN x L x K spatial correlation matrices
    % pilotLen :                length of pilot sequence
    % clustMat :                L x K matrix of 0s and 1s. If element in position (l, k) = 1, AP l serves UE k 
    % pilotIndex :              vector of length numUE, each element is the pilot index
    %                           for a user
    % eta :                     UE UL power in linear units
    % noisePower :              white noise variance, default in dbw
    % noiseFormat (optional) :  string indicating the format of noise power,
    %                           possible values are "dbw" (default) | "w" | "dbm"
    %
    % Outputs:
    % --------------------
    % psi :                     N x N x L x K collection of pilot correlation matrices
    % B :                       N x N x L x K collection of channel estimate covariance matrices
    % C :                       N x N x L x K collection of channel estimate error covariance matrices
    % h :                       NL x K x numRealizations channel realizations
    % hhat =                    NL x K x numRealizations generated channel estimates
    % NMSEs =                   K x 1 vector of NMSE of channel estimate for each user K

    arguments
        numAP 
        numUE 
        numAntennas 
        numRealizations
        R  
        pilotLen 
        clustMat
        pilotIndex 
        UEpow 
        noisePower 
        noiseFormat string = "dbw"
    end

    % Suppress warnings
    warning('off', 'MATLAB:sqrtm:SingularMatrix');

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

    % size of the collective channel matrices is MxM
    M = numAP * numAntennas;
    
    % Preallocate outputs
    % channel realizations
    H = randn(M, numUE, numRealizations, "like", 1i);
    % channel estimates
    hhat = zeros(M, numUE, numRealizations);

    psi = zeros(numAntennas, numAntennas, numAP, numUE);
    B = zeros(numAntennas, numAntennas, numAP, numUE);
    C = zeros(numAntennas, numAntennas, numAP, numUE);
    NMSEs = zeros(numUE, numRealizations);

    % Generate the clustering matrizes of the collective channel
    D = D_change(numAP, numUE, numAntennas, clustMat);

    % Loop over all APs        
    for k=1:numUE
        Dk = collectiveMatrix(numAntennas, numAP, D(:, :, :, k));

        for l=1:numAP   
            % Evaluate pilot correlation matrix for AP-UE combination (l, k)
            psi(:, :, l, k) = pilotCorrelMat(k, pilotLen, pilotIndex, UEpow, R(:, :, l, :), noiseVar);
            rayMat = squeeze(R(:, :, l, k));
            % Generate the channel statistics
            B(:, :, l, k) = UEpow * pilotLen * rayMat * (squeeze(psi(:, :, l, k)) \ rayMat);   
            C(:, :, l, k)= rayMat - B(:, :, l, k);
        end         

        % Generate the channel estimate error covariance matrix
        Ck = collectiveMatrix(numAntennas, numAP, C(:, :, :, k));
        % Generate the collective channel covariance matrix
        Rk = collectiveMatrix(numAntennas, numAP, R(:, :, :, k));
        % Generate channel estimate errors
        covMat = Dk*Ck;
        % Generate a small plus factor to make the matrix positive definite
        sigmaHhat = sqrtm(covMat);
        sigmaH = sqrtm(Rk);

        % Generate channel realizations and estimates for each realization
        % Generate channel realization
        h_k = sigmaH * squeeze(H(:, k, :));
        H(:, k, :) = h_k;
        % Generate channel estimate
        % Generate error samples
        err = sigmaHhat * randn(M, numRealizations, "like", 1i);
        % add error to the channel estimate
        hhat(:, k, :) = h_k + err;
        NMSEs(k) = trace(Dk*Ck)/trace(Dk*Rk);        
        
    end
end