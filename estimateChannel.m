function estimate = estimateChannel(UEpow, pilotLen, rayMat, corrMat)
    % Generate a channel estimate for an AP by sampling a complex normal
    % distribution with covariance matrix dependent on channel statistics
    % Parameters:
    % --------------
    % UEpow = UL power of the user, linear units
    % pilotLen = length of the pilot sequences
    % rayMat = Rayleigh Matrix used to generate small scale fading
    % corrMat = correlation matrix of the received pilot signal by the AP

    N = size(rayMat, 1);

    % Compute covariance matrix
    covMat = UEpow * pilotLen * rayMat * corrMat \ rayMat;

    % Cholesky decomp of covariance matrix
    R = chol(covMat);
    
    % Sample from complex Gaussian distribution
    estimate = R*randn(N,1, "like", 1i);

end