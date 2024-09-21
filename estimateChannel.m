function estimate = estimateChannel(UEpow, pilotLen, rayMat, corrMat)
    % Generate a channel estimate for an AP by sampling a complex normal
    % distribution with covariance matrix dependent on channel statistics
    % N = number of antennas on the AP
    %
    % Parameters:
    % --------------
    % UEpow = UL power of the user, linear units
    % pilotLen = length of the pilot sequences
    % rayMat = NxN Rayleigh Matrix used to generate small scale fading.
    % corrMat = NxN correlation matrix of the received pilot signal by the AP
    %
    % Returns:
    % ---------------
    % estimate = Nx1 complex vector containing the channel estimates

    N = size(rayMat, 1);

    % Compute covariance matrix
    covMat = UEpow * pilotLen * rayMat * corrMat \ rayMat;

    % Cholesky decomp of covariance matrix
    R = chol(real(covMat));
    
    % Sample from complex Gaussian distribution
    estimate = R*randn(N,1, "like", 1i);

end