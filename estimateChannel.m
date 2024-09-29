function [B, C, hhat] = estimateChannel(UEpow, pilotLen, rayMat, corrMat, h)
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
    % h = Nx1 vector of real channel
    %
    % Returns:
    % ---------------
    % estimate = Nx1 complex vector containing the channel estimates
    % B = NxN spatial correlation matrix of channel estimate

    N = size(rayMat, 1);

    % Compute covariance matrix
    B = UEpow * pilotLen * rayMat * (corrMat \ rayMat);   
    C = rayMat - B;
    % Generate channel estimate errors
    err = chol(C) * sqrt(0.5) * (randn(N, 1) + 1i * randn(N, 1));
    % Generate channel estimate
    hhat = h + err;
end