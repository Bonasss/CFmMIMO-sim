function psi = pilotCorrelMat(UEidx, pilotAssignment, UEsPower, APrayMats, ULnoiseVar)
    % Compute the correlation matrix of the received pilot signal by an AP with 
    % N antennas.
    % N = no of antennas on the AP
    % K = no of UEs in the system
    % taup = length of pilot sequences
    %
    % Parameters:
    % ------------
    % UEidx = index of the user. In range [1, K]
    % pilotAssignment = taup x K matrix of 0 and 1. If (l, k) is 1 UE k has
    % been assigned pilot sequence l.
    % UEsPower = scalar or Kx1 vector, definining UL TX power of UEs (linear units)
    % APrayMats = NxNxK collection of spatial correlation Matrices between the AP and all UEs
    % ULnoiseVar = variance of the uplink additive noise
    %
    % Returns:
    % ------------
    % psi = NxN correlation matrix of the pilot signal at the AP
    
    % marginalize on the pilot sequence with user index
    taup = size(pilotAssignment, 1);
    pilotSeqIndex = pilotAssignment(:, UEidx);
    interferingUEs = pilotAssignment(pilotSeqIndex==1, :);
    K = length(interferingUEs);

    % find which users have the same pilot assigned (they cause interference)
    indices = 1:K;
    interferingIdx = indices(interferingUEs==1);

    % If UEs power is scalar, vectorize it
    if isscalar(UEsPower)
       UEsPower = UEsPower * ones(K, 1);
    end

    % Preallocate Psi
    N = size(APrayMats, 1);
    psi = ULnoiseVar * eye(N);
    
    % Perform summation of interfering spatial correlation matrices
    for idx = interferingIdx
        psi = psi + UEsPower(idx) * taup * squeeze(APrayMats(:, :, idx));
    end

end