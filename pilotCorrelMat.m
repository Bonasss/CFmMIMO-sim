function psi = pilotCorrelMat(UEidx, pilotLen, pilotAssignment, UEsPower, APrayMats, ULnoiseVar)
    % Compute the correlation matrix of the received pilot signal by an AP with 
    % N antennas.
    % N = no of antennas on the AP
    % K = no of UEs in the system
    % taup = length of pilot sequences
    %
    % Parameters:
    % ------------
    % UEidx = index of the user. In range [1, K]
    % pilotAssignment = 1 x K matrix of user pilots.
    % UEsPower = scalar or Kx1 vector, definining UL TX power of UEs (linear units)
    % APrayMats = NxNxK collection of spatial correlation Matrices between the AP and all UEs
    % ULnoiseVar = variance of the uplink additive noise
    %
    % Returns:
    % ------------
    % psi = NxN correlation matrix of the pilot signal at the AP
    
    % Number of UEs
    K = length(pilotAssignment);
    % find out which pilot sequence has been assigned to the UE of interest
    pilotNo = pilotAssignment(UEidx);
    % Logical Kx1 vector of interfering UEs
    interferingUEs = pilotAssignment == pilotNo;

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
        psi = psi + UEsPower(idx) * pilotLen * squeeze(APrayMats(:, :, idx));
    end

end