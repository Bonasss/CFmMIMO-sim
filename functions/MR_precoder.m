function V_MR = MR_precoder(hhat,D)

    % Function to calculate the precoding vector for MR
    % INPUT:
    % hhat:             Channel matrix
    % clustMat:         L x K matrix of 0s and 1s. If element in position (l, k) = 1, AP l serves UE k
    % Nsim:             Number of Monte Carlo simulations
    % numAntennas:      Number of antennas per AP
    % num_UE:           Number of UEs
    % num_AP:           Number of APs
    % rho:              Power allocation coefficients

    % OUTPUT:
    % w_MR:             MR precoding vector
    
    servedUEs = reshape(D, [1 size(D)]);
    % V_MR(k, l) = hhat(k, l) if UE k is served by AP l
    V_MR = hhat .* servedUEs;
    

end