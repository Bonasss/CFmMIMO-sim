function V_LMMSE = LMMSE_precoder(hhat,C,D, numAntennas, num_AP, num_UE, p, noiseMat)

    % Function to calculate the precoding vector for L-MMSE
    % INPUT:
    % hhat:             Channel matrix
    % D:                L x K matrix of 0s and 1s. If element in position (l, k) = 1, AP l serves UE k
    % C:                N x N x L x K collection of channel estimate error covariance matrices
    % num_AP:           Number of APs
    % num_UE:           Number of UEs
    % p:                UE uplink transmit power
    % noiseMat:         Covariance matrix of noise (diagonal if gaussian)

    % OUTPUT:
    % V_LMMSE:          L-MMSE precoding vector

    V_LMMSE = zeros(numAntennas, num_AP, num_UE);
    
    % Loop over APs and calculate precoding vector for each AP
    for l = 1:num_AP
        % Extract the UEs served by AP l (0s and 1s vector of length K)
        servedUEs = reshape(D(l, :) == 1, 1, []);
        Hhat_l = squeeze(hhat(:,l,:));
        % Calculate the regularization (NxN matrix for each AP)
        sum_in = p * (Hhat_l * Hhat_l' + sum(C(:,:,l,:), 4));
        % Compute the precoding vector following equation 5.29
        V_LMMSE(:, l, :) = p * ((sum_in + noiseMat) \ (Hhat_l.*servedUEs));
            
    end
end