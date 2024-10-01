function w = LMMSE_precoding(L, K, N, D, h, C, rho, p, ULnoiseVar)

    % L: Number of APs
    % K: Number of UEs
    % N: Number of antennas per AP
    % D: Decoupling matrix [N, N, L, K]
    % h: Channel estimates [N, L, K]
    % C: Channel estimation error covariance [N, N, L, K]
    % rho: Power allocation [L, K]
    % ULnoiseVar = variance of the uplink additive noise

    w = zeros(N, L, K);  % Pre-coding vectors
    for l = 1:L
        % Compute the regularization matrix for AP l
        R_inv = ULnoiseVar * eye(N);  % Start with noise power term

        for i = 1:K
            % Add the covariance term for each user i
            R_inv = R_inv + p * (h(:, l, i) * h(:, l, i)' + C(:, :, l, i));
        end

        % Invert the regularization matrix
        R_inv = inv(R_inv);

        % Compute the L-MMSE precoding vector for each user k
        for k = 1:K
            w_LMMSE = p * R_inv * D(:, :, l, k) * h(:, l, k);

            % Normalize the power of the precoding vector
            E_w = mean(norm(w_LMMSE)^2);
            w(:, l, k) = sqrt(rho(l,k)) * w_LMMSE / sqrt(E_w);
        end
    end

    % Handle any NaN values that may arise
    w(isnan(w)) = 0;
end
