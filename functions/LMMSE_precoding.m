function w = LMMSE_precoding(L, K, N, D, h, C, rho, p, ULnoiseVar)

    % L: Number of APs
    % K: Number of UEs
    % N: Number of antennas per AP
    % D: Decoupling matrix [N, N, L, K]
    % h: Channel estimates [N, L, K]
    % C: Channel estimation error covariance [N, N, L, K]
    % rho: Power allocation [L, K]
    % ULnoiseVar = variance of the uplink additive noise

    w = zeros(N, L, K);  
    for l = 1:L
        R_inv = ULnoiseVar * eye(N);  

        for i = 1:K
            R_inv = R_inv + p * (h(:, l, i) * h(:, l, i)' + C(:, :, l, i));
        end

        R_inv = inv(R_inv);

        for k = 1:K
            w_LMMSE = p * R_inv * D(:, :, l, k) * h(:, l, k);

            E_w = mean(norm(w_LMMSE)^2);
            w(:, l, k) = sqrt(rho(l,k)) * w_LMMSE / sqrt(E_w);
        end
    end

    w(isnan(w)) = 0;
end
