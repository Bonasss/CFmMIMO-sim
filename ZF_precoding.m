function w = ZF_precoding(L, K, N, D, h, rho)
    % ZF Precoding function without handling ill-conditioning
    % Inputs:
    % L - Number of cells
    % K - Number of users per cell
    % N - Number of antennas per base station
    % D - Power control diagonal matrix (N x N x L x K)
    % h - Channel matrix (N x L x K)
    % rho - Power control coefficients (L x K)
    % Output:
    % w - ZF precoding matrix (N x L x K)
    
    w = zeros(N, L, K); % Initialize ZF precoding matrix

    for l = 1:L 
        
        % Collect channel vectors for all users in the l-th cell
        H_l = zeros(N, K);
        for k = 1:K
            H_l(:,k) = D(:,:,l,k) * h(:,l,k);
        end
        
        % Calculate the ZF precoding matrix W_ZF 
        W_ZF = (H_l' * H_l) \ H_l';  % Inverse of Gram matrix (H_l' * H_l)

        % Normalize the ZF precoding vectors based on power control
        for k = 1:K
            w_ZF = W_ZF(:,k);  
            E_w = norm(w_ZF)^2;  
            w(:,l,k) = sqrt(rho(l,k)) * w_ZF / sqrt(E_w);  
        end
    end
    
end
