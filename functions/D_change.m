function D_new = D_change(L,K,N,D)
    % Function to create the collective clustering matrix for each antenna
    % Input:
    % -------------------------
    % N : scalar number for number of antennas
    % L : scalar number for number of APs
    % K : scalar for number of UEs
    % D : LxK matrix indicating which AP serves which UE
    % Output:
    % -----------------------------
    % D_new : N x N x K x L collection of matrices whose D_new(:, :, l, k) is the identity matrix if
    % AP l serves UE k.
    D_new = zeros(N, N, L, K);  

    for l = 1:L
        for k = 1:K
            if D(l, k) == 1
                D_new(:, :, l, k) = eye(N);  
            end
        end
    end

end
