function M_k = collectiveMatrix(N, L, M_kl)
    % Function to reduce the dimension of a matrix from 3 to 2 by
    % diagonalizing it.
    % Input:
    % -------------------------
    % N : scalar number for dim 1 and 2 size
    % L : scalar number for dim 3 size
    % M_kl : N x N x L matrix
    % Output:
    % -----------------------------
    % M_k : NL x NL matrix whose each N x N subblock (i, j) is M_kl(:, :,
    % i) if i is equal to j, and the all-zero matrix otherwise.
    
    M_k = zeros(N*L, N*L);
    for ii = 0:L-1
        idx = N*ii + 1 : N * (ii+1);
        M_k(idx, idx) = M_kl(:, :, ii+1);
    end
end