function M_k = collectiveMatrix(N, L, M_kl)
    M_k = zeros(N*L, N*L);
    for ii = 0:L-1
        idx = N*ii + 1 : N * (ii+1);
        M_k(idx, idx) = M_kl(:, :, ii+1);
    end
end