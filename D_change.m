function D_new = D_change(L,K,N,D)

    D_new = zeros(N, N, L, K);  

    for l = 1:L
        for k = 1:K
            if D(l, k) == 1
                D_new(:, :, l, k) = eye(N);  
            end
        end
    end

end
