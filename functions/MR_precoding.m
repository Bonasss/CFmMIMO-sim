% MR Precoding

function w = MR_precoding(L,K,N,D,h,rho)
    
    w = zeros(N,L,K);
    w_MR = zeros(N,L,K);

    for l = 1:L
        
        for k = 1:K

            w_MR(:,l,k) = D(:,:,l,k) * h(:,l,k);

            w(:,l,k) = sqrt(rho(l,k)) * w_MR(:,l,k) ./ norm(w_MR(:, l, k));

        end

    end

    w(isnan(w)) = 0;

end