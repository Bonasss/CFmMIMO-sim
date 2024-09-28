% MR Precoding

function w = MR_precoding(L,K,N,D,h,rho)
    
    w = zeros(N,L,K);
    w_MR = zeros(N,L,K);

    for l = 1:L
        
        for k = 1:K

            w_MR(:,l,k) = D(:,:,l,k) * h(:,l,k);

            E_w = mean(norm(w_MR(:,l,k))^2);
            w(:,l,k) = sqrt(rho(l,k)) * w_MR(:,l,k) / sqrt(E_w);

        end

    end

    w(isnan(w)) = 0;

end