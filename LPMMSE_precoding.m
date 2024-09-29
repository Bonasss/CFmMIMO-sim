function w = LPMMSE_precoding(L, K, N, D, h, C, rho, p, noise, clustMat)

    w = zeros(N, L, K);  % Pre-coding vectors
    w_LPMMSE = zeros(N, L, K);
    sum = zeros(N,N,L);

    for l = 1:L

    servedUEs = find(clustMat(l,:)==1);
  
        for ind = 1:length(servedUEs)

            k = servedUEs(ind);
            sum(:,:,l) = sum(:,:,l) + p * (h(:,l,k) * h(:,l,k)' + C(:,:,l,k));
              
        end

        sum(:,:,l) = sum(:,:,l) + noise * eye(N);

    end

    for k = 1:K
        
        for l = 1:L

            w_LPMMSE(:,l,k) = p * inv(sum(:,:,l)) * D(:, :, l, k) * h(:, l, k);

            E_w = mean(norm(w_LPMMSE(:,l,k))^2);

            w(:, l, k) = sqrt(rho(l,k)) * w_LPMMSE(:,l,k) / sqrt(E_w);

        end

    end
    
    w(isnan(w)) = 0;

end