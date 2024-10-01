function w = LPMMSE_precoding(L, K, N, D, h, C, rho, p, noise, clustMat)

% Input: 
% L:Number of APs
% K:Number of UEs
% N:Number of Antennas
% D:Diagonal matrices determining which APs communicate with which UEs.( page 205 )
% h:Channel Estimation Matrix
% C:Channel estimation error covariance
% rho:Transmit power that AP l assigns to UE k
% p:Uplink transmit power per UE
% noise:Variance of the uplink additive noise
% clustMat:(l,k) = 1 if AP l  serves UE k 

% Output:
% w:Precoding vector of LP-MMSE precoding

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