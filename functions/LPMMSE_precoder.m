function w_LPMMSE = LPMMSE_precoder(hhat,D,clustMat,C,Nsim,numAntennas,num_UE,num_AP,p,rho,noisePower, noiseFormat)

    % Function to calculate the precoding vector for L-MMSE
    % INPUT:
    % hhat:             Channel matrix
    % clustMat:         L x K matrix of 0s and 1s. If element in position (l, k) = 1, AP l serves UE k
    % C:                N x N x L x K collection of channel estimate error covariance matrices
    % Nsim:             Number of Monte Carlo simulations
    % numAntennas:      Number of antennas per AP
    % num_UE:           Number of UEs
    % num_AP:           Number of APs
    % rho:              Power allocation coefficients

    % OUTPUT:
    % w_LPMMSE:          LP-MMSE precoding vector

    % Checking noise format is among the valid formats
    if noiseFormat == "dbw"
        noiseVar = db2pow(noisePower);
    elseif noiseFormat == "w"
        noiseVar = noisePower;
    elseif noiseFormat == "dbm"
        noiseVar = db2pow(noisePower - 30);
    else
        error("Noise format not valid!")
    end

    w_LPMMSE = zeros(numAntennas,num_AP,num_UE,Nsim);
    E_LPMMSE = zeros(num_AP,num_UE);

    eyeN = noiseVar * eye(numAntennas);

    for n = 1:Nsim
    
        for l = 1:num_AP
            
            sum_in = zeros(numAntennas,numAntennas);

            servedUEs = find(clustMat(l,:)==1);
  
            for ind = 1:length(servedUEs)
    
                i = servedUEs(ind);
    
                sum_in = sum_in + p * (hhat(:,l,i,n) * hhat(:,l,i,n)' + C(:,:,l,i));
    
            end

            for k = 1:num_UE

                V_LPMMSE = p * (sum_in + eyeN) \ (D(:,:,l,k) * hhat(:,l,k,n));

                E_LPMMSE(l,k) = E_LPMMSE(l,k) + sum(abs(V_LPMMSE).^2);

            end
            
        end

    end

    E_LPMMSE = E_LPMMSE ./ Nsim;

    for n = 1:Nsim
        
        % Go through all APs
        for l = 1:num_AP
            
            sum_in = zeros(numAntennas,numAntennas);

            servedUEs = find(clustMat(l,:)==1);
  
            for ind = 1:length(servedUEs)
    
                i = servedUEs(ind);
    
                sum_in = sum_in + p * (hhat(:,l,i,n) * hhat(:,l,i,n)' + C(:,:,l,i));
    
            end

            for k = 1:num_UE

                V_LPMMSE = p * (sum_in + eyeN) \ (D(:,:,l,k) * hhat(:,l,k,n));

                w_LPMMSE(:,l,k,n) = V_LPMMSE * sqrt(rho(l,k)/E_LPMMSE(l,k));

            end
            
        end

    end

    w_LPMMSE(isnan(w_LPMMSE)) = 0;

end