function w_LMMSE = LMMSE_precoder(hhat,D,C,Nsim,numAntennas,num_UE,num_AP,p,rho,noisePower, noiseFormat)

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
    % w_LMMSE:          L-MMSE precoding vector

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

    w_LMMSE = zeros(numAntennas,num_AP,num_UE,Nsim);
    E_LMMSE = zeros(num_AP,num_UE);

    eyeN = noiseVar * eye(numAntennas);
    
    for n = 1:Nsim
    
        for l = 1:num_AP

                sum_in = zeros(numAntennas,numAntennas);

                for i = 1:num_UE

                    sum_in = sum_in + p * (hhat(:,l,i,n) * hhat(:,l,i,n)' + C(:,:,l,i));

                end

            for k = 1:num_UE

                V_LMMSE = p * (sum_in + eyeN) \ (D(:,:,l,k) * hhat(:,l,k,n));

                E_LMMSE(l,k) = E_LMMSE(l,k) + sum(abs(V_LMMSE).^2);

            end
            
        end

    end

    E_LMMSE = E_LMMSE ./ Nsim;

    for n = 1:Nsim
        
        for l = 1:num_AP
            
            for k = 1:num_UE
            
                sum_in = zeros(numAntennas,numAntennas);

                    for i = 1:num_UE
    
                        sum_in = sum_in + p * (hhat(:,l,i,n) * hhat(:,l,i,n)' + C(:,:,l,i));
    
                    end
            
                V_LMMSE = p * (sum_in + eyeN) \ (D(:,:,l,k) * hhat(:,l,k,n));

                w_LMMSE(:,l,k,n) = V_LMMSE * sqrt(rho(l,k)/E_LMMSE(l,k));

            end
       
        end

    end

    w_LMMSE(isnan(w_LMMSE)) = 0;

end