function w_MR = MR_precoder(hhat,D,Nsim,numAntennas,num_UE,num_AP,rho)

    % Function to calculate the precoding vector for MR
    % INPUT:
    % hhat:             Channel matrix
    % clustMat:         L x K matrix of 0s and 1s. If element in position (l, k) = 1, AP l serves UE k
    % Nsim:             Number of Monte Carlo simulations
    % numAntennas:      Number of antennas per AP
    % num_UE:           Number of UEs
    % num_AP:           Number of APs
    % rho:              Power allocation coefficients

    % OUTPUT:
    % w_MR:             MR precoding vector

    w_MR = zeros(numAntennas,num_AP,num_UE,Nsim);
    E_MR = zeros(num_AP,num_UE);

    for n = 1:Nsim
    
        for l = 1:num_AP

            for k  = 1: num_UE

                V_MR = D(:,:,l,k) * hhat(:,l,k,n);
                
                % Normalization
                E_MR(l,k) = E_MR(l,k) + sum(abs(V_MR).^2);

            end
            
        end

    end

    E_MR = E_MR ./ Nsim;

    for n = 1:Nsim
        
        for l = 1:num_AP

            for k = 1:num_UE

                V_MR = D(:,:,l,k) * hhat(:,l,k,n);
                    
                % MR precoding
                w_MR(:,l,k,n) = V_MR * sqrt(rho(l,k)/E_MR(l,k));

            end
            
        end

    end

    w_MR(isnan(w_MR)) = 0;

end