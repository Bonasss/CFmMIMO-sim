function [SE_LMMSE, SE_LPMMSE, SE_MR] = seCalculate(hhat,h,clustMat,C,prelogFactor, ...
                                                    Nsim,numAntennas,num_UE,num_AP,p,rho, ... 
                                                    noisePower, noiseFormat)
    % Function to calculate the SE for the MR, L-MMSE, and LP-MMSE precoding
    % schemes in a cell-free massive MIMO system.
    % The SE is calculated based on the Monte Carlo simulations in Corollary 6.3.
    %
    % Inputs:
    % --------------------
    % hhat :            NL x K x Nsim matrix with channel estimates
    % h :               NL x K x Nsim matrix with true channel realizations
    % clustMat :        L x K matrix of 0s and 1s. If element in position (l, k) = 1, AP l serves UE k
    % C :               N x N x L x K collection of channel estimate error covariance matrices
    % prelogFactor :    Prelog factor (1 in the ideal case)
    % Nsim :            Number of Monte Carlo simulations
    % numAntennas :     Number of antennas per AP
    % num_UE :          Number of UEs
    % num_AP :          Number of APs
    % p :               Transmit power per UE
    % rho :             Power allocation coefficients
    % noiseVar :        Noise variance
    % noiseFormat :     String indicating the format of noise power,
    %                   possible values are "dbw" (default) | "w" | "dbm"
    %
    % Outputs:
    % --------------------
    % SE_MR :           K x 1 vector with SE values for MR precoding
    % SE_LMMSE :        K x 1 vector with SE values for L-MMSE precoding
    % SE_LPMMSE :       K x 1 vector with SE values for LP-MMSE precoding
    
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

    % Store the data
    signal_MR = zeros(num_UE,1);
    interf_MR = zeros(num_UE,1);
    scaling_MR = zeros(num_AP,num_UE);
 
    signal_L_MMSE = zeros(num_UE,1);
    interf_L_MMSE = zeros(num_UE,1);
    scaling_L_MMSE = zeros(num_AP,num_UE);
    
    signal_LP_MMSE = zeros(num_UE,1);
    interf_LP_MMSE = zeros(num_UE,1);
    scaling_LP_MMSE = zeros(num_AP,num_UE);

    %Noise variance matrix
    eyeN = noiseVar * eye(numAntennas);
    
    for n = 1:Nsim
    
        %L-MMSE, LP-MMSE precoding
        for l = 1:num_AP
            
            %Extract which UEs are served by the AP
            servedUEs = find(clustMat(l,:)==1);
            
            Cserved = sum(C(:,:,l,servedUEs),4);
            
            V_MR = reshape(hhat(:,l,:,n),[numAntennas num_UE]);
            V_L_MMSE = p*((p*(V_MR*V_MR')+p*sum(C(:,:,l,:),4)+eyeN)\V_MR(:,servedUEs));
            V_LP_MMSE = p*((p*(V_MR(:,servedUEs)*V_MR(:,servedUEs)')+p*Cserved+eyeN)\V_MR(:,servedUEs));
            
            %Scaling factor by Monte Carlo methods
            scaling_MR(l,servedUEs) = scaling_MR(l,servedUEs) + sum(abs(V_MR(:,servedUEs)).^2,1)/Nsim;
            scaling_L_MMSE(l,servedUEs) = scaling_L_MMSE(l,servedUEs) + sum(abs(V_L_MMSE).^2,1)/Nsim;
            scaling_LP_MMSE(l,servedUEs) = scaling_LP_MMSE(l,servedUEs) + sum(abs(V_LP_MMSE).^2,1)/Nsim;
            
        end

    end

    for n = 1:Nsim
    
        %Matrix to store Monte-Carlo results for this realization
        interf_MR_n = zeros(num_UE,num_UE);
        interf_L_MMSE_n = zeros(num_UE,num_UE);
        interf_LP_MMSE_n = zeros(num_UE,num_UE);
        
        %Go through all APs
        for l = 1:num_AP
            
            %Extract channel realizations from all UEs to AP l
            H_NK = reshape(h(:,l,:,n),[numAntennas num_UE]);
            
            %Extract channel estimates from all UEs to AP l
            Hhat_NK = reshape(hhat(:,l,:,n),[numAntennas num_UE]);
            
            %Extract which UEs are served by AP l
            servedUEs = find(clustMat(l,:)==1);

            Cserved = sum(C(:,:,l,servedUEs),4);
            
            %Compute MR combining
            V_MR = Hhat_NK(:,servedUEs);
            
            %Compute L-MMSE combining
            V_L_MMSE = p*((p*(Hhat_NK*Hhat_NK')+p*sum(C(:,:,l,:),4)+eyeN)\V_MR);
            
            %Compute LP-MMSE combining
            V_LP_MMSE = p*((p*(V_MR*V_MR')+p*Cserved+eyeN)\V_MR);
            
            
            %Go through all UEs served by the AP
            for ind = 1:length(servedUEs)
                
                %Extract UE index
                k = servedUEs(ind);
                
                %MR precoding
                w = V_MR(:,ind)*sqrt(rho(l,k)/scaling_MR(l,k));
                
                signal_MR(k) = signal_MR(k) + (H_NK(:,k)'*w)/Nsim;
                interf_MR_n(:,k) = interf_MR_n(:,k) + H_NK'*w;

                %L-MMSE precoding
                w = V_L_MMSE(:,ind)*sqrt(rho(l,k)/scaling_L_MMSE(l,k));
                
                signal_L_MMSE(k) = signal_L_MMSE(k) + (H_NK(:,k)'*w)/Nsim;
                interf_L_MMSE_n(:,k) = interf_L_MMSE_n(:,k) + H_NK'*w;
                
                %LP-MMSE precoding
                w = V_LP_MMSE(:,ind)*sqrt(rho(l,k)/scaling_LP_MMSE(l,k));
                 
                signal_LP_MMSE(k) = signal_LP_MMSE(k) + (H_NK(:,k)'*w)/Nsim;
                interf_LP_MMSE_n(:,k) = interf_LP_MMSE_n(:,k) + H_NK'*w;
   
            end
            
        end

        interf_MR = interf_MR + sum(abs(interf_MR_n).^2,2)/Nsim;
        interf_L_MMSE = interf_L_MMSE + sum(abs(interf_L_MMSE_n).^2,2)/Nsim;
        interf_LP_MMSE = interf_LP_MMSE + sum(abs(interf_LP_MMSE_n).^2,2)/Nsim;

    end

    % Compute SE in Corollary 6.3
    % MR
    SE_MR = prelogFactor*real(log2(1+(abs(signal_MR).^2) ./ (interf_MR - abs(signal_MR).^2 + noiseVar)));
    % L-MMSE
    SE_LMMSE = prelogFactor*real(log2(1+(abs(signal_L_MMSE).^2) ./ (interf_L_MMSE - abs(signal_L_MMSE).^2 + noiseVar)));
    % LP-MMSE
    SE_LPMMSE = prelogFactor*real(log2(1+(abs(signal_LP_MMSE).^2) ./ (interf_LP_MMSE - abs(signal_LP_MMSE).^2 + noiseVar)));
    
end