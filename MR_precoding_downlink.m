% Maximum Ratio Transmission Precoding with the Power Allocation (downlink)
% This MATLAB code was developed with reference to the "Cell-Free Massive MIMO" book 
% and its accompanying code by Ozlem Tugfe Demir, Emil Bjornson, and Luca Sanguinetti.

function [signal_MR, interf_MR, cont_MR] = MR_precoding_downlink(L, K, B, R, D, pilotIndex, gain, rho_max)

% INPUT：
% L: Number of AP
% K: Number of UE
% N: Number of antennas per AP
% B (N x N x L x K): (:,:,l,k) is the spatial correlation matrix of the channel estimate between AP l and UE k, 
% normalized by noise variance 
% R ( N x N x L x K): (:,:,l,k) is the spatial correlation matrix between AP l and UE k,
% normalized by noise
% D (L x K): (l,k) is one if AP l serves UE k and zero otherwise
% pilotIndex: Vector containing the pilot assigned to each UE
% gain (L x K): (l,k) is the channel gain (normalized by the noise variance) between AP l and UE k

% OUTPUT：
% signal_MR: Signal power received by each UE
% interf_MR: Incoherent interference received by each UE
% cont_MR: Coherent interference between UEs

signal_MR = zeros(K, 1);  
interf_MR = zeros(K, 1);  
cont_MR = zeros(K, K);
power_UE = zeros(L,K);
gain_l = db2pow(gain);


for l = 1:L
    
    %Extract which UEs are served by the AP
    servedUEs = find(D(l,:)==1);

    % Compute denominator in (6.36)
    normalizationAPl = sum(sqrt(gain_l(l,servedUEs)));
    
    %Go through all UEs served by the AP
    for ind = 1:length(servedUEs)
        
        %Extract UE index
        k = servedUEs(ind);
        
        power_UE(l,k) = rho_max * sqrt(gain_l(l,k))/normalizationAPl;

        % Signal power received by UE k
        signal_MR(k) = signal_MR(k) + sqrt(power_UE(l,k)*real(trace(B(:,:,l,k))));
        
        
        for i = 1:K
            
            
            % Non-coherent interference from UE k to UE i
            interf_MR(i) = interf_MR(i) + power_UE(l,k)*real(trace(B(:,:,l,k)*R(:,:,l,i)))/real(trace(B(:,:,l,k)));
            
            if pilotIndex(k) == pilotIndex(i)
                
                % Coherent interference from UE k to UE i
                cont_MR(i,k) = cont_MR(i,k) + sqrt(power_UE(l,k))*real(trace((B(:,:,l,k)/R(:,:,l,k))*R(:,:,l,i)))/sqrt(real(trace(B(:,:,l,k))));
                
            end
            
        end
        
    end

end

end

% Reference:
% Ozlem Tugfe Demir, Emil Bjornson, Luca Sanguinetti (2021), 
% "Foundations of User-Centric Cell-Free Massive MIMO," 
% Foundations and Trends in Signal Processing, Vol. 14, No. 3-4,
% pp 162-472, DOI: 10.1561/2000000109
