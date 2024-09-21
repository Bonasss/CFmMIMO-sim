function [signal_MR, interf_MR, cont_MR] = MR_precoding_uplink(L, K, B, R, D, pilotIndex, gain, rho_max)

% INPUT：
% L: Number of APs
% K: Number of UEs
% B (N x N x L x K): (:,:,l,k) is the spatial correlation matrix of the channel estimate between AP l and UE k, 
% normalized by noise variance 
% R (N x N x L x K): (:,:,l,k) is the spatial correlation matrix between AP l and UE k,
% normalized by noise
% D (L x K): (l,k) is one if AP l serves UE k and zero otherwise
% pilotIndex: Vector containing the pilot assigned to each UE
% gain (L x K): (l,k) is the channel gain (normalized by the noise variance) between AP l and UE k
% rho_max: Maximum transmit power per UE (mW)

% OUTPUT：
% signal_MR: Signal power received at each AP from each UE
% interf_MR: Incoherent interference received at each AP
% cont_MR: Coherent interference between UEs

signal_MR = zeros(L, 1);  
interf_MR = zeros(L, 1);  
cont_MR = zeros(L, K);
power_UE = zeros(K, L);
gain_l = db2pow(gain); % Convert gain from dB to linear scale


for k = 1:K
    
    % Extract which APs are served by the UE
    servedAPs = find(D(:,k)==1);

    % Compute the normalization term
    normalizationUEk = sum(sqrt(gain_l(servedAPs, k)));
    
    % Go through all APs served by the UE
    for ind = 1:length(servedAPs)
        
        % Extract AP index
        l = servedAPs(ind);
        
        power_UE(k, l) = rho_max * sqrt(gain_l(l, k)) / normalizationUEk;

        % Signal power received at AP l from UE k
        signal_MR(l) = signal_MR(l) + sqrt(power_UE(k, l) * real(trace(B(:,:,l,k))));
        
        
        for i = 1:K
            
            % Non-coherent interference from UE i to AP l
            interf_MR(l) = interf_MR(l) + power_UE(i, l) * real(trace(B(:,:,l,i) * R(:,:,l,k))) / real(trace(B(:,:,l,i)));
            
            if pilotIndex(k) == pilotIndex(i)
                
                % Coherent interference from UE i to AP l
                cont_MR(l, k) = cont_MR(l, k) + sqrt(power_UE(i, l)) * real(trace((B(:,:,l,i) / R(:,:,l,i)) * R(:,:,l,k))) / sqrt(real(trace(B(:,:,l,i))));
                
            end
            
        end
        
    end

end

end
