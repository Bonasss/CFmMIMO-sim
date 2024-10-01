% SE

function [SE,SINR, signal, interf] = SE_calculate(L,K,N,h,D,w,noise,prelogFactor)

% INPUT:
% L:number of APs
% K:number of UEs
% N:number of antennas
% h:Small-scale Fading Coefficients
% D:clustMat
% w:Precoding vector of LP-MMSE precoding
% noise:Variance of the uplink additive noise
% prelogFactor:prelogFactor = (1-tau_p/tau_c)

% Output:
% SE:SE of each UE
% SINR:SINR of each UE
interf_n = zeros(K,K);
signal = zeros(K,1);
interf = zeros(K,1);


for l = 1:L
        
        %Extract channel realizations from all UEs to AP l
        Hallj = reshape(h(:, l, :), [N, K]);
        
        
        %Extract which UEs are served by AP l
        servedUEs = find(D(l,:)==1);
        
        
        %Go through all UEs served by the AP
        for ind = 1:length(servedUEs)
            
            %Extract UE index
            k = servedUEs(ind);
            
            %Compute realizations of the terms inside the expectations
            %of the signal and interference terms in Corollary 6.3
            signal(k) = signal(k) + (Hallj(:,k)'*w(:,l,k));
            interf_n(:,k) = interf_n(:,k) + Hallj'*w(:,l,k);

        end
        
end
signal = abs(signal).^2;
interf = interf + sum(abs(interf_n).^2,2);
SINR = signal ./ (interf - signal) + noise;
SE = prelogFactor .* real(log2(1+SINR));

end