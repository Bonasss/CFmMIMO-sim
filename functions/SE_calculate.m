function [SE, SINR, signal, interf] = SE_calculate(L, K, N, h, D, w, noise, prelogFactor)

% INPUT:
% L: number of APs
% K: number of UEs
% N: number of antennas
% h: Small-scale Fading Coefficients
% D: clustMat
% w: Precoding vector of LP-MMSE precoding
% noise: Variance of the uplink additive noise
% prelogFactor: prelogFactor = (1 - tau_p/tau_c)

% OUTPUT:
% SE: SE of each UE
% SINR: SINR of each UE

interf_n = zeros(K, K);
signal = zeros(K, 1);  
interf = zeros(K, 1); 

for l = 1:L

    Hallj = reshape(h(:, l, :), [N, K]);

    servedUEs = find(D(l,:) == 1);

    for ind = 1:length(servedUEs)

        k = servedUEs(ind);

        signal(k) = signal(k) + Hallj(:,k)' * w(:,l,k);

        for i = 1:K
            interf_n(i,k) = interf_n(i,k) + Hallj(:,i)' * w(:,l,k);
        end
    end
end

signal = abs(signal).^2;
interf = sum(abs(interf_n).^2, 2);  

interf = interf - signal;

SINR = signal ./ (interf + noise);

SE = prelogFactor .* real(log2(1 + SINR));

end
