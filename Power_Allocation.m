% Power Allocation (Book (6.36))

function rho = Power_Allocation(L,K,D,gain,rho_max)

% Input: 
% L:Number of APs
% K：Number of UEs
% D：(l,k) = 1 if AP l  serves UE k 
% gain:Gain between AP and UE
% rho_max:Total downlink transmit power per AP

% Output:
% rho:Transmit power that AP l assigns to UE k

    rho = zeros(L,K);

    gain_l = db2pow(gain);

    for l = 1:L

        servedUEs = find(D(l,:)==1);
        normalizationAPl = sum(sqrt(gain_l(l,servedUEs)));
      
        for ind = 1:length(servedUEs)

            k = servedUEs(ind);
            rho(l,k) = rho_max * sqrt(gain_l(l,k))/normalizationAPl;
              
        end
    end
end