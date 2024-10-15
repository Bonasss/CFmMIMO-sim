function rho = powerAllocation(gainOverNoisedB, rho_tot, L, K, D)

    gainOverNoise = db2pow(gainOverNoisedB);

    %Compute the power allocation in (6.36) for distributed precoding
    rho = zeros(L,K);
    
    for l = 1:L
        
        %Extract which UEs are served by AP l
        servedUEs = find(D(l,:)==1);
        
        %Compute denominator in (6.36)
        normalizationAPl = sum(sqrt(gainOverNoise(l,servedUEs)));
        
        for ind = 1:length(servedUEs)
            
            rho(l,servedUEs(ind)) = rho_tot*sqrt(gainOverNoise(l,servedUEs(ind)))/normalizationAPl;
            
        end
        
    end

end