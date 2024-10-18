function pilotIndex = pilotAssignment(numUE, R, noiseVar, taup, masterIdx, UEpow, nIter)
% Algorithm for Pilot allocation
% Taken from:

% Learning-Based Downlink Power Allocation in
%Cell-Free Massive MIMO Systems
%Mahmoud Zaher , Özlem Tu˘gfe Demir , Member, IEEE, Emil Björnson , Fellow, IEEE,
%and Marina Petrova , Member, IEEE
% Inputs:
% ---------------------
% R = N x N x L x K collection of spatial correlation matrices
% noiseVar = noise variance in Watt
% taup = length of pilot sequences
% masterIdx = K x 1 vector of master AP indices for each user
% UEpow = scalar or K x 1 vector of UEs' powers 
% nIter = number of iterations of the pilot assignment algorithm (default 10)
%
% Outputs:
% ---------------------
% pilotIndex = K x 1 vector of the assigned pilot index to each user

    arguments        
        numUE 
        R
        noiseVar
        taup 
        masterIdx 
        UEpow = 1
        nIter = 10
    end
    
    pilot_assignment = zeros(K, 1);
    used_pilots = zeros(L, tau_p);
    pilot_assignment(1:tau_p) = 1:tau_p;

    for k = tau_p+1:K
         [~, MasterIdx] = max(gaindB(:, k));

        min_interference = inf;
        best_pilot = 1;
        
        for t = 1:tau_p
            interference = 0;
            for i = 1:k-1
                if pilot_assignment(i) == t
                    interference = interference + gaindB(MasterIdx, i);
                end
            end

            if interference < min_interference
                min_interference = interference;
                best_pilot = t;
            end
        end

        pilot_assignment(k) = best_pilot;
    end
end
