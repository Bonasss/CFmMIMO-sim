function pilotIndex = pilotAssignment(numUE,numAP, noiseVardbW, tau_p, masterIdx, UEpow, nIter)
% Algorithm for Pilot allocation
% TanumUEen from:

% Learning-Based DownlinnumUE Power Allocation in
%Cell-Free Massive MIMO Systems
%Mahmoud Zaher , Özlem Tu˘gfe Demir , Member, IEEE, Emil Björnson , Fellow, IEEE,
%and Marina Petrova , Member, IEEE
% Inputs:
% ---------------------
% R = N x N x L x numUE collection of spatial correlation matrices
% noiseVar = noise variance in Watt
% taup = length of pilot sequences
% masterIdx = numUE x 1 vector of master AP indices for each user
% UEpow = scalar or numUE x 1 vector of UEs' powers 
% nIter = number of iterations of the pilot assignment algorithm (default 10)
%
% Outputs:
% ---------------------
% pilotIndex = numUE x 1 vector of the assigned pilot index to each user

    arguments        
        numUE 
        numAP
        noiseVardbW
        tau_p
        masterIdx 
        UEpow = 1
        nIter = 10
    end
    for j= 1:nIter
    pilot_assignment = zeros(numUE, 1);
 used_pilots = zeros(numAP, tau_p);
pilot_assignment(1:tau_p) = 1:tau_p;

    for numUE = tau_p+1:numUE
         [~, MasterIdx] = max(noiseVardbW(:, numUE));

        min_interference = inf;
        best_pilot = 1;
        
        for t = 1:tau_p
            interference = 0;
            for i = 1:numUE-1
                if pilot_assignment(i) == t
                    interference = interference + noiseVardbW(MasterIdx, i);
                end
            end

            if interference < min_interference
                min_interference = interference;
                best_pilot = t;
            end
        end

        pilot_assignment(numUE) = best_pilot;
    end
end
end 
