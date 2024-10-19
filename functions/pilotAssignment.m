function pilotIndex = pilotAssignment(numUE, gain, tau_p, masterIdx)
% Algorithm for Pilot allocation
% TanumUEen from:
%
% Learning-Based DownlinnumUE Power Allocation in
% Cell-Free Massive MIMO Systems
% Mahmoud Zaher , Özlem Tu˘gfe Demir , Member, IEEE, Emil Björnson , Fellow, IEEE,
% and Marina Petrova , Member, IEEE
% Inputs:
% ---------------------
% R = N x N x L x numUE collection of spatial correlation matrices
% gain = L x K Gain matrix of large scale parameter
% taup = length of pilot sequences
% masterIdx = numUE x 1 vector of master AP indices for each user
%
% Outputs:
% ---------------------
% pilotIndex = numUE x 1 vector of the assigned pilot index to each user

    arguments        
        numUE 
        gain
        tau_p
        masterIdx 
    end
    
    % Preallocate empty pilot assignment vector
    pilotIndex = zeros(numUE, 1);

    % Assign pilots sequentially
    for k = 1:numUE
        % extract master index
        mstr = masterIdx(k);
        % Preallocate interference vector for each pilot sequence
        interfAtMaster = zeros(tau_p, 1);
        % Loop over all orthogonal pilots
        for tau = 1:tau_p
            interferingUEs = pilotIndex == tau;
            interfAtMaster(tau) = sum(gain(mstr, interferingUEs), "all");
        end
        % Assign the pilot index corresponding to minimum interference
        pilotIndex(k) = find(interfAtMaster == min(interfAtMaster), 1);
    end