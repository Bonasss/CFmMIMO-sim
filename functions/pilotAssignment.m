function pilotIndex = pilotAssignment(numUE, R, noiseVar, taup, masterIdx, UEpow, nIter)
% Algorithm for Pilot allocation
% Taken from:
% Bjornson, Emil, and Luca Sanguinetti. “Scalable Cell-Free Massive MIMO Systems.” 
% https://doi.org/10.1109/TCOMM.2020.2987311.
%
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
    
    % Assign pilots sequentially
    pilotIndex = mod(1:numUE, taup) +1;
    
    % Repeat the algorithm to converge to a solution
    for i = 1:nIter
        % Loop over users
        for k = 1:numUE
            % find master AP
            l = masterIdx(k);
            % loop over pilot sequences 
            currentBestPilot = 0;
            bestPilotTrace = inf;

            for t = 1:taup
                % Assign this pilot and look at interference
                pilotIndex(k) = t;
                % Calculate pilot correlation matrix
                psi = pilotCorrelMat(k, taup, pilotIndex, UEpow, squeeze(R(:, :, l, :)), noiseVar);
                % Update current best values
                if trace(psi) < bestPilotTrace
                    bestPilotTrace = trace(psi);
                    currentBestPilot = t;
                end
            end

            pilotIndex(k) = currentBestPilot;
        end

    end


end