function [masterGain, masterIdx] = assignMaster(numAP, numUE, channelGains)
    % function that assigns a master AP to each UE.
    % Inputs:
    % --------------------
    % numAP : number of APs in the scenario
    % numUE : number of UEs in the scenario
    % channelGains : numAP x numUE matrix with the gains of channels
    % between each AP and UE
    % Outputs: 
    % --------------------
    % masterGain: numUE x 1 vector of the gain between the user k and its
    % master
    % masterIdx: numUE x 1 vector of master indices assigned to each user

    if any(size(channelGains) ~= [numAP, numUE])
        error("channel gain matrix does not have size %d %d", numAP, numUE)
    end
    % max by default operates on the rows
    [masterGain, masterIdx] = max(channelGains);

end