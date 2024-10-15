function [R, h, gaindB, noiseVardbW, measuredGain] = channelModeling(numAP, numUE, numAntennas, AP2UEdist, ...
                                                                BW, noiseFigure, alpha, constantTerm, sigmaSf)
    % This function generates channel gains for a multi-user MIMO system with uncorrelated Rayleigh fading.
    % The model used is 3GPP urban microcellular (UMi) NLOS scenario.
    % INPUT:
    % ---------------------------------------------------
    % numAP : Number of APs
    % numUE : Number of UEs
    % numAntennas : Number of antennas per AP
    % UE2APdist : LxK matrix of Distance between UEs and APs
    % BW : Bandwidth in Hz
    % noiseFigure : Noise figure in dB
    % alpha : Path loss exponent
    % constantTerm : Constant term in path loss model
    % sigmaSf : Shadow fading standard deviation
    % OUTPUT:
    % ----------------------------------------------------
    % R : N x N x L x K Spatial correlation matrix collection between all UEs and APs
    % h : N x L x K channel realizations
    % gaindB : L x K of large scale pathlosses (propagation + shadowing in dB) between APs and UEs
    % measuredGain : L x K gain of the channel realizations perceived at
    % the APs (linear)
    % noiseVardBW: scalar channel noise variance in dBW

    % Set default values for arguments based on 3GPP UMi
    arguments (Input)
        numAP 
        numUE 
        numAntennas 
        AP2UEdist
        BW = 1e6
        noiseFigure = 7
        alpha = 36.7
        constantTerm = -30.5
        sigmaSf = 4
    end

%------------------------------------------------------------------------------------
% Generate &Initalize
% Define simulation parameters
noiseVardbW = -204 + 10*log10(BW) + noiseFigure; % Noise power in dBW

%------------------------------------------------------------------------------------

% Initialize output variables
gaindB = zeros(numAP, numUE);
measuredGain = zeros(numAP, numUE);
h = zeros(numAntennas, numAP, numUE); % Small-scale fading coefficients (Rayleigh)

% Loop over each UE
for k = 1:numUE
    % Generate shadow fading for each AP-UE pair (shadowing in dB)
    shadowing = sigmaSf * randn(numAP, 1);
    
    % Compute the large-scale fading (path loss) in dB
    gaindB(:, k) = constantTerm - alpha * log10(AP2UEdist(:, k)) + shadowing;
    % Convert to linear power gain
    gainLin = db2pow(gaindB(:, k));

    % Generate small-scale Rayleigh fading (complex Gaussian with zero mean)
    h(:, :, k) = sqrt(gainLin'/2) .* (randn(numAntennas, numAP) + 1i * randn(numAntennas, numAP));
    % measure the average channel gain over the antennas
    measuredGain(:, k) = mean(abs(h(:, :, k)).^2, 1);
end

gainOverNoiseLin = db2pow(gaindB);
% Compute the spatial correlation matrix (in this case diagonal since uncorrelated Rayleigh)
R = reshape(gainOverNoiseLin, 1, 1, numAP, numUE).*repmat(eye(numAntennas), 1, 1, numAP, numUE);

end