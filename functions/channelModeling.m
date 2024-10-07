function [R, h, noiseVariancedB, gainOverNoisedB, finalGain_dB] = channelModeling(num_AP, num_UE, numAntennas, distances, bw, noiseFigure, alpha, constantTerm, sigma_sf, seed)

% Input
% num_AP           Number of APs
% num_UE           Number of UEs
% numAntennas      Number of antennas per AP
% distances        Distances matrix of APs and UEs (num_AP x num_UE)
% bw               Bandwidth in Hz
% noiseFigure      Noise figure in dB
% alpha            Path loss exponent
% constantTerm     Constant term in path loss model
% sigma_sf         Shadow fading standard deviation
% seed             Random seed for reproducibility

% Output
% R                Spatial correlation matrices (numAntennas x numAntennas x num_AP x num_UE)
% h                Small-scale fading coefficients (numAntennas x num_AP x num_UE)
% noiseVariancedB  Noise power in dBw
% gainOverNoisedB  Large-scale fading gains without small-scale fading (num_AP x num_UE)
% finalGain_dB     Final channel gain matrix including small-scale fading (numAntennas x num_AP x num_UE)
% largeScaleGaindB Large-scale fading gain matrix (num_AP x num_UE)

    %% Set the seed for reproducibility
    if seed > 0
        rng(seed)
    end

    %% Initialize
    % Define simulation parameters
    noiseVariancedB = -204 + 10*log10(bw) + noiseFigure; % Noise power in dBw

    % Initialize output variables
    gaindB = zeros(num_AP, num_UE);
    h = zeros(numAntennas, num_AP, num_UE); % Small-scale fading coefficients
    R = zeros(numAntennas, numAntennas, num_AP, num_UE); % Spatial correlation matrices

    %% Channel Modeling
    % Generate shadow fading for each AP-UE pair (shadowing in dB)
    shadowing = sigma_sf * randn(num_AP, num_UE); % num_AP x num_UE matrix for shadowing

    % Compute the large-scale fading (path loss) in dB
    gaindB = constantTerm - alpha * log10(distances) + shadowing; % num_AP x num_UE matrix

    % Compute gain over noise in dB
    gainOverNoisedB = gaindB - noiseVariancedB;

    % Convert to linear scale
    gainLinear = db2pow(gainOverNoisedB); % num_AP x num_UE matrix

    % Generate small-scale Rayleigh fading (uncorrelated)
    for k = 1:num_UE
        h(:, :, k) = sqrt(1/2) * (randn(numAntennas, num_AP) + 1i * randn(numAntennas, num_AP));
        % scaling with sqrt of gainLinear
        h(:, :, k) = sqrt(repmat(gainLinear(:, k).', numAntennas, 1)) .* h(:, :, k);
        
        R(:, :, :, k) = reshape(gainLinear(:, k), [1, 1, num_AP]) .* repmat(eye(numAntennas), [1, 1, num_AP]);
    end

    % Compute the final channel gain matrix including small-scale fading
    % Compute the magnitude squared of h (channel gains)
    finalGainLinear = abs(h).^2;

    % Convert to dB
    finalGain_dB = 10 * log10(finalGainLinear);
    R = reshape(gainLinear, 1, 1, num_AP, num_UE) .* repmat(eye(numAntennas), 1, 1, num_AP, num_UE);

end

  
