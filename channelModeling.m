function [R, gainOverNoisedB] = channelModeling(L, K, N, distances, bw, noiseFigure, alpha, constantTerm, sigma_sf, seed)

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
    noiseVariancedB = -174 + 10*log10(bw) + noiseFigure; % Noise power in dBw

    % Initialize output variables
    gaindB = zeros(L, K);
    h = zeros(N, L, K); % Small-scale fading coefficients
    R = zeros(N, N, L, K); % Spatial correlation matrices

    %% Channel Modeling
    % Generate shadow fading for each AP-UE pair (shadowing in dB)
    shadowing = sigma_sf * randn(L, K); % num_AP x num_UE matrix for shadowing

    % Compute the large-scale fading (path loss) in dB
    gaindB = constantTerm - alpha * log10(distances) + shadowing; % num_AP x num_UE matrix

    % Compute gain over noise in dB
    gainOverNoisedB = gaindB - noiseVariancedB;

    % Convert to linear scale
    gainLinear = db2pow(gainOverNoisedB); % num_AP x num_UE matrix

    R = reshape(gainLinear, 1, 1, L, K) .* repmat(eye(N), 1, 1, L, K);

    % %Generate uncorrelated Rayleigh fading channel realizations
    % H = (randn(N,L,K,nbrOfRealizations)+1i*randn(N,L,K,nbrOfRealizations));
    % 
    % %Go through all channels and apply the spatial correlation matrices
    % for l = 1:L
    % 
    %     for k = 1:K
    % 
    %         %Apply correlation to the uncorrelated channel realizations
    %         Rsqrt = sqrtm(R(:,:,l,k));
    %         H(:,l,k,:) = sqrt(0.5) * Rsqrt * squeeze(H(:,l,k,:));
    % 
    %     end
    % 
    % end
    % 
    % finalGainLinear = abs(H).^2;
    % 
    % % Convert to dB
    % finalGain_dB = 10 * log10(finalGainLinear);

end

  
