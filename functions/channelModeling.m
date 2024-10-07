function [finalGain_dB, gainOverNoisedB, h, R] = channelModeling(num_AP, num_UE, numAntennas, bw, noiseFigure, alpha, distances,constantTerm, sigma_sf, seed)
% Input
%num_AP  Number of APs
%num_UE  Number of UEs
%numAntennas
%bw  Bandwidth in Hz
%noiseFigure     Noise figure in dB
%alpha   Path loss exponent
%distances Distances matrix of APs and UEs
%constantTerm    Constant term in path loss model
%sigma_sf    Shadow fading standard deviation

%Output
%finalGain_dB  3-Dimension Matrix(AP,UE,Antenna)
%gainOverNoisedB Large-Scale Fading without Small-scale Fading
%h  Small-scale Fading Coefficients



    %% Set the seed for reproducibility
    if seed > 0
        rng(seed)
    end

    %% Initial
    % Define simulation parameters
    noiseVariancedBm = -174 + 10*log10(bw) + noiseFigure; % Noise power in dBm
    c = 3e8; % Speed of light in meters/second
    frequency = bw; % Approximate the bandwidth as the carrier frequency in Hz
    lambda = c / frequency; % Wavelength in meters
    d = lambda / 2; % Antenna spacing (half wavelength)

    % Initialize output variables
    gainOverNoisedB = zeros(num_AP, num_UE);
    h = zeros(num_AP, num_UE, numAntennas); % Small-scale fading coefficients for each AP-UE link, N antennas per AP
    finalGain_dB = zeros(num_AP, num_UE, numAntennas); % Initialize final gain as a 3D matrix (L x K x N)

     % Correlation matrix for antennas (N x N)
    correlationMatrix = zeros(numAntennas, numAntennas);
    for i = 1:numAntennas
        for j = 1:numAntennas
            correlationMatrix(i, j) = exp(-abs(i - j) * d / lambda); % Exponential correlation model
        end
    end
   

    %% Channel Modeling
    % Generate shadow fading for each AP-UE pair (shadowing in dB)
    shadowing = sigma_sf * randn(num_AP, num_UE); % L x K matrix for shadowing

    % Compute the large-scale fading (path loss) in dB
    gainOverNoisedB = constantTerm - alpha * log10(distances) + shadowing - noiseVariancedBm;
    gainLinear = 10.^(gainOverNoisedB / 10); % Convert dB to linear scale

    % Generate small-scale Rayleigh fading with antenna correlation
    % Cholesky decomposition to generate correlated Rayleigh fading
    cholMatrix = chol(correlationMatrix, 'lower');

    % Generate uncorrelated Rayleigh fading for all AP-UE pairs and antennas
    uncorrelatedRayleigh = (1/sqrt(2)) * (randn(num_AP, num_UE, numAntennas) + 1i * randn(num_AP, num_UE, numAntennas)); % L x K x N matrix for Rayleigh fading

    % Apply the correlation matrix using Cholesky decomposition for all APs and UEs
   for k = 1:num_UE
    % Extract the Rayleigh fading for all antennas and APs for the current UE
    uncorrelatedRayleigh2D = squeeze(uncorrelatedRayleigh(:, k, :)); % L x N matrix
    
    % Apply the correlation matrix to each AP (L x N) * (N x N) = (L x N)
    h2D = uncorrelatedRayleigh2D * cholMatrix;
    
    % Reshape back to 3D matrix (L x 1 x N)
    h(:, k, :) = reshape(h2D, [num_AP, 1, numAntennas]);
   end


   % Combine large-scale fading and Rayleigh fading for each AP-UE pair and antenna
    finalGainLinear = gainLinear .* abs(h).^2; % Element-wise multiplication for large scale * Rayleigh fading per antenna
    finalGain_dB = 10 * log10(finalGainLinear); % Convert linear gain to dB
    
    %R matrix from cell_free book page.  221
    R = zeros(numAntennas,numAntennas,num_AP, num_UE);
    % R = reshape(gainLinear, 1, 1, num_AP, num_UE).*repmat(eye(numAntennas), 1, 1, num_AP, num_UE);

    h = permute(h, [3, 1, 2]);

    for l = 1:num_AP
        for k = 1:num_UE
            R(:,:,l,k) = h(:,l,k) * h(:,l,k)';
        end
    end

end
