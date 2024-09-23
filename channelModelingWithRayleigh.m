function [gainOverNoisedB, distances, APpositions, UEpositions, h] = channelModelingWithRayleigh(L, K, B, noiseFigure, alpha, constantTerm, sigma_sf, seed)
%L  Number of APs
%K  Number of UEs

%B  Bandwidth in Hz
%noiseFigure     Noise figure in dB
%alpha   Path loss exponent
%constantTerm    Constant term in path loss model
%sigma_sf    Shadow fading standard deviation



% Set the seed for reproducibility
if seed > 0
    rng(seed)
end

%------------------------------------------------------------------------------------
%   Generate &Initalize
% Define simulation parameters
squareLength = 1000; % meters (size of the coverage area)
noiseVariancedBm = -174 + 10*log10(B) + noiseFigure; % Noise power in dBm
distanceVertical = 10; % Vertical distance between AP and UE (in meters)

% Generate random positions for APs and UEs
APpositions = (rand(L, 1) + 1i * rand(L, 1)) * squareLength; % AP positions in the complex plane
UEpositions = (rand(K, 1) + 1i * rand(K, 1)) * squareLength; % UE positions in the complex plane

%------------------------------------------------------------------------------------

% Initialize output variables
gainOverNoisedB = zeros(L, K);
distances = zeros(L, K);
h = zeros(L, K); % Small-scale fading coefficients (Rayleigh)



% Loop over each UE
for k = 1:K
    % Compute distances between APs and the current UE (including vertical distance)
    horizontalDistances = abs(APpositions - UEpositions(k));
    distances(:, k) = sqrt(horizontalDistances.^2 + distanceVertical^2);
    
    % Generate shadow fading for each AP-UE pair (shadowing in dB)
    shadowing = sigma_sf * randn(L, 1);
    
    % Compute the large-scale fading (path loss) in dB
    gainOverNoisedB(:, k) = constantTerm - alpha * log10(distances(:, k)) + shadowing - noiseVariancedBm;
    gainOverNoiseLinear = 10.^(gainOverNoisedB(:, k) / 10);
    
    
    % Generate small-scale Rayleigh fading (complex Gaussian with zero mean and unit variance)
    h(:, k) = (1/sqrt(2)) * (randn(L, 1) + 1i * randn(L, 1)); % Rayleigh fading (complex)
    finalGain(:, k) = gainOverNoiseLinear .* abs(h(:, k)).^2; % large scale*Rayleigh fading
    finalGain_dB(:, k) = 10 * log10(finalGain(:, k));
end

end
