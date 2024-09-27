function [gainOverNoisedB, R, h] = channelModelingWithRayleigh(L, K, N, B, noiseFigure, alpha, constantTerm, sigma_sf, AP2UEdist, seed)
    % This function generates channel gains for a multi-user MIMO system with uncorrelated Rayleigh fading.
    % L : Number of APs
    % K : Number of UEs
    % N : Number of antennas per AP
    % B : Bandwidth in Hz
    % noiseFigure : Noise figure in dB
    % alpha : Path loss exponent
    % constantTerm : Constant term in path loss model
    % sigma_sf : Shadow fading standard deviation
    % UE2APdist : LxK matrix of Distance between UEs and APs

% Set the seed for reproducibility
if seed > 0
    rng(seed)
end

%------------------------------------------------------------------------------------
%   Generate &Initalize
% Define simulation parameters
noiseVariancedBm = -174 + 10*log10(B) + noiseFigure; % Noise power in dBm

%------------------------------------------------------------------------------------

% Initialize output variables
gainOverNoisedB = zeros(L, K);
h = zeros(N, L, K); % Small-scale fading coefficients (Rayleigh)

% Loop over each UE
for k = 1:K
    % Generate shadow fading for each AP-UE pair (shadowing in dB)
    shadowing = sigma_sf * randn(L, 1);
    
    % Compute the large-scale fading (path loss) in dB
    gainOverNoisedB(:, k) = constantTerm - alpha * log10(AP2UEdist(:, k)) + shadowing - noiseVariancedBm;

    % Generate small-scale Rayleigh fading (complex Gaussian with zero mean and unit variance)
    h(:, :, k) = (1/sqrt(2)) * (randn(N, L) + 1i * randn(N, L)); % Rayleigh fading (complex)
end

gainOverNoiseLin = db2pow(gainOverNoisedB);
% Compute the spatial correlation matrix (in this case diagonal since uncorrelated Rayleigh)
R = reshape(gainOverNoiseLin, 1, 1, L, K).*repmat(eye(N), 1, 1, L, K);

end
