function [gainOverNoisedB, R, distances, APpositions, UEpositions] = channelModeling(L, K, N, B, noiseFigure, alpha, constantTerm, sigma_sf, ASD_varphi, ASD_theta, antennaSpacing, seed)

if seed > 0
    rng(seed)
end

% Define simulation parameters
squareLength = 1000; 
noiseVariancedBm = -174 + 10*log10(B) + noiseFigure; % Noise power in dBm
distanceVertical = 10; % Vertical distance between AP and UE (in meters)
gainOverNoisedB = zeros(L, K);
R = zeros(N, N, L, K);
distances = zeros(L, K);

APpositions = (rand(L, 1) + 1i * rand(L, 1)) * squareLength; % AP positions in the complex plane
UEpositions = (rand(K, 1) + 1i * rand(K, 1)) * squareLength; % UE positions in the complex plane

for k = 1:K
    % Compute distances between APs and the current UE (including vertical distance)
    horizontalDistances = abs(APpositions - UEpositions(k));
    distances(:, k) = sqrt(horizontalDistances.^2 + distanceVertical^2);
    
    % Generate shadow fading for each AP-UE pair (shadowing in dB)
    shadowing = sigma_sf * randn(L, 1);
    
    % Compute the large-scale fading (path loss) in dB
    gainOverNoisedB(:, k) = constantTerm - alpha * log10(distances(:, k)) + shadowing - noiseVariancedBm;
    
    for l = 1:L
        % Compute azimuth and elevation angles between AP l and UE k
        angletoUE_varphi = angle(UEpositions(k) - APpositions(l)); % Azimuth angle
        angletoUE_theta = asin(distanceVertical / distances(l, k)); % Elevation angle
        
        % Use your pre-defined functionRlocalscattering
        R(:, :, l, k) = db2pow(gainOverNoisedB(l, k)) * functionRlocalscattering(N, angletoUE_varphi, angletoUE_theta, ASD_varphi, ASD_theta, antennaSpacing);
    end
end

end
