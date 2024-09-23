L = 10; % Number of APs
K = 5; % Number of UEs
B = 20e6; % Bandwidth in Hz
noiseFigure = 7; % Noise figure in dB
alpha = 36.7; % Path loss exponent
constantTerm = -30.5; % Constant term in path loss model
sigma_sf = 4; % Shadow fading standard deviation

seed = 1; 

[gainOverNoisedB, distances, APpositions, UEpositions] = channelModelingWithRayleigh(L, K, B, noiseFigure, alpha, constantTerm, sigma_sf, seed);

