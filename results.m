L = 10; % Number of APs
K = 5; % Number of UEs
N = 4; % Number of antennas per AP
B = 20e6; % Bandwidth in Hz
noiseFigure = 7; % Noise figure in dB
alpha = 36.7; % Path loss exponent
constantTerm = -30.5; % Constant term in path loss model
sigma_sf = 4; % Shadow fading standard deviation
ASD_varphi = deg2rad(5); % Angular standard deviation for azimuth in radians
ASD_theta = deg2rad(10); % Angular standard deviation for elevation in radians
antennaSpacing = 0.5; % Antenna spacing in wavelengths
seed = 1; 

[gainOverNoisedB, R, distances, APpositions, UEpositions] = channelModeling(L, K, N, B, noiseFigure, alpha, constantTerm, sigma_sf, ASD_varphi, ASD_theta, antennaSpacing, seed)

