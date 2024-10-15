%% 

clc
clear
close all
addpath("../functions/")
%% Scenario
% Parameter definition

rng(80)

squareLength = 1000;

numAP = 16;
numUE = 16;
numAntennas = 4;
verticalDistance = 10;

[distances,APclusters, UEclusters, clustMat, ... 
 APx, APy,  UEx, UEy] = generateScenarioHardClusters(numAP, numUE, squareLength, verticalDistance);

%% Channel modeling

tau_c = 100;            % Length of coherence block
tau_p = 16;             % Length of pilot sequences
prelogFactor = (1-tau_p/tau_c);
bw = 20e6;              % Bandwidth in Hz
noiseFigure = 7;        % Noise figure in dB
alpha = 36.7;           % Path loss exponent
constantTerm = -30.5;   % Constant term in path loss model
sigma_sf = 4;           % Shadow fading standard deviation

% pilotIndex = randi([1, tau_p], num_UE, 1);  % Randomly assign pilot indices
pilotIndex1 = mod(1:numUE, 8);
pilotIndex2 = mod(1:numUE, tau_p);

% Channel modeling
[R, h, ~, noiseVardbW, measuredGain] = channelModeling(...
    numAP, numUE, numAntennas, distances);

gainDB = pow2db(measuredGain);

% Channel estimate
etas = [1e-3 1e-1];
thNMSEs = zeros(numUE, length(etas));
thContNMSEs = zeros(numUE, length(etas));

for eta = etas

    [~, ~, ~, hhat1, NMSEs1] = estimateCollectiveChannel(numAP, numUE, numAntennas, R, h, ...
                                              8, clustMat, pilotIndex1, eta, noiseVardbW);
    [~, ~, ~, hhat2, NMSEs2] = estimateCollectiveChannel(numAP, numUE, numAntennas, R, h, ...
                                              tau_p, clustMat, pilotIndex2, eta, noiseVardbW);

    thContNMSEs(:, etas == eta) = NMSEs1;
    thNMSEs(:, etas == eta) = NMSEs2;

end

%% Plots

% Sort the users by max SNR
[gainDBsorted, idxGainSort] = sort(max(gainDB));

niceplot

figure
semilogy(gainDBsorted - noiseVardbW, thNMSEs(idxGainSort, :), "-^")
hold on
plot(gainDBsorted - noiseVardbW, thContNMSEs(idxGainSort, :), "--*")
xlabel("Maximum Gain over Noise [dB]")
ylabel("NMSE")
legend([compose("$K = \\tau_p$, $\\eta = %.3f$ W", etas) compose("$K = 2\\tau_p$, $\\eta = %.3f$ W", etas)], ...
    "Interpreter", "Latex")
grid on