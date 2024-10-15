%% 

clc
clear
close all
addpath("../functions/")
%% Scenario
% Parameter definition

rng(42)

squareLength = 1000;

numAP = 16;
numUE = 16;
numAntennas = 4;
verticalDistance = 10;

[distances,APclusters, ... 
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


% Channel modeling
[R, h, ~, noiseVardbW, measuredGain] = channelModeling(...
    numAP, numUE, numAntennas, distances);


[ UEclusters, clustMat] = assignPredefinedClusters(measuredGain, APclusters);
[ masterGain, masterIdx] = assignMaster(numAP, numUE, measuredGain);

% pilot Assignment
taup2 = 8;
pilotIndex1 = mod(1:numUE, taup2);
pilotIndex2 = mod(1:numUE, tau_p);

gainDB = pow2db(measuredGain);

% Channel estimate
etas = [1e-2];
NMSEnoCont = zeros(numUE, length(etas));
NMSErand = zeros(numUE, length(etas));
NMSEminInt = zeros(numUE, length(etas));

for eta = etas

    pilotIndex3 = pilotAssignment(numUE, R, db2pow(noiseVardbW), taup2, masterIdx, eta, 10);

    [~, ~, ~, hhat1, NMSEs1] = estimateCollectiveChannel(numAP, numUE, numAntennas, R, h, ...
                                              taup2, clustMat, pilotIndex1, eta, noiseVardbW);
    [~, ~, ~, hhat2, NMSEs2] = estimateCollectiveChannel(numAP, numUE, numAntennas, R, h, ...
                                              tau_p, clustMat, pilotIndex2, eta, noiseVardbW);
    [~, ~, ~, hhat3, NMSEs3] = estimateCollectiveChannel(numAP, numUE, numAntennas, R, h, ...
                                          taup2, clustMat, pilotIndex3, eta, noiseVardbW);

    NMSErand(:, etas == eta) = NMSEs1;
    NMSEnoCont(:, etas == eta) = NMSEs2;
    NMSEminInt(:, etas == eta) = NMSEs3;
end

%% Plots

% Sort the users by max SNR
[gainDBsorted, idxGainSort] = sort(max(gainDB));

niceplot

figure
semilogy(gainDBsorted - noiseVardbW, NMSEnoCont(idxGainSort, :), "-^")
hold on
plot(gainDBsorted - noiseVardbW, NMSErand(idxGainSort, :), "--*")
plot(gainDBsorted - noiseVardbW, NMSEminInt(idxGainSort, :), "--o")
xlabel("Maximum Gain over Noise [dB]")
ylabel("NMSE")
legend([compose("$K = \\tau_p$, $\\eta = %.3f$ W", etas) ...
        compose("$K = 2\\tau_p$ rand, $\\eta = %.3f$ W", etas) ...
        compose("$K = 2\\tau_p$ min interf., $\\eta = %.3f$ W", etas)], ...
    "Interpreter", "Latex")
grid on