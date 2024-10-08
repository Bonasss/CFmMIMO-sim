% Tests for the channel modeling part
% Visualization of gains of channel realization and NMSE of channel
% estimation

clc
clear
close all

addpath("..\functions\")

%% Parameters and seed

L = 64;                 % AP count
K = 15;                 % UE count
N = 4;                  % Antenna per AP count
squareLength = 1000;    % Square length of the considered scenario
seed = 42;              % Random generator seed
Nsim = 10;              % Number of simulations run on channel generations

% Seed for reproducibility
rng(seed)

%% Channel realization generation

% Generate distances randomly (between 0 and sqrt(2)/2 * squareLenght since wrapped world)
distances = sqrt(2)/2 * squareLength  * rand(L, K);

% Channel modeling with default values
[R, h, noiseVardbW] = channelModeling(L, K, N, distances);
fprintf('Noise Variance = %d dBW\n', noiseVardbW)

% Extract magnitudes of channel realizations
recordedGain = mean(abs(h), 1);
recordedGaindB = mag2db(recordedGain);

%% Channel modeling plots

% Gain over distance
figure
scatter(distances(:), recordedGaindB(:), "filled")
yline(noiseVardbW, "r--")
xlabel("Distance [m]")
ylabel("Channel gain [dB]")
legend("Channel gain", "Noise variance [dBW]")

% Gain distribution
gainVar = var(recordedGaindB(:));
scaleParamSquared = 2*gainVar / (4 - pi);
pdfRayleigh = @(x) x./scaleParamSquared .* exp(-x.^2 ./ (2*scaleParamSquared));
xPdf = linspace(0, max(recordedGaindB(:)) - min(recordedGaindB(:)), 100);
figure
histogram(recordedGaindB(:), 100, "Normalization", "pdf")
hold on
plot(xPdf + min(recordedGaindB(:)), pdfRayleigh(xPdf), "r-")
xlabel("Gain [dB]")
ylabel("$f_x$(gain)", "Interpreter", "latex")
legend("histogram", "theoretical pdf")


%% Channel estimation

tau_p = 8; % Length of pilot sequences
pilotIndex = mod(1:K, tau_p) + 1;

etas = (10:1:100) * 1e-3;
NMSEs = zeros(size(etas));

for eta = etas
[R, h, noiseVardbW] = channelModeling(L, K, N, distances);
hhat = zeros(N, L, K);
% Loop over all APs
for l=1:L
    for k=1:K
    corrMat = pilotCorrelMat(k, tau_p, pilotIndex, eta, R(:, :, l, :), db2pow(noiseVardbW));
    [B(:,:, l, k), hhat(:, l, k)] = estimateChannel(eta, tau_p, ...
                                    squeeze(R(:, :, l, k)), corrMat, h(:,l,k));
    end
end

NMSEs(etas == eta) = mean(abs(h - hhat).^2, 'all')/mean(abs(hhat).^2, 'all');
end

figure
hold on
plot(etas, NMSEs)
xlabel("UE power [W]")
ylabel("NMSE")
legend("NMSE all APs")
grid on
