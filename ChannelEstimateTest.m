clc
clear 
close all

rayMat1 = rayleighMat(1e-5, pi/3, pi/6, pi/100, pi/100, 2)
rayMat2 = rayleighMat(0.7e-5, pi/4, pi/8, pi/120, pi/120, 2)
APrayMat = zeros(2, 2, 2);
APrayMat(:, :, 1) = rayMat1;
APrayMat(:, :, 2) = rayMat2

UEidx = 2
psi = pilotCorrelMat(UEidx, eye(2), 1, APrayMat, 1e-9)
hhat = estimateChannel(1, 2, squeeze(APrayMat(:, :, UEidx)), psi)