% Small test for power allocation
% Checks the total allocated power does not exceed maximum power

clc
clear 
close all

addpath("../functions/")

L = 64; % APs
K = 16; % UEs
D = randi([0 1], L, K); % cluster matrix
gain = 1/sqrt(2) * abs(randn(L, K)+1i*randn(L, K)); % generate gains randomly ditributed (Rayleigh)
rho_max = 1; % W
tol = 1e-6;

rho = Power_Allocation(L,K,D,gain,rho_max);
totalAllocatedPower = sum(rho, 2);
if ~all(totalAllocatedPower <= rho_max + tol)
    disp("Total allocated power is greater than constraint")
elseif ~all(all(totalAllocatedPower >= rho_max - tol))
    disp("Total allocated power is lower than constraint")
else
    disp("Test passed")
end