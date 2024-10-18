function [distances, APx, APy, UEx, UEy] = generateScenario(numAP, numUE, ...
                                            squareLength, verticalDistance)
% generateScenario: Generates a scenario with equispaced Access Points (APs)
% and uniformly distributed User Equipments (UEs) in a square area. 
% The function places APs on a grid and UEs randomly within the area.
% 
% Inputs:
% ------------------------
% numAP: scalar, number of Access Points, recommended to be a square number.
% numUE: scalar, number of User Equipments (UEs), placed uniformly in the area.
% squareLength: scalar, side length (meters) of the square area.
% verticalDistance: scalar, height difference between APs and UEs.
%
% Outputs:
% ------------------------
% distances: numAP x numUE matrix, distances between UEs and APs.
% APx: 1 x numAP vector, x-coordinates of APs.
% APy: 1 x numAP vector, y-coordinates of APs.
% UEx: 1 x numUE vector, x-coordinates of UEs.
% UEy: 1 x numUE vector, y-coordinates of UEs.

% Parameter definition
area_length = squareLength; % Length of the area
area_width = squareLength;  % Width of the area (square area)

% Determine number of AP rows and columns for grid placement
num_AP_rows = floor(sqrt(numAP)); % Number of rows in AP grid
num_AP_cols = ceil(sqrt(numAP));  % Number of columns in AP grid

% Compute spacing between APs in x and y directions
x_spacing = area_length / (num_AP_cols + 1); % x-direction spacing
y_spacing = area_width / (num_AP_rows + 1);  % y-direction spacing

% Initialization of AP positions (x and y coordinates)
APx = zeros(1, numAP); % Pre-allocate x-coordinates for APs
APy = zeros(1, numAP); % Pre-allocate y-coordinates for APs

% Place APs on a grid in the area
idx = 1; % AP index counter
for row = 1:num_AP_rows
    for col = 1:num_AP_cols
        APx(idx) = col * x_spacing;  % Assign x-coordinate for AP
        APy(idx) = row * y_spacing;  % Assign y-coordinate for AP
        idx = idx + 1; % Move to the next AP
        
        % If we have placed all APs, stop the loop
        if idx > numAP
            break;
        end
    end
    if idx > numAP
        break;
    end
end

% Uniformly place UEs in the area
UEx = area_length * rand(1, numUE); % x-coordinates of UEs (random)
UEy = area_width * rand(1, numUE);  % y-coordinates of UEs (random)

% Compute the distance between each AP and each UE
distances = computePairwiseDist(APx, APy, ...
                                UEx, UEy, ...
                                verticalDistance, area_length);
% The function 'computePairwiseDist' calculates the Euclidean distances
% between APs and UEs, taking into account the wrap around distance between them.
end
