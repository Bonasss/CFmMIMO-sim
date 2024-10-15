function  [distances, APx, APy,  UEx, UEy] = generateScenario(numAP, numUE, ...
                                            squareLength, verticalDistance)
% The following script generates a scenario with equispaced APs and
% uniformly distributed UEs in a square area. 4 network-centric clusters
% are hardcoded. The UE is assigned to the cluster of the AP closest to it.
% Inputs:
% ------------------------
% numAP: scalar, number of Access Points, will be distributed on a grid, a
% square number is recommended
% numUE: scalar, number of Users, will be uniformly distributed in the
% area
% squareLenght: scalar, the side length in meters of the square of the simulated
% area
% verticalDistance: difference in height between UEs and APs
% Outputs:
% ------------------------
% distances: numAP x numUE matrix of distances between users and access
% points
% k) indicates that AP l serves UE k
% APx, APy, UEx, UEy = x and y positions of APs and UEs respectively


% Parameter definition
area_length = squareLength;
area_width = squareLength;

num_AP_rows = floor(sqrt(numAP));
num_AP_cols = ceil(sqrt(numAP));

x_spacing = area_length / (num_AP_cols + 1);
y_spacing = area_width / (num_AP_rows + 1);

% Initialization of AP postions
APx = zeros(1, numAP);
APy = zeros(1, numAP);

idx = 1;
for row = 1:num_AP_rows
    for col = 1:num_AP_cols
        APx(idx) = col * x_spacing;
        APy(idx) = row * y_spacing;
        idx = idx + 1;
        if idx > numAP
            break;
        end
    end
end

% Uniformly place UEs in the area
UEx = area_length * rand(1, numUE);
UEy = area_width * rand(1, numUE);

% Compute the distance of each UE from each AP
distances = computePairwiseDist(APx, APy, ...
                                UEx, UEy, ...
                                verticalDistance, area_length);
end