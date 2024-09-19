function distances = computePairwiseDist(APx, APy, UEx, UEy, elevation)
    % Compute the pairwise distances between L APs and K users, returns 
    % an LxK matrix whose element (l, k) is the distance between AP l and
    % UE k
    % Parameters:
    % -----------
    % APx = vector of size L containing the x coordinates of the APs
    % APy = vector of size L containing the y coordinates of the APs
    % UEx = vector of size K containing the x coordinates of the UEs
    % UEy = vector of size K containing the y coordinates of the UEs
    % elevation = scalar value specifying the height at which APs are
    % placed
    
    % Check that the arguments are vectors 
    if length(size(APx)) > 2 || (~any(size(APx) == 1))
        error("APx is not a vector")
    end
    if length(size(APy)) > 2 || (~any(size(APx) == 1))
        error("APy is not a vector")
    end
    if length(size(UEx)) > 2 || (~any(size(APx) == 1))
        error("UEx is not a vector")
    end
    if length(size(UEy)) > 2 || (~any(size(APx) == 1))
        error("UEy is not a vector")
    end
    if length(elevation) ~= 1
        error("Elevation should be a scalar")
    end
    
    L = length(APx);
    K = length(UEx);

    % Make sure the vectors are both row or column (avoid broadcasting)
    reshape(UEy, size(UEx));
    reshape(APy, size(APx))
    
    posAPs = APx + 1j*APy;
    posUEs = UEx + 1j*UEy;

    distances = sqrt(elevation^2 + abs(posAPs-posUEs.').^2);
end