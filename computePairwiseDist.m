function distances = computePairwiseDist(APx, APy, UEx, UEy, elevation, squareLength)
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

    % Shape them so that UEs are row vectors and APs are column to
    % broadcast to a LxK mare
    UEx = reshape(UEx, 1, K);
    UEy = reshape(UEy, 1, K);
    APx = reshape(APx, L, 1);
    APy = reshape(APy, L, 1);
    
    % Compute wrapped x distances
    xdistsSquare = abs(APx - UEx);
    xdistsWrapped = squareLength - xdistsSquare;
    xmask = xdistsWrapped < xdistsSquare;
    xdists = xdistsWrapped.*(xmask) + xdistsSquare.*(~xmask);
    % Compute wrapped y distances
    ydistsSquare = abs(APy - UEy);
    ydistsWrapped = squareLength - ydistsSquare;
    ymask = ydistsWrapped < ydistsSquare;
    ydists = ydistsWrapped.*ymask + ydistsSquare.*(~ymask);
    % Compute the horizontal square distances
    horizontal = xdists.^2 + ydists.^2;

    distances = sqrt(elevation^2 + horizontal);
end