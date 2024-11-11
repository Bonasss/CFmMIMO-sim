function w = scalePrecoding(V, rho)
    % function scaling the precoding vector by its norm and power
    % allocation.
    % Inputs:
    % --------------------
    % V =   NxLxKxNsim  unscaled matrix of precoding vectors
    % rho = LxK power allocation

    % Calculate the expectation of the square norm as mean over all
    % realizations
    normSquared = squeeze(mean(sum(abs(V).^2, 1), 4));
    
    % Scaling based on power and normalization 
    scaling = sqrt(rho./normSquared);
    w = V .* reshape(scaling, [1 size(scaling) 1]);

    % Take care of NaN values
    w(isnan(w)) = 0;
end