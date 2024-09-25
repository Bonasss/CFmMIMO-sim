function R = rayleighMat(beta, phi, theta, stdphi, stdtheta, N)
    % Computes the NxN the Rayleigh matrix between a UE and an AP with N antennas. 
    % Parameters:
    % -----------
    % beta = shadowing gain (in linear units)
    % phi = nominal azimuth angle
    % theta = nominal elevation angle
    % stdphi = standard deviation of azimuth angle
    % stdtheta = standard deviation of elevation angle
    % N = number of AP antennas
    
    % Define joint Gaussian PDF for reflected path angles
    PDF = @(pp, tt) 1/(2*pi*stdphi*stdtheta) * ... 
                    exp(-(pp - phi).^2 / 2*stdphi^2 -(tt - theta).^2 / 2*stdtheta^2);
    
    % Initialize vector containing computed integrals
    doubleInt = zeros(2*N-1, 1);

    % Matrix indices m-l
    R = (1:N) - (1:N)';
        
    for ml = -N+1:N-1
    doubleInt(ml+N) = integral2(@(pp, tt) exp(1j*pi*ml.*sin(pp).*cos(tt)) .* PDF(pp, tt), ...
                -5*stdphi, 5*stdphi, -5*stdtheta, 5*stdtheta);
    end

    % Assign the values to the Rayleigh matrix
    R = beta*doubleInt(R + N);
end