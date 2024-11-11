function [SE_LMMSE, SE_MR, SE_LPMMSE] = precodingSE(h, hhat, C, D, numAntennas, num_AP, num_UE, ...
                                                    Nsim, p, rho, prelogFactor, noisePower, noiseFormat)

    noiseVar = convertNoise(noisePower, noiseFormat);
    noiseMat = noiseVar*eye(numAntennas);
    
    % Calculate SE for LMMSE precoding
    % tic
    w_LMMSE = zeros(numAntennas, num_AP, num_UE, Nsim);
    for n = 1:Nsim
        w_LMMSE(:, :, :, n) = LMMSE_precoder(hhat(:, :, :, n), C, D, ...
                                            numAntennas, num_AP, num_UE, p, noiseMat);
    end
    % lmmse = toc
    w_LMMSE = scalePrecoding(w_LMMSE, rho);
    % lmmse_scaling = toc
    SE_LMMSE = SE_calculation(w_LMMSE,h,D,prelogFactor,Nsim,numAntennas, num_UE, noisePower, noiseFormat);
    % lmmse_se = toc

    % If the number of output arguments is > 1 calculate MR
    if nargout > 1
        w_MR = zeros(numAntennas, num_AP, num_UE, Nsim);
        for n = 1:Nsim
            w_MR(:, :, :, n) = MR_precoder(hhat(:, :, :, n), D);
        end
        % mr = toc
        w_MR = scalePrecoding(w_MR, rho);
        % mr_scaling = toc
        SE_MR = SE_calculation(w_MR,h,D,prelogFactor,Nsim,numAntennas, num_UE, noisePower, noiseFormat);
        % mr_se = toc
    end

    % Calculate SE for LMMSE precoding
    if nargout > 2
        w_LPMMSE = zeros(numAntennas, num_AP, num_UE, Nsim);
        for n = 1:Nsim
            w_LPMMSE(:, :, :, n) = LPMMSE_precoder(hhat(:, :, :, n), C, D, ...
                                                    numAntennas, num_AP, num_UE, p, noiseMat);
        end
        % lpmmse = toc
        w_LPMMSE = scalePrecoding(w_LPMMSE, rho);
        % lpmmse_scaling = toc
        SE_LPMMSE = SE_calculation(w_LPMMSE,h,D,prelogFactor,Nsim,numAntennas, num_UE, noisePower, noiseFormat);
        % lpmmse_se = toc
    end