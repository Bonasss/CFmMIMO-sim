function SE = SE_calculation(w,h,D,prelogFactor,Nsim, numAntennas, num_UE, noisePower, noiseFormat)

    % Function to calculate SE of each user
    % INPUT:
    % w:                Precoding vector
    % h :               N x L x K x Nsim matrix with true channel realizations
    % D :               L x K matrix of 0s and 1s. If element in position (l, k) = 1, AP l serves UE
    % prelogFactor :    Prelog factor (1 in the ideal case)
    % Nsim :            Number of Monte Carlo simulations
    % numAntennas :     Number of antennas per AP
    % num_UE :          Number of UEs
    % num_AP :          Number of APs
    % noiseVar :        Noise variance
    % noiseFormat :     String indicating the format of noise power,
    %                   possible values are "dbw" (default) | "w" | "dbm"

    % OUTPUT:
    % SE:               Spectral efficiency of each user

    noiseVar = convertNoise(noisePower, noiseFormat);
    signal = zeros(num_UE,1);
    interf = zeros(num_UE,1);

    for n = 1:Nsim
       
        % reshape channel and precoding to KxLN to compute sum
        % efficiently
        Hk_flat = reshape(h(:, :, :, n), [], num_UE);
        wk_flat = reshape(w(:, :, :, n), [], num_UE);
        % compute the A = KxK precoding preduct where element A(i, j) is
        % sum_{l}h_il * D_jl * w_jl
        precodingProduct = Hk_flat' * (wk_flat .* repelem(D, numAntennas, 1));
        % The useful signal for user k is A(k, k)
        signal = signal + diag(precodingProduct);
        % The interference is instead
        interf = interf + sum(abs(precodingProduct).^2, 2);

    end

    signal = signal ./ Nsim;
    interf = interf ./ Nsim;
    signal = abs(signal).^2;

    % Compute SE in Corollary 6.3
    SE = prelogFactor*real(log2(1 + signal ./ (interf - signal + noiseVar)));

end