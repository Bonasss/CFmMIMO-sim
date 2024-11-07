function SE = SE_calculation(w,h,D,prelogFactor,Nsim,num_UE,num_AP,noisePower, noiseFormat)

    % Function to calculate SE of each user
    % INPUT:
    % w:                Precoding vector
    % h :               NL x K x Nsim matrix with true channel realizations
    % clustMat :        L x K matrix of 0s and 1s. If element in position (l, k) = 1, AP l serves UE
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

    signal = zeros(num_UE,1);
    interf = zeros(num_UE,1);

    % Checking noise format is among the valid formats
    if noiseFormat == "dbw"
        noiseVar = db2pow(noisePower);
    elseif noiseFormat == "w"
        noiseVar = noisePower;
    elseif noiseFormat == "dbm"
        noiseVar = db2pow(noisePower - 30);
    else
        error("Noise format not valid!")
    end

    for n = 1:Nsim
        
        % Go through all APs
        for k = 1:num_UE

            for l = 1:num_AP

                signal(k) = signal(k) + h(:,l,k,n)' * D(:,:,l,k) * w(:,l,k,n);

            end
     
        end

        for k = 1:num_UE

            sum_k = 0;

            for i = 1:num_UE

                sum_l = 0;

                for l = 1:num_AP

                    sum_l = sum_l + h(:,l,k,n)' * D(:,:,l,i) * w(:,l,i,n);

                end

                sum_k = sum_k + abs(sum_l).^2;

            end

            interf(k) = interf(k) + sum_k; 

        end

    end

    signal = signal ./ Nsim;
    interf = interf ./ Nsim;
    signal = abs(signal).^2;

    % Compute SE in Corollary 6.3
    SE = prelogFactor*real(log2(1 + signal ./ (interf - signal + noiseVar)));

end