% SE

function [SE,signal_power,interf_sum,SINR] = SE_calculate(L,K,h,D,w,noise,prelogFactor)

    signal = zeros(K,1);
    signal_power = zeros(K,1);
    interf = zeros(K,1);
    interf_sum = zeros(K,1);

    % SINR

    for k = 1:K

        for l = 1:L

            signal(k) = signal(k) + mean(h(:,l,k)' * D(:,:,l,k) * w(:,l,k));

        end

        signal_power(k) = abs(signal(k)) ^ 2;

    end

    for k = 1:K

        for i = 1:K
    
            for l = 1:L
    
                interf(k) = interf(k) + h(:,l,k)' * D(:,:,l,i) * w(:,l,i);
    
            end
    
            interf_mean = mean(abs(interf(k))^2);

            interf_sum(k) = interf_sum(k) + interf_mean;
    
        end

    end

    SINR = signal_power ./ (interf_sum + noise - signal_power);

    SE = prelogFactor .* log2(1+SINR);

end