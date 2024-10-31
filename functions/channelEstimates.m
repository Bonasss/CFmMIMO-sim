function [Hhat,H,B,C, NMSEs] = channelEstimates(R,nbrOfRealizations,L,K,N,tau_p,pilotIndex,p)

    % Function that estimates all channels. Based on section 4.2 of Massive
    % MIMO book
    %
    % Inputs:
    % --------------------
    % numAP : no of APs
    % numUE : no of UEs
    % numAntennas : no of Antennas on each AP
    % R : N x N x L x K spatial correlation matrices normalized by noise
    % tau_p : length of pilot sequence
    % pilotIndex : vector of length numUE, each element is the pilot index
    % for a user
    % p : UE UL power in linear units
    %
    % Outputs:
    % --------------------
    % Hhat = N x L x K x numRealizations  generated channel estimates
    % H : N x L x K x numRealizations channel realizations
    % B = N x N x L x K   collection of channel estimate covariance matrices
    % C = N x N x L x K collection of channel estimate error covariance matrices
    % NMSEs = L x K matrix of NMSE of channel estimate for each AP/UE pair


%% Generate channel realizations

%Generate uncorrelated Rayleigh fading channel realizations
H = (randn(N,L,K,nbrOfRealizations)+1i*randn(N,L,K,nbrOfRealizations));


%Go through all channels and apply the spatial correlation matrices
for l = 1:L
    
    for k = 1:K
        
        %Apply correlation to the uncorrelated channel realizations
        Rsqrt = sqrtm(R(:,:,l,k));
        H(:,l,k,:) = sqrt(0.5) * Rsqrt * squeeze(H(:,l,k,:));
        
    end
    
end


%% Perform channel estimation

%Store identity matrix of size N x N
eyeN = eye(N);

%Generate realizations of normalized noise
Np = randn(N,nbrOfRealizations,L,tau_p, "like", 1i);

%Prepare to store results
Hhat = zeros(N,L,K,nbrOfRealizations);

if nargout>2
    B = zeros(size(R));
end

if nargout>3
    C = zeros(size(R));
end

if nargout>4
    NMSEs = zeros(L, K);
end


%Go through all APs
for l = 1:L
    
    %Go through all pilots
    for t = 1:tau_p
        
        %Compute processed pilot signal for all UEs that use pilot t
        %according to (4.4) 
        yp = sqrt(p*tau_p)*squeeze(sum(H(:,l,t==pilotIndex,:),3)) + Np(:,:,l,t);
        
        %Compute the matrix in (4.6) that is inverted in the MMSE estimator
        %in (4.5)
        PsiInv = (p*tau_p*sum(R(:,:,l,t==pilotIndex),4) + eyeN);
        
        %Go through all UEs that use pilot t
        for k = find(t==pilotIndex)'
            
            %Compute the MMSE estimate
            RPsi = R(:,:,l,k) / PsiInv;
            Hhat(:,l,k,:) = sqrt(p)*RPsi*yp;
            
            if nargout>2
                % Compute the spatial correlation matrix of the estimate
                % according to (4.7)
                B(:,:,l,k) = p*tau_p*RPsi*R(:,:,l,k);
            end
            
            if nargout>3
                % Compute the spatial correlation matrix of the estimation
                % error according to (4.9)
                C(:,:,l,k) = R(:,:,l,k) - B(:,:,l,k);
            end

            if nargout>4
                % Compute the NMSE for channel (l, k) according to (4.12)
                NMSEs(l, k) = trace(C(:, :, l, k))/trace(R(:, :, l, k));
            end
           
        end
        
    end
    
end
