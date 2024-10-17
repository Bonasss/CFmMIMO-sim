function [Hhat,H,B,C] = channelEstimates(R,nbrOfRealizations,L,K,N,tau_p,pilotIndex,p)

%INPUT:
%R                 = Matrix with dimension N x N x L x K where (:,:,l,k) is
%                    the spatial correlation matrix between AP l and UE k,
%                    normalized by noise variance
%nbrOfRealizations = Number of channel realizations
%L                 = Number of APs
%K                 = Number of UEs in the network
%N                 = Number of antennas per AP
%tau_p             = Number of orthogonal pilots
%pilotIndex        = Vector containing the pilot assigned to each UE
%p                 = Uplink transmit power per UE (same for everyone)
%
%OUTPUT:
%Hhat         = Matrix with dimension L*N x nbrOfRealizations x K where
%               (:,n,k) is the estimated collective channel to UE k in
%               channel realization n.
%H            = Matrix with dimension L*N x nbrOfRealizations x K with the
%               true channel realizations. The matrix is organized in the
%               same way as Hhat.
%B            = Matrix with dimension N x N x L x K where (:,:,l,k) is the
%               spatial correlation matrix of the channel estimate between
%               AP l and UE k, normalized by noise variance
%C            = Matrix with dimension N x N x L x K where (:,:,l,k) is the
%               spatial correlation matrix of the channel estimation error
%               between AP l and UE k, normalized by noise variance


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
Np = sqrt(0.5)*(randn(N,nbrOfRealizations,L,tau_p) + 1i*randn(N,nbrOfRealizations,L,tau_p));

%Prepare to store results
Hhat = zeros(N,L,K,nbrOfRealizations);

if nargout>2
    B = zeros(size(R));
end

if nargout>3
    C = zeros(size(R));
end


%Go through all APs
for l = 1:L
    
    %Go through all pilots
    for t = 1:tau_p
        
        %Compute processed pilot signal for all UEs that use pilot t
        %according to (4.4) with an additional scaling factor \sqrt{tau_p}

        yp = sqrt(p)*tau_p*squeeze(sum(H(:,l,t==pilotIndex,:),3)) + sqrt(tau_p)*Np(:,:,l,t);
        
        %Compute the matrix in (4.6) that is inverted in the MMSE estimator
        %in (4.5)
        PsiInv = (p*tau_p*sum(R(:,:,l,t==pilotIndex),4) + eyeN);
        
        %Go through all UEs that use pilot t
        for k = find(t==pilotIndex)'
            
            %Compute the MMSE estimate
            RPsi = R(:,:,l,k) / PsiInv;
            Hhat(:,l,k,:) = sqrt(p)*RPsi*yp;
            
            if nargout>2
                %Compute the spatial correlation matrix of the estimate
                %according to (4.7)
                B(:,:,l,k) = p*tau_p*RPsi*R(:,:,l,k);
            end
            
            if nargout>3
                %Compute the spatial correlation matrix of the estimation
                %error according to (4.9)
                C(:,:,l,k) = R(:,:,l,k) - B(:,:,l,k);
            end
            
        end
        
    end
    
end
