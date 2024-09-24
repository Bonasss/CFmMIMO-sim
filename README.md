# PAC

## Scenario generation

A scenario script is provided in **predefClusters.m** which places APs and UEs in a 2D area, 
and computes distances among them and network-centric clusters. It is the foundation for
further simulations.
Other relevant files:
- **computePairwiseDist.m**, for computing UE-to-AP distances
- **assignPredefinedClusters.m** for UE cluster assignment

## Channel estimation

The channel estimation uses a method from section 4.2 of “Foundations of User-Centric Cell-Free 
Massive MIMO.” by Demir, Özlem Tuğfe, Emil Björnson, and Luca Sanguinetti. The channel estimate
are computed by sampling a normal distribution with covariance matrix obtained from known channel
statistics. 
Functions have been developed for this scope:
- **pilotCorrMat.m** computes the pilot correlation matrix **$\Psi$** at the AP.
- **rayleighMat.m** computes the spatial correlation matrix for correlated Rayleigh fading
- **estimateChannel.m** samples the channel estimates **$\hat{h}_{kl}$**