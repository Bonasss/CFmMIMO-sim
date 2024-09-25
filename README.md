# Precoding with Power Allocation
Authors: Xiaoyi Zhang, Xu Wang

This repository implements the uplink and downlink processing for Maximum Ratio (MR) precoding and the power allocation in cell-free MIMO systems. 

We have developed functions for both uplink and downlink to calculate the signal power and incoherent interference received by each UE after applying MR precoding and power allocation, as well as the coherent interference between UEs.

Reference:
Ozlem Tugfe Demir, Emil Bjornson, Luca Sanguinetti (2021), "Foundations of User-Centric Cell-Free Massive MIMO," Foundations and Trends in Signal Processing, Vol. 14, No. 3-4, pp 162-472, DOI: 10.1561/2000000109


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