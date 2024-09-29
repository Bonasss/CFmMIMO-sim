# PAC

## Phase 1

### Channel Modeling With Rayleigh

Authors: Fangpu Zhang, Zilin Ge

The function channelModelingWithRayleigh simulates the wireless channel conditions between a set of Access Points (APs) and User Equipment (UEs) using an uncorrelated Rayleigh fading model. It computes the gain over noise ratio for each AP-UE pair based on path loss, shadow fading, and Rayleigh fading. The output includes the channel gain matrix, and fading coefficients.
Correlated Rayleigh still under development

Reference Code：
- **channelModelingWithRayleigh.m**
- **channelModeling.m**
- **functionRlocalscattering.m**

### Precoding with Power Allocation
Authors: Xiaoyi Zhang, Xu Wang

We have developed several fundamental functions for precoding and implemented three distributed precoding schemes: MR precoding, L-MMSE precoding, and LP-MMSE precoding. We also modified the output parameter of estimateChannel() to obtain sufficient data.

In Test_Precoding_PowerAllocation.m, we compare these three precoding schemes by plotting the CDFs of the SE of UEs.

Reference Code：
- **D_change.m**
- **Power_Allocation.m**
- **SE_calculate.m**
- **MR_precoding.m**
- **LMMSE_precoding.m**
- **LPMMSE_precoding.m**

### Scenario generation

Authors: Gabriele Bona, Vedant S. Rane

A scenario script is provided in **testPredefClusters.m** which places APs and UEs in a 2D area, 
and computes distances among them and network-centric clusters. It is the foundation for
further simulations.

Reference code:
- **computePairwiseDist.m** for computing UE-to-AP distances in a wrapped world
- **assignPredefinedClusters.m** for UE cluster assignment

### Channel estimation

Authors: Gabriele Bona, Vedant S. Rane

The channel estimation uses a method from section 4.2 of “Foundations of User-Centric Cell-Free 
Massive MIMO.” by Demir, Özlem Tuğfe, Emil Björnson, and Luca Sanguinetti. The channel estimate
are computed by sampling a normal distribution with covariance matrix obtained from known channel
statistics. 

Reference code:
- **pilotCorrMat.m** computes the pilot correlation matrix **$\Psi$** at the AP.
- **rayleighMat.m** computes the spatial correlation matrix for correlated Rayleigh fading
- **estimateChannel.m** samples the channel estimates **$\hat{h}_{kl}$**, and pilot correlation matrix
- **testScenarioAndChannel.m** validates scenario and channel estimation by plotting clusters and NMSE vs UE power.

Reference:
Ozlem Tugfe Demir, Emil Bjornson, Luca Sanguinetti (2021), "Foundations of User-Centric Cell-Free Massive MIMO," Foundations and Trends in Signal Processing, Vol. 14, No. 3-4, pp 162-472, DOI: 10.1561/2000000109