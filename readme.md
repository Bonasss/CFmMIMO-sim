# PAC

![SE_own](https://gits-15.sys.kth.se/storage/user/23557/files/89f90ffd-1dc2-47c3-b177-9dafa716e61f)


## Phase 1

### Scenario generation

_Authors_: Gabriele Bona, Vedant S. Rane

The scenario considered for phase 1 has the APs placed on an equispaced grid and the UEs deployed uniformly at random on the area. In order to have a pre-existing foundation supporting clustering, expected in phase 2, hard-coded clusters are implemented. In the script `midtermScenarioPlots.m`, a scenario is generated and displayed.

Reference code:
- **midtermScenarioPlots.m** display APs and UEs on a 2D area, colors them based on the cluster. UEs are connected to master AP with red dashed lines, and assigned pilot sequences are displayed for each UE.
- **generateScenario.m** Generates APs and UEs positions as well as computing distances.
- **generateScenarioHardClusters.m** Generates APs and UEs positions as well as computing distances and AP clusters.
- **computePairwiseDist.m** for computing UE-to-AP distances in a wrapped world
- **assignPredefinedClusters.m** for UE cluster assignment
- **plotScenario.m** function to plot the scenario.

![Scenario with masters and random pilots](./figures/ScenarioRandomPA.png)

*A top view of a scenario with 16 APs and 40 UEs, colors indicate clusters (hardcoded, the surface is dived in 4 quadrants). Red dashed lines indicate master AP, and numbers on the left of users indicate the assigned pilot sequence*

### Channel Modeling With Rayleigh

_Authors_: Fangpu Zhang, Zilin Ge

The function `channelModeling.m` simulates the wireless channel conditions between a set of Access Points (APs) and User Equipment (UEs) using an uncorrelated Rayleigh fading model. It computes the gain over noise ratio for each AP-UE pair based on path loss, shadow fading. The output includes the channel spatial correlation matrix **R**, and large scale fading coefficients $\beta_{kl}$ for each AP-UE pair.
Correlated Rayleigh still under development

Reference Code：
- **channelModeling.m**
- **channelModelingNorm.m**

![Small scale channel realizations gains](./figures/ChannelGain_total.png)

*The gain distribution vs distance of the channel realization gains normalized by noise*

### Channel estimation

_Authors_: Gabriele Bona, Vedant S. Rane

The channel estimation uses a method from section 4.2 of “Foundations of User-Centric Cell-Free 
Massive MIMO.” by Demir, Özlem Tuğfe, Emil Björnson, and Luca Sanguinetti. The channel estimate
are computed by processing the received UL signal at each AP. The function `channelEstimates.m` also generates channel realizations, for monte carlo simulation purposes.

Reference code:
- **channelEstimates.m** samples the channel estimates **$\hat{h}_{kl}$**, and computes channel statistics matrices **B** = **R**$\Psi^{-1}$**R** and **C = R - B**.

![NMSEs](./figures/PA_NMSE.png)

*NMSE CDF on channel estimates for two pilot allocation techniques: random and local minimum interference.*

### Precoding with Power Allocation
_Authors_: Xiaoyi Zhang, Xu Wang

We have developed several fundamental functions for precoding and implemented three distributed precoding schemes: MR precoding, L-MMSE precoding, and LP-MMSE precoding. We also modified the output parameter of estimateChannel() to obtain sufficient data.

In Test_SE.m, we compare these three precoding schemes by plotting the CDFs of the SE of UEs.

Reference Code：
- **midterm_poweralloc.m**
- **D_change.m**
- **Power_Allocation.m**
- **seCalculate.m**

![SE](./figures/SE_perf.png)

*CDF of downlink spectral efficiencies experienced by an user for 3 different precoding methods, using channel estimates and perfect channel knowledge. The scenario considered has 64 APs with 4 antennas per AP, and 16 UEs. AP clusters are hardcoded in quadrants as shown in the Figure 1. 300 setups are used to generate the curves.*

## Phase 2

### Simple Pilot Assignment
__Authors__: Gabriele Bona, Vedant S. Rane

We implemented a simple pilot assignment method based on minimizing interference at each UE's master AP. First a UE entering the network gets assigned a master AP $l$ based on the best gain $\beta_{kl}$. This master AP will assign the user pilot sequence $\tau$ based on: 
```math
\text{argmin}_t \sum_{i, \tau_i = t}^{k-1}\beta_{il}
```

![SE](./figures/SE_PA.png)


*CDF of downlink spectral efficiencies experienced by an user for 3 different precoding methods, using random and local minimum interference pilot assignment. The scenario considered has 64 APs with 4 antennas per AP, and 16 UEs. AP clusters are hardcoded in quadrants as shown in the Figure 1. 300 setups are used to generate the curves.*

### References:
Ozlem Tugfe Demir, Emil Bjornson, Luca Sanguinetti (2021), "Foundations of User-Centric Cell-Free Massive MIMO," Foundations and Trends in Signal Processing, Vol. 14, No. 3-4, pp 162-472, DOI: 10.1561/2000000109

Zaher, Mahmoud, Ozlem Tugfe Demir, Emil Bjornson, and Marina Petrova. “Learning-Based Downlink Power Allocation in Cell-Free Massive MIMO Systems.” IEEE Transactions on Wireless Communications 22, no. 1 (January 2023): 174–88. https://doi.org/10.1109/TWC.2022.3192203.
