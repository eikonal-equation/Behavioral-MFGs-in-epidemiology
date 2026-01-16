# Behavioral-MFGs-in-epidemiology

This (soon to be public) repository contains MATLAB codes used to generate all examples presented in the paper "Behavioral patterns and mean-field games in epidemiological models" by Finnegan Buckley and Alexander Vladimirsky. 


# License #
This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version. This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see http://www.gnu.org/licenses/.

# Manuscript #
**Preprint:** <https://arxiv.org/abs/2512.20547>  

**Abstract:**
We introduce a new type of Mean Field Game epidemiological models, in which subpopulations have different behavioral patterns: some are viewed as "highly rational" (choosing Nash-equilibrium long-term strategies) while others follow pre-specified "non-rational" patterns (e.g., either sticking to their usual habits or trying to mimic those around them). Our model also allows for occasional behavioral switches, which rational individuals also take into account when formulating their Nash-equilibrium strategies. While this modeling approach is general, here we develop it for individuals choosing their "contact rates" within a particular Susceptible-Infected-Recovered-Susceptible-Dead (SIRSD) epidemics model. The latter is based on a frequency-based force of infection and the mortality rate that rapidly increases once the proportion of infected individuals exceeds some prescribed threshold, resulting in a strain on medical resources. Numerical tests illustrate the properties of our model and highlight the ways in which additional/non-rational behavioral patterns and behavioral switching increase the impact of infectious diseases. The paper aims to build a bridge between two distinct communities of epidemiological modelers and to promote the consideration of behavioral patterns in broader Mean Field Games literature.

# Contributions & Acknowledgements # 
  * Problem statement and general modeling approach by A. Vladimirsky.
  * Modeling details A. Vladimirsky and F. Buckley.
  * Numerical implementation by F. Buckley and A. Vladimirsky.
  * Numerical experiments by F. Buckley.
  * Interpretation of results and contextualization by A. Vladimirsky and F. Buckley.
  * Manuscript writing and editing by A. Vladimirsky and F. Buckley.
  * Funded by the National Science Foundation (award DMS-2111522) as well as the Air Force Office of Scientific Research (award FA9550-22-1-0528) and the second author’s Royal Society Wolfson Visiting Fellowship. A part of this work was done during the second author’s sabbatical year at Imperial College London (ICL), and he is thus grateful to ICL for its hospitality.
  * The authors also thank A. Gumel for pointing out many relevant papers and S. Ellner for useful suggestions on improving the manuscript.

# Instructions #
  
**Computations carried out using MATLAB version R2021a.** 

<font color="red">(Finn's unsorted/unedited instuctions follow.)</font>

All files in this folder will produce plots with no input, just through running in MATLAB. Outputs are described below, and descriptive comments are provided within the files themselves. 

SINGLE RUNS
==================================================================

___switching_grapher.m___  
***All features in the model can be run using this script***

Plots susceptible, infected, recovered, and dead populations with o, r, f subpopulations and behavioral switching. 

Plots (one figure, 2 subplots):  
    - Population dynamics: Plots susceptible, infected, recovered, and dead populations over the time horizon. Susceptible is broken down into S_o, S_r, and S_f.  
    - Contact dynamics   : c*(t) for S_o (optimizers) and c_f for S_f (followers) with constant reference lines cbar_I and cbar_R  

Note: If you want to run trials with your own parameters, this script is the one to use. You can modify the zeta_matrix function to change switching styles, and change the parameters to your desired values to see any single epidemic run.   


___SIRSD200.m___  
	Runs by default: single horizon simulation (T=200) with 3 behavior groups: o (optimizer), r (reckless), f (follower), with no switching between behavioral groups using MFG dynamics.  
  Plots (one figure, 2 subplots):  
    - Population dynamics: Plots susceptible, infected, recovered, and dead populations over the time horizon  
    - Contact dynamics   : c*(t) for S_o with constant reference lines cbar_I and cbar_R  

Note: zeta_matrix and rho_r, rho_f can be changed to allow for any switching or subpopulation split desired  


___Segmented_SIRSD_MFG_solver.m___  
	Plots susceptible, infected, recovered, and dead populations with o and r subpopulations and no behavioral switching. (A more basic version of switching_grapher.m).  

Plots (one figure, 2 subplots):  
    - Population dynamics: Plots susceptible, infected, recovered, and dead populations over the time horizon. Susceptible is broken down into S_o and S_r.  
    - Contact dynamics   : c*(t) for S_o (optimizers) with constant reference lines cbar_I and cbar_R  


PARAMETER SWEEPS  
================================================  

___gamma_grapher.m___  
  Plots epidemic dynamics for a range of values of gamma, the rate of loss of immunity.  
  Plots:  
    - reckless: infections among a reckless only population  
    - inf     : infections among an optimizer only population  
    - cont    : MFG optimizer only contact policy c*(t)  


___I_0_grapher.m___  
  Plots epidemic dynamics for a range of values of I_0 (xi), the initial proportion if infections in the population.  
  Plots:  
    - reckless: infections among a reckless only population  
    - inf     : infections among an optimizer only population  
    - cont    : MFG optimizer only contact policy c*(t)  


___mu_grapher.m___  
  Plots epidemic dynamics for a range of values of mu, the rate of recovery.  
  Plots:  
    - reckless: infections among a reckless only population  
    - inf     : infections among an optimizer only population  
    - cont    : MFG optimizer only contact policy c*(t)  


___rho_grapher.m___
  Plots epidemic dynamics for a range of values of rho_r, the proportion of reckless in the population where the rest are optimizers.  
  Plots:  
    - inf     : total infections among both optimizers and reckless  
    - cont    : MFG optimizer only contact policy c*(t)  


___alpha_grapher.m___  
  Sweeps alpha, the coefficient controlling the optimizer to reckless switching rate, and plots epidemic dynamics for a 1/2 reckless 1/2 optimizer inital population.  
  Plots:  
    - inf         : total infections among all subpopulations  
    - cont        : optimizer contact policy c*(t)  
    - switch_rate : optimizer -> reckless switching rate  
    - pmeet_fig   : pRandomMeetInfects(t) (prob. a random contact causes infection)  


___delta_2_grapher.m___  
	Plots epidemic dynamics for a range of values of delta_2, the upper death-rate level in the smoothed death-rate function delta(I) among an only optimizer population.  
Plots:  
- reckless : infections under reference SIRSD_only dynamics  
- inf : infections under MFG equilibrium dynamics  
- cont : MFG optimizer contact policy c*(t)  
- dead : bar chart comparing terminal deaths D(T) under MFG vs SIRSD only dynamics  
- death_rate : realized death rate delta(I(t)) along the MFG trajectory  
- Value_diff : value gap V_S(t) - V_I(t) along the MFG trajectory  
- V_S_values : susceptible value function V_S(t) along the MFG trajectory  
- V_I_values : infected value function V_I(t) along the MFG trajectory  



HEATMAPS (DOUBLE SWEEPS)  
==================================================================  
___gamma_mu_grapher.m___  
	Plots 9x9 heatmaps of total dead and peak infection across a grid of gamma and mu values for an optimizer only population (no behavioral switching).  
Plots:  
	- peakI_reckless : heatmap of peak infected (up to t=50) under fixed-contact SIRSD-only dynamics  
	- peakI_opt : heatmap of peak infected (up to t=50) under MFG optimizer-only dynamics  
	- dead_reckless : heatmap of final dead D(T) under fixed-contact SIRSD-only dynamics  
	- dead_opt : heatmap of final dead D(T) under MFG optimizer-only dynamics  

___xi_rho_grapher.m___  
	Plots 11x9 heatmaps of total dead and peak infection across a grid of rho and xi values for an optimizer only population (no behavioral switching).  
Plots:  
	- peakI_reckless : heatmap of peak infected (up to t=50) under fixed-contact SIRSD-only dynamics  
	- peakI_opt : heatmap of peak infected (up to t=50) under MFG optimizer-only dynamics  
	- dead_reckless : heatmap of final dead D(T) under fixed-contact SIRSD-only dynamics  
	- dead_opt : heatmap of final dead D(T) under MFG optimizer-only dynamics  






