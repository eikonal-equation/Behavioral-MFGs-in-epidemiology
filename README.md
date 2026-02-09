# Behavioral-MFGs-in-epidemiology

This public repository contains MATLAB codes used to generate all examples presented in the paper "Behavioral patterns and mean-field games in epidemiological models" by Finnegan Buckley and Alexander Vladimirsky. 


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
  
All figures in the manuscript can be produced by simply running the corresponding MATLAB script as described below. To the right of the name of each script is the number of the figure in the manuscript produced by that script. Scripts are presented in order of appeareance of respective figures in the manuscript. All computations carried out using MATLAB version R2021a.


**=====SIRSD200.m===== (Figure 1)**

Runs by default: basic SIRSD dynamics over a 200 day time interval. No selfish optimization or switching behaviors.

Plots population dynamics: susceptible, infected, recovered, and dead populations over the time horizon.


**=====SIRSD_MFG_solver.m===== (Figure 3)**

Plots basic SIRSD dynamics along with MFG dynamics with contact rates. No switching between behavioral groups.

Plots
* reckless: SIRSD dynamics
* inf: MFG dynamics
* cont: contact rate for MFG dynamics


**=====I_0_grapher.m===== (Figure 4)**

Plots epidemic dynamics for a range of values of I_0 (xi), the initial proportion of infections in the population. Uses a simplified implementation where the whole population is a single behavioral group (with no switching) in order to study sensitivity to I_0.

Plots
* reckless: infection dynamics among reckless only populations
* inf     : infection dynamics among optimizer only populations
* cont    : MFG optimizer only contact policy c*(t)


**=====mu_grapher.m===== (Figure 5)**

Plots epidemic dynamics for a range of values of mu, the rate of recovery from infection. Uses a simplified implementation where the whole population is a single behavioral group (with no switching) in order to study sensitivity to mu.

Plots
* reckless: infection dynamics among reckless only populations
* inf     : infection dynamics among optimizer only populations
* cont    : MFG optimizer only contact policy c*(t)


**=====gamma_grapher.m===== (Figure 6)**

Plots epidemic dynamics for a range of values of gamma, the rate of loss of immunity to infection. Uses a simplified implementation where the whole population is a single behavioral group (with no switching) in order to study sensitivity to gamma.

Plots
* reckless: infection dynamics among reckless only populations
* inf     : infection dynamics among optimizer only populations
* cont    : MFG optimizer only contact policy c*(t)


**=====gamma_mu_grapher.m===== (Figure 7)**

Plots 9x9 heatmaps of total dead and peak infection across a grid of gamma and mu values for an optimizer only population (no behavioral switching).

Plots
* peakI_reckless : heatmap of peak infected (up to t=50) under fixed-contact SIRSD-only dynamics
* peakI_opt : heatmap of peak infected (up to t=50) under MFG optimizer-only dynamics
* dead_reckless : heatmap of final dead D(T) under fixed-contact SIRSD-only dynamics
* dead_opt : heatmap of final dead D(T) under MFG optimizer-only dynamics


**=====delta_2_grapher.m===== (Figure 8)**

Plots epidemic dynamics for a range of values of delta_2, the upper death-rate level in the smoothed death-rate function delta(I). Uses a simplified implementation where the whole population is a single behavioral group (with no switching).

Plots
* reckless : infections under reference SIRSD_only dynamics
* inf : infections under MFG equilibrium dynamics
* cont : MFG optimizer contact policy c*(t)
* dead : bar chart comparing terminal total deaths, D(T), under MFG vs SIRSD only dynamics
* death_rate : realized death rate delta(I(t)) along the MFG trajectory
* Value_diff : value gap V_S(t) - V_I(t) along the MFG trajectory
* V_S_values : susceptible value function V_S(t) along the MFG trajectory
* V_I_values : infected value function V_I(t) along the MFG trajectory


**=====rho_grapher.m===== (Figure 9)**

Plots epidemic dynamics for a range of values of rho_r, the proportion of reckless in the population where the rest are optimizers.
Plots
* inf     : total infections among both optimizers and reckless
* cont    : MFG optimizer only contact policy c*(t)


**=====xi_rho_grapher.m===== (Figure 10)**

Plots 11x9 heatmaps of total dead and peak infection across a grid of rho and xi values for an optimizer only population (no behavioral switching).

Plots
* peakI_reckless : heatmap of peak infected (up to t=50) under fixed-contact SIRSD-only dynamics
* peakI_opt : heatmap of peak infected (up to t=50) under MFG optimizer-only dynamics
* dead_reckless : heatmap of final dead D(T) under fixed-contact SIRSD-only dynamics
* dead_opt : heatmap of final dead D(T) under MFG optimizer-only dynamics


**=====Segmented_SIRSD_MFG_solver.m===== (Figure 11)**

Plots susceptible, infected, recovered, and dead populations for a population with only optimizers and reckless, and a regime with optimizers, reckless, and followers with no switching between behavioral groups.

Plots
* pops1: epidemic dynamics for a 50/50 optimizer reckless split
* cont1: MFG optimizer only contact policy c*(t) for the population with a 50/50 reckless/optimizer split
* pops2: epidemic dynamics for a 50/25/25 reckless, optimizer, follower split
* cont2: MFG optimizer only contact policy c*(t) for the population with a 50/25/25 reckless/optimizer/follower split


**=====switching_grapher.m===== (Figure 12)**

***Note that all features in the model can be run using this script.  All others can be viewed as simplified versions of it.***

Plots susceptible, infected, recovered, and dead populations with o, r, f subpopulations and constant behavioral switching with lambda = 1/30. 

Plots
* pops1: epidemic dynamics for a 50/50 optimizer reckless split with switching btween r and o
* cont1: MFG optimizer only contact policy c*(t) for the population described in pops1
* pops2: epidemic dynamics for an initial population of only optimizers with switching between all behavioral groups
* cont2: MFG optimizer only contact policy c*(t) for the initial population described in pops2

Note: If you want to run trials with your own parameters, this script is the one to use. You can modify the zeta_matrix function to change switching styles (non-constant, or constant), and change the parameters to your desired values to see any single epidemic run. 


**=====alpha_grapher.m===== (Figure 13)**

Sweeps alpha, the coefficient controlling the optimizer to reckless switching rate, and plots epidemic dynamics for a 1/2 reckless 1/2 optimizer inital population. Alpha-dependent switching between optimizers and reckless is enabled, there is no switching to follower. 
  
Plots
* inf         : total infections among all subpopulations
* cont        : optimizer MFG optimal contact policy c*(t)
* switch_rate : optimizer -> reckless switching rate
* pmeet_fig   : pRandomMeetInfects(t) (prob. a random contact causes infection)




